# Classification of low-scoring LLM product descriptions — findings

> **Who assigned these labels.** The `failure_type`, agreement and hierarchy
> labels over all 2,475 rows were assigned by **Claude Opus 4.8**, not by a
> person. They were checked by JT, who independently assigned the same four
> labels to 100 pairs while blind to the model's answers: agreement 93.9%
> weighted on the Yes/Review/No judgement and 91.0% weighted on failure type
> after combining the two naming classes. See `JT_verification/`, and
> Supplementary Methods S6.
>
> **The classification prompt is not recoverable.** It was run inside a Claude
> Code session that has since passed the 30-day history retention window. The
> model is recorded; the prompt is not, and cannot be reconstructed. Treat this
> as a limitation of the classification, stated in the supplement.
>
> An earlier version of this file described the work as a hand review. That was
> wrong and is corrected throughout.

**Scope.** Classification of the pipeline's *worst-scoring* product descriptions (PDs) against curator ground-truth (GT) PDs, to work out whether low NLP scores reflect genuine LLM errors or scoring artefacts, and to inform the `verifyPDs` prompt. Two passes: (1) the original low scorers, (2) the same gene–paper pairs after swapping in the best-of-candidate PD.

**Artefacts produced** (in this directory):
- `low_scorers_review_annotated.csv` — all 2,475 rows, labelled by Claude Opus 4.8 (`failure_type`, `curator_putative_placeholder`, `LLM_hierarchy`, `GroundTruth_hierarchy`, `LLM_and_groundTruth_agreement`, `agreement_note`).
- `low_scorers_disagreements_worklist.csv` + `low_scorers_disagreement_theme_summary.csv` — the 141 No/Review cases, themed.
- `low_scorers_bestof_reassessed.csv` — the 1,049 rows whose PD changed after the best-of swap, re-assessed + abbreviation-categorised.
- `disagreement_analysis.R`, `bestof_reassessment_analysis.R` — re-runnable; plots in `review_plots/`.

---

## 1. Dataset

- **2,475 rows** (1,525 distinct LLM/GT pairs; 1,181 pairs occur once). Every row scored **"Acceptable or worse" and "No match"** (2,462) or "One-word-out" (13).
- Long-tailed and ortholog-duplicated: the same mismatch recurs across species (e.g. `VPS52`, `IMC1m`, `MyoJ` each 10–11×), so the top 200 pairs cover only ~41 % of rows.
- Genera: *Plasmodium* 1,842 · *Trypanosoma* 255 · Fungi 161 · *Toxoplasma* 125 · *Leishmania* 64 · Amoebozoa 14 · Other 14.
- **76 % of GT PDs contain "putative"; only 1.7 % of LLM PDs do.** 66 % of genes carry orthology/similarity evidence codes (ISO 910 + ISS 735) — exactly the genes curators annotate conservatively.

## 2. Headline: the low scores are mostly *metric false-negatives*, not LLM errors

Assigned agreement over all 2,475 rows:

| verdict | rows | % |
|---|---|---|
| **Yes** — same gene, both accurate, different aspect highlighted | 2,334 | 94 % |
| **No** — genuine mismatch | 77 | 3 % |
| **Review** — uncertain | 64 | 3 % |

The genuine errors concentrate in **two** `failure_type`s; the bucket the metric punishes hardest (`nomenclature_divergence`) is 96 % legitimate agreement:

```
failure_type              No  Review   Yes
symbol_collapse           18       0     0     <- 100% genuine error
llm_no_content            49       1     4     <- extraction failures
nomenclature_divergence    8      54  1291     <- 96% Yes (scoring artefact)
shared_symbol_reframed     2       6   967     <- 99% Yes
llm_too_terse              0       3    72
```

**The NLP composite score cannot separate these classes** — the Yes/Review/No score distributions overlap almost completely (see `review_plots/05_score_vs_agreement.png`), which is the core justification for treating these "failures" as under-credited rather than wrong.

### Why "same gene, different words" is so common
- **Role vs. molecular identity.** LLM describes the biological role; curator gives the molecular identity. Both correct.
  - `cell division regulator ARK3` ⟷ `aurora-related kinase ARK3`
  - `deubiquitinase OTUD6B` ⟷ `OTU domain-containing protein OTUD6B`
  - `rhoptry secretion regulator ND9` ⟷ `ND9 protein`
  - The LLM is the *more specific* side ~3:1 (it commits to a gene symbol in 81 % of cases; `LLM_hierarchy` = `specific_function`).
- **Curator "putative" placeholder vs. confident LLM** (dominant in *Plasmodium*, 87 % putative):
  - `copper metallochaperone SCO1` ⟷ `protein SCO1, putative`
  - `Class VI myosin MyoJ` ⟷ `myosin J, putative`
- **Divergent nomenclature** (widest in Fungi): the curator uses one generic family label for many uncharacterised genes.
  - `Fungal-specific Zn(2)-Cys(6) domain-containing transcription factor, putative` was the GT for **42** different genes, each given a specific name by the LLM (`Sclerotia-like`, `capsule biosynthesis regulator FKH101`, …).

## 3. The genuine error classes (worth the curator's / prompt's attention)

From the 141 No+Review cases (`…theme_summary.csv`):

| theme | rows | illustrative example |
|---|---|---|
| **extraction_failure** (no usable PD) | 53 | `no relevant gene info in this paper`, `hypothetical protein, conserved` returned when the paper does characterise the gene |
| **unverifiable LLM claim** | 41 | symbol matches but the LLM adds a functional claim we can't confirm (`Unc51-like kinase IMC35`, `CENP-C paralog AKiT10`) |
| **symbol_collapse** (one label → many genes) | 20 | `DEAD-box RNA helicase mt-LAF2` stamped onto ~18 *distinct* mitoribosomal-subunit genes (`mS41`, `mS48`, `mS61`…) in one *Trypanosoma* paper |
| ortholog/paralog ambiguity | 7 | LLM `AP2-O5` vs curator `AP2-G3` (wrong ApiAP2 paralog) |
| annotation conflict (LLM vs curator) | 6 | `CPK1` as pheromone-MAPK (LLM) vs calcium-dependent kinase (curator) |
| wrong_identity | 4 | `40S ribosomal protein S3` vs `60S ribosome biogenesis factor NIP7`; `ATP synthase subunit` vs `eIF3 subunit H` |
| symbol/name collision | 3 | see §4 |

## 4. The gene-symbol problem (the actionable one)

Low scores often hide a match that lives **inside the gene symbol**. We categorised, for every reassessed pair, how the shared symbol/acronym maps across the two descriptions:

- **`LLM_abbreviates_GT`** — the LLM's terse symbol *encodes* the words the curator spells out. This is the `MFR5`/`FD1` pattern the analysis was seeded with:
  - `aminophospholipid-transporting P4-type ATPase MFR5` ⟷ `major facilitator superfamily-related transporter` — **MFR = Major Facilitator Related**
  - `putative RNA helicase FD1` ⟷ `female development protein FD1` — **FD = Female Development**
  - `cell division regulator ARK3` ⟷ `aurora-related kinase ARK3` — **ARK = Aurora-Related Kinase**
  - others: **CAMK** = calcium/calmodulin-dependent kinase; **CARP** = cAMP response protein; **MIT** = Mg²⁺/metal-ion transporter; **MORN** = membrane occupation and recognition nexus; **SCC** = sister chromatid cohesion; **FZC** = fungal Zn2Cys6.
- **`GT_abbreviates_LLM`** — the curator uses the short form, the LLM spells it out:
  - `iron-sulfur cluster assembly protein HCF101` ⟷ `Fe-S cluster assembly factor HCF101` (**Fe-S = iron-sulfur**)
  - `ATP-binding cassette subfamily F member 1` ⟷ `ABC transporter F family member 1` (**ABC**)
  - `ovarian tumor domain-containing deubiquitinase OTUD6B` ⟷ `OTU domain-containing protein OTUD6B` (**OTU = ovarian tumor**)
- **`abbreviation_mismatch`** — a small but real error class: the LLM *invents a wrong expansion* of a symbol:
  - **`IMP1`** ("immune mapped protein 1") mislabelled as **"inner membrane complex protein"** (IMP/IMC collision)
  - **`FOPL`** ("FGR1 oncogene partner-like") expanded as "flagellar outer dense fiber of sperm tails protein"

## 5. Swapping in the best-of-candidate PD helps

For the **1,049 rows** (747 distinct pairs) where the pipeline's best candidate differed from the low scorer, ground truth unchanged:

| | Yes | Review | No |
|---|---|---|---|
| original low scorer | 999 | 31 | 19 |
| **best-of candidate** | **1,017** | **26** | **6** |

**31 recovered** (No/Review → Yes) vs 13 regressed (Yes → No/Review, mostly candidates that became *vaguer*, e.g. "conserved protein"). Clean recoveries: `FD1` → exactly `female development protein FD1`; `MFR5` → `major facilitator superfamily transporter MFR5`; also `PTP1`, `Nup637`, `U1A`, `AKiT7`, `kelch K10`, `CBAP`, `PRP1=phosphoglucomutase`. The mitoribosome collapse only partly improved (a generic "mitoribosome biogenesis factor" replacing the wrong helicase). Crucially, most changed pairs became `no_abbreviation` **because the better candidate spells the symbol out** — i.e. the fix for the low score is to resolve the symbol into a product phrase when it's supportable.

## 6. Implications for the `verifyPDs` prompt

1. **Resolve the gene symbol into a product phrase when its meaning is supported** — by the paper *or* by well-established nomenclature — and keep the symbol for disambiguation (`aurora-related kinase ARK3`, not `cell division regulator ARK3` alone). This directly converts symbol-hidden matches into scored matches and matches curator style.
2. **Never invent an expansion.** If unsure what a symbol stands for, keep the acronym plus only what the paper supports — a wrong expansion (`IMP1` → "inner membrane complex protein") is worse than an honest acronym.
3. **One identity per gene.** Don't transfer a paper's headline-factor name (e.g. `mt-LAF2`) onto every distinct gene in a multi-subunit study.
4. **Don't regress to generic.** Reserve `hypothetical protein, conserved` for genes the paper genuinely leaves uncharacterised; re-check for a specific identity first.

*(Draft rule block + six new SENIOR AUDITOR examples covering categories 1–4 were prepared for `pipeline/prompts.py`; `prompts.py` is identical between the dev folder and the `JT` branch of `VPDB_AI_gene_paper_summary`, so they apply cleanly there.)*

## 7. Caveats

- `Yes/No/Review` reflect the reviewer's biological judgement, not an external database; `Review` flags genuine uncertainty and is where curator input adds most value.
- `failure_type`/`agreement`/abbreviation labels were assigned by Claude Opus 4.8 and verified by JT on a blind sample of 100; hierarchy factors are approximate for a handful of borderline PDs. The classification prompt is not recoverable (see the note at the top).
