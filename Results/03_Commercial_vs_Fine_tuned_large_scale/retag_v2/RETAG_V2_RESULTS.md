# Re-classification of the tier-change taxonomy

The taxonomy behind Table S5, Table S6 and Supplementary Figure 4C has been
re-derived. This note describes what was done, what it found, and what it
changes in the manuscript. The prompt is deposited in full as
`RETAG_V2_PROMPT.md`; development history is in `RETAG_V2_PROVENANCE.md`.

## Why

The original taxonomy placed eight mutually exclusive categories on one axis,
and one of them, `nomenclature_style_swap`, asserted both a form, "canonical
family nomenclature replaced by a functional, complex or localisation
paraphrase", and a consequence, "no information change". The second does not
follow from the first: `cullin-1` and `SCF ubiquitin ligase complex subunit
CUL1` name the same protein in different styles, but only one of them states
the complex. A blind re-grading by the lead author agreed with the original
labels across the taxonomy but on only 31.4% of that class, which located the
problem in the category definition rather than in the labelling.

The original tagger was also shown the arm names and the tier transition, so it
knew which description the similarity metrics had preferred before labelling
it, and the prompt it was given was not retained.

## Method

Unique description triples were classified by `claude-opus-5`: 1,048 in the main
run, plus 7 added after the scoring correction described below. Seven further
triples are used as worked examples inside the prompt and are held out.

**Three independent questions replace the single axis.** Identity:
`same_entity`, `different_entity`, `refusal`, `other`. Information, from PD_1 to
PD_2: `none`, `gain_pd2`, `loss_pd2`, `exchange`. Correctness:
`both_plausible`, `pd1_doubtful`, `pd2_doubtful`, `cannot_tell`. Overlap between
categories is impossible, `exchange` accommodates a pair that trades content,
and recording correctness separately means a description that adds a detail
counts as adding information whether or not the detail is true.

**A refusal is treated as an output, not a failure.** "No relevant gene info in
this paper" correctly reports that the publication will not support a
description, so what is lost is the whole of the other side's content. Where a
refusal is paired with a description naming the wrong protein, the refusal was
the informative answer and the direction reverses.

**The classification is blind.** Descriptions are presented as PD_1 and PD_2 in
randomised order, PD_1 holding the second arm on 510 of 1,048 rows. The model is
not shown which system produced which description, which scored better, the
similarity scores, the quality tiers, the tier transition, which comparison the
row belongs to, or the original label. Case identifiers are opaque and the two
comparisons are interleaved. The prompt was corrected once during the work; the
88 rows the correction could affect were re-classified under the final version,
and each row records in `retag_v2_tags.csv` which prompt produced it.

**Validation.** The lead author independently classified 92 of the triples under
the same three questions and the same rules, blind to the arms and to the
model's answers.

## The scoring correction, and what it moved

After the classification was complete, a defect was found in how the scorer
cleaned the curated reference. Removing the gene symbol and the word "putative"
left the preceding comma stranded, so `ATP-dependent DNA helicase UvrD,
putative` became `atp-dependent dna helicase ,` in the `NoSym` representation
that BioMedBERT embeds. The comma survives only where the curated description
ends `SYMBOL, putative`, which is about a fifth of VEuPathDB references, and it
depressed the cosine for those rows alone. Levenshtein and Jaccard read the
lemmatised `Clean` form and were unaffected, so Bronze and Failed could not
move; the damage was confined to the Gold/Silver boundary.

The scorer has been fixed and every file re-scored. Gold rises by 2.6 to 4.3
percentage points depending on the file, entirely at Silver's expense, so any
claim phrased as "good or better" is unchanged. Because the fine-tuned model's
outputs had been scored against a copy of the curated text with ", putative"
already removed, that arm never carried the artefact, and the comparison between
it and the commercial pipeline was the one place the bias was asymmetric. Both
arms are now scored against the same references.

The changed-pair frames moved as a result: the supplementary comparison from 762
to 694 pairs and the fine-tuned comparison from 698 to 632. Most triples are
unaffected; a few left the set and 7 newly entered and were classified under the
deposited prompt by `retag_v2_newpairs.py`. Labels are matched to pairs by their
text, not by `triple_id`, because the ids are assigned by numbering the sorted
triples of `changed_PDs_tagged.csv` and therefore shift whenever that file does.

## Findings

### Protein misidentification is concentrated in the fine-tuned model

| | Supplementary (noSUPP vs withSUPP) | Fine-tuned (commercial vs fine-tuned) |
|---|---|---|
| Triples / pairs | 589 / 689 | 392 / 630 |
| `different_entity` | 29 triples, 4.9% | **41 triples, 10.5%** |
| `different_entity`, pairs | 29 pairs, 4.2% | **75 pairs, 11.9%** |
| Arm judged wrong | noSUPP in 27 of 29 | **fine-tuned in 39 of 41** |

Where the two systems name different proteins, the fine-tuned model is the one
carrying the error in 39 of 41 cases. Correctness, judged independently of
identity, points the same way across the whole frame: doubt attaches to the
fine-tuned model on 96 triples and 153 pairs, against 6 triples and 8 pairs for
the commercial pipeline. The supplementary comparison is closer to balanced, 48
triples against 20.

The refusals carry the same signal. All 14 descriptions paired with a
supplementary-arm refusal are correct, and they divide evenly between the arms,
7 each. Of the 3 paired with a commercial refusal, where the fine-tuned model
answered a question the pipeline had declined, 2 name the wrong protein.

### A reused name is only an error when it spans different proteins

The fine-tuned model reuses specific protein names across unrelated genes, but
reuse on its own is not a fault: `Fungal-specific Zn (II) 2Cys6 transcription
factor` is its output for 50 genes and is the correct name for all of them, each
sharing one curated description. What distinguishes a misassignment is the
number of **distinct curated descriptions** a single output is given to.

| | outputs reused across 3 or more distinct curated PDs | worst case |
|---|---|---|
| Fine-tuned model | **11** | `pre-mRNA-splicing factor CWC2`, 8 curated PDs across 22 genes |
| Commercial pipeline | **2** | `autophagy inhibitor UIS3`, 3 curated PDs across 5 genes |

CWC2 is the clear instance: one specific, confident, wrong name applied to 22
genes whose curators describe 8 different proteins. A model that answers with a
plausible but wrong specific name is harder for a curator to catch than one that
answers vaguely, which is the practical case for the pipeline over the
fine-tuned model.

### Most changed pairs trade content rather than gaining or losing it

`exchange` is the largest single class in both comparisons: 259 of 589
supplementary triples and 170 of 392 fine-tuned triples. Of the triples the
original taxonomy recorded as carrying no information change, 77% state a
difference under the revised questions. This is the category the original
instrument lacked, and its absence is what produced the disagreement that
prompted the re-classification.

### Table S5, rebuilt

**Supplementary**, noSUPP to withSUPP, 589 triples and 689 pairs:

| Identity | Information | Triples | Pairs |
|---|---|---|---|
| same_entity | none | 71 | 85 |
| same_entity | gain | 148 | 188 |
| same_entity | loss | 68 | 84 |
| same_entity | exchange | 259 | 289 |
| different_entity | exchange | 29 | 29 |
| refusal | gain | 7 | 7 |
| refusal | loss | 7 | 7 |

**Fine-tuned**, commercial to fine-tuned, 392 triples and 630 pairs:

| Identity | Information | Triples | Pairs |
|---|---|---|---|
| same_entity | none | 36 | 52 |
| same_entity | gain | 20 | 24 |
| same_entity | loss | 122 | 239 |
| same_entity | exchange | 170 | 236 |
| different_entity | exchange | 41 | 75 |
| refusal | gain | 1 | 2 |
| refusal | loss | 2 | 2 |

Among same-entity pairs the supplementary arm gains over the arm without
supplementary material by 2.24:1, against 2.3:1 in the published table, so the
benefit holds in direction and closely in magnitude. Refusals divide evenly
between the two arms, so processing supplementary material does not change how
often the pipeline declines. In the fine-tuned comparison the commercial
pipeline holds the extra content by 9.96:1 by pairs, against the published
7.2:1. Of the fine-tuned model's 20 same-entity gains, 5 carry a doubt against
it.

### Agreement with an independent human classification

| Field | Agreement | Weighted to the frame |
|---|---|---|
| Identity | 86 of 92, 93.5% | **97.1%** |
| Correctness, which arm, where both name one | **11 of 11, 100%** | 100% |
| Correctness, class | 70 of 92, 76.1% | 84.8% |
| Information, including direction | 48 of 92, 52.2% | 54.3% |
| Information, which arm holds the extra | 26 of 29, 89.7% | 96.2% |

Identity and the attribution of error reproduce between a human reader and the
model. The information axis does not, and the residual is specific rather than
diffuse: on 27 cases the human reads a direction where the model reads
`exchange`, turning on whether a gene symbol carries the meaning of its
expansion. The human credits it, so that `transcription termination factor
Wdr82` retains the WD-repeat content of `WD repeat domain 82 homolog` through
the symbol while adding a function. The model does not, under the rule
forbidding information to be read out of a recognised name, so each side holds
something the other lacks. We report this as an unresolved difference of
reading. It bears on neither the identity nor the correctness finding, and the
direction of the supplementary-material benefit holds under both readings.

The validation sample was drawn before the scoring correction. The agreement
counts above are unaffected, since neither the descriptions nor either set of
labels changed, but 88 of the 100 sampled triples remain in the corrected frame
and the design weights refer to the frame as it then stood.

## Consequences for the manuscript

1. **Table S5** is replaced by the cross-tabulation above.
2. **Table S6** is rebuilt from the new identity column.
3. **Supplementary Figure 4C**, "Tag composition per genus", and
   **Supplementary Figure 7B**, "Why does the tier differ?", both plot the
   original seven categories and cannot stand. Panels 4A, 4B and 7A are
   regenerated from the corrected scoring but keep their design. The seven cells
   realised in the rebuilt Table S5 are mutually exclusive and exhaustive, so
   each panel redraws as a single stacked bar in those classes, keeping its
   current x-axis: genus for 4C, and which arm scored better for 7B. Both are
   PowerPoint composites and need reassembling.
4. **Supplementary Methods S7** gains the model, the deposited prompt, the
   blinding, and the per-row prompt record.
5. The note that nomenclature convention "splits almost symmetrically, as it
   should" is withdrawn.
6. Information gains are described as added **specificity**, not added
   accuracy, with correctness cited as the bound on the difference.
7. The identity finding belongs in the main text rather than the supplement.
8. The treatment of a refusal as a legitimate output rather than a pipeline
   failure is load-bearing and is stated in the methods.
9. Gold rates rise by 2.6 to 4.3 percentage points, so every quoted Gold or
   "excellent" figure needs updating. Good-or-better figures are unchanged.

## Limitations

The classifier cannot consult the publication, so correctness is a doubt raised
from the curated description and general knowledge, not a verification.
`different_entity` is a floor rather than an estimate: it can only be reached
where the curated description is specific enough to adjudicate, and many curated
descriptions are generic or carry a putative qualifier.

Seven triples are held out as worked examples in the prompt, and remain excluded
by decision, so counts read 689 and 630 pairs rather than 694 and 632. Restoring
them would alter counts in Tables S5, S7, S10 and S12 for no gain in validity,
since their labels were assigned by the same reader whose agreement the exercise
measures. An eighth held-out triple left the changed set under the corrected
scoring and no longer needs excluding.

The classification was performed by a language model, as was the original. It is
an independent re-reading of the same text under a corrected instrument,
checked against one human reader, not a human adjudication of the descriptions.

## Reproduction

```
py retag_v2_build_inputs.py            # frame, blinding, holdout
py retag_v2_run.py submit / collect    # classification, Batch API
py retag_v2_rerun.py merge             # final-prompt rows
py retag_v2_analyse.py                 # de-blinding and Table S5
py retag_v2_newpairs.py --run          # triples that entered after the rescoring
py build_panel_data.py                 # panel data and the Table S5 cross-tab
py build_table_S6.py                   # worked examples
Rscript plot_panels.R                  # Supplementary Figures 4C and 7B
py ../blind_check/analyse_regrade.py   # agreement with the human reader
```

Prompt: `RETAG_V2_PROMPT.md`. Provenance and development history:
`RETAG_V2_PROVENANCE.md`. Data: `retag_v2_inputs.csv`,
`retag_v2_blinding_key.csv`, `retag_v2_holdout.csv`, `retag_v2_tags.csv`,
`retag_v2_deblinded.csv`, `retag_v2_newpairs_tags.csv`.
