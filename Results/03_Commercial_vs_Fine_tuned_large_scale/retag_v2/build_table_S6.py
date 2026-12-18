"""Rebuild Table S6, the worked examples behind Table S5.

The old table drew its examples from the v1 `different_entity` tag. Under the
revised classification two of its four cases are the same protein described
differently and a third is an exchange, so the examples are reselected.

Examples are selected by GENE, and each gene's label is then found by its text
triple. They were previously selected by triple_id, which is not stable: the ids
in retag_v2_blinding_key.csv are assigned by numbering the sorted text triples
of changed_PDs_tagged.csv, so correcting the BioMedBERT reference-cleaning
artefact renumbered them all. Gene plus text is stable.

Selection is deliberate, not automatic, and the reasons are recorded in the
`why_chosen` column so the editor can swap any of them:

  * both comparisons are represented
  * the supplementary rows show one coherent failure mode, the arm without
    supplementary material falling back on the paper's biosynthetic-cluster
    framing instead of naming the enzyme
  * the fine-tuned rows are the highest pair counts, and include the repeated
    CWC2 misassignment
  * PCHAS_0818300 is deliberately excluded: the classifier returned
    cannot_tell on it, and whether merozoite organizing protein MOP and
    condensin complex subunit CAP-G are the same locus needs the source paper

Run: py build_table_S6.py
"""
import collections
import csv
import io
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R3 = os.path.dirname(HERE)
OUT = os.path.join(HERE, "table_S6_examples.csv")

ARMS = {"supplementary": ("noSUPP", "withSUPP"),
        "fine_tuned": ("commercial", "finetuned")}
SRC = {"supplementary": ("SUPP_vs_noSUPP/changed_PDs_tagged.csv",
                         "RPD_noSUPP", "RPD_withSUPP"),
       "fine_tuned": ("LARGE_SCALE_NOSUPP_VS_FINETUNED/changed_PDs_tagged.csv",
                      "RPD_commercial", "RPD_finetuned")}
PRETTY = {"noSUPP": "Without supplementary", "withSUPP": "With supplementary",
          "commercial": "Commercial pipeline", "finetuned": "Fine-tuned model"}

PICKS = [
    ("AN6007", "supplementary",
     "the cluster-framing failure mode, with a clear curated enzyme"),
    ("AN3222", "supplementary",
     "same mode, polyketide synthase asserted for a 5'-nucleotidase"),
    ("AN8377", "supplementary",
     "names the wrong member of the right cluster, a subtler error"),
    ("PBANKA_1233000", "fine_tuned",
     "asserts an MDM2 ligase, a pathway absent from Plasmodium"),
    ("PBANKA_0713800", "fine_tuned",
     "a ubiquitin-ribosomal fusion in place of the NEDD8 E1 subunit"),
    ("PBANKA_1454500", "fine_tuned",
     "the CWC2 misassignment, the fine-tuned model's most repeated wrong name"),
    ("PCHAS_0927800", "supplementary",
     "same protein, but the classifier flags the arm without supplementary "
     "material as wrong: MFR5 is an MFS-related transporter, not a P4-ATPase"),
]


def rd(p):
    with io.open(p, encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh))


def labels_by_text():
    """(comparison, curated, arm_a, arm_b) -> full label record, in arm terms."""
    inp = {r["case_id"]: r for r in rd(os.path.join(HERE, "retag_v2_inputs.csv"))}
    key = {r["case_id"]: r for r in rd(os.path.join(HERE, "retag_v2_blinding_key.csv"))}
    out = {}
    for r in rd(os.path.join(HERE, "retag_v2_deblinded.csv")):
        cid = r["case_id"]
        i, k = inp[cid], key[cid]
        an, bn = ARMS[r["comparison"]]
        a = i["PD_1"] if k["PD_1_is_which_arm"] == an else i["PD_2"]
        b = i["PD_2"] if k["PD_2_is_which_arm"] == bn else i["PD_1"]
        out[(r["comparison"], i["curated_PD"].strip(), a.strip(), b.strip())] = {
            "identity": r["identity"], "information": r["information"],
            "correctness": r["correctness_raw"], "doubtful_arm": r["doubtful_arm"],
            "note": r["note"], "organism": i["organism"]}

    add = os.path.join(HERE, "retag_v2_newpairs_tags.csv")
    if os.path.isfile(add):
        for r in rd(add):
            an, bn = ARMS[r["comparison"]]
            info = r["information"]
            if r["PD_1_is_which_arm"] != an:
                info = {"gain_pd2": "loss_pd2", "loss_pd2": "gain_pd2"}.get(info, info)
            info = {"gain_pd2": "gain", "loss_pd2": "loss"}.get(info, info)
            corr = r["correctness_likely"]
            doubt = ""
            if corr in ("pd1_doubtful", "pd2_doubtful"):
                holder = "PD_1" if corr == "pd1_doubtful" else "PD_2"
                doubt = r["%s_is_which_arm" % holder]
            out[(r["comparison"], r["curated"].strip(), r["arm_a"].strip(),
                 r["arm_b"].strip())] = {
                "identity": r["identity"], "information": info,
                "correctness": corr, "doubtful_arm": doubt,
                "note": r["note"], "organism": ""}
    return out


LAB = labels_by_text()

# gene -> (its row, its text triple, how many pairs share that triple)
index = {}
for comp, (rel, a, b) in SRC.items():
    rows = rd(os.path.join(R3, rel))
    tri = collections.Counter()
    for x in rows:
        tri[((x["Official_Description"] or "").strip(), (x[a] or "").strip(),
             (x[b] or "").strip())] += 1
    for x in rows:
        t = ((x["Official_Description"] or "").strip(), (x[a] or "").strip(),
             (x[b] or "").strip())
        index.setdefault((comp, x["gene_ID"]), (x, t, tri[t]))

out_rows = []
for gene, comp, why in PICKS:
    found = index.get((comp, gene))
    if found is None:
        raise SystemExit("ERROR: %s is no longer in the %s changed set" % (gene, comp))
    x, t, n_pairs = found
    lab = LAB.get((comp,) + t)
    if lab is None:
        raise SystemExit("ERROR: no v2 label for %s; run retag_v2_newpairs.py --run" % gene)
    an, bn = ARMS[comp]
    out_rows.append({
        "Comparison": comp,
        "Classification": "%s, %s" % (lab["identity"], lab["information"] or "none"),
        "Correctness": lab["correctness"],
        "Arm judged wrong": lab["doubtful_arm"] or "not determined",
        "Gene": gene,
        "Organism": lab["organism"] or x.get("species_plot", ""),
        "Pairs": n_pairs,
        "Curated description": t[0],
        PRETTY[an]: t[1],
        PRETTY[bn]: t[2],
        "Classifier note": lab["note"],
        "why_chosen": why,
    })

cols = ["Comparison", "Classification", "Correctness", "Arm judged wrong",
        "Gene", "Organism", "Pairs", "Curated description",
        "Without supplementary", "With supplementary",
        "Commercial pipeline", "Fine-tuned model", "Classifier note",
        "why_chosen"]
with io.open(OUT, "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    for r in out_rows:
        w.writerow(r)

print("wrote %s  (%d examples)" % (os.path.basename(OUT), len(out_rows)))
for r in out_rows:
    print("\n%-14s %s  [%s pairs]  %s"
          % (r["Comparison"], r["Gene"], r["Pairs"], r["Classification"]))
    print("   curated : %s" % r["Curated description"])
    for a in ("Without supplementary", "With supplementary",
              "Commercial pipeline", "Fine-tuned model"):
        if r.get(a):
            print("   %-22s: %s" % (a, r[a]))
    print("   wrong arm: %s" % r["Arm judged wrong"])
    print("   why     : %s" % r["why_chosen"])
