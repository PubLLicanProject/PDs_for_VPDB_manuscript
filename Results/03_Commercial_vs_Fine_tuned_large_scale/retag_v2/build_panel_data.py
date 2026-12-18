"""Expand the v2 triple labels to pairs, and write the panel data and Table S5.

Supplementary Figure 4C and 7B both plotted the old single-axis categories and
have to be redrawn. The seven cells realised in the rebuilt Table S5 are
mutually exclusive and exhaustive, so each panel stays a single stacked bar; it
is the classes that change, not the design.

4C keeps its x-axis of genus, over the supplementary comparison.
7B keeps its x-axis of which arm scored better, over the fine-tuned comparison.

KEYING. Labels are matched to pairs by the TEXT triple (curated PD, arm A text,
arm B text), not by triple_id. The ids in retag_v2_blinding_key.csv were
assigned by numbering the sorted text triples of changed_PDs_tagged.csv, so when
that file changes every id shifts and an id-keyed join would silently attach the
wrong label. This matters because correcting the BioMedBERT reference-cleaning
artefact moved the changed frames (supplementary 762 -> 694 pairs, fine-tuned
698 -> 632): most triples are unaffected, a few left the set, and 7 newly
entered and were classified by retag_v2_newpairs.py.

The triples used as worked examples inside RETAG_V2_PROMPT.md stay excluded, so
the plotted totals sit below the changed-pair counts.

Run: py build_panel_data.py
"""
import collections
import csv
import io
import os

HERE = os.path.dirname(os.path.abspath(__file__))
R3 = os.path.dirname(HERE)

ARMS = {"supplementary": ("noSUPP", "withSUPP"),
        "fine_tuned": ("commercial", "finetuned")}
SRC = {"supplementary": ("SUPP_vs_noSUPP/changed_PDs_tagged.csv",
                         "RPD_noSUPP", "RPD_withSUPP"),
       "fine_tuned": ("LARGE_SCALE_NOSUPP_VS_FINETUNED/changed_PDs_tagged.csv",
                      "RPD_commercial", "RPD_finetuned")}

# display names, in plotting order; {a} and {b} take the arm names
CLASSES = [
    ("same_none", "Same protein, no information change"),
    ("same_exchange", "Same protein, information exchanged"),
    ("same_gain", "Same protein, {b} adds"),
    ("same_loss", "Same protein, {a} adds"),
    ("different", "Different protein named"),
    ("refusal_gain", "Refusal, {b} has the content"),
    ("refusal_loss", "Refusal, {a} has the content"),
]


def rd(p):
    with io.open(p, encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh))


def labels_by_text():
    """(comparison, curated, arm_a, arm_b) -> identity / information / doubtful arm.

    The main run is de-blinded already. The addendum carries its own blinding
    record, so its PD_1 / PD_2 answers are resolved to arm terms here.
    """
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
            "doubtful_arm": r["doubtful_arm"], "source": "main"}

    add = os.path.join(HERE, "retag_v2_newpairs_tags.csv")
    if os.path.isfile(add):
        for r in rd(add):
            an, bn = ARMS[r["comparison"]]
            # information is reported PD_1 -> PD_2; restate it arm_a -> arm_b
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
                "doubtful_arm": doubt, "source": "addendum"}
    return out


def holdout_texts():
    p = os.path.join(HERE, "retag_v2_holdout.csv")
    return {(r["comparison"], r["curated"].strip(), r["pd_arm_a"].strip(),
             r["pd_arm_b"].strip()) for r in rd(p)}


def classify(lab):
    ident, info = lab["identity"], lab["information"]
    if ident in ("different_entity", "other"):
        return "different"
    if ident == "refusal":
        return "refusal_gain" if info == "gain" else "refusal_loss"
    return {"none": "same_none", "exchange": "same_exchange",
            "gain": "same_gain", "loss": "same_loss"}[info]


LAB, HELD = labels_by_text(), holdout_texts()
rows_out = {c: [] for c in SRC}
tri_counts = {c: collections.Counter() for c in SRC}
pair_counts = {c: collections.Counter() for c in SRC}
doubt_tri = {c: collections.Counter() for c in SRC}
doubt_pairs = {c: collections.Counter() for c in SRC}
held_pairs = collections.Counter()
missing = collections.Counter()

for comp, (rel, a, b) in SRC.items():
    tri = collections.defaultdict(list)
    for x in rd(os.path.join(R3, rel)):
        tri[(comp, (x["Official_Description"] or "").strip(),
             (x[a] or "").strip(), (x[b] or "").strip())].append(x)
    for t, rows in tri.items():
        if t in HELD:
            held_pairs[comp] += len(rows)
            continue
        lab = LAB.get(t)
        if lab is None:
            missing[comp] += len(rows)
            continue
        cls = classify(lab)
        cell = (lab["identity"], lab["information"] or "none")
        tri_counts[comp][cell] += 1
        pair_counts[comp][cell] += len(rows)
        if lab["doubtful_arm"]:
            doubt_tri[comp][lab["doubtful_arm"]] += 1
            doubt_pairs[comp][lab["doubtful_arm"]] += len(rows)
        for x in rows:
            rows_out[comp].append({
                "genus_group": (x.get("genus_group") or "").strip(),
                "tier_change": (x.get("tier_change") or "").strip(),
                "class": cls, "gene_ID": x.get("gene_ID", ""),
            })

for comp in SRC:
    print("%-16s %4d pairs classified, %d held out, %d unlabelled"
          % (comp, len(rows_out[comp]), held_pairs[comp], missing[comp]))
if sum(missing.values()):
    raise SystemExit("ERROR: unlabelled pairs remain; run retag_v2_newpairs.py --run")


def write_panel(name, comp, group_col, path):
    an, bn = ARMS[comp]
    rows = [r for r in rows_out[comp] if r[group_col]]
    counts = collections.Counter((r[group_col], r["class"]) for r in rows)
    order = {k: i for i, (k, _) in enumerate(CLASSES)}
    with io.open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([group_col, "class_key", "class_label", "class_order", "n_pairs"])
        for (g, c), n in sorted(counts.items(), key=lambda kv: (kv[0][0], order[kv[0][1]])):
            w.writerow([g, c, dict(CLASSES)[c].format(a=an, b=bn), order[c], n])
    print("  %s: %d pairs over %d groups -> %s"
          % (name, len(rows), len({r[group_col] for r in rows}), os.path.basename(path)))


print()
write_panel("4C", "supplementary", "genus_group",
            os.path.join(HERE, "panel_4C_data.csv"))
write_panel("7B", "fine_tuned", "tier_change",
            os.path.join(HERE, "panel_7B_data.csv"))

# Table S5 as a file, so 06_Manuscript_Tables builds from the v2 classification
# rather than the superseded v1 tag taxonomy.
s5_path = os.path.join(HERE, "table_S5_v2.csv")
with io.open(s5_path, "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["comparison", "arm_a", "arm_b", "identity", "information",
                "triples", "pairs"])
    for comp in ("supplementary", "fine_tuned"):
        an, bn = ARMS[comp]
        for cell in sorted(tri_counts[comp]):
            w.writerow([comp, an, bn, cell[0], cell[1],
                        tri_counts[comp][cell], pair_counts[comp][cell]])
print("\nwrote %s" % os.path.basename(s5_path))

print("\n==================== Table S5 ====================")
for comp in ("supplementary", "fine_tuned"):
    an, bn = ARMS[comp]
    ntri = sum(tri_counts[comp].values())
    print("\n%s, %s to %s: %d triples, %d pairs"
          % (comp, an, bn, ntri, len(rows_out[comp])))
    print("  %-18s %-12s %8s %8s" % ("identity", "information", "triples", "pairs"))
    for cell in sorted(tri_counts[comp]):
        print("  %-18s %-12s %8d %8d"
              % (cell[0], cell[1], tri_counts[comp][cell], pair_counts[comp][cell]))
    print("  correctness doubt attaches to:")
    for arm in (an, bn):
        print("    %-12s %4d triples, %4d pairs"
              % (arm, doubt_tri[comp][arm], doubt_pairs[comp][arm]))
