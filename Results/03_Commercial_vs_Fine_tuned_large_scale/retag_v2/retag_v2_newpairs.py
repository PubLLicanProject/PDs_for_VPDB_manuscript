"""Classify the triples that entered the changed set after the scoring fix.

Correcting the BioMedBERT reference-cleaning artefact moved the tier of some
pairs, so the changed-pair frames moved: supplementary 762 -> 694 pairs and
fine-tuned 698 -> 632. Most triples are unaffected, but a few pairs newly
became tier-changed and so have no v2 label, while others left the set and
their labels simply go unused.

Labels are matched to triples by their TEXT, not by triple_id. The ids in
retag_v2_blinding_key.csv were assigned by numbering the sorted text triples of
changed_PDs_tagged.csv, so any change to that file renumbers everything; the
text triple is the stable key.

Blinding follows retag_v2_build_inputs.py: PD_1 holds arm A or arm B on a coin
seeded from SEED plus the triple's text, so the assignment is deterministic and
reproducible without depending on the row order of a file that has changed.

Run:  py retag_v2_newpairs.py           # list what needs classifying
      py retag_v2_newpairs.py --run     # classify and write the addendum
"""
import collections
import csv
import io
import json
import os
import random
import sys

import retag_v2_run as R

HERE = os.path.dirname(os.path.abspath(__file__))
R3 = os.path.dirname(HERE)
SEED = 20261022
OUT = os.path.join(HERE, "retag_v2_newpairs_tags.csv")

ARMS = {"supplementary": ("noSUPP", "withSUPP"),
        "fine_tuned": ("commercial", "finetuned")}
SRC = {"supplementary": ("SUPP_vs_noSUPP/changed_PDs_tagged.csv",
                         "RPD_noSUPP", "RPD_withSUPP"),
       "fine_tuned": ("LARGE_SCALE_NOSUPP_VS_FINETUNED/changed_PDs_tagged.csv",
                      "RPD_commercial", "RPD_finetuned")}


def rd(p):
    with io.open(p, encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh))


def labelled_by_text():
    """Existing v2 labels, keyed by (comparison, curated, arm_a, arm_b)."""
    inp = {r["case_id"]: r for r in rd(os.path.join(HERE, "retag_v2_inputs.csv"))}
    key = {r["case_id"]: r for r in rd(os.path.join(HERE, "retag_v2_blinding_key.csv"))}
    out = {}
    for r in rd(os.path.join(HERE, "retag_v2_deblinded.csv")):
        cid = r["case_id"]
        i, k = inp[cid], key[cid]
        an, bn = ARMS[r["comparison"]]
        a = i["PD_1"] if k["PD_1_is_which_arm"] == an else i["PD_2"]
        b = i["PD_2"] if k["PD_2_is_which_arm"] == bn else i["PD_1"]
        out[(r["comparison"], i["curated_PD"].strip(), a.strip(), b.strip())] = r
    return out


def holdout_by_text():
    return {(r["comparison"], r["curated"].strip(), r["pd_arm_a"].strip(),
             r["pd_arm_b"].strip()) for r in rd(os.path.join(HERE, "retag_v2_holdout.csv"))}


def uncovered():
    have, held = labelled_by_text(), holdout_by_text()
    todo = []
    for comp, (rel, a, b) in SRC.items():
        tri = collections.defaultdict(list)
        for x in rd(os.path.join(R3, rel)):
            tri[(comp, (x["Official_Description"] or "").strip(),
                 (x[a] or "").strip(), (x[b] or "").strip())].append(x)
        for t, rows in sorted(tri.items()):
            if t in have or t in held:
                continue
            todo.append({"comparison": comp, "curated": t[1], "arm_a": t[2],
                         "arm_b": t[3], "n_pairs": len(rows),
                         "gene": rows[0].get("gene_ID", ""),
                         "organism": rows[0].get("species_plot",
                                                 rows[0].get("genus_group", ""))})
    return todo


def blind(t):
    """Deterministic PD_1/PD_2 order, seeded from the triple's own text."""
    rng = random.Random("%d|%s|%s|%s" % (SEED, t["curated"], t["arm_a"], t["arm_b"]))
    pd1_is = "arm_a" if rng.random() < 0.5 else "arm_b"
    p1, p2 = ((t["arm_a"], t["arm_b"]) if pd1_is == "arm_a"
              else (t["arm_b"], t["arm_a"]))
    return pd1_is, p1, p2


def main(run):
    todo = uncovered()
    print("triples needing classification: %d (%d pairs)"
          % (len(todo), sum(t["n_pairs"] for t in todo)))
    for t in todo:
        print("   %-14s %-28s %d pair(s)" % (t["comparison"], t["gene"], t["n_pairs"]))
        print("      curated : %s" % t["curated"])
        print("      arm_a   : %s" % t["arm_a"])
        print("      arm_b   : %s" % t["arm_b"])
    if not run or not todo:
        if not run:
            print("\n(dry run; pass --run to classify)")
        return

    R.load_key()
    import anthropic
    client = anthropic.Anthropic()
    recs = []
    for n, t in enumerate(todo, 1):
        pd1_is, p1, p2 = blind(t)
        row = {"gene": t["gene"] or "(unnamed)", "organism": t["organism"] or "(unspecified)",
               "curated_PD": t["curated"], "PD_1": p1, "PD_2": p2}
        print("\n[%d/%d] %s" % (n, len(todo), t["gene"]))
        msg = client.messages.create(**R.params(row))
        parsed, err = R.parse(R.text_of(msg))
        if parsed is None:
            print("   VALIDATION FAILED: %s" % err)
            print("   raw: %s" % R.text_of(msg)[:400])
            sys.exit("stopping: a reply did not validate, nothing written")
        an, bn = ARMS[t["comparison"]]
        recs.append({
            "comparison": t["comparison"], "gene": t["gene"],
            "curated": t["curated"], "arm_a": t["arm_a"], "arm_b": t["arm_b"],
            "arm_a_name": an, "arm_b_name": bn, "n_pairs": t["n_pairs"],
            "PD_1_is_which_arm": an if pd1_is == "arm_a" else bn,
            "PD_2_is_which_arm": bn if pd1_is == "arm_a" else an,
            "identity": parsed["identity"], "information": parsed["information"],
            "correctness_likely": parsed["correctness_likely"],
            "note": parsed["note"], "model": R.MODEL, "seed": SEED,
        })
        print("   %s / %s / %s" % (parsed["identity"], parsed["information"],
                                   parsed["correctness_likely"]))
        print("   %s" % parsed["note"])

    cols = list(recs[0].keys())
    with io.open(OUT, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in recs:
            w.writerow(r)
    print("\nwrote %s (%d rows)" % (os.path.basename(OUT), len(recs)))


if __name__ == "__main__":
    main("--run" in sys.argv)
