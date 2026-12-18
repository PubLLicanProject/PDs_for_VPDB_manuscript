"""Build the blinded input file for the v2 re-tagging.

Frame is the same 1,056 unique text triples the v1 tagging worked on, built
by the same collapse as blind_check/build_blind_sample.py so the two rounds
are comparable triple for triple.

Blinding: the two arms are presented as PD_1 and PD_2 in a randomised order,
and nothing in the input file says which comparison a row belongs to. The
mapping goes in the key, which the analysis reads and the model never sees.

Run: py retag_v2_build_inputs.py
"""
import collections
import csv
import io
import os
import random

SEED = 20261022

# The seven worked examples in RETAG_V2_PROMPT.md are real triples from this
# frame, so they are held out of the scored set: a tagger shown the answer
# cannot be said to have reached it. Example 1 doubles as the Rule 3 "none"
# case and SUPP_012 as the Rule 3 "gain" case, hence eight ids for seven
# examples. Each carries one pair, so the cost is 8 triples and 8 pairs.
HOLDOUT = {
    "SUPP_417": "example 1, none by expansion (ISP1)",
    "FINE_008": "example 2, identical text (UvrD)",
    "SUPP_205": "example 3, gain by added domain (OTUD1D)",
    "SUPP_445": "example 4, loss by dropped specificity (KKT13)",
    "FINE_203": "example 5, exchange (Lsm1)",
    "FINE_238": "example 6, different_entity (ERC/biP)",
    "SUPP_063": "example 7, refusal (DDX27)",
    "SUPP_012": "rule 3, symbol added (AP2-EXP2)",
}

HERE = os.path.dirname(os.path.abspath(__file__))
R3 = os.path.dirname(HERE)

SOURCES = [
    ("supplementary", "SUPP_vs_noSUPP/changed_PDs_tagged.csv",
     "Official_Description", "RPD_noSUPP", "RPD_withSUPP", "noSUPP", "withSUPP"),
    ("fine_tuned", "LARGE_SCALE_NOSUPP_VS_FINETUNED/changed_PDs_tagged.csv",
     "Official_Description", "RPD_commercial", "RPD_finetuned", "commercial", "finetuned"),
]


def rd(p):
    with io.open(p, encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh))


def collapse(rows, cur, a, b):
    out = {}
    for x in rows:
        k = ((x[cur] or "").strip(), (x[a] or "").strip(), (x[b] or "").strip())
        r = out.setdefault(k, {"n_pairs": 0, "genes": set(), "pmids": set(),
                               "organisms": set(), "tag": (x["Tag"] or "").strip(),
                               "notes": (x["Notes"] or "").strip()})
        r["n_pairs"] += 1
        r["genes"].add((x.get("gene_ID") or "").strip())
        r["pmids"].add((x.get("pmid") or "").strip())
        r["organisms"].add((x.get("species_plot") or x.get("genus_group") or "").strip())
    return out


frame = []
for label, rel, cur, a, b, an, bn in SOURCES:
    tri = collapse(rd(os.path.join(R3, rel)), cur, a, b)
    for i, (k, v) in enumerate(sorted(tri.items()), 1):
        frame.append({
            "triple_id": "%s_%03d" % (label[:4].upper(), i),
            "comparison": label,
            "curated": k[0], "pd_arm_a": k[1], "pd_arm_b": k[2],
            "arm_a_name": an, "arm_b_name": bn,
            "v1_tag": v["tag"], "v1_note": v["notes"], "n_pairs": v["n_pairs"],
            "gene": sorted(v["genes"])[0] if v["genes"] else "",
            "organism": sorted(v["organisms"])[0] if v["organisms"] else "",
        })

held = [x for x in frame if x["triple_id"] in HOLDOUT]
frame = [x for x in frame if x["triple_id"] not in HOLDOUT]
assert len(held) == len(HOLDOUT), "holdout ids not all found: %s" % (
    sorted(set(HOLDOUT) - {x["triple_id"] for x in held}),)

hold = os.path.join(HERE, "retag_v2_holdout.csv")
with io.open(hold, "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["triple_id", "comparison", "reason", "n_pairs", "v1_tag",
                "curated", "pd_arm_a", "pd_arm_b"])
    for x in sorted(held, key=lambda y: y["triple_id"]):
        w.writerow([x["triple_id"], x["comparison"], HOLDOUT[x["triple_id"]],
                    x["n_pairs"], x["v1_tag"], x["curated"],
                    x["pd_arm_a"], x["pd_arm_b"]])
print("held out %d triples (%d pairs) used as worked examples in the prompt"
      % (len(held), sum(x["n_pairs"] for x in held)))

print("frame: %d unique triples" % len(frame))
for c, n in collections.Counter(x["comparison"] for x in frame).most_common():
    print("   %-16s %4d" % (c, n))

rng = random.Random(SEED)
for x in frame:
    x["pd1_is"] = "arm_a" if rng.random() < 0.5 else "arm_b"
rev = sum(1 for x in frame if x["pd1_is"] == "arm_b")
print("\nPD_1 holds arm B on %d of %d rows" % (rev, len(frame)))

# Neither the case id nor the row order may encode the comparison. triple_id
# is prefixed SUPP_ / FINE_, so the model gets an opaque case_id instead and
# the two comparisons are interleaved. The key holds the mapping.
rng.shuffle(frame)
for i, x in enumerate(frame, 1):
    x["case_id"] = "T%04d" % i

inp = os.path.join(HERE, "retag_v2_inputs.csv")
with io.open(inp, "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["case_id", "gene", "organism", "curated_PD", "PD_1", "PD_2"])
    for x in frame:
        p1, p2 = ((x["pd_arm_a"], x["pd_arm_b"]) if x["pd1_is"] == "arm_a"
                  else (x["pd_arm_b"], x["pd_arm_a"]))
        w.writerow([x["case_id"], x["gene"], x["organism"], x["curated"], p1, p2])

key = os.path.join(HERE, "retag_v2_blinding_key.csv")
with io.open(key, "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["case_id", "triple_id", "comparison", "PD_1_is_which_arm",
                "PD_2_is_which_arm", "arm_a_name", "arm_b_name", "v1_tag",
                "n_pairs", "seed", "v1_note"])
    for x in frame:
        a_first = x["pd1_is"] == "arm_a"
        w.writerow([x["case_id"], x["triple_id"], x["comparison"],
                    x["arm_a_name"] if a_first else x["arm_b_name"],
                    x["arm_b_name"] if a_first else x["arm_a_name"],
                    x["arm_a_name"], x["arm_b_name"], x["v1_tag"],
                    x["n_pairs"], SEED, x["v1_note"]])

print("\nwrote:\n   %s\n   %s" % (os.path.basename(inp), os.path.basename(key)))
print("\nthe input file carries no arm name, tier, score, comparison label or v1 tag")
