"""D10: draw the blind sample, write the grading sheet and the key.

Frame     the 1,056 unique text triples (638 supplementary, 418 fine-tuned).
Strata    comparison x LLM category. 7 categories occur, so 14 strata.
Design    every triple from strata of 5 or fewer; each remaining stratum gets
          at least 5; the rest shared in proportion to stratum size, to a
          total of 100. The per-comparison split is whatever falls out and is
          reported, not forced.
Blinding  rows shuffled; which arm appears as "PD A" randomised per row; arm
          names, tiers, scores, the LLM label and its note all withheld.

Outputs   blind_grading_sheet.csv   give to the grader
          blind_sample_key.csv      withhold until grading is finished
          blind_sample_manifest.csv per-stratum N, n and design weight

Run: py build_blind_sample.py
"""
import collections
import csv
import io
import os
import random

SEED = 20261021                      # recorded in the manifest and the key
TARGET = 100
MIN_PER_STRATUM = 5
TAKE_ALL_AT_OR_BELOW = 5

HERE = os.path.dirname(os.path.abspath(__file__))
R3 = os.path.dirname(HERE)

SOURCES = [
    # label, tagged file, curated col, arm-A col, arm-B col, arm-A name, arm-B name
    ("supplementary", "SUPP_vs_noSUPP/changed_PDs_tagged.csv",
     "Official_Description", "RPD_noSUPP", "RPD_withSUPP", "noSUPP", "withSUPP"),
    ("fine_tuned", "LARGE_SCALE_NOSUPP_VS_FINETUNED/changed_PDs_tagged.csv",
     "Official_Description", "RPD_commercial", "RPD_finetuned", "commercial", "finetuned"),
]


def rd(p):
    with io.open(p, encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh))


def collapse(rows, cur, a, b):
    """One record per unique text triple, keeping the pair count."""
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


# ---------------------------------------------------------------- build frame
frame = []
for label, rel, cur, a, b, an, bn in SOURCES:
    tri = collapse(rd(os.path.join(R3, rel)), cur, a, b)
    for i, (k, v) in enumerate(sorted(tri.items()), 1):
        frame.append({
            "triple_id": "%s_%03d" % (label[:4].upper(), i),
            "comparison": label,
            "curated": k[0], "pd_arm_a": k[1], "pd_arm_b": k[2],
            "arm_a_name": an, "arm_b_name": bn,
            "llm_tag": v["tag"], "llm_note": v["notes"], "n_pairs": v["n_pairs"],
            "gene": sorted(v["genes"])[0] if v["genes"] else "",
            "organism": sorted(v["organisms"])[0] if v["organisms"] else "",
            "n_genes": len(v["genes"]),
        })

print("frame: %d unique triples" % len(frame))
for c, n in collections.Counter(x["comparison"] for x in frame).most_common():
    print("   %-16s %4d" % (c, n))

# ---------------------------------------------------------------- allocation
strata = collections.defaultdict(list)
for x in frame:
    strata[(x["comparison"], x["llm_tag"])].append(x)

alloc, small = {}, []
for k, v in strata.items():
    if len(v) <= TAKE_ALL_AT_OR_BELOW:
        alloc[k] = len(v)
        small.append(k)
for k, v in strata.items():
    if k not in alloc:
        alloc[k] = MIN_PER_STRATUM

remaining = TARGET - sum(alloc.values())
big = {k: len(v) for k, v in strata.items() if k not in small}
pool = float(sum(big.values()))
if remaining > 0 and pool:
    extra = {k: remaining * (n / pool) for k, n in big.items()}
    floors = {k: int(v) for k, v in extra.items()}
    for k, v in floors.items():
        alloc[k] = min(len(strata[k]), alloc[k] + v)
    # hand out what rounding left over, largest fractional part first
    left = TARGET - sum(alloc.values())
    order = sorted(big, key=lambda k: -(extra[k] - floors[k]))
    i = 0
    while left > 0 and i < len(order) * 4:
        k = order[i % len(order)]
        if alloc[k] < len(strata[k]):
            alloc[k] += 1
            left -= 1
        i += 1

rng = random.Random(SEED)
sample = []
for k in sorted(strata):
    v = sorted(strata[k], key=lambda x: x["triple_id"])
    sample.extend(rng.sample(v, alloc[k]))

print("\nsampled: %d triples" % len(sample))
for c, n in collections.Counter(x["comparison"] for x in sample).most_common():
    print("   %-16s %3d" % (c, n))

# ---------------------------------------------------------------- randomise
rng.shuffle(sample)
for x in sample:
    x["a_is"] = "arm_a" if rng.random() < 0.5 else "arm_b"

# ---------------------------------------------------------------- write out
sheet = os.path.join(HERE, "blind_grading_sheet.csv")
with io.open(sheet, "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh)
    # The sheet carries an opaque case id only. triple_id encodes the
    # comparison in its prefix, which would tell the grader whether a row came
    # from the supplementary or the fine-tuned arm; the key holds the mapping.
    w.writerow(["case_id", "gene", "organism", "curated_PD",
                "PD_A", "PD_B", "category", "note"])
    for i, x in enumerate(sample, 1):
        pa, pb = ((x["pd_arm_a"], x["pd_arm_b"]) if x["a_is"] == "arm_a"
                  else (x["pd_arm_b"], x["pd_arm_a"]))
        w.writerow(["C%03d" % i, x["gene"], x["organism"], x["curated"],
                    pa, pb, "", ""])

key = os.path.join(HERE, "blind_sample_key.csv")
with io.open(key, "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["case_id", "triple_id", "comparison", "A_is_which_arm", "arm_a_name",
                "arm_b_name", "llm_tag", "llm_tag_orientation", "stratum_N",
                "stratum_n", "design_weight", "n_pairs", "seed", "llm_note"])
    for i, x in enumerate(sample, 1):
        k = (x["comparison"], x["llm_tag"])
        N, n = len(strata[k]), alloc[k]
        w.writerow(["C%03d" % i, x["triple_id"], x["comparison"],
                    x["arm_a_name"] if x["a_is"] == "arm_a" else x["arm_b_name"],
                    x["arm_a_name"], x["arm_b_name"], x["llm_tag"],
                    "%s->%s" % (x["arm_a_name"], x["arm_b_name"]),
                    N, n, round(N / float(n), 4), x["n_pairs"], SEED, x["llm_note"]])

man = os.path.join(HERE, "blind_sample_manifest.csv")
with io.open(man, "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["comparison", "llm_tag", "stratum_N", "sampled_n",
                "design_weight", "took_all", "seed"])
    for k in sorted(strata):
        N, n = len(strata[k]), alloc[k]
        w.writerow([k[0], k[1], N, n, round(N / float(n), 4),
                    "yes" if k in small else "no", SEED])

print("\nwrote:\n   %s\n   %s\n   %s" % (
    os.path.basename(sheet), os.path.basename(key), os.path.basename(man)))
print("\nseed: %d" % SEED)
