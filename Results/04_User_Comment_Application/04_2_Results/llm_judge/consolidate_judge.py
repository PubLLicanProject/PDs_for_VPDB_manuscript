"""Consolidate round 1 + round 2 judgements and weight them to the 1,628-row batch.

Each judged item stands for one distinct judging unit - a unique combination of
(paper, comment text, generated description, existing product, organism, evidence code).
Units are weighted by how many population rows they cover, so percentages describe the
BATCH, not the judged sample.
"""
import csv, io, os, re, glob, collections, math

csv.field_size_limit(10_000_000)
HERE = os.path.dirname(os.path.abspath(__file__))


def rd(p, d="\t"):
    with io.open(p, encoding="utf-8-sig", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh, delimiter=d))


def n(s):
    return re.sub(r"\s+", " ", (s or "")).strip().lower()


def key(r):
    return (r["pmid"], n(r["comment_content"]), n(r["generated_PD"]),
            n(r["existing_product"]), n(r["organism"]), n(r["pd_evidence_code"]))


pop = rd(os.path.join(HERE, "judge_population.tsv"))
groups = collections.defaultdict(list)
for r in pop:
    groups[key(r)].append(r)

# round 1: sample rows carry the context; results carry the labels
r1_ctx = {r["judge_id"]: r for r in rd(os.path.join(HERE, "judge_sample.tsv"))}
r1 = rd(os.path.join(HERE, "judge_results.tsv"))
# round 2: one file per batch, context in the matching sample file
r2_ctx = {}
for f in glob.glob(os.path.join(HERE, "round2", "judge_sample_r2_batch*.tsv")):
    for r in rd(f):
        r2_ctx[r["judge_id"]] = r
r2 = []
for f in sorted(glob.glob(os.path.join(HERE, "round2", "judge_results_r2_batch*.tsv"))):
    r2 += rd(f)

rows = []
missing = 0
for src, res, ctx in (("round1", r1, r1_ctx), ("round2", r2, r2_ctx)):
    for r in res:
        c = ctx.get(r["judge_id"])
        if c is None:
            missing += 1
            continue
        k = key(c)
        w = len(groups.get(k, []))
        rows.append(dict(r, round=src, weight=w, _unit=k, pmid=c["pmid"],
                         database=c["database"], organism=c["organism"],
                         gene_id=c["gene_id"], generated_PD=c["generated_PD"],
                         pd_evidence_code=c["pd_evidence_code"]))

# ---- deduplicate: one judgement per unit -------------------------------------
# Round 1 sampled ROWS, so several sampled rows can fall in one unit. Those
# accidental replicates are used below as an inter-rater check, then collapsed
# so that unit weights are counted exactly once.
byunit = collections.defaultdict(list)
for r in rows:
    byunit[r["_unit"]].append(r)
reps = {k: v for k, v in byunit.items() if len(v) > 1}
print("judged items: %d (round1 %d, round2 %d)  context missing: %d"
      % (len(rows), len(r1), len(r2), missing))
print("distinct units: %d   units judged more than once: %d" % (len(byunit), len(reps)))

FIELDS_AGREE = ("verdict", "informative", "supported", "evidence_code_supported",
                "hedging_appropriate", "style_conformant")
if reps:
    print("\nACCIDENTAL REPLICATE AGREEMENT (independent judges, same unit):")
    for f in FIELDS_AGREE:
        tot = ag = 0
        for v in reps.values():
            vals = [(x.get(f) or "").strip() for x in v if (x.get(f) or "").strip()]
            for i in range(len(vals)):
                for j in range(i + 1, len(vals)):
                    tot += 1
                    ag += (vals[i] == vals[j])
        if tot:
            print("    %-24s %3d/%3d pairs agree  %5.1f%%" % (f, ag, tot, 100.0 * ag / tot))

rows = [max(v, key=lambda x: x["round"] == "round2") for v in byunit.values()]
print("\ncollapsed to %d unit-level judgements" % len(rows))
tw = sum(r["weight"] for r in rows)
print("population rows covered: %d of %d (%.1f%%)" % (tw, len(pop), 100.0 * tw / len(pop)))
dup = [k for k, v in collections.Counter(
    (r["round"], r["judge_id"]) for r in rows).items() if v > 1]
print("duplicate judge_ids within a round:", len(dup))

with io.open(os.path.join(HERE, "judge_results_all.tsv"), "w",
             encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t",
                       extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)
print("wrote judge_results_all.tsv")


def wilson(k, nn):
    if not nn:
        return (0.0, 0.0)
    p = float(k) / nn
    z = 1.96
    d = 1 + z * z / nn
    c = (p + z * z / (2 * nn)) / d
    h = z * math.sqrt(p * (1 - p) / nn + z * z / (4 * nn * nn)) / d
    return (100 * (c - h), 100 * (c + h))


print("\n%s" % ("=" * 74))
print("WEIGHTED TO THE BATCH (denominator = 1,628 rows)")
print("=" * 74)
for f in ("verdict", "informative", "supported", "evidence_code_supported",
          "hedging_appropriate", "style_conformant"):
    ctr = collections.Counter()
    uctr = collections.Counter()
    for r in rows:
        v = (r.get(f) or "").strip()
        if v:
            ctr[v] += r["weight"]
            uctr[v] += 1
    t = sum(ctr.values())
    print("\n%s   (weighted n=%d)" % (f, t))
    for k, v in ctr.most_common():
        lo, hi = wilson(uctr[k], sum(uctr.values()))
        print("    %-16s %6d  %5.1f%%   [unweighted %5.1f%%, CI %.1f-%.1f]"
              % (k, v, 100.0 * v / t, 100.0 * uctr[k] / sum(uctr.values()), lo, hi))

print("\n%s" % ("=" * 74))
print("BY PAPER (weighted), papers with >=20 batch rows")
print("=" * 74)
print("  %-10s %6s %8s %10s %10s %10s" %
      ("pmid", "rows", "judged", "not_usable", "uninform.", "omits putat."))
bp = collections.defaultdict(list)
for r in rows:
    bp[r["pmid"]].append(r)
poprows = collections.Counter(r["pmid"] for r in pop)
for p, v in sorted(bp.items(), key=lambda kv: -poprows[kv[0]]):
    tot = sum(x["weight"] for x in v)
    if poprows[p] < 20:
        continue
    nu = sum(x["weight"] for x in v if x["verdict"] == "not_usable")
    ui = sum(x["weight"] for x in v if x["informative"] == "no")
    sh = sum(x["weight"] for x in v if x["hedging_appropriate"] == "should_hedge")
    print("  %-10s %6d %8d %9.1f%% %9.1f%% %9.1f%%"
          % (p, poprows[p], len(v), 100.0 * nu / tot, 100.0 * ui / tot, 100.0 * sh / tot))

print("\n  %-10s %6d %8d %9.1f%% %9.1f%% %9.1f%%" % (
    "ALL", len(pop), len(rows),
    100.0 * sum(r["weight"] for r in rows if r["verdict"] == "not_usable") / tw,
    100.0 * sum(r["weight"] for r in rows if r["informative"] == "no") / tw,
    100.0 * sum(r["weight"] for r in rows if r["hedging_appropriate"] == "should_hedge") / tw))

print("\nputative-qualifier check (the one-directional claim):")
sh = sum(r["weight"] for r in rows if r["hedging_appropriate"] == "should_hedge")
oh = sum(r["weight"] for r in rows if r["hedging_appropriate"] == "over_hedged")
print("    omits putative %d rows / applies unnecessarily %d rows" % (sh, oh))
uo = sum(1 for r in rows if r["hedging_appropriate"] == "over_hedged")
print("    judged units: omits putative %d / applies unnecessarily %d"
      % (sum(1 for r in rows if r["hedging_appropriate"] == "should_hedge"), uo))
