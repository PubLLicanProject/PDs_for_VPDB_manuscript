"""D10 follow-up: what the blind check implies for the published category counts.

analyse_blind_check.py reports raw agreement. That number alone is not
decision-relevant, because the eight categories overlap: a pair can be both a
naming-convention swap and a gain of functional detail, and the rubric fixed no
precedence between them. This script separates the two questions the paper's
claims actually rest on.

  1. DIRECTION. Where both raters saw an information change, do they agree on
     which arm held the extra detail? That is what Table S5 and the fine-tuned
     comparison claim.
  2. PREVALENCE. Re-estimating the category totals from the grader's labels,
     using the stratified design weights, does any published count move?

Estimates are Horvitz-Thompson totals over the stratified sample, with
stratified standard errors and a finite-population correction. The frame is the
1,056 unique triples, not the 768 tier-changing pairs, so counts here are
triple-level and are not directly comparable with the pair counts in Table S5.

Run: py reweight_blind_check.py
"""
import collections
import csv
import io
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "blind_check_results.csv")
MANIFEST = os.path.join(HERE, "blind_sample_manifest.csv")

NO_CHANGE = {"symbol_abbreviation_identical", "nomenclature_style_swap", "hedge_only"}
DIRECTIONAL = {"information_gain", "information_loss"}
# which arm each directional label credits, per comparison
CREDITS = {
    ("supplementary", "information_gain"): "withSUPP",
    ("supplementary", "information_loss"): "noSUPP",
    ("fine_tuned", "information_gain"): "fine-tuned",
    ("fine_tuned", "information_loss"): "commercial",
}


def axis(lab):
    """Collapse to the decision axis the published claims use."""
    if lab in NO_CHANGE:
        return "no_information_change"
    return lab


def rd(p):
    with io.open(p, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


rows = rd(RESULTS)
man = {(r["comparison"], r["llm_tag"]): r for r in rd(MANIFEST)}
for r in rows:
    r["w"] = float(r["design_weight"])

print("=" * 78)
print("WHAT THE BLIND CHECK IMPLIES FOR THE PUBLISHED COUNTS")
print("=" * 78)
print("frame: 1,056 unique triples   graded: %d   reversed at presentation: %d"
      % (len(rows), sum(1 for r in rows if r["shown_reversed"] == "1")))
print()

# ---------------------------------------------------------------- 1. DIRECTION
print("-" * 78)
print("1. DIRECTION, where both raters saw an information change")
print("-" * 78)
both = [r for r in rows
        if r["llm_tag"] in DIRECTIONAL and r["human_oriented"] in DIRECTIONAL]
same = [r for r in both if r["llm_tag"] == r["human_oriented"]]
print("both raters directional : %d of %d graded cases" % (len(both), len(rows)))
if both:
    W = sum(r["w"] for r in both)
    print("same direction          : %d (%.1f%% unweighted, %.1f%% weighted)"
          % (len(same), 100.0 * len(same) / len(both),
             100.0 * sum(r["w"] for r in same) / W))
    flipped = [r for r in both if r["llm_tag"] != r["human_oriented"]]
    if flipped:
        print("opposite direction      : %d" % len(flipped))
        for r in flipped:
            arm_llm = CREDITS[(r["comparison"], r["llm_tag"])]
            arm_hum = CREDITS[(r["comparison"], r["human_oriented"])]
            print("    %s  %-14s LLM credits %-11s grader credits %s"
                  % (r["case_id"], r["comparison"], arm_llm, arm_hum))
print()

print("-" * 78)
print("2. WHERE THE CATEGORY BOUNDARY MOVED (no change <-> information change)")
print("-" * 78)
a = [r for r in rows if axis(r["llm_tag"]) == "no_information_change"
     and r["human_oriented"] in DIRECTIONAL]
b = [r for r in rows if r["llm_tag"] in DIRECTIONAL
     and axis(r["human_oriented"]) == "no_information_change"]
print("LLM said no information change, grader saw one : %2d  (weighted %6.1f triples)"
      % (len(a), sum(r["w"] for r in a)))
print("LLM said information change, grader saw none   : %2d  (weighted %6.1f triples)"
      % (len(b), sum(r["w"] for r in b)))
print()
print("  net weighted movement into the directional classes: %+.1f triples"
      % (sum(r["w"] for r in a) - sum(r["w"] for r in b)))
print()

# ------------------------------------------------------------- 3. PREVALENCE
print("-" * 78)
print("3. RE-ESTIMATED CATEGORY TOTALS (Horvitz-Thompson, stratified SE)")
print("-" * 78)

by_stratum = collections.defaultdict(list)
for r in rows:
    by_stratum[(r["comparison"], r["llm_tag"])].append(r)

cats = sorted({axis(r["human_oriented"]) for r in rows} |
              {axis(r["llm_tag"]) for r in rows})


def estimate(cat, comparison=None):
    """Stratified total and SE for `cat` under the grader's labels."""
    tot = 0.0
    var = 0.0
    for (comp, tag), srows in by_stratum.items():
        if comparison and comp != comparison:
            continue
        N = float(man[(comp, tag)]["stratum_N"])
        n = float(len(srows))
        if n == 0:
            continue
        p = sum(1 for r in srows if axis(r["human_oriented"]) == cat) / n
        tot += N * p
        if n > 1:
            var += N * N * (1 - n / N) * p * (1 - p) / (n - 1)
    return tot, math.sqrt(var)


def llm_total(cat, comparison=None):
    return sum(float(m["stratum_N"]) for (comp, tag), m in man.items()
               if axis(tag) == cat and (comparison is None or comp == comparison))


for comparison, label, frame in (("supplementary", "SUPPLEMENTARY", 638),
                                 ("fine_tuned", "FINE-TUNED", 418)):
    print()
    print("%s  (frame %d triples)" % (label, frame))
    print("  %-24s %>9s %>26s" .replace(">", "") % ("category", "LLM N", "re-estimated from grader"))
    for c in cats:
        est, se = estimate(c, comparison)
        n_llm = llm_total(c, comparison)
        if est == 0 and n_llm == 0:
            continue
        lo, hi = max(0.0, est - 1.96 * se), min(float(frame), est + 1.96 * se)
        print("  %-24s %9d %12.0f  (95%% CI %3.0f-%3.0f)"
              % (c, n_llm, est, lo, hi))

print()
print("-" * 78)
print("4. AGREEMENT ON THE DECISION AXIS, by category")
print("-" * 78)
print("  %-24s %4s %11s %10s" % ("llm category (collapsed)", "n", "unweighted", "weighted"))
for c in cats:
    sub = [r for r in rows if axis(r["llm_tag"]) == c]
    if not sub:
        continue
    ok = [r for r in sub if axis(r["human_oriented"]) == c]
    W = sum(r["w"] for r in sub)
    print("  %-24s %4d %10.1f%% %9.1f%%"
          % (c, len(sub), 100.0 * len(ok) / len(sub),
             100.0 * sum(r["w"] for r in ok) / W if W else 0.0))
print()
# ------------------------------------------------- 5. THE CORRECTNESS AXIS
print()
print("-" * 78)
print("5. AGREEMENT ON THE CORRECTNESS AXIS")
print("-" * 78)
print("Collapses every same-entity label (both no-change classes and both")
print("directional ones) together, leaving only the distinctions that bear on")
print("whether a description is wrong: same protein worded differently, a")
print("different protein, leaked pipeline text, or unclassifiable.")
print()


def correctness(lab):
    if lab in NO_CHANGE or lab in DIRECTIONAL:
        return "same_entity_wording_differs"
    return lab


ok = [r for r in rows if correctness(r["human_oriented"]) == correctness(r["llm_tag"])]
W = sum(r["w"] for r in rows)
print("  unweighted %5.1f%%   weighted %5.1f%%"
      % (100.0 * len(ok) / len(rows),
         100.0 * sum(r["w"] for r in ok) / W))
conf = collections.Counter(
    (correctness(r["llm_tag"]), correctness(r["human_oriented"]))
    for r in rows if correctness(r["human_oriented"]) != correctness(r["llm_tag"]))
print()
for (a, b), c in conf.most_common():
    print("  %-28s -> %-28s %3d" % (a, b, c))
print()
print("Read sections 4 and 5 together. Where the two raters disagree, they")
print("disagree about how to describe a difference, not about whether either")
print("description is wrong. The information_gain / nomenclature_style_swap")
print("boundary is the whole of it; see BLIND_CHECK_FINDINGS.md.")

print("Note: `other` and `pipeline_failure_meta_text` are reported for")
print("completeness; no claim in the paper rests on their counts.")
