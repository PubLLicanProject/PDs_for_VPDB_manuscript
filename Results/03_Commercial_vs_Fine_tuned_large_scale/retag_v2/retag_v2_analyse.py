"""Analyse the v2 re-tagging: de-blind it, validate it, and rebuild Table S5.

Three things, in the order they matter.

1. VALIDATION. JT's blind labels from blind_check/ are a held-out human
   reference that the v2 run never saw. Eight of the 100 graded triples are
   the worked examples in the prompt and are excluded from the scored frame,
   so the overlap is smaller than 99. They were recorded in the v1
   taxonomy, so they are mapped onto the two v2 fields here. Identity is
   directly observed only where JT chose different_entity, pipeline failure
   or other; elsewhere it is implied same_entity, and that is stated rather
   than hidden. JT had no `exchange` option, so a v2 `exchange` against a
   human gain or loss is counted as partial, not as a disagreement.

2. MOVEMENT. What the revised rubric changed relative to v1, per v1 category.

3. TABLE S5, rebuilt as the identity x information cross-tabulation the two
   fields now support, at triple level and pair level.

Run: py retag_v2_analyse.py
"""
import collections
import csv
import io
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
R3 = os.path.dirname(HERE)
BLIND = os.path.join(R3, "blind_check")

TAGS = os.path.join(HERE, "retag_v2_tags.csv")
INPUTS = os.path.join(HERE, "retag_v2_inputs.csv")

# One side of a refusal pair is not a product description. The match is
# exact: all 17 triples the model called a refusal match on one side only,
# and no other triple matches at all.
REFUSAL = re.compile(r"no relevant gene info|no information|not .*(mentioned|discussed) in this paper|cannot (be )?determin", re.I)
KEY = os.path.join(HERE, "retag_v2_blinding_key.csv")
OUT = os.path.join(HERE, "retag_v2_deblinded.csv")

# v1 label -> (identity, information) in the grader's PD_A -> PD_B direction
V1_MAP = {
    "information_gain": ("same_entity", "gain"),
    "information_loss": ("same_entity", "loss"),
    "nomenclature_style_swap": ("same_entity", "none"),
    "symbol_abbreviation_identical": ("same_entity", "none"),
    "hedge_only": ("same_entity", "none"),
    "different_entity": ("different_entity", "none"),
    "pipeline_failure_meta_text": ("refusal", "none"),
    "other": ("other", "none"),
}


def rd(p):
    with io.open(p, encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh))


def need(p, what):
    if not os.path.isfile(p):
        raise SystemExit("missing %s\n  %s" % (what, p))
    return rd(p)


tags = {r["case_id"]: r for r in need(TAGS, "the v2 tags (run retag_v2_run.py)")}
key = {r["case_id"]: r for r in need(KEY, "the blinding key")}
inputs = {r["case_id"]: r for r in need(INPUTS, "the input file")}

# ------------------------------------------------------------------ de-blind
# information is recorded as gain_pd2 / loss_pd2, relative to PD_2. Express it
# in arm terms: which named arm holds the extra content.
rows = []
for cid, t in tags.items():
    k = key[cid]
    info = t["information"]
    # Worked example 7 in RETAG_V2_PROMPT.md wrongly instructed `none` whenever
    # identity is a refusal. A refusal states nothing about the protein, so the
    # whole of the other description is a difference, and a human re-grading
    # read it that way in 7 of 8 such cases. Which side refused is deterministic
    # from the text, so the direction is derived here instead of being taken
    # from the model. The raw reply in retag_v2_tags.csv is left untouched.
    source = "model"
    if t["identity"] == "refusal":
        i = inputs[cid]
        r1 = bool(REFUSAL.search(i["PD_1"] or ""))
        r2 = bool(REFUSAL.search(i["PD_2"] or ""))
        if r1 != r2:
            # normally the side that produced a description holds the content
            holds = "PD_2" if r1 else "PD_1"
            # exception: where that description names the wrong protein, the
            # refusal was the informative answer and the hallucination is the
            # more damaging failure, so the direction reverses
            doubt_on_holder = ("pd1_doubtful" if holds == "PD_1"
                               else "pd2_doubtful")
            if t["correctness_likely"] == doubt_on_holder:
                holds = "PD_1" if holds == "PD_2" else "PD_2"
                source = "derived_refusal_hallucination"
            else:
                source = "derived_refusal"
            info = "gain_pd2" if holds == "PD_2" else "loss_pd2"
    if info in ("none", "exchange"):
        holder, oriented = "", info
    else:
        pd2_arm = k["PD_2_is_which_arm"]
        pd1_arm = k["PD_1_is_which_arm"]
        holder = pd2_arm if info == "gain_pd2" else pd1_arm
        # orient to the canonical arm_a -> arm_b direction used by Table S5
        oriented = "gain" if holder == k["arm_b_name"] else "loss"
    # correctness is recorded against PD_1 / PD_2; express it in arm terms too
    corr = t["correctness_likely"]
    doubtful_arm = ""
    if corr == "pd1_doubtful":
        doubtful_arm = k["PD_1_is_which_arm"]
    elif corr == "pd2_doubtful":
        doubtful_arm = k["PD_2_is_which_arm"]
    rows.append({
        "case_id": cid, "triple_id": k["triple_id"], "comparison": k["comparison"],
        "identity": t["identity"], "information_raw": info,
        "information": oriented, "arm_with_extra_detail": holder,
        "correctness_raw": corr, "doubtful_arm": doubtful_arm,
        "information_source": source,
        "note": t["note"], "v1_tag": k["v1_tag"], "n_pairs": int(k["n_pairs"]),
        "arm_a_name": k["arm_a_name"], "arm_b_name": k["arm_b_name"],
    })

with io.open(OUT, "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
    w.writeheader()
    for r in sorted(rows, key=lambda x: x["triple_id"]):
        w.writerow(r)

print("=" * 78)
print("V2 RE-TAGGING: VALIDATION, MOVEMENT, AND THE REBUILT TABLE S5")
print("=" * 78)
print("tagged %d of %d triples   model %s   prompt %s"
      % (len(rows), len(key), tags[rows[0]["case_id"]]["model"],
         tags[rows[0]["case_id"]]["prompt"]))
print("de-blinded rows -> %s" % os.path.basename(OUT))
_der = [r for r in rows if r["information_source"].startswith("derived_refusal")]
_hal = [r for r in rows if r["information_source"] == "derived_refusal_hallucination"]
if _der:
    print("refusal direction derived from the text on %d triples, %d pairs"
          % (len(_der), sum(r["n_pairs"] for r in _der)))
    print("  of which %d reverse, the refusal being correct and the other side"
          " naming the wrong protein" % len(_hal))
    for r in _hal:
        print("     %s  %s  loses to the refusing arm"
              % (r["triple_id"], r["arm_with_extra_detail"]))
print()

# --------------------------------------------------------------- 1 VALIDATION
print("-" * 78)
print("1. AGAINST JT'S 99 BLIND LABELS (held out; the v2 run never saw them)")
print("-" * 78)

bres = os.path.join(BLIND, "blind_check_results.csv")
bkey = os.path.join(BLIND, "blind_sample_key.csv")
if not (os.path.isfile(bres) and os.path.isfile(bkey)):
    print("  blind_check outputs not found; skipping validation")
else:
    bk = {r["case_id"]: r for r in rd(bkey)}
    by_triple = {r["triple_id"]: r for r in rows}
    v2_of = {}
    for r in rd(bres):
        tid = bk[r["case_id"]]["triple_id"]
        if tid in by_triple:
            v2_of[r["case_id"]] = (by_triple[tid], r)

    ident_ok = ident_n = 0
    info_ok = info_part = info_n = 0
    conf_i = collections.Counter()
    conf_f = collections.Counter()
    for cid, (v2, hum) in v2_of.items():
        h_ident, h_info = V1_MAP[hum["human_oriented"]]
        ident_n += 1
        if v2["identity"] == h_ident:
            ident_ok += 1
        else:
            conf_i[(v2["identity"], h_ident)] += 1
        # information is only comparable where the human label carries one,
        # which is every v1 label except different_entity / refusal / other
        if hum["human_oriented"] in ("information_gain", "information_loss",
                                     "nomenclature_style_swap",
                                     "symbol_abbreviation_identical", "hedge_only"):
            info_n += 1
            if v2["information"] == h_info:
                info_ok += 1
            elif v2["information"] == "exchange" and h_info in ("gain", "loss"):
                info_part += 1
            else:
                conf_f[(v2["information"], h_info)] += 1

    print("  identity     %d of %d agree  (%.1f%%)"
          % (ident_ok, ident_n, 100.0 * ident_ok / ident_n if ident_n else 0))
    print("  information  %d of %d agree  (%.1f%%), plus %d partial where v2 said"
          % (info_ok, info_n, 100.0 * info_ok / info_n if info_n else 0, info_part))
    print("               exchange and the human had no exchange option")
    if info_n:
        print("               counting partial as agreement: %.1f%%"
              % (100.0 * (info_ok + info_part) / info_n))
    print()
    print("  NOTE: the human identity value is directly observed only for")
    print("  different_entity, refusal and other; otherwise it is implied")
    print("  same_entity by the v1 label, so the identity figure is a weak test.")
    if conf_i:
        print("\n  identity disagreements (v2 -> human)")
        for (a, b), c in conf_i.most_common():
            print("    %-18s -> %-18s %3d" % (a, b, c))
    if conf_f:
        print("\n  information disagreements (v2 -> human)")
        for (a, b), c in conf_f.most_common():
            print("    %-10s -> %-10s %3d" % (a, b, c))
print()

# ----------------------------------------------------------------- 2 MOVEMENT
print("-" * 78)
print("2. WHAT THE REVISED RUBRIC MOVED, BY v1 CATEGORY")
print("-" * 78)
print("  %-30s %5s  %s" % ("v1 tag", "n", "v2 information verdict"))
for v1 in sorted({r["v1_tag"] for r in rows}):
    sub = [r for r in rows if r["v1_tag"] == v1]
    c = collections.Counter(r["information"] for r in sub)
    parts = ", ".join("%s %d" % (k, v) for k, v in c.most_common())
    print("  %-30s %5d  %s" % (v1, len(sub), parts))
print()
no_change_v1 = {"nomenclature_style_swap", "symbol_abbreviation_identical", "hedge_only"}
moved = [r for r in rows if r["v1_tag"] in no_change_v1 and r["information"] != "none"]
held = [r for r in rows if r["v1_tag"] in no_change_v1 and r["information"] == "none"]
tot = len(moved) + len(held)
if tot:
    print("  of the %d triples v1 called no information change, v2 finds an" % tot)
    print("  information difference in %d (%.1f%%) and agrees on %d"
          % (len(moved), 100.0 * len(moved) / tot, len(held)))
print()

# --------------------------------------------------------- 2b CORRECTNESS
print("-" * 78)
print("2b. CORRECTNESS, BY ARM")
print("-" * 78)
print("  The tagger cannot consult the publication, so this is a doubt flag,")
print("  not a verification. It bounds how much of the gain column could be")
print("  confabulation rather than real added specificity.")
for comparison in ("supplementary", "fine_tuned"):
    srows = [r for r in rows if r["comparison"] == comparison]
    if not srows:
        continue
    print("\n  %s   %d triples, %d pairs"
          % (comparison, len(srows), sum(r["n_pairs"] for r in srows)))
    c = collections.Counter(r["correctness_raw"] for r in srows)
    for lab in ("both_plausible", "cannot_tell", "pd1_doubtful", "pd2_doubtful"):
        if c.get(lab):
            print("    %-16s %4d triples" % (lab, c[lab]))
    arms = collections.Counter(r["doubtful_arm"] for r in srows if r["doubtful_arm"])
    for arm, n in arms.most_common():
        pairs = sum(r["n_pairs"] for r in srows if r["doubtful_arm"] == arm)
        print("    doubt falls on %-12s %4d triples, %4d pairs" % (arm, n, pairs))
    for arm_key, label in (("arm_b_name", "gain"), ("arm_a_name", "loss")):
        gl = [r for r in srows if r["information"] == label]
        if not gl:
            continue
        flagged = [r for r in gl if r["doubtful_arm"] == r[arm_key]]
        print("    of %d %s triples, %d carry a doubt against the arm holding"
              " the extra (%.1f%%)"
              % (len(gl), label, len(flagged), 100.0 * len(flagged) / len(gl)))
print()

# ------------------------------------------------------------- 3 NEW TABLE S5
print("-" * 78)
print("3. TABLE S5 REBUILT: identity x information")
print("-" * 78)
IDS = ["same_entity", "different_entity", "refusal", "other"]
INFOS = ["none", "gain", "loss", "exchange"]

for comparison in ("supplementary", "fine_tuned"):
    sub = [r for r in rows if r["comparison"] == comparison]
    if not sub:
        continue
    an, bn = sub[0]["arm_a_name"], sub[0]["arm_b_name"]
    print()
    print("%s   %s -> %s   %d triples, %d pairs"
          % (comparison.upper(), an, bn, len(sub), sum(r["n_pairs"] for r in sub)))
    print("  gain means %s holds the extra detail; loss means %s does" % (bn, an))
    print()
    print("  %-18s %-24s %10s %10s" % ("identity", "information", "triples", "pairs"))
    for i in IDS:
        for f in INFOS:
            cell = [r for r in sub if r["identity"] == i and r["information"] == f]
            if not cell:
                continue
            print("  %-18s %-24s %10d %10d"
                  % (i, f, len(cell), sum(r["n_pairs"] for r in cell)))
    print("  %-18s %-24s %10d %10d"
          % ("TOTAL", "", len(sub), sum(r["n_pairs"] for r in sub)))

    se = [r for r in sub if r["identity"] == "same_entity"]
    g = [r for r in se if r["information"] == "gain"]
    l = [r for r in se if r["information"] == "loss"]
    if l:
        print("\n  among same-entity pairs, gain:loss is %d:%d = %.2f:1 by triples"
              % (len(g), len(l), len(g) / float(len(l))))
        pg, pl = sum(r["n_pairs"] for r in g), sum(r["n_pairs"] for r in l)
        if pl:
            print("  and %d:%d = %.2f:1 by pairs" % (pg, pl, pg / float(pl)))

print()
print("-" * 78)
print("Compare the gain:loss ratios above with the v1 figures in")
print("blind_check/BLIND_CHECK_FINDINGS.md before quoting either.")
