"""Compare the human re-grade with the v2 machine tagging, field by field.

Both passes answered the same three questions under the same rules, so this is
a like-for-like agreement test, which the first blind check could not be.

Orientation. The human graded A to B on the sheet; the model graded PD_1 to
PD_2 in its own randomised order. Both are converted to arm terms, "which arm
holds the extra content" and "which arm is doubtful", so the comparison does
not depend on either presentation order.

Weights. The 100 cases were a stratified sample of the 1,056 triples, with a
design weight per stratum. Agreement is reported unweighted, and weighted to
the frame. Eight cases were removed as v2 prompt examples, so the weighted
figures are approximate: the stratum sizes are unchanged but two strata lost a
sampled case.

Run: py analyse_regrade.py
"""
import collections
import csv
import io
import os

from openpyxl import load_workbook

HERE = os.path.dirname(os.path.abspath(__file__))
R3 = os.path.dirname(HERE)
SHEET = os.path.join(HERE, "blind_regrade_sheet.xlsx")
BKEY = os.path.join(HERE, "blind_sample_key.csv")
BRES = os.path.join(HERE, "blind_check_results.csv")
V2 = os.path.join(R3, "retag_v2", "retag_v2_deblinded.csv")


def rd(p):
    with io.open(p, encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh))


bkey = {r["case_id"]: r for r in rd(BKEY)}
bres = {r["case_id"]: r for r in rd(BRES)}
v2 = {r["triple_id"]: r for r in rd(V2)}

ws = load_workbook(SHEET)["Regrading"]
hdr = [c.value for c in ws[1]]
sheet = [dict(zip(hdr, r)) for r in ws.iter_rows(min_row=2, values_only=True) if r[0]]

# ------------------------------------------------------------------ join
rows = []
for d in sheet:
    cid = d["case_id"]
    k = bkey[cid]
    t = v2.get(k["triple_id"])
    if t is None:
        continue
    a_arm = k["A_is_which_arm"]
    b_arm = k["arm_b_name"] if a_arm == k["arm_a_name"] else k["arm_a_name"]

    # human: express in arm terms
    hi = d["information"]
    h_holder = {"gain_B": b_arm, "loss_B": a_arm}.get(hi, "")
    hc = d["correctness_likely"]
    h_doubt = {"A_doubtful": a_arm, "B_doubtful": b_arm}.get(hc, "")
    h_info = {"gain_B": "directional", "loss_B": "directional"}.get(hi, hi)

    # model: already de-blinded to arm terms by retag_v2_analyse.py
    mi = t["information"]          # none | gain | loss | exchange (arm_a->arm_b)
    m_holder = t["arm_with_extra_detail"]
    m_info = "directional" if mi in ("gain", "loss") else mi
    m_doubt = t["doubtful_arm"]

    rows.append({
        "case_id": cid, "comparison": k["comparison"],
        "weight": float(bres[cid]["design_weight"]) if cid in bres else 1.0,
        "h_ident": d["identity"], "m_ident": t["identity"],
        "h_info": h_info, "m_info": m_info,
        "h_holder": h_holder, "m_holder": m_holder,
        "h_corr": hc, "m_corr": t["correctness_raw"],
        "h_doubt": h_doubt, "m_doubt": m_doubt,
        "v1_tag": d["v1_category"], "note_v2": (d["note_v2"] or "").strip(),
        "PD_A": d["PD_A"], "PD_B": d["PD_B"], "curated": d["curated_PD"],
        "gene": d["gene"],
    })

W = lambda rs: sum(r["weight"] for r in rs)


def rate(hits, all_rows, label):
    n, tot = len(hits), len(all_rows)
    wn, wtot = W(hits), W(all_rows)
    print("  %-34s %3d of %3d  (%5.1f%%)   weighted %5.1f%%"
          % (label, n, tot, 100.0 * n / tot if tot else 0,
             100.0 * wn / wtot if wtot else 0))


print("=" * 78)
print("HUMAN RE-GRADE AGAINST THE v2 TAGGING, SAME RULES, SAME CASES")
print("=" * 78)
print("%d cases; the human and the model each answered three independent"
      % len(rows))
print("questions and neither saw the other's answer.")
print()

# ------------------------------------------------------------- 1 identity
print("-" * 78)
print("1. IDENTITY")
print("-" * 78)
ok = [r for r in rows if r["h_ident"] == r["m_ident"]]
rate(ok, rows, "agree")
conf = collections.Counter((r["h_ident"], r["m_ident"])
                           for r in rows if r not in ok)
if conf:
    print("\n  disagreements (human -> model)")
    for (h, m), c in conf.most_common():
        print("    %-18s -> %-18s %3d" % (h, m, c))
print()

# ---------------------------------------------------------- 2 information
print("-" * 78)
print("2. INFORMATION")
print("-" * 78)
exact = [r for r in rows if r["h_info"] == r["m_info"]
         and (r["h_info"] != "directional" or r["h_holder"] == r["m_holder"])]
rate(exact, rows, "agree, including direction")
cls = [r for r in rows if r["h_info"] == r["m_info"]]
rate(cls, rows, "agree on class")
dirs = [r for r in rows if r["h_info"] == "directional" == r["m_info"]]
dok = [r for r in dirs if r["h_holder"] == r["m_holder"]]
rate(dok, dirs, "of those, same arm holds extra")

print("\n  cross-tabulation (rows human, columns model)")
cats = ["none", "directional", "exchange"]
print("    %-14s %10s %12s %10s" % ("", "none", "directional", "exchange"))
for h in cats:
    line = "    %-14s" % h
    for m in cats:
        line += " %10d" % len([r for r in rows
                               if r["h_info"] == h and r["m_info"] == m])
    print(line)
print()

# ---------------------------------------------------------- 3 correctness
print("-" * 78)
print("3. CORRECTNESS")
print("-" * 78)
ok = [r for r in rows if r["h_corr"].replace("A_doubtful", "x").replace("B_doubtful", "x")
      == r["m_corr"].replace("pd1_doubtful", "x").replace("pd2_doubtful", "x")]
rate(ok, rows, "agree on class")
both = [r for r in rows if r["h_doubt"] and r["m_doubt"]]
same = [r for r in both if r["h_doubt"] == r["m_doubt"]]
rate(same, both, "where both name a side, same arm")
print("\n  human flagged %d cases, model flagged %d, overlap %d"
      % (len([r for r in rows if r["h_doubt"]]),
         len([r for r in rows if r["m_doubt"]]), len(both)))
hd = collections.Counter(r["h_doubt"] for r in rows if r["h_doubt"])
md = collections.Counter(r["m_doubt"] for r in rows if r["m_doubt"])
print("  human doubts by arm: %s" % dict(hd))
print("  model doubts by arm: %s" % dict(md))
print()

# -------------------------------------------------- 4 the 19 disputed cases
print("-" * 78)
print("4. THE CASES WHERE v1-STYLE GRADING AND v2 DISAGREED")
print("-" * 78)
print("  These are the cases where the first pass gave a direction and the")
print("  model said exchange. The question was whether the first pass was")
print("  measuring preference rather than content.")
disputed = [r for r in rows
            if r["m_info"] == "exchange"
            and bres.get(r["case_id"], {}).get("human_oriented")
            in ("information_gain", "information_loss")]
if disputed:
    moved = [r for r in disputed if r["h_info"] == "exchange"]
    print("\n  %d of these cases are in the re-graded set" % len(disputed))
    rate(moved, disputed, "human now says exchange too")
    still = [r for r in disputed if r["h_info"] == "directional"]
    if still:
        print("\n  still directional under the v2 rules (%d):" % len(still))
        for r in still:
            print("    %s  %s  human %s -> %s" % (r["case_id"], r["gene"],
                                                  r["h_info"], r["h_holder"]))
            print("       A: %s" % r["PD_A"])
            print("       B: %s" % r["PD_B"])
            if r["note_v2"]:
                print("       note: %s" % r["note_v2"])
print()

# ------------------------------------------------------- 5 what moved most
print("-" * 78)
print("5. HOW THE HUMAN'S OWN ANSWER CHANGED BETWEEN PASSES")
print("-" * 78)
print("  %-30s %5s  %s" % ("v1 category", "n", "v2-rule information answer"))
for v1 in sorted({r["v1_tag"] for r in rows}):
    sub = [r for r in rows if r["v1_tag"] == v1]
    c = collections.Counter(r["h_info"] for r in sub)
    print("  %-30s %5d  %s" % (v1, len(sub),
                               ", ".join("%s %d" % kv for kv in c.most_common())))
print()
out = os.path.join(HERE, "regrade_agreement.csv")
with io.open(out, "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=[k for k in rows[0] if k not in
                                       ("PD_A", "PD_B", "curated")])
    w.writeheader()
    for r in sorted(rows, key=lambda x: x["case_id"]):
        w.writerow({k: v for k, v in r.items()
                    if k not in ("PD_A", "PD_B", "curated")})
print("per-case comparison -> %s" % os.path.basename(out))
