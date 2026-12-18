"""D10: analyse the blind check once the grading sheet is filled in.

Re-orients the grader's labels to the arm order the LLM worked in, then
reports agreement weighted to the 1,056-triple frame alongside the unweighted
figures, per comparison and per LLM category, with and without the two
no-information-change classes merged, plus Cohen's kappa.

Run: py analyse_blind_check.py [graded_sheet.csv]
     default graded_sheet is blind_grading_sheet.csv
"""
import collections
import csv
import io
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
if len(sys.argv) > 1:
    SHEET = sys.argv[1]
else:
    # prefer the workbook, since that is what gets graded
    xl = os.path.join(HERE, "blind_grading_sheet.xlsx")
    SHEET = xl if os.path.isfile(xl) else os.path.join(HERE, "blind_grading_sheet.csv")
KEY = os.path.join(HERE, "blind_sample_key.csv")

# Labels whose meaning depends on which arm is which. If the grader saw the
# arms in the opposite order to the LLM, these two swap.
MIRROR = {"information_gain": "information_loss",
          "information_loss": "information_gain"}
NO_CHANGE = {"symbol_abbreviation_identical", "nomenclature_style_swap"}


def rd(p):
    """Read the sheet whether it was graded as .xlsx or saved back as .csv."""
    if p.lower().endswith((".xlsx", ".xlsm")):
        from openpyxl import load_workbook
        wb = load_workbook(p, data_only=True)
        ws = wb["Grading"] if "Grading" in wb.sheetnames else wb.worksheets[0]
        it = ws.iter_rows(values_only=True)
        head = [str(h).strip() if h is not None else "" for h in next(it)]
        out = []
        for row in it:
            if all(v is None or str(v).strip() == "" for v in row):
                continue
            out.append({h: ("" if v is None else str(v).strip())
                        for h, v in zip(head, row)})
        return out
    with io.open(p, encoding="utf-8", errors="replace", newline="") as fh:
        return list(csv.DictReader(fh))


def merge(lab):
    return "no_information_change" if lab in NO_CHANGE else lab


def kappa(pairs):
    """Cohen's kappa on (rater1, rater2) label pairs."""
    n = len(pairs)
    if not n:
        return float("nan")
    labs = sorted({l for p in pairs for l in p})
    po = sum(1 for a, b in pairs if a == b) / float(n)
    m1 = collections.Counter(a for a, _ in pairs)
    m2 = collections.Counter(b for _, b in pairs)
    pe = sum((m1[l] / float(n)) * (m2[l] / float(n)) for l in labs)
    return (po - pe) / (1 - pe) if pe != 1 else float("nan")


def agreement(rows, wkey="w"):
    n = len(rows)
    if not n:
        return 0, 0.0, 0.0
    unw = sum(1 for r in rows if r["ok"]) / float(n)
    W = sum(r[wkey] for r in rows)
    wtd = sum(r[wkey] for r in rows if r["ok"]) / W if W else 0.0
    return n, unw, wtd


key = {r["case_id"]: r for r in rd(KEY)}
sheet = rd(SHEET)

graded = [r for r in sheet if (r.get("category") or "").strip()]
if not graded:
    sys.exit("No rows graded yet: fill the 'category' column in %s first."
             % os.path.basename(SHEET))

rows = []
for r in graded:
    k = key.get(r["case_id"])
    if k is None:
        print("  ! case_id %s not in the key, skipped" % r["case_id"])
        continue
    human = (r["category"] or "").strip()
    # The key records which arm was shown as A. The LLM's orientation is
    # always arm_a_name -> arm_b_name, so a reversed row mirrors the two
    # directional labels.
    reversed_row = k["A_is_which_arm"] != k["arm_a_name"]
    oriented = MIRROR.get(human, human) if reversed_row else human
    llm = (k["llm_tag"] or "").strip()
    rows.append({
        "case_id": r["case_id"], "comparison": k["comparison"],
        "human_raw": human, "human": oriented, "llm": llm,
        "ok": oriented == llm,
        "human_m": merge(oriented), "llm_m": merge(llm),
        "ok_m": merge(oriented) == merge(llm),
        "w": float(k["design_weight"]), "n_pairs": int(k["n_pairs"]),
        "reversed": reversed_row,
    })

print("=" * 78)
print("BLIND CHECK OF THE TIER-CHANGE TAGS")
print("=" * 78)
print("graded %d of %d sampled cases   (%d shown with the arms reversed)"
      % (len(rows), len(sheet), sum(1 for r in rows if r["reversed"])))
print("weights are design weights N/n, so figures weight to the 1,056-triple frame")
print()

n, unw, wtd = agreement(rows)
print("OVERALL        n=%-4d unweighted %5.1f%%   weighted %5.1f%%" % (n, 100 * unw, 100 * wtd))
rm = [dict(r, ok=r["ok_m"]) for r in rows]
n2, unw2, wtd2 = agreement(rm)
print("  classes merged  unweighted %5.1f%%   weighted %5.1f%%" % (100 * unw2, 100 * wtd2))
print("  Cohen's kappa   %.3f          merged %.3f"
      % (kappa([(r["human"], r["llm"]) for r in rows]),
         kappa([(r["human_m"], r["llm_m"]) for r in rows])))
print()

print("BY COMPARISON")
for comp in sorted({r["comparison"] for r in rows}):
    sub = [r for r in rows if r["comparison"] == comp]
    n, unw, wtd = agreement(sub)
    sm = [dict(r, ok=r["ok_m"]) for r in sub]
    _, unw_m, wtd_m = agreement(sm)
    print("  %-14s n=%-4d unweighted %5.1f%%  weighted %5.1f%%   merged: %5.1f%% / %5.1f%%"
          % (comp, n, 100 * unw, 100 * wtd, 100 * unw_m, 100 * wtd_m))
print()

print("BY LLM CATEGORY")
print("  %-30s %4s %10s %10s" % ("llm_tag", "n", "unweighted", "weighted"))
for tag in sorted({r["llm"] for r in rows}):
    sub = [r for r in rows if r["llm"] == tag]
    n, unw, wtd = agreement(sub)
    print("  %-30s %4d %9.1f%% %9.1f%%" % (tag, n, 100 * unw, 100 * wtd))
print()

print("CONFUSIONS (llm -> human, where they differ)")
conf = collections.Counter((r["llm"], r["human"]) for r in rows if not r["ok"])
if not conf:
    print("  none")
for (a, b), c in conf.most_common():
    print("  %-30s -> %-30s %3d" % (a, b, c))

out = os.path.join(HERE, "blind_check_results.csv")
with io.open(out, "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["case_id", "comparison", "human_raw", "human_oriented", "llm_tag",
                "agree", "human_merged", "llm_merged", "agree_merged",
                "design_weight", "n_pairs", "shown_reversed"])
    for r in rows:
        w.writerow([r["case_id"], r["comparison"], r["human_raw"], r["human"], r["llm"],
                    int(r["ok"]), r["human_m"], r["llm_m"], int(r["ok_m"]),
                    r["w"], r["n_pairs"], int(r["reversed"])])
print("\nwrote %s" % os.path.basename(out))
