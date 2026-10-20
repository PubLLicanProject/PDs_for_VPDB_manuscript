"""
Compare JT's blind labels with the LLM's, once the batch has been graded.

Run after filling JT_verification/JT_verification_batch.xlsx:
    py score_JT_verification.py

WEIGHTING IS NOT OPTIONAL HERE
  The batch deliberately over-samples rare and disagreeing cells, so an
  unweighted accuracy describes the batch and nothing else. Every figure that is
  projected back to the 2,475 is computed with the design weights, and both the
  weighted and the unweighted versions are printed so the difference is visible
  rather than hidden.

WHAT IT REPORTS
  * agreement between JT and the LLM on each of the four labels, weighted and
    unweighted, with the confusion matrix
  * the symbol_collapse cell separately, because all 18 were drawn and it is the
    paper's one claim of a genuine error class, so its accuracy needs no
    projection at all
  * every row where JT and the LLM disagree, written out for reading
"""
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DIR = os.path.join(HERE, "JT_verification")
XLSX = os.path.join(DIR, "JT_verification_batch.xlsx")
CSV = os.path.join(DIR, "JT_verification_batch.csv")
KEY = os.path.join(DIR, "JT_verification_KEY_do_not_open.csv")

PAIRS = [("JT_failure_type", "failure_type", "failure type"),
         ("JT_agreement", "LLM_and_groundTruth_agreement", "agreement"),
         ("JT_llm_level", "LLM_hierarchy", "generated PD level"),
         ("JT_curated_level", "GroundTruth_hierarchy", "curated PD level")]


def load_graded():
    if os.path.exists(XLSX):
        g = pd.read_excel(XLSX, sheet_name="grade")
        src = "xlsx"
    else:
        g = pd.read_csv(CSV, low_memory=False)
        src = "csv"
    print("read the graded sheet from the %s" % src)
    return g


def main():
    g = load_graded()
    k = pd.read_csv(KEY, low_memory=False)
    d = g.merge(k, on="row_id", how="left", suffixes=("", "_key"))
    assert len(d) == len(g), "the key did not join cleanly"

    filled = d.JT_failure_type.notna() & (d.JT_failure_type.astype(str).str.strip() != "")
    print("graded rows: %d of %d" % (filled.sum(), len(d)))
    if filled.sum() == 0:
        print("\nNothing graded yet. Fill the amber columns first.")
        return
    if filled.sum() < len(d):
        print("  (ungraded rows are excluded from every figure below)")
    d = d[filled].copy()

    norm = lambda s: s.astype(str).str.strip().str.lower()
    print("\n%-22s %12s %12s   %s" % ("label", "unweighted", "weighted", "n"))
    print("-" * 64)
    rows = []
    for jt_col, llm_col, name in PAIRS:
        ok = norm(d[jt_col]) == norm(d[llm_col])
        sub = d[d[jt_col].notna() & (d[jt_col].astype(str).str.strip() != "")]
        okm = ok.loc[sub.index]
        w = sub.design_weight
        unw = 100 * okm.mean() if len(sub) else float("nan")
        wt = 100 * (okm * w).sum() / w.sum() if len(sub) else float("nan")
        print("%-22s %11.1f%% %11.1f%%   %d" % (name, unw, wt, len(sub)))
        rows.append({"label": name, "n": len(sub),
                     "agreement_unweighted_pct": round(unw, 1),
                     "agreement_weighted_pct": round(wt, 1)})
    pd.DataFrame(rows).to_csv(os.path.join(DIR, "JT_verification_agreement.csv"),
                              index=False)

    # The one stratum that was sampled exhaustively, so it needs no projection.
    sc = d[d.failure_type == "symbol_collapse"]
    if len(sc):
        hit = (norm(sc.JT_failure_type) == "symbol_collapse").sum()
        print("\nsymbol_collapse, all %d drawn (census, no projection needed):"
              % len(sc))
        print("  JT also called it symbol_collapse in %d of %d" % (hit, len(sc)))
        print("  -> the paper's n = 18 genuine-error claim is %s"
              % ("supported" if hit >= len(sc) * 0.8 else "NOT supported, read the rows"))

    print("\nconfusion, failure type (rows JT, columns LLM):")
    print(pd.crosstab(d.JT_failure_type, d.failure_type).to_string())
    print("\nconfusion, agreement (rows JT, columns LLM):")
    print(pd.crosstab(d.JT_agreement, d.LLM_and_groundTruth_agreement).to_string())

    dis = d[(norm(d.JT_failure_type) != norm(d.failure_type)) |
            (norm(d.JT_agreement) != norm(d.LLM_and_groundTruth_agreement))]
    out = os.path.join(DIR, "JT_verification_disagreements.csv")
    dis[["row_id", "pmid", "gene_ID", "LLM_PD", "ground_truth_PD",
         "JT_failure_type", "failure_type",
         "JT_agreement", "LLM_and_groundTruth_agreement",
         "JT_llm_level", "LLM_hierarchy",
         "JT_curated_level", "GroundTruth_hierarchy",
         "JT_notes", "design_weight"]].to_csv(out, index=False)
    print("\n%d rows where JT and the LLM disagree on failure type or agreement"
          % len(dis))
    print("  -> %s" % out)
    print("  Read these before writing the sentence: a disagreement may be the")
    print("  LLM's error or an ambiguous pair, and only reading tells you which.")

    sensitivity(d, norm)


# Three labels in the batch cannot be graded from the two PDs alone, or rest on a
# distinction the collapsed taxonomy does not carry. Each is reported both ways so
# the reader sees the raw disagreement and the part of it that is definitional.
#
#   author_suggested   the curator LLM took this from the paper's own wording. The
#                      grading sheet shows only the two PDs, so JT cannot confirm
#                      it. JT called all of these generic_function.
#   generic vs         a biological role with no part of the process specified
#   specific function  reads as generic to JT and as specific to the LLM. The
#                      disagreement is directional, not noise.
#   nomenclature_      both mean "right protein, wrong name"; they differ only in
#   divergence vs      whether the symbol is shared with another gene, which also
#   shared_symbol_     usually needs the paper. Figure 3D's combined naming bar is
#   reframed           verified; the split between its two halves is not.
NAMING = {"nomenclature_divergence": "naming", "shared_symbol_reframed": "naming"}
FUNCTION = {"generic_function": "function", "specific_function": "function"}


def sensitivity(d, norm):
    """Re-score the labels after setting aside each definitional mismatch."""
    rows = []

    def rep(name, ok, sub):
        w = sub.design_weight
        unw, wt = 100 * ok.mean(), 100 * (ok * w).sum() / w.sum()
        print("%-48s %10.1f%% %10.1f%%   %d" % (name, unw, wt, len(sub)))
        rows.append({"variant": name, "n": len(sub),
                     "agreement_unweighted_pct": round(unw, 1),
                     "agreement_weighted_pct": round(wt, 1)})

    print("")
    print("%-48s %11s %11s   %s" % ("sensitivity", "unweighted", "weighted", "n"))
    print("-" * 84)
    rep("failure type, as graded",
        norm(d.JT_failure_type) == norm(d.failure_type), d)
    rep("failure type, naming categories merged",
        norm(d.JT_failure_type).replace(NAMING) ==
        norm(d.failure_type).replace(NAMING), d)

    for jt, llm, nm in [("JT_llm_level", "LLM_hierarchy", "generated"),
                        ("JT_curated_level", "GroundTruth_hierarchy", "curated")]:
        rep("%s level, as graded" % nm, norm(d[jt]) == norm(d[llm]), d)
        s = d[norm(d[llm]) != "author_suggested"]
        rep("%s level, author_suggested set aside" % nm,
            norm(s[jt]) == norm(s[llm]), s)
        rep("%s level, + function levels merged" % nm,
            norm(s[jt]).replace(FUNCTION) == norm(s[llm]).replace(FUNCTION), s)

    n_auth = (norm(d.LLM_hierarchy) == "author_suggested").sum()
    print("")
    print("%d rows carry author_suggested on the generated PD and none on the "
          "curated PD, so that exclusion affects the generated level only."
          % n_auth)
    pd.DataFrame(rows).to_csv(
        os.path.join(DIR, "JT_verification_sensitivity.csv"), index=False)


if __name__ == "__main__":
    main()
