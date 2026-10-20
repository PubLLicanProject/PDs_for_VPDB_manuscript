"""
Build the blind 100-example batch for JT to hand-verify the LLM's classification.

WHAT THIS SUPPORTS
  Table 1 describes the low-scoring review set as "read by an LLM against its
  curated counterpart; subset of 100 examples hand-verified by JT". That
  verification has not been done: curator_LLM_acceptable, curator_which_better
  and curator_notes are filled for 0 of 2,475 rows. This builds the batch.

  It verifies the LLM labels behind main Figure 3B (specificity) and 3D (failure
  type and agreement), so the grader assigns all four of those labels.

SAMPLING, AND WHY IT IS NOT PROPORTIONAL
  Strata are failure_type x agreement. A proportional sample of 100 would draw
  about one symbol_collapse and about three disagreements in total, which would
  verify nothing about either. The allocation below deliberately over-samples the
  rare and the disagreeing cells:

    * ALL 18 symbol_collapse rows, because "a single label applied to several
      distinct genes (n = 18)" is the paper's one claim of a genuine error class
    * ALL rows in every cell with fewer than 10 members
    * a fixed draw from the three large agreeing cells

  Each row therefore carries a DESIGN WEIGHT, stratum_N / stratum_n. Any accuracy
  figure projected back to the 2,475 must be weighted, exactly as the Bronze
  curator batch was. Unweighted percentages from this batch describe the batch
  only and must not be reported as properties of the review set.

BLINDING
  The grading sheet carries no LLM label, no metric, no tier, and no stratum, and
  the rows are shuffled so the strata cannot be inferred from the order. The key
  is written to a separate file. Do not open the key before grading.

POPULATION, AND A FRAME RESTRICTION THAT MUST BE REPORTED
  The 2,475-row review set is the pre-supplementary cohort, which is what the
  paper now reports. The draw is restricted further, to the 1,810 rows whose gene
  carries a VEuPathDB symbol in merged_gaf.tsv, because grading is far quicker
  with the symbol in front of you.

  That restriction changes the inference frame. Genes with a curated symbol are
  better characterised than genes without, so the 1,810 are NOT a random subset
  of the 2,475. Design weights are therefore computed against the symbol-bearing
  stratum sizes, and any figure from this batch describes the symbol-bearing 73%
  of the review set, not all of it. Say so when the sentence is written.

  All 18 symbol_collapse rows survive the restriction, so that claim is still
  verified by census.

  The symbol is taken from merged_gaf.tsv column 2 (DB_Object_Symbol) ONLY. No
  evidence code or other GO-derived field is used anywhere in this project.

Run:  py build_JT_verification_batch.py
"""
import os

import numpy as np
import pandas as pd

SEED = 2026
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "low_scorers_review_annotated.csv")
OUT = os.path.join(HERE, "JT_verification")
os.makedirs(OUT, exist_ok=True)

# (failure_type, agreement) -> how many to draw. "all" takes the whole cell.
# Cell sizes below are AFTER the symbol restriction.
ALLOCATION = {
    ("symbol_collapse", "No"): "all",          # 18, the genuine-error claim
    ("llm_no_content", "No"): 10,              # 37
    ("llm_no_content", "Review"): "all",       # 1
    ("llm_no_content", "Yes"): "all",          # 4
    ("llm_too_terse", "Review"): "all",        # 2
    ("llm_too_terse", "Yes"): 10,              # 56
    ("nomenclature_divergence", "No"): "all",  # 8
    ("nomenclature_divergence", "Review"): 10, # 34
    ("nomenclature_divergence", "Yes"): 15,    # 912
    ("shared_symbol_reframed", "No"): "all",   # 2
    ("shared_symbol_reframed", "Review"): "all",  # 5
    ("shared_symbol_reframed", "Yes"): 15,     # 731
}

SYMBOLS = os.path.join(OUT, "gene_symbols.csv")
GAF = os.path.join(HERE, "..", "curated_data", "merged_gaf.tsv")

# Vocabulary the grader picks from, so their labels can be compared with the
# LLM's without free-text reconciliation.
FAILURE_TYPES = ["nomenclature_divergence", "shared_symbol_reframed",
                 "llm_too_terse", "llm_no_content", "symbol_collapse", "other"]
AGREEMENT = ["Yes", "Review", "No"]
LEVELS = ["specific_function", "structure_or_domain", "generic_function",
          "unknown_function_or_domain", "author_suggested"]

BLIND_COLS = ["row_id", "pmid", "gene_ID", "gene_symbol", "genus", "species",
              "LLM_PD", "ground_truth_PD", "ground_truth_evidence_code"]
GRADE_COLS = ["JT_failure_type", "JT_agreement",
              "JT_llm_level", "JT_curated_level", "JT_notes"]


def diversify(cell, rng):
    """
    Order a stratum so that distinct specificity combinations are interleaved.
    Without this, taking the first n of a shuffled cell can land entirely on
    specific_function/specific_function and verify nothing about the hierarchy.
    """
    cell = cell.sample(frac=1.0, random_state=rng).copy()
    cell["combo"] = cell.LLM_hierarchy.astype(str) + "|" + cell.GroundTruth_hierarchy.astype(str)
    cell["within"] = cell.groupby("combo").cumcount()
    return cell.sort_values(["within", "combo"]).drop(columns=["combo", "within"])


def gene_symbols(wanted):
    """
    gene_ID -> VEuPathDB symbol, from merged_gaf.tsv column 2. Cached, because the
    GAF is 1.3 GB and a full scan is slow. Only the symbol is read; no evidence
    code or other GO field is taken from this file.
    """
    if os.path.exists(SYMBOLS):
        c = pd.read_csv(SYMBOLS, low_memory=False)
        if wanted <= set(c.gene_ID.astype(str)):
            print("symbols: %d from cache" % len(c))
            return dict(zip(c.gene_ID.astype(str), c.gene_symbol.astype(str)))
    import csv
    print("scanning the GAF for symbols, this takes a minute")
    found = {}
    with open(GAF, encoding="utf-8", errors="replace", newline="") as fh:
        rd = csv.reader(fh, delimiter="	")
        next(rd, None)
        for row in rd:
            if len(row) < 11:
                continue
            g = row[1].strip()
            if g in wanted and g not in found and row[2].strip():
                found[g] = row[2].strip()
    pd.DataFrame([{"gene_ID": k, "gene_symbol": v} for k, v in found.items()])         .to_csv(SYMBOLS, index=False)
    print("symbols: %d of %d genes" % (len(found), len(wanted)))
    return found


def main():
    r = pd.read_csv(SRC, low_memory=False)
    r["gene_ID"] = r.gene_ID.astype(str).str.strip()

    sym = gene_symbols(set(r.gene_ID))
    r["gene_symbol"] = r.gene_ID.map(sym)
    before = len(r)
    r = r[r.gene_symbol.notna() & (r.gene_symbol != "")].copy()
    print("restricted to rows with a gene symbol: %d of %d (%.0f%%)"
          % (len(r), before, 100 * len(r) / before))
    r = r.reset_index(drop=False).rename(columns={"index": "src_row"})
    r["row_id"] = ["JT%03d" % (i + 1) for i in range(len(r))]  # replaced after sampling
    print("review set: %d rows" % len(r))

    rng = np.random.RandomState(SEED)
    picked, meta = [], []
    for (ft, ag), want in ALLOCATION.items():
        cell = r[(r.failure_type == ft) & (r.LLM_and_groundTruth_agreement == ag)]
        n_cell = len(cell)
        take = n_cell if want == "all" else min(int(want), n_cell)
        if take == 0:
            print("  EMPTY CELL, skipped: %s / %s" % (ft, ag))
            continue
        sel = diversify(cell, rng).head(take)
        picked.append(sel)
        meta.append({"failure_type": ft, "agreement": ag,
                     "stratum_N": n_cell, "stratum_n": take,
                     "design_weight": round(n_cell / take, 4)})
        print("  %-24s %-6s  %4d in set -> %3d drawn  (weight %.2f)"
              % (ft, ag, n_cell, take, n_cell / take))

    batch = pd.concat(picked, ignore_index=True)
    assert batch.src_row.is_unique, "a row was drawn twice"
    print("\ntotal drawn: %d" % len(batch))

    strata = pd.DataFrame(meta)
    batch = batch.merge(strata[["failure_type", "agreement", "stratum_N",
                                "stratum_n", "design_weight"]],
                        left_on=["failure_type", "LLM_and_groundTruth_agreement"],
                        right_on=["failure_type", "agreement"], how="left")

    # Shuffle, then number. The number must not encode the stratum.
    batch = batch.sample(frac=1.0, random_state=rng + 1 if isinstance(rng, int) else
                         np.random.RandomState(SEED + 1)).reset_index(drop=True)
    batch["row_id"] = ["JT%03d" % (i + 1) for i in range(len(batch))]

    # ---- the blind grading sheet ----
    blind = batch[BLIND_COLS].copy()
    for c in GRADE_COLS:
        blind[c] = ""
    blind.to_csv(os.path.join(OUT, "JT_verification_batch.csv"), index=False)

    # ---- the key, not to be opened before grading ----
    key = batch[["row_id", "pmid", "gene_ID", "failure_type",
                 "LLM_and_groundTruth_agreement", "LLM_hierarchy",
                 "GroundTruth_hierarchy", "agreement_note",
                 "Levenshtein", "BioMedBERT", "stratum_N", "stratum_n",
                 "design_weight"]].copy()
    key.to_csv(os.path.join(OUT, "JT_verification_KEY_do_not_open.csv"), index=False)
    strata.to_csv(os.path.join(OUT, "JT_verification_strata.csv"), index=False)

    write_xlsx(blind)

    print("\nwritten to %s" % OUT)
    print("  JT_verification_batch.xlsx           <- grade this")
    print("  JT_verification_batch.csv            <- same, plain text")
    print("  JT_verification_KEY_do_not_open.csv  <- the LLM labels")
    print("  JT_verification_strata.csv           <- design weights")
    print("\nCoverage of the LLM labels being verified:")
    print(pd.crosstab(batch.failure_type, batch.LLM_and_groundTruth_agreement,
                      margins=True).to_string())
    print("\nSpecificity combinations represented: %d distinct"
          % batch.groupby(["LLM_hierarchy", "GroundTruth_hierarchy"]).ngroups)


def write_xlsx(blind):
    """Excel sheet with dropdowns, so the labels come back in the LLM's vocabulary."""
    try:
        from openpyxl import Workbook
        from openpyxl.worksheet.datavalidation import DataValidation
        from openpyxl.utils import get_column_letter
        from openpyxl.styles import Font, Alignment, PatternFill
    except ImportError:
        print("  openpyxl not available; CSV only")
        return

    wb = Workbook()
    ws = wb.active
    ws.title = "grade"
    ws.append(list(blind.columns))
    for row in blind.itertuples(index=False):
        ws.append(list(row))

    head = Font(bold=True)
    fill = PatternFill("solid", fgColor="FFF2CC")
    for i, c in enumerate(blind.columns, 1):
        ws.cell(row=1, column=i).font = head
        if c.startswith("JT_"):
            ws.cell(row=1, column=i).fill = fill

    widths = {"row_id": 9, "pmid": 11, "gene_ID": 18, "genus": 14, "species": 20,
              "LLM_PD": 52, "ground_truth_PD": 52, "ground_truth_evidence_code": 14,
              "JT_failure_type": 26, "JT_agreement": 13,
              "JT_llm_level": 26, "JT_curated_level": 26, "JT_notes": 40}
    for i, c in enumerate(blind.columns, 1):
        ws.column_dimensions[get_column_letter(i)].width = widths.get(c, 16)
    for c in ("LLM_PD", "ground_truth_PD", "JT_notes"):
        j = list(blind.columns).index(c) + 1
        for row in range(1, len(blind) + 2):
            ws.cell(row=row, column=j).alignment = Alignment(wrap_text=True, vertical="top")
    ws.freeze_panes = "A2"

    lists = {"JT_failure_type": FAILURE_TYPES, "JT_agreement": AGREEMENT,
             "JT_llm_level": LEVELS, "JT_curated_level": LEVELS}
    for col, vals in lists.items():
        j = get_column_letter(list(blind.columns).index(col) + 1)
        dv = DataValidation(type="list", formula1='"%s"' % ",".join(vals),
                            allow_blank=True, showDropDown=False)
        ws.add_data_validation(dv)
        dv.add("%s2:%s%d" % (j, j, len(blind) + 1))

    gl = wb.create_sheet("how to grade")
    for line in [
        ["Grade every row in the 'grade' sheet. Do not open the KEY file first."],
        [""],
        ["For each row, read LLM_PD against ground_truth_PD and fill the four"],
        ["amber columns. All four use dropdowns."],
        [""],
        ["JT_failure_type   why the generated PD scored below the gate"],
        ["  nomenclature_divergence  same thing, different naming convention"],
        ["  shared_symbol_reframed   same gene symbol, framed differently"],
        ["  llm_too_terse            generated PD is correct but thinner"],
        ["  llm_no_content           generated PD carries no usable content"],
        ["  symbol_collapse          one label applied to several distinct genes"],
        ["  other                    none of the above; say what in JT_notes"],
        [""],
        ["JT_agreement      do the two descriptions describe the same gene accurately?"],
        ["  Yes / Review / No"],
        [""],
        ["JT_llm_level      level of the GENERATED description in the PD hierarchy"],
        ["JT_curated_level  level of the CURATED description, same scale"],
        ["  specific_function > structure_or_domain > generic_function >"],
        ["  unknown_function_or_domain > author_suggested"],
        [""],
        ["JT_notes          free text, only where something needs saying"],
        [""],
        ["This batch is NOT a proportional sample. Rare and disagreeing cases are"],
        ["deliberately over-represented so they can be checked at all. Every row"],
        ["carries a design weight in JT_verification_strata.csv, and any figure"],
        ["projected back to the 2,475 must be weighted."],
    ]:
        gl.append(line)
    gl.column_dimensions["A"].width = 78

    wb.save(os.path.join(OUT, "JT_verification_batch.xlsx"))


if __name__ == "__main__":
    main()
