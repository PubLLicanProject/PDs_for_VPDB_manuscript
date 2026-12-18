"""
Prepare the Bronze-tier curator re-scores for analysis and re-calibration.

WHAT THIS DOES
--------------
1. Reads the curator's returned workbook (xlsx, no external dependency) and the
   sampling key that records which stratum each row was drawn from and what the
   metrics scored it.
2. Joins them and writes `bronze_rescores.csv`.
3. Attaches the design weight each row carries, from the stratum sizes measured in
   the large-scale corpus.
4. Writes `calibration_set_combined.csv`, the original development-set grades plus
   these, which is the input to the threshold re-fit.

THE SAMPLING DESIGN, WHICH THE WEIGHTS DEPEND ON
------------------------------------------------
Every row here scored below the deployed Levenshtein gate, so all 100 sit inside
the Bronze tier. Within Bronze they were split on the bottom quartile of
Levenshtein into a predicted-Poor and a predicted-Acceptable stratum, and sampled
60 and 40 respectively. The strata are unequal in the corpus, so an unweighted
proportion over these 100 rows is not an estimate of anything; the weight column
is what makes it one.

Run:  py prepare_bronze_data.py
"""
import collections
import csv
import io
import os
import re
import zipfile
from xml.etree import ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.dirname(HERE)

XLSX = os.path.join(HERE, "2026_08_05_PDs_to_score_curator.xlsx")
KEY = os.path.join(RESULTS, "03_Commercial_vs_Fine_tuned_large_scale",
                   "for_manual_review", "new_to_score_key.csv")
SRC = os.path.join(RESULTS, "03_Commercial_vs_Fine_tuned_large_scale",
                   "for_manual_review", "new_to_score.csv")
LARGE = os.path.join(RESULTS, "03_Commercial_vs_Fine_tuned_large_scale",
                     "LARGE_SCALE_WITH_SUPP", "analysis_set_RPD.csv")
DEV = os.path.join(RESULTS, "00_Scoring_method_comparison", "Curator_scores.csv")
DEV_SCORED = os.path.join(RESULTS, "00_Scoring_method_comparison",
                          "PD_rows_all_models_full_scored_for_plots.csv")

GRADE = {"1": "Excellent", "2": "Good", "3": "Acceptable",
         "4": "Unacceptable", "5": "Poor"}
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def read_xlsx(path, sheet="xl/worksheets/sheet1.xml"):
    """Minimal xlsx reader: first row is the header."""
    zf = zipfile.ZipFile(path)
    shared = []
    try:
        sst = ET.fromstring(zf.read("xl/sharedStrings.xml"))
        shared = ["".join(t.text or "" for t in si.iter(NS + "t"))
                  for si in sst.iter(NS + "si")]
    except KeyError:
        pass
    rows = []
    for row in ET.fromstring(zf.read(sheet)).iter(NS + "row"):
        cells = {}
        for c in row.iter(NS + "c"):
            ref = re.match(r"([A-Z]+)", c.get("r")).group(1)
            v = c.find(NS + "v")
            inline = c.find(NS + "is")
            if c.get("t") == "s" and v is not None:
                val = shared[int(v.text)]
            elif inline is not None:
                val = "".join(t.text or "" for t in inline.iter(NS + "t"))
            else:
                val = v.text if v is not None else ""
            cells[ref] = val
        rows.append(cells)
    header = rows[0]
    return [{header[k]: v for k, v in r.items() if k in header} for r in rows[1:]]


def read_csv_rows(path):
    with io.open(path, encoding="utf-8-sig", errors="replace") as fh:
        return list(csv.DictReader(fh))


def write_csv(path, rows, fields):
    with io.open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print("  wrote %s (%d rows)" % (os.path.basename(path), len(rows)))


def main():
    csv.field_size_limit(10 ** 7)

    scored = read_xlsx(XLSX)
    key = {r["row_id"]: r for r in read_csv_rows(KEY)}
    src = {r["row_id"]: r for r in read_csv_rows(SRC)}
    print("curator returned %d graded descriptions" % len(scored))

    # --- stratum sizes in the corpus, so weights are measured not assumed -----
    large = read_csv_rows(LARGE)
    # new_to_score_key.csv froze Levenshtein and BioMedBERT when the batch was
    # drawn (August 2026), before the reference-cleaning fix. Take both from
    # the current analysis set instead so the calibration file, and Figures 2D
    # and 3B built from it, carry the corrected scores.
    large_by_key = {(x['pmid'].strip(), x['gene_ID'].strip()): x for x in large}
    bronze = [x for x in large
              if x["tier_class"] == "Bronze (acceptable or worse)"
              and x["Levenshtein"] not in ("", "NA")]
    lev_sorted = sorted(float(x["Levenshtein"]) for x in bronze)
    q1 = lev_sorted[len(lev_sorted) // 4]
    pop = {"Poor": sum(1 for v in lev_sorted if v <= q1),
           "Acceptable": sum(1 for v in lev_sorted if v > q1)}
    print("Bronze in corpus: %d  (Levenshtein Q1 = %.4f)" % (len(bronze), q1))
    print("  stratum sizes: predicted-Poor %d, predicted-Acceptable %d"
          % (pop["Poor"], pop["Acceptable"]))

    sampled = collections.Counter(key[r["row_id"]]["predicted_tier"] for r in scored)
    weights = {s: pop[s] / sampled[s] for s in sampled}
    for s in sorted(weights):
        print("  weight for predicted-%-11s = %7.2f  (%d sampled of %d)"
              % (s, weights[s], sampled[s], pop[s]))

    # --- assemble -------------------------------------------------------------
    out = []
    def _cur(k, col):
        """Current value from the analysis set, falling back to the frozen key."""
        row = large_by_key.get((str(k.get('pmid','')).strip(),
                                str(k.get('gene_ID','')).strip()))
        return (row or k).get(col, k.get(col, ''))

    for r in scored:
        k = key[r["row_id"]]
        s = src.get(r["row_id"], {})
        code = str(r.get("Assigned Category", "")).strip()
        out.append({
            "row_id": r["row_id"],
            "pmid": r.get("pmid") or k.get("pmid"),
            "gene_ID": r.get("gene_ID") or k.get("gene_ID"),
            "genus": s.get("genus", ""),
            "species": s.get("species", ""),
            "LLM_PD": r.get("LLM_product_description", ""),
            "curated_PD": r.get("curated_ground_truth", ""),
            "ground_truth_evidence_code": s.get("ground_truth_evidence_code", ""),
            "curated_is_putative": s.get("curated_is_putative", ""),
            "grade_code": code,
            "curator_grade": GRADE.get(code, ""),
            "curator_note": (r.get("Curator Notes") or "").strip(),
            "predicted_stratum": k["predicted_tier"],
            "Levenshtein": _cur(k, "Levenshtein"),
            "BioMedBERT": _cur(k, "BioMedBERT"),
            "deployed_tier": "Bronze",
            "design_weight": "%.6f" % weights[k["predicted_tier"]],
            "source": "bronze_rescore",
        })

    fields = ["row_id", "pmid", "gene_ID", "genus", "species", "LLM_PD", "curated_PD",
              "ground_truth_evidence_code", "curated_is_putative", "grade_code",
              "curator_grade", "curator_note", "predicted_stratum", "Levenshtein",
              "BioMedBERT", "deployed_tier", "design_weight", "source"]
    write_csv(os.path.join(HERE, "bronze_rescores.csv"), out, fields)

    tally = collections.Counter(r["curator_grade"] for r in out)
    print("  curator grades:", dict(tally))

    # --- combined calibration set --------------------------------------------
    # The development grades carry weight 1: they are the sample the original
    # thresholds were fitted on and are not a stratified draw from the corpus.
    dev = read_csv_rows(DEV)
    dev_scored = {}
    if os.path.exists(DEV_SCORED):
        for x in read_csv_rows(DEV_SCORED):
            dev_scored[(x.get("gene_ID", "").strip(), x.get("pmid", "").strip())] = x

    def dev_col(row, *names):
        for n in names:
            for k in row:
                if k.strip().lower() == n:
                    return row[k]
        return ""

    combined, missing = [], 0
    for r in dev:
        gene = r.get("gene_ID", "").strip()
        pmid = r.get("pmid", "").strip()
        sc = dev_scored.get((gene, pmid), {})
        lev = sc.get("SemSim_RPD_levenshtein", "")
        bb = sc.get("SemSim_RPD_embed1_cosine", "")
        # Exact matches are Gold by rule and were excluded from the threshold
        # fit, so Figure 2D needs to be able to drop them.
        ex = sc.get("RPD_Exact_clean", "")
        if lev == "" or bb == "":
            missing += 1
            continue
        code = str(dev_col(r, "assigned category")).strip()
        combined.append({
            "row_id": "dev_%s_%s" % (gene, pmid), "pmid": pmid, "gene_ID": gene,
            "LLM_PD": dev_col(r, "llm_description"),
            "curated_PD": dev_col(r, "veupathdb product description"),
            "grade_code": code, "curator_grade": GRADE.get(code, ""),
            "curator_note": dev_col(r, "curator notes"),
            "predicted_stratum": "development_set",
            "Levenshtein": lev, "BioMedBERT": bb, "exact_clean": ex,
            "design_weight": "1", "source": "development_set",
        })
    if missing:
        print("  NOTE: %d development rows had no stored metric scores and were dropped"
              % missing)

    for r in out:
        combined.append({k: r.get(k, "") for k in
                         ["row_id", "pmid", "gene_ID", "LLM_PD", "curated_PD",
                          "grade_code", "curator_grade", "curator_note",
                          "predicted_stratum", "Levenshtein", "BioMedBERT",
                          "exact_clean", "design_weight", "source"]})

    cfields = ["row_id", "pmid", "gene_ID", "LLM_PD", "curated_PD", "grade_code",
               "curator_grade", "curator_note", "predicted_stratum",
               "Levenshtein", "BioMedBERT", "exact_clean",
               "design_weight", "source"]
    write_csv(os.path.join(HERE, "calibration_set_combined.csv"), combined, cfields)
    print("  combined by source:",
          dict(collections.Counter(r["source"] for r in combined)))

    # --- corpus tier counts, so the R scripts need not re-read the big file ---
    tiers = collections.Counter(x["tier_class"] for x in large)
    write_csv(os.path.join(HERE, "corpus_tier_counts.csv"),
              [{"tier_class": k, "n": v} for k, v in tiers.items()] +
              [{"tier_class": "Bronze predicted-Poor stratum", "n": pop["Poor"]},
               {"tier_class": "Bronze predicted-Acceptable stratum", "n": pop["Acceptable"]}],
              ["tier_class", "n"])


if __name__ == "__main__":
    main()
