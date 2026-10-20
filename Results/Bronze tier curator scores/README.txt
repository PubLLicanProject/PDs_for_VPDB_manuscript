BRONZE TIER CURATOR SCORES
==========================

PURPOSE
  Curator grades for 100 descriptions drawn from the Bronze tier, combined with the
  development-set grades. -> Figure 2D, 3B.

SAMPLING
  All 100 scored below the Levenshtein gate. Within Bronze they were split on the
  bottom Levenshtein quartile into two strata (715 and 2,012 of 2,727 in the corpus)
  and sampled 60 and 40. Design weights are 11.92 and 50.30.

RUN ORDER
  1.  py prepare_bronze_data.py             builds the CSVs below from the workbook
  2.  source("bronze_posthoc_analysis.R")   -> plots/ (panel tables committed,
                                               images not)

  Figures 2D and 3B are drawn from calibration_set_combined.csv by
  ../07_Paper_Figures/render_panels_v2.R.

FILES
  2026_08_05_PDs_to_score_curator.xlsx   the curator's returned workbook
  prepare_bronze_data.py             extracts, joins metrics, computes weights
  bronze_rescores.csv                the 100 grades with metrics and weights
  calibration_set_combined.csv       those plus the original 96 development grades
  corpus_tier_counts.csv             tier sizes in the large-scale corpus
  bronze_posthoc_analysis.R          the analysis
  plots/*.csv                        the tables behind its panels
