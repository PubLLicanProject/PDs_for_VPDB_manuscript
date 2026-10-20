00_SCORING_METHOD_COMPARISON
================================================================================

PURPOSE
  Compares the similarity metrics against curator grades and fits the quality-tier
  gates used by every other analysis. -> Figure 2E; Supplementary Figure 2.

INPUTS
  Curator_scores.csv                          curator quality grades
  PD_rows_all_models_full_scored_for_plots.csv  the scored development-set descriptions
  biomedbert_null_pairs_{A,B,C}_*.csv         randomly paired descriptions for the null
                                              baseline, raw and scored (_scored2)
  ../01_PipelineComponents/PDs_all_variations_scored_new.csv
  ../03_Commercial_vs_Fine_tuned_large_scale/PD_rows_all_models_full_scored_for_plots.csv

HOW TO RUN
  1. Rscript Scoring_correlation_to_Curator_assignments.R
       metric-vs-curator correlations; Supplementary Figure 2A-D panels
       -> plots_final_Jun2026/
  2. Rscript decision_tree_PD_scoring_exact_excluded.R      <- CURRENT
       -> decision_tree_thresholds_exact_excluded.csv, decision_tree_approach_plots*/
  decision_tree_PD_scoring.R is the fit with exact matches included
  -> decision_tree_thresholds.csv.

  Other scripts:
  null_baseline_stats.py       summarises the null-baseline pairs
  null_gold_inspection.py      inspects the gold-vs-gold null pairs
  prepare_curator_batch.R      built the batch for the later curator round, from
                               ../03_.../for_manual_review/master_review.csv

OUTPUTS
  decision_tree_thresholds_exact_excluded.csv, decision_tree_thresholds.csv
  quality_thresholds_by_metric.csv
  plots_final_Jun2026/biomedbert_null_summary.csv, real_vs_null_B_pairs.csv
  decision_tree_approach_plots*/approach_accuracy.csv   (_final is current)

  Plot images are not committed. Supplementary Figure 2E-F is rebuilt by
  ../07_Paper_Figures/render_null_v2.R.

NOTES
  Exact string matches are removed before fitting the exact-excluded tree and are
  assigned Gold at scoring time.
