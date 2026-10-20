02_OPTIMAL_PIPELINE_MODEL_COMPARISON
================================================================================

PURPOSE
  Benchmarks several models on the representative subset.
  -> Supplementary Figure 3B-C.

INPUTS
  PDs_scored_merged_batches.csv        scored outputs for every model
  harmonized_subset_pair_summary.csv   per-pair metadata for the subset, from
                                       ../00_archive_early_comparisons/
  plots/Curator_scores.csv is a copy of the curator grades kept with the plots.

HOW TO RUN
  Rscript ScorePlotter_Pipeline_assessment_openroiuter_2025_11_07.R
  (models were run through OpenRouter; the date in the filename is the run date)
  Writes plots/full_comparison/, which is not committed.
