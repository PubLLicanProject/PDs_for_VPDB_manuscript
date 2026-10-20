LARGE_SCALE_WITH_SUPP - the tiered analysis set
================================================================================

PURPOSE
  Tier assignment (Gold / Silver / Bronze / Failed) for the combined,
  supplementary-enabled corpus. -> Figure 3A.

INPUTS
  PD_rows_all_models_for_large_scale_analysis_v2_for_plots.csv   scored union table
  PD_rows_all_models_for_large_scale_analysis_v2.csv             union table with the
                                                                 withSUPP flag
  PD_rows_all_models_full_{noSUPP,withSUPP}_scored.csv           alternative
                                                                 descriptions, scored
  ../all_PDs_with_PMID_2026.csv

HOW TO RUN
  Rscript build_analysis_set.R    -> analysis_set_RPD.csv, analysis_set_APD.csv

FILES
  beta_4tier_config.R     the classifier (classify_4tier), palettes, gene-count
                          buckets and the species/genus mapping. Sourced by the
                          scripts here and in the two comparison folders.
  analysis_set_RPD.csv    the tiered recommended descriptions. Read by other
                          analyses, and by ../../07_Paper_Figures/render_panels_v2.R
                          for Figure 3A.
  analysis_set_APD.csv    the alternative descriptions, tiered the same way

NOTES
  Failed is checked before the metric tree, and requires the curated description to
  be informative.
  The THRESHOLD_VERSION column in the committed outputs carries an earlier wording of
  the label set in beta_4tier_config.R; a re-run changes only that column.
