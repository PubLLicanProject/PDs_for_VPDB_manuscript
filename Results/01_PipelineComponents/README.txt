01_PIPELINE_COMPONENTS
================================================================================

PURPOSE
  Compares seven pipeline configurations. -> Figure 2A-C.

  Label                  Description                        Final PD type
  no_summary_step        paper -> PD directly               RPD
  Option_1_baseline      summary -> PD                      raw_PD
  Option_2_verify_summary  summary -> verify -> PD          raw_PD
  Option_3_verify_pds    summary -> PD -> rewrite           RPD
  Option_4_select_pd     summary -> PD -> select best       selected_PD
  Option_2+3_combined    verify summary + rewrite PD        RPD
  Option_2+4_combined    verify summary + select PD         selected_PD

INPUTS
  PDs_all_variations_scored_new.csv            every variation, scored
  PDs_all_variations_scored_nosummarysubset.csv  the no-summary subset
  ../00_Scoring_method_comparison/plots_final_Jun2026/real_vs_null_B_pairs.csv

HOW TO RUN
  1. Rscript Plotting_scored_pipleine_variations.R   <- CURRENT (the typo in the
                                                        filename is the real name)
  2. Rscript Summary_vs_no_summary.R
  3. Rscript verification_benefit_check.R            -> verification_benefit/

  The Figure 2A-C panels are rebuilt from PDs_all_variations_scored_new.csv by
  ../07_Paper_Figures/render_panels_v2.R.

OUTPUTS
  results/summary_statistics.csv
  verification_benefit/verification_summary.csv
  Plot images go to plots_final_June2026/ and new_plots_nosummary/ and are not
  committed.

NOTES
  Each variation is filtered to its own final PD type (table above) before plotting.
