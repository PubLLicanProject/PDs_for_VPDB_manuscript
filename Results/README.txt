RESULTS - map of the analyses
================================================================================

Numbered by the order they appear in the paper, not chronologically. Each folder
has its own README.txt (what is here and how to run it). Run every script from its
own directory.

  00_Scoring_method_comparison/       Metric-vs-curator calibration; fits the
                                      quality-tier gates.
                                      -> Figure 2E; Supplementary Figure 2
  00_archive_early_comparisons/       The representative-subset selection.
                                      -> Supplementary Figure 3A
  01_PipelineComponents/              Comparison of the pipeline variations.
                                      -> Figure 2A-C
  02_Optimal_Pipeline_Model_Comparison/  Model benchmarking on the balanced
                                      development subset. -> Supplementary Figure 3B-C
  03_Commercial_vs_Fine_tuned_large_scale/  The large-scale evaluation, the
                                      supplementary-material comparison, the
                                      fine-tuned comparison, and the classification of
                                      low-scoring descriptions in for_manual_review/.
                                      -> Figure 3A, 3C, 3D; Supplementary Figures 4, 7
  04_User_Comment_Application/        Application to VEuPathDB user comments and the
                                      structured assessment of that batch.
                                      -> Figure 4A; Supplementary Figure 5
  06_Manuscript_Tables/               Builds every table for the paper and its
                                      supplement into a Word file. -> all Tables
  07_Paper_Figures/                   Renders the plot panels and assembles them into
                                      the submitted figures. Documented in
                                      MANUAL_STEPS.md. figures_published/ holds the
                                      submitted files.
  Bronze tier curator scores/         Curator grades for 100 descriptions from the
                                      Bronze tier, plus the development-set grades.
                                      -> Figure 2D, 3B
  Post_Implementation_Analysis/       Edits users made to generated comments in the
                                      deployed tool. -> Table S16

CONVENTIONS
  Quality tiers      Gold / Silver / Bronze, plus Failed. The gates are read at
                     runtime from 00_Scoring_method_comparison/ (see ../README.md).
