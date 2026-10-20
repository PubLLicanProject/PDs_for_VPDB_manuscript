06_MANUSCRIPT_TABLES - every table in the paper, built from the analysis outputs
================================================================================

PURPOSE
  Builds Manuscript_Tables.docx (not committed) directly from the analysis tables.

HOW TO RUN
  Rscript Table_Compilation.R     (needs officer, flextable, tidyverse)

  Every input is committed, so it runs from a clone. A table whose input is missing
  is rendered as "NOT BUILT" with the reason, rather than failing the run.

WHAT IT BUILDS
  Main text
    Table 1    Datasets used in the study
  Supplementary
    Table S1   Pipeline configurations compared
    Table S3   Examples at each grade assigned by the expert curator
    Table S4   Examples in each quality tier assigned by the metrics
    Table S5   Differences between the with- and without-supplementary arms, by which
               arm the difference favours
    Table S6   Worked examples of those differences
    Table S7   Specificity of generated against curated descriptions (Figure 3C)
    Table S8   Worked examples of those specificity mismatches
    Table S9   Failure type and whether the reviewer judged agreement (Figure 3D)
    Table S10  Worked examples of each failure type
    Table S11  Themes among the genuine disagreements
    Table S12  Annotation opportunity in user comments
    Table S13  Generated description type by tier, as pairs and as genes
    Table S14  Outcome for every user-comment pair attempted
    Table S16  Every pipeline-generated comment a user changed before posting
    Table S18  Commercial against fine-tuned Gold rate, per species

  Not built here:
    Table S2   the curator grading rubric (text only)
    Table S15  cost and run time per stage: ../07_Paper_Figures/plot_costs.R writes
               cost_table_for_editor.csv
    Table S17  the change taxonomy (text only); the same definitions are printed as
               the Meaning column of Table S5

SOURCES
  ../00_Scoring_method_comparison/Curator_scores.csv
  ../03_.../SUPP_vs_noSUPP/changed_PDs_tagged.csv
  ../03_.../LARGE_SCALE_WITH_SUPP/analysis_set_RPD.csv
  ../03_.../LARGE_SCALE_NOSUPP_VS_FINETUNED/paired_pair_level_comparison.csv
  ../03_.../for_manual_review/low_scorers_review_annotated.csv
  ../03_.../for_manual_review/low_scorers_disagreement_theme_summary.csv
  ../04_User_Comment_Application/04_1_Scope/scope_tiers.tsv
  ../04_User_Comment_Application/04_2_Results/pipeline_status_by_pair.tsv
  ../04_User_Comment_Application/04_2_Results/PD_rows_user_comments.csv
  ../Post_Implementation_Analysis/results/deployment_edits.csv

NOTES
  Edit the script and re-run rather than editing the docx.
  Table S4 samples the 10th, 50th and 90th percentile of Levenshtein within each tier.
  Curator_scores.csv headers carry stray whitespace; columns are resolved by
  pick_col().
