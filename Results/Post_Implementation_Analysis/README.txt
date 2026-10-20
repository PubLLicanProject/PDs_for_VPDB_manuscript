POST_IMPLEMENTATION_ANALYSIS - edits users made to generated comments
================================================================================

PURPOSE
  Compares the original AI draft with the posted text for every comment generated
  with the deployed tool. -> Table S16 and the deployment results.

INPUTS
  user_comments_full.tsv          every AI-assisted comment, original draft and posted
                                  text; users pseudonymised user_01..user_18
  UserCommentsThatUseTheTool.txt  the comments that used the tool
  edit_classification.csv         classification of each edited comment
  ../04_User_Comment_Application/04_1_Scope/gene_current_PD.tsv

HOW TO RUN
  1. py post_implementation_analysis.py   -> most of results/, including
                                             per_comment_summary.csv (not committed)
  2. py deployment_edits_table.py         -> results/deployment_edits.csv (Table S16)
  3. py deployment_edit_sections.py       -> results/deployment_edit_sections.csv,
                                             results/deployment_edit_cases.md
  4. Rscript plot_implementation.R        -> plots/ (not committed); needs step 1

OUTPUTS (committed)
  results/deployment_edits.csv, deployment_edit_sections.csv, deployment_edit_cases.md,
  edits_by_section.csv, edits_by_user.csv, comments_per_user.csv,
  section_level_edits.csv, pd_section_outcomes.csv, commented_genes_current_pd.csv
