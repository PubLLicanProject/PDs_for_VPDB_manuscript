04_2_RESULTS - outcome of applying the pipeline to user comments
================================================================================

PURPOSE
  What the pipeline generated for each scope tier, by genus, species and component
  database. -> Figure 4A, Supplementary Figure 5, Tables S13-S14.

INPUTS
  PD_rows_user_comments.csv          generated descriptions (both processing rounds)
  pipeline_status_by_pair.tsv        per-pair outcome, including pairs the pipeline
                                     declined to describe
  ../04_1_Scope/batch_needs_description.tsv
  ../04_1_Scope/scope_tiers.tsv

HOW TO RUN
  1. ../04_1_Scope/build_scope_inputs.R
  2. ../04_1_Scope/scope_taxonomy.R
  3. py extract_pipeline_status.py    -> pipeline_status_by_pair.tsv
     Reads the pipeline's status JSONs (env var PD_USER_COMMENT_STATUS), which are
     not in this repository. Its output is committed.
  4. Rscript results_analysis.R
  5. Rscript llm_judge/judge_dashboard_v2.R   -> llm_judge/plots_v2/category_by_tier.csv,
                                                 the table Figure 4A is drawn from
  Steps 1, 2, 4 and 5 run from a clone.

OUTPUTS
  Committed:
  pipeline_status_by_pair.tsv   every attempted pair and what became of it
  coverage_by_tier.csv, delivered_by_tier.csv
  llm_judge/                    (own README)

  Written by results_analysis.R when run, not committed:
  processed_with_tiers.tsv, processed_by_{database,genus,species}.csv,
  batch_needs_description_outstanding.tsv,
  tier1_needs_description_for_review.tsv, tier2_alternative_PD_for_review.tsv, plots/

NOTES
  results_analysis.R filters to PD_type == "RPD"; alternatives are counted separately.
  A small number of processed pairs do not join scope_tiers.tsv because the scope
  table stored the citation as a PMC identifier, DOI or fragment rather than a PMID;
  they are listed in llm_judge/plots_v2/pairs_not_joining_scope.tsv.
