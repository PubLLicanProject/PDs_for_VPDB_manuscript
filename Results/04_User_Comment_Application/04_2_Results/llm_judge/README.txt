LLM_JUDGE - structured LLM assessment of the targeted batch
================================================================================

PURPOSE
  A structured LLM assessment of the 1,628 descriptions generated for Tier 1 genes,
  plus the output-category table behind Figure 4A.

  Figure 4A uses only plots_v2/category_by_tier.csv, whose categories come from a
  deterministic rule applied to the description string. The judge's verdicts are not
  used in the manuscript.

HOW TO RUN
  1. py build_judge_inputs.py    builds judge_sample.tsv, judge_population.tsv,
                                 style_exemplars.tsv. Seed 20260813.
  2. Run the judging pass (the protocol document is not distributed).
  3. py consolidate_judge.py       -> judge_results_all.tsv
  4. Rscript judge_dashboard_v2.R  -> plots_v2/          <- CURRENT
     Needs ../pipeline_status_by_pair.tsv (committed).

  Only judge_population.tsv and judge_results_all.tsv from steps 1-3 are committed.
  Step 4 runs from a clone.

  judge_dashboard.R (-> plots/) is the earlier 200-description version.

OUTPUTS
  judge_results_all.tsv  922 unit-level judgements with a `weight` column mapping
                         units to the 1,628 descriptions
  judge_population.tsv
  plots_v2/              category_by_tier.csv, improvement_by_tier.csv,
                         worse_than_existing_issues.csv, improvement_examples.tsv,
                         promoted_missing_evidence.tsv, pairs_not_joining_scope.tsv.
                         Panel images are written here on a run and not committed.

NOTES
  Percentages over the batch use the `weight` column.
  Rows the judge graded worse for issue = unsupported_claim are promoted, controlled
  by PROMOTE_ISSUES and PROMOTE_TO at the top of judge_dashboard_v2.R; each promoted
  row is listed in plots_v2/promoted_missing_evidence.tsv.
  The column `hedging_appropriate` records use of the "putative" qualifier.
