00_ARCHIVE_EARLY_COMPARISONS
================================================================================

The representative-subset selection behind Supplementary Figure 3A.

  00_2_representative_subset_selection_2025_10_07/
    POST_SCORING_REPRESENTATIVE_SET_SELECTION.R   selects the representative subset
                                                  from the scored early model runs
    out/all_scores_to_date_07_10_25/*.csv         the scored early runs (inputs)
    results/harmonized_subset_pair_summary.csv    the selected subset

HOW TO RUN
  Rscript POST_SCORING_REPRESENTATIVE_SET_SELECTION.R   (from the 00_2_... folder)
  Writes to out/all_scores_to_date_07_10_25/plots/; its
  harmonized_subset_pair_summary.csv is the file copied to results/ and to
  ../../02_Optimal_Pipeline_Model_Comparison/.
