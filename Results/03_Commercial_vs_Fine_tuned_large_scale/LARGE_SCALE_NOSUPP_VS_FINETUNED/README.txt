LARGE_SCALE_NOSUPP_VS_FINETUNED - fine-tuned model vs commercial pipeline
================================================================================

PURPOSE
  Compares a fine-tuned Llama 3.1 8B against the commercial pipeline on the 1,840
  gene-paper pairs scorable by both, with LLM tagging of every pair whose tier
  differed. -> Supplementary Figure 7, Table S18.

INPUTS
  Tianhui_results_final_scored_for_plots.csv   the fine-tuned model's output, scored
  PD_rows_all_models_full_noSUPP_for_plots.csv the commercial (noSUPP) arm, scored
  UniProt_PDs_withPMID.csv                     UniProt descriptions with PubMed
                                               identifiers, for the leakage check
  manual_tags.csv                              418 LLM-assigned tags; not produced by
                                               any script
  ../all_PDs_with_PMID_2026.csv

HOW TO RUN
  1. Rscript finetuned_comparison_analysis.R   paired set, tiers, statistics
  2. Rscript leakage_check.R                   train/test overlap check
  3. Rscript tag_analysis.R                    summarises the tags
  Plot images go to plots/ and are not committed.

OUTPUTS
  paired_pair_level_comparison.csv the paired set
  changed_PDs_tagged.csv           tagged pairs whose tier changed
  overall_summary.csv, comparison_summary.csv, tag_summary.csv,
  by_genus_summary.csv, by_species_summary.csv, tier_by_gene_bucket_summary.csv
  Also written, not committed: tag_headline.csv, leakage_check.csv,
  divergent_reference_pairs.csv

NOTES
  The fine-tuned model was trained by a co-author; its training code is not in this
  repository.
