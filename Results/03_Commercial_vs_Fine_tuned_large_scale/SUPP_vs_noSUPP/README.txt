SUPP_vs_noSUPP - supplementary-material processing
================================================================================

PURPOSE
  Compares main text only (noSUPP) against main text plus supplementary material
  (withSUPP) on the same gene-paper pairs. -> Supplementary Figure 4.

INPUTS
  PD_rows_all_models_full_{noSUPP,withSUPP}_for_plots.csv   recommended descriptions,
                                                            scored, per arm
  PD_rows_all_models_full_{noSUPP,withSUPP}_scored.csv      all candidates, scored
  manual_tags.csv                  638 LLM-assigned tags; not produced by any script
  ../all_PDs_with_PMID_2026.csv

HOW TO RUN
  1. Rscript supplementary_comparison_analysis.R   paired set, tiers, statistics
  2. Rscript tier_by_gene_bucket_comparison.R      outcome by genes-per-paper
  3. Rscript tag_analysis.R                        summarises the tags
  Plot images go to plots/ and are not committed.

OUTPUTS
  paired_pair_level_comparison.csv the paired set
  changed_PDs_tagged.csv           tagged pairs whose tier changed (read by
                                   ../../06_Manuscript_Tables/)
  overall_summary.csv, supplementary_comparison_summary.csv, tag_summary.csv,
  by_genus_summary.csv, by_species_summary.csv,
  tier_by_gene_bucket_summary.csv, tier_by_gene_bucket_delta.csv
  Also written, not committed: apd_rescue_comparison.csv,
  candidate_recovery_by_transition.csv
