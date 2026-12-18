03_COMMERCIAL_VS_FINE_TUNED_LARGE_SCALE
================================================================================

PURPOSE
  The large-scale evaluation:
    (a) the commercial pipeline across the full curated corpus, by quality tier,
        species and genes-per-paper;
    (b) supplementary-material processing (noSUPP vs withSUPP);
    (c) a fine-tuned Llama model against the commercial pipeline.
  -> Figure 3A, 3C, 3D; Supplementary Figures 4, 7.

FILES HERE
  PD_rows_all_models_full_scored_for_plots.csv   scored large-scale descriptions
  all_PDs_with_PMID_2026.csv                     the curated corpus with species
                                                 metadata (read as META_FILE)
  all_PDs_with_PMID_2026_preprocessed.csv        the same, preprocessed
  VPDB_PDs_withPMID.csv                          curated descriptions with PubMed
                                                 identifiers
  scored_gene_list.txt
  fungi_bronze_concentration.py                  Bronze concentration within the
                                                 Fungi genus group -> fungi_bronze/

  Gates are read from
  ../00_Scoring_method_comparison/decision_tree_thresholds_exact_excluded.csv.

SUBFOLDERS - each with its own README
  LARGE_SCALE_WITH_SUPP/           the tiered analysis set behind Figure 3A
  SUPP_vs_noSUPP/                  supplementary-material comparison
                                   -> Supplementary Figure 4
  LARGE_SCALE_NOSUPP_VS_FINETUNED/ fine-tuned vs commercial
                                   -> Supplementary Figure 7
  for_manual_review/               LLM classification of every description scored
                                   acceptable or worse, against its curated
                                   counterpart. -> Figure 3C, 3D; Tables S7-S11.
                                     low_scorers_review_annotated.csv  the annotated set
                                     master_review.csv                 the review master
                                       table, read by
                                       ../../00_Scoring_method_comparison/prepare_curator_batch.R
                                     summary.md                        overview
                                     regenerate_bronze_panels.R        -> bronze_panels/,
                                       the tables Figure 3C and 3D are drawn from
                                     disagreement_analysis.R           -> theme summary
                                       and disagreement worklist
                                     new_to_score*.csv                 the batch sent to
                                       the curator, read by
                                       ../Bronze tier curator scores/prepare_bronze_data.py
                                     JT_verification/                  hand check of the
                                       LLM labels (own README)
  retag_v2/                        classification of every pair whose tier differed
                                   between two arms (Supplementary Methods S7).
                                   -> Table S5, S6; Supplementary Figures 4C, 7B.
                                     RETAG_V2_PROMPT.md       the prompt, sent verbatim
                                     retag_v2_deblinded.csv   labels and justifications
                                     RETAG_V2_PROVENANCE.md   why and how it was run
  blind_check/                     blind re-grade of 100 sampled tier-change triples,
                                   checking the retag_v2 labels
                                   (BLIND_CHECK_FINDINGS.md)
