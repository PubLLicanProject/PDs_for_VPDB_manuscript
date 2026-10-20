04_1_SCOPE - annotation opportunity in the VEuPathDB user-comment corpus
================================================================================

PURPOSE
  Turns every user comment citing a PubMed identifier into gene-paper pairs and
  assigns each pair a tier:

    Tier 1  gene needs a description (none, or an uninformative placeholder)
    Tier 2  potential for an alternative PD - the gene has an informative
            description, but this paper is not cited in the PD record's Reference
            field
    Tier 3  already covered - the paper is cited in the PD record's Reference field

  -> Figure 4A, Supplementary Figure 5, Table S12.

INPUTS
  all_user_comments_with_pmid.tsv  user comments citing a PubMed identifier
                                   (contributor names blanked)
  uninformative_PDs.tsv.gz         export of every product description in VEuPathDB,
                                   gzip-compressed (786 MB uncompressed). Decompress
                                   to uninformative_PDs.tsv before running step 1.
  ../../03_Commercial_vs_Fine_tuned_large_scale/VPDB_PDs_withPMID.csv

HOW TO RUN
  1. Rscript build_scope_inputs.R    -> gene_current_PD.tsv, comment_gene_pmid_pairs.tsv,
                                        curated_gene_pmid_pairs.tsv
  2. Rscript scope_taxonomy.R        -> scope_tiers.tsv, scope_by_*.csv,
                                        scope_summary.csv, batch_needs_description.tsv
     Plot images go to plots/ and are not committed.
  Both source scope_config.R, which holds the tier definitions, the uninformative-PD
  regex and the shared palette.

OUTPUTS
  scope_tiers.tsv               one row per gene-paper pair with its tier
  scope_by_database.csv / _genus.csv / _species.csv, scope_summary.csv
  batch_needs_description.tsv   the Tier 1 pairs sent for targeted processing

NOTES
  build_scope_inputs.R stops if fewer than 7,534,005 rows are read from the PD export
  (EXPECTED_PD_ROWS) or if under 95% of genes are found.
  Gene IDs are trimmed before matching. Blank Product fields count as uninformative.
  A comment reaches genes both directly and through its "Related Stable IDs".
