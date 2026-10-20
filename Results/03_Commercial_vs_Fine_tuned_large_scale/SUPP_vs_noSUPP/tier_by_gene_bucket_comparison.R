# =============================================================================
# TIER BY PAPER GENE-COUNT BUCKET: noSUPP vs withSUPP, side by side
# -----------------------------------------------------------------------------
# The paired counterpart of
#   ../LARGE_SCALE_WITH_SUPP/plots_paper_gene_density_4tier/TIER_by_gene_bucket.png
# Same buckets, same 4-tier scheme and same styling, but split by arm on the
# BOOSTED PAIRED cohort: gene-paper pairs processed and scorable BOTH ways, so
# the two panels describe exactly the same genes.
#
# It answers whether supplementary information helps more or less on papers that
# curate many genes (the high-throughput "IDs listed in a table" confusion mode).
#
# The classifier, palette, buckets and gene-load helper are sourced from the
# large-scale config; both folders sit at the same depth under
# Results/03_Commercial_vs_Fine_tuned_large_scale/, so its relative paths resolve.
#
# *** PROVISIONAL *** gates fitted on 55 dev pairs; Failed rule uncalibrated.
# =============================================================================
source("../LARGE_SCALE_WITH_SUPP/beta_4tier_config.R")

NOSUPP_RPD   <- "./PD_rows_all_models_full_noSUPP_for_plots.csv"
WITHSUPP_RPD <- "./PD_rows_all_models_full_withSUPP_for_plots.csv"
PLOT_DIR     <- "./plots/"
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

ARM_LEVELS <- c("noSUPP", "withSUPP")

# --------------------------------------------------------------------------- #
#  BOOSTED PAIRED COHORT                                                       #
#  Cohort definition is identical to supplementary_comparison_analysis.R -      #
#  both arms must be scorable - so n matches the rest of the report. Failed      #
#  therefore arises only from the content rule, never from an unscorable PD.    #
# --------------------------------------------------------------------------- #
read_arm <- function(path, arm) read_csv(path, show_col_types = FALSE) %>%
  transmute(pmid = as.character(pmid), gene_ID = as.character(gene_ID), arm = arm,
            RPD, Official_Description,
            Levenshtein = SemSim_RPD_levenshtein,
            BioMedBERT  = SemSim_RPD_embed1_cosine) %>%
  filter(!is.na(Levenshtein), !is.na(BioMedBERT))

no_arm   <- read_arm(NOSUPP_RPD,   "noSUPP")
with_arm <- read_arm(WITHSUPP_RPD, "withSUPP")

paired_keys <- inner_join(distinct(no_arm, pmid, gene_ID),
                          distinct(with_arm, pmid, gene_ID), by = c("pmid", "gene_ID"))
cat(sprintf("Boosted paired cohort (scorable in both arms): %s gene-paper pairs\n",
            comma(nrow(paired_keys))))

metadata   <- read_csv(META_FILE, show_col_types = FALSE)
paper_load <- paper_gene_load(metadata)

paired <- bind_rows(no_arm, with_arm) %>%
  semi_join(paired_keys, by = c("pmid", "gene_ID")) %>%
  left_join(paper_load, by = "pmid") %>%
  mutate(arm         = factor(arm, levels = ARM_LEVELS),
         tier_class  = classify_4tier(RPD, Official_Description, Levenshtein, BioMedBERT),
         gene_bucket = bucket_genes(paper_n_genes))

# Safety net: any PMID absent from the curation master falls back to the gene
# count seen in this cohort, so it is bucketed rather than dropped.
n_missing <- sum(is.na(paired$paper_n_genes))
if (n_missing > 0) {
  fb <- paired %>% group_by(pmid) %>% summarise(fb = n_distinct(gene_ID), .groups = "drop")
  paired <- paired %>% left_join(fb, by = "pmid") %>%
    mutate(paper_n_genes = coalesce(paper_n_genes, fb),
           gene_bucket   = bucket_genes(paper_n_genes)) %>% select(-fb)
  cat(sprintf("Note: %d rows had a PMID not in the curation master; used cohort gene count as fallback.\n",
              n_missing))
}
stopifnot(nrow(paired) == 2 * nrow(paired_keys))

# --------------------------------------------------------------------------- #
#  SUMMARY                                                                     #
# --------------------------------------------------------------------------- #
bucket_tier <- paired %>%
  filter(!is.na(gene_bucket)) %>%
  count(arm, gene_bucket, tier_class) %>%
  group_by(arm, gene_bucket) %>%
  mutate(pct = n / sum(n), n_b = sum(n)) %>% ungroup()

summary_tbl <- paired %>%
  filter(!is.na(gene_bucket)) %>%
  group_by(arm, gene_bucket) %>%
  summarise(n = n(),
            pct_gold   = 100 * mean(tier_class == "Gold (excellent)"),
            pct_silver = 100 * mean(tier_class == "Silver (good)"),
            pct_bronze = 100 * mean(tier_class == "Bronze (acceptable or worse)"),
            pct_failed = 100 * mean(tier_class == "Failed (unusable)"),
            pct_good_or_better = 100 * mean(tier_class %in% c("Gold (excellent)", "Silver (good)")),
            .groups = "drop") %>%
  mutate(THRESHOLD_VERSION = THRESHOLD_VERSION)
cat("\n---- tier by gene bucket and arm (boosted paired cohort) ----\n")
print(as.data.frame(summary_tbl))

# withSUPP minus noSUPP, per bucket - the quantity the figure is read for
delta <- summary_tbl %>%
  select(arm, gene_bucket, n, pct_gold, pct_good_or_better) %>%
  pivot_wider(names_from = arm, values_from = c(n, pct_gold, pct_good_or_better)) %>%
  mutate(d_pct_gold           = pct_gold_withSUPP - pct_gold_noSUPP,
         d_pct_good_or_better = pct_good_or_better_withSUPP - pct_good_or_better_noSUPP)
cat("\n---- withSUPP minus noSUPP, per bucket (percentage points) ----\n")
print(as.data.frame(delta))

write_csv(summary_tbl, "./tier_by_gene_bucket_summary.csv")
write_csv(delta,       "./tier_by_gene_bucket_delta.csv")

# --------------------------------------------------------------------------- #
#  FIGURE - same styling as TIER_by_gene_bucket.png, faceted by arm            #
# --------------------------------------------------------------------------- #
p <- ggplot(bucket_tier, aes(gene_bucket, pct, fill = tier_class)) +
  geom_col(width = 0.75) +
  geom_text(aes(label = ifelse(pct > 0.05, sprintf("%.0f%%", pct * 100), "")),
            position = position_stack(vjust = 0.5), size = LBL, fontface = "bold") +
  geom_text(data = distinct(bucket_tier, arm, gene_bucket, n_b),
            aes(gene_bucket, 1.02, label = sprintf("n=%s", comma(n_b))),
            inherit.aes = FALSE, vjust = 0, size = LBL, fontface = "bold") +
  facet_wrap(~ arm) +
  scale_fill_manual(values = tier_class_cols, name = NULL, guide = TIER_GUIDE, drop = FALSE) +
  scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.10))) +
  labs(x = "genes curated per paper", y = "Proportion of PDs",
       title = "Quality class by paper gene-count bucket, without and with supplementary information",
       subtitle = sprintf("Boosted paired cohort: the same %s gene-paper pairs processed both ways",
                          comma(nrow(paired_keys)))) +
  theme_minimal(base_size = BASE) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold"),
        axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(PLOT_DIR, "TIER_by_gene_bucket_noSUPP_vs_withSUPP.png"), p,
       width = 22, height = 9, dpi = 300)

cat("\nDone. Wrote tier_by_gene_bucket_summary.csv, tier_by_gene_bucket_delta.csv and\n")
cat("  ", file.path(PLOT_DIR, "TIER_by_gene_bucket_noSUPP_vs_withSUPP.png"), "\n")
cat("NOTE: PROVISIONAL thresholds. Regenerate after the curator re-calibration.\n")
