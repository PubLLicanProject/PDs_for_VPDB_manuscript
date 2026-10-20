# =============================================================================
# COMMERCIAL PIPELINE vs FINE-TUNED LLAMA, on the pairs both processed
# -----------------------------------------------------------------------------
# Mirrors ../SUPP_vs_noSUPP/supplementary_comparison_analysis.R in structure,
# styling and statistics. Arms:
#   Commercial (noSUPP)      - Claude Sonnet 4, no supplementary information
#   Fine-tuned (Llama 3.1 8B) - Tianhui's fine-tuned model
#
# Reported on the paired cohort (scorable in BOTH arms, so the two panels
# describe exactly the same genes):
#   * exact / one-word-out match rate
#   * Levenshtein (primary), BioMedBERT (the gate metric), composite
#   * Gold / Silver / Bronze / Failed decision-tree class
#   * within-pair deltas, Wilcoxon, McNemar and tier transitions
# overall, then by genus, by species, and by paper gene-count bucket.
#
# NO APD RESCUE: the fine-tuned outputs are a single PD per gene (PD_Type is
# 100% RPD), so there are no alternates to run a best-of-candidates oracle over.
#
# INTERPRETATION WARNING: the fine-tuned model was trained on curator-written
# PDs, so it has learned curator PHRASING. The tagging work in SUPP_vs_noSUPP
# showed this scoring rewards phrasing adherence (55% of tier churn carried no
# information change; 37% of genuine information gains were penalised). A raw
# tier advantage therefore cannot be read as better extraction. See
# tag_analysis.R and report.md, which is what separates the two.
#
# *** PROVISIONAL *** gates fitted on 55 dev pairs; Failed rule uncalibrated.
# =============================================================================
source("../LARGE_SCALE_WITH_SUPP/beta_4tier_config.R")

FT_FILE   <- "./Tianhui_results_final_scored_for_plots.csv"
COMM_FILE <- "./PD_rows_all_models_full_noSUPP_for_plots.csv"
PLOT_DIR  <- "./plots/"
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

COMM_LAB <- "Commercial (noSUPP)"
FT_LAB   <- "Fine-tuned (Llama 3.1 8B)"
ARM_LEVELS <- c(COMM_LAB, FT_LAB)
arm_cols <- setNames(c("#56B4E9", "#E69F00"), ARM_LEVELS)

# --------------------------------------------------------------------------- #
#  PAIRED COHORT                                                               #
# --------------------------------------------------------------------------- #
read_arm <- function(path, arm) read_csv(path, show_col_types = FALSE) %>%
  transmute(pmid = as.character(pmid), gene_ID = as.character(gene_ID), arm = arm,
            RPD, Official_Description, Clean_RPD, Clean_Official_Description,
            Levenshtein = SemSim_RPD_levenshtein,
            BioMedBERT  = SemSim_RPD_embed1_cosine,
            Jaccard     = SemSim_RPD_jaccard,
            n_curated_PDs = suppressWarnings(as.integer(n_curated_PDs))) %>%
  filter(!is.na(Levenshtein), !is.na(BioMedBERT))

comm <- read_arm(COMM_FILE, COMM_LAB)
ft   <- read_arm(FT_FILE,   FT_LAB)
cat(sprintf("Scorable pairs: commercial %s, fine-tuned %s\n", comma(nrow(comm)), comma(nrow(ft))))

paired_keys <- inner_join(distinct(comm, pmid, gene_ID), distinct(ft, pmid, gene_ID),
                          by = c("pmid", "gene_ID"))
cat(sprintf("PAIRED cohort (scorable in both arms): %s gene-paper pairs\n", comma(nrow(paired_keys))))

metadata <- read_csv(META_FILE, show_col_types = FALSE)
gene_species <- metadata %>%
  select(gene_ID = `Gene ID`, Organism) %>% distinct() %>%
  group_by(gene_ID) %>% filter(n() == 1) %>% ungroup() %>%
  mutate(gene_ID = as.character(gene_ID))

paired <- bind_rows(comm, ft) %>%
  semi_join(paired_keys, by = c("pmid", "gene_ID")) %>%
  left_join(gene_species, by = "gene_ID") %>%
  mutate(
    arm             = factor(arm, levels = ARM_LEVELS),
    species_short   = recode(Organism, !!!species_map, .default = Organism),
    genus_group     = recode(species_short, !!!genus_group_map, .default = "Other"),
    composite_score = rowMeans(cbind(BioMedBERT, Levenshtein), na.rm = TRUE),
    rpd_nop = strip_putative(Clean_RPD), off_nop = strip_putative(Clean_Official_Description),
    exact_nop   = !is.na(rpd_nop) & !is.na(off_nop) & rpd_nop != "" & rpd_nop == off_nop,
    oneword_nop = map2_lgl(rpd_nop, off_nop, is_one_word_out),
    match_category = factor(case_when(exact_nop ~ "Exact match",
                                      oneword_nop & !exact_nop ~ "One-word-out",
                                      TRUE ~ "No match"),
                            levels = c("No match", "One-word-out", "Exact match")),
    near_match  = match_category %in% c("Exact match", "One-word-out"),
    tier_class  = classify_4tier(RPD, Official_Description, Levenshtein, BioMedBERT),
    tier_rank   = as.integer(tier_class),
    THRESHOLD_VERSION = THRESHOLD_VERSION)

stopifnot(!any(duplicated(paired[c("pmid", "gene_ID", "arm")])),
          nrow(paired) == 2 * nrow(paired_keys),
          all(!is.na(paired$tier_class)))

# species pooling, shared across arms so the panels stay comparable
small <- paired %>% filter(arm == COMM_LAB, !is.na(species_short)) %>%
  count(species_short) %>% filter(n < MIN_PER_SPECIES) %>% pull(species_short)
paired <- paired %>%
  mutate(species_plot = if_else(species_short %in% small, paste0("Other ", genus_group), species_short))
paired_sp <- paired %>%
  filter(!is.na(species_plot), !(species_plot %in% DROP_SPECIES),
         genus_group %in% unique(genus_group_map))

# --------------------------------------------------------------------------- #
#  GROUND-TRUTH COMPATIBILITY CHECK                                            #
#  The two arms were scored independently; on a handful of multi-reference      #
#  genes each picked a different valid curated PD. Report them, do not re-score. #
# --------------------------------------------------------------------------- #
gt_check <- paired %>%
  select(pmid, gene_ID, arm, Official_Description, n_curated_PDs) %>%
  pivot_wider(names_from = arm, values_from = c(Official_Description, n_curated_PDs)) %>%
  rename(GT_commercial = !!paste0("Official_Description_", COMM_LAB),
         GT_finetuned  = !!paste0("Official_Description_", FT_LAB)) %>%
  mutate(same_after_putative =
           str_squish(str_remove_all(str_to_lower(GT_commercial), ",?\\s*\\bputative\\b")) ==
           str_squish(str_remove_all(str_to_lower(GT_finetuned),  ",?\\s*\\bputative\\b")))
n_diff <- sum(!gt_check$same_after_putative, na.rm = TRUE)
cat(sprintf("\nGround truth identical after stripping 'putative': %d / %d (%.1f%%). Divergent references: %d\n",
            sum(gt_check$same_after_putative, na.rm = TRUE), nrow(gt_check),
            100 * mean(gt_check$same_after_putative, na.rm = TRUE), n_diff))
gt_check %>% filter(!same_after_putative) %>% write_csv("./divergent_reference_pairs.csv")

# --------------------------------------------------------------------------- #
#  WIDE (per-pair) VIEW                                                        #
# --------------------------------------------------------------------------- #
wide <- paired %>%
  select(pmid, gene_ID, genus_group, species_plot, arm,
         Levenshtein, BioMedBERT, composite_score, exact_nop, near_match,
         tier_rank, tier_class, RPD, Official_Description) %>%
  mutate(arm = if_else(arm == COMM_LAB, "comm", "ft")) %>%
  pivot_wider(names_from = arm,
              values_from = c(Levenshtein, BioMedBERT, composite_score,
                              exact_nop, near_match, tier_rank, tier_class, RPD, Official_Description),
              names_sep = "_") %>%
  mutate(d_Levenshtein = Levenshtein_ft - Levenshtein_comm,
         d_BioMedBERT  = BioMedBERT_ft  - BioMedBERT_comm,
         d_composite   = composite_score_ft - composite_score_comm,
         d_tier        = tier_rank_ft - tier_rank_comm,
         tier_change   = case_when(d_tier > 0 ~ "fine-tuned better",
                                   d_tier < 0 ~ "commercial better",
                                   TRUE       ~ "same tier"))

# --------------------------------------------------------------------------- #
#  1. HEADLINE + WITHIN-PAIR STATISTICS                                        #
# --------------------------------------------------------------------------- #
overall <- paired %>% group_by(arm) %>% summarise(
  n = n(),
  exact_pct = 100 * mean(match_category == "Exact match"),
  near_pct  = 100 * mean(near_match),
  median_levenshtein = median(Levenshtein, na.rm = TRUE),
  median_biomedbert  = median(BioMedBERT,  na.rm = TRUE),
  median_composite   = median(composite_score, na.rm = TRUE),
  pct_gold   = 100 * mean(tier_class == "Gold (excellent)"),
  pct_silver = 100 * mean(tier_class == "Silver (good)"),
  pct_bronze = 100 * mean(tier_class == "Bronze (acceptable or worse)"),
  pct_failed = 100 * mean(tier_class == "Failed (unusable)"),
  pct_good_or_better = 100 * mean(tier_class %in% c("Gold (excellent)", "Silver (good)")),
  .groups = "drop") %>% mutate(THRESHOLD_VERSION = THRESHOLD_VERSION)
cat("\n================ HEADLINE (paired cohort) ================\n"); print(as.data.frame(overall))
write_csv(overall, "./overall_summary.csv")

metric_delta_stats <- function(d, label) {
  d <- d[!is.na(d)]
  tibble(metric = label, n = length(d),
         n_ft_better = sum(d > 0), n_comm_better = sum(d < 0), n_tied = sum(d == 0),
         pct_ft_better = 100 * mean(d > 0), median_delta = median(d), mean_delta = mean(d),
         wilcoxon_p = tryCatch(wilcox.test(d, mu = 0)$p.value, error = function(e) NA_real_))
}
delta_summary <- bind_rows(
  metric_delta_stats(wide$d_Levenshtein, "Levenshtein"),
  metric_delta_stats(wide$d_BioMedBERT,  "BioMedBERT"),
  metric_delta_stats(wide$d_composite,   "Composite"))
cat("\n---- fine-tuned minus commercial, per pair ----\n"); print(as.data.frame(delta_summary))

mcnemar_flag <- function(a, b, label) {
  tb <- table(commercial = factor(a, c(FALSE, TRUE)), finetuned = factor(b, c(FALSE, TRUE)))
  tibble(flag = label,
         commercial_pct = 100 * mean(a), finetuned_pct = 100 * mean(b),
         gained_by_ft = tb["FALSE", "TRUE"], lost_by_ft = tb["TRUE", "FALSE"],
         mcnemar_p = tryCatch(mcnemar.test(tb)$p.value, error = function(e) NA_real_))
}
match_summary <- bind_rows(
  mcnemar_flag(wide$exact_nop_comm,  wide$exact_nop_ft,  "Exact match"),
  mcnemar_flag(wide$near_match_comm, wide$near_match_ft, "Exact or one-word-out"))
cat("\n---- match flags (McNemar, paired) ----\n"); print(as.data.frame(match_summary))

tier_tab <- table(commercial = wide$tier_class_comm, finetuned = wide$tier_class_ft)
cat("\n---- tier transition matrix (rows commercial, cols fine-tuned) ----\n"); print(tier_tab)
n_up <- sum(wide$d_tier > 0, na.rm = TRUE); n_dn <- sum(wide$d_tier < 0, na.rm = TRUE)
sign_p <- tryCatch(binom.test(n_up, n_up + n_dn, 0.5)$p.value, error = function(e) NA_real_)
cat(sprintf("\nFine-tuned better in %d pairs, commercial better in %d, same tier in %d (sign test p = %.3g)\n",
            n_up, n_dn, sum(wide$d_tier == 0, na.rm = TRUE), sign_p))

write_csv(bind_rows(
  delta_summary %>% mutate(block = "metric_delta") %>% rename(item = metric),
  match_summary %>% mutate(block = "match_flag")  %>% rename(item = flag),
  as_tibble(as.data.frame(tier_tab)) %>%
    transmute(block = "tier_transition", item = paste(commercial, "->", finetuned), n = Freq),
  tibble(block = "tier_sign_test", item = "fine-tuned better / commercial better",
         n_ft_better = n_up, n_comm_better = n_dn, wilcoxon_p = sign_p)
) %>% mutate(THRESHOLD_VERSION = THRESHOLD_VERSION), "./comparison_summary.csv")

wide %>%
  arrange(desc(d_tier), desc(d_Levenshtein)) %>%
  select(pmid, gene_ID, genus_group, species_plot,
         Official_Description = Official_Description_comm,
         RPD_commercial = RPD_comm, RPD_finetuned = RPD_ft,
         tier_class_comm, tier_class_ft, tier_change,
         Levenshtein_comm, Levenshtein_ft, d_Levenshtein,
         BioMedBERT_comm, BioMedBERT_ft, d_BioMedBERT) %>%
  write_csv("./paired_pair_level_comparison.csv")

# --------------------------------------------------------------------------- #
#  2. OVERALL FIGURES                                                          #
# --------------------------------------------------------------------------- #
stacked <- function(df, fillvar, cols, ylab, title, subtitle = NULL, guide = "legend") {
  f <- rlang::sym(fillvar)
  t <- df %>% count(arm, !!f) %>% group_by(arm) %>%
    mutate(pct = n / sum(n), n_arm = sum(n)) %>% ungroup()
  ggplot(t, aes(arm, pct, fill = !!f)) +
    geom_col(width = 0.65) +
    geom_text(aes(label = ifelse(pct > 0.04, sprintf("%.0f%%", pct * 100), "")),
              position = position_stack(vjust = 0.5), size = LBL, fontface = "bold") +
    geom_text(data = distinct(t, arm, n_arm), aes(arm, 1.02, label = sprintf("n=%s", comma(n_arm))),
              inherit.aes = FALSE, vjust = 0, size = LBL, fontface = "bold") +
    scale_fill_manual(values = cols, name = NULL, guide = guide, drop = FALSE) +
    scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.10))) +
    labs(x = NULL, y = ylab, title = title, subtitle = subtitle) +
    theme_minimal(base_size = BASE) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"),
          axis.text.x = element_text(angle = 12, hjust = 1))
}
ggsave(file.path(PLOT_DIR, "MATCH_commercial_vs_finetuned.png"),
       stacked(paired, "match_category", match_cols, "Match rate", "Match rate"),
       width = 11, height = 9, dpi = 300)
ggsave(file.path(PLOT_DIR, "TIER_commercial_vs_finetuned.png"),
       stacked(paired, "tier_class", tier_class_cols, "Proportion of PDs",
               "Quality class", "Beta 4-tier, PROVISIONAL thresholds", TIER_GUIDE),
       width = 11, height = 9, dpi = 300)

metric_levels <- c("Levenshtein", "BioMedBERT", "Composite")
metric_long <- paired %>%
  transmute(arm, Levenshtein, BioMedBERT, Composite = composite_score) %>%
  pivot_longer(-arm, names_to = "metric", values_to = "score") %>%
  mutate(metric = factor(metric, levels = metric_levels))
gate_df <- tibble(metric = factor(c("Levenshtein", "BioMedBERT"), levels = metric_levels),
                  gate = c(lev_good_thr, bb_exc_thr))
med_lab <- metric_long %>% group_by(arm, metric) %>%
  summarise(med = median(score, na.rm = TRUE), .groups = "drop")
p_metrics <- ggplot(metric_long, aes(arm, score, fill = arm)) +
  geom_violin(alpha = 0.25, colour = NA) +
  geom_boxplot(width = 0.35, alpha = 0.85, outlier.alpha = 0.08) +
  geom_hline(data = gate_df, aes(yintercept = gate), linetype = "dashed", colour = "grey30") +
  geom_text(data = med_lab, aes(arm, 1.06, label = sprintf("%.2f", med)),
            inherit.aes = FALSE, size = LBL, fontface = "bold") +
  facet_wrap(~ metric, nrow = 1) +
  scale_fill_manual(values = arm_cols, guide = "none") +
  coord_cartesian(ylim = c(0, 1.12)) +
  labs(x = NULL, y = "Similarity score", title = "Levenshtein, BioMedBERT and composite",
       subtitle = "Dashed lines = decision gates; on-plot numbers = median") +
  theme_minimal(base_size = BASE) +
  theme(strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"),
        axis.text.x = element_text(angle = 12, hjust = 1))
ggsave(file.path(PLOT_DIR, "METRICS_commercial_vs_finetuned.png"), p_metrics, width = 16, height = 9, dpi = 300)

delta_long <- wide %>%
  transmute(Levenshtein = d_Levenshtein, BioMedBERT = d_BioMedBERT, Composite = d_composite) %>%
  pivot_longer(everything(), names_to = "metric", values_to = "delta") %>%
  filter(!is.na(delta)) %>% mutate(metric = factor(metric, levels = metric_levels))
delta_lab <- delta_summary %>%
  mutate(metric = factor(metric, levels = metric_levels),
         label = sprintf("fine-tuned better in\n%s of %s (%.0f%%)\nmedian %+.3f",
                         comma(n_ft_better), comma(n), pct_ft_better, median_delta))
p_delta <- ggplot(delta_long, aes(delta)) +
  geom_histogram(bins = 60, fill = arm_cols[[FT_LAB]], alpha = 0.85) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey20", linewidth = 1) +
  geom_text(data = delta_lab, aes(x = -Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = -0.05, vjust = 1.2, size = LBL, fontface = "bold") +
  facet_wrap(~ metric, nrow = 1, scales = "free_y") +
  labs(x = "fine-tuned minus commercial (per pair)", y = "Gene-paper pairs",
       title = "Per-pair difference between the two systems",
       subtitle = "Right of the dashed line = the fine-tuned model scored higher") +
  theme_minimal(base_size = BASE) +
  theme(strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))
ggsave(file.path(PLOT_DIR, "DELTA_distributions.png"), p_delta, width = 16, height = 7.5, dpi = 300)

trans_df <- as.data.frame(tier_tab) %>%
  mutate(commercial = factor(commercial, levels = class_levels),
         finetuned  = factor(finetuned,  levels = class_levels),
         pct = 100 * Freq / sum(Freq))
p_trans <- ggplot(trans_df, aes(finetuned, fct_rev(commercial), fill = pct)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%s\n%.1f%%", comma(Freq), pct)), size = LBL, fontface = "bold") +
  scale_fill_gradient(low = "white", high = "#E69F00", guide = "none") +
  labs(x = "Fine-tuned class", y = "Commercial class",
       title = "Tier transitions between the two systems",
       subtitle = "Above the diagonal = the fine-tuned model rated higher") +
  theme_minimal(base_size = BASE) +
  theme(plot.title = element_text(face = "bold"), panel.grid = element_blank(),
        axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(file.path(PLOT_DIR, "TIER_transition_heatmap.png"), p_trans, width = 13, height = 10, dpi = 300)

# --------------------------------------------------------------------------- #
#  3. BY GENUS / BY SPECIES                                                    #
# --------------------------------------------------------------------------- #
summarise_arm <- function(df, ...) df %>% group_by(arm, ...) %>% summarise(
  n = n(),
  exact_pct = 100 * mean(match_category == "Exact match"),
  near_pct  = 100 * mean(near_match),
  median_levenshtein = median(Levenshtein, na.rm = TRUE),
  median_biomedbert  = median(BioMedBERT,  na.rm = TRUE),
  pct_gold   = 100 * mean(tier_class == "Gold (excellent)"),
  pct_silver = 100 * mean(tier_class == "Silver (good)"),
  pct_bronze = 100 * mean(tier_class == "Bronze (acceptable or worse)"),
  pct_failed = 100 * mean(tier_class == "Failed (unusable)"),
  pct_good_or_better = 100 * mean(tier_class %in% c("Gold (excellent)", "Silver (good)")),
  .groups = "drop") %>% mutate(THRESHOLD_VERSION = THRESHOLD_VERSION)
write_csv(summarise_arm(paired_sp, genus_group) %>% arrange(genus_group, arm), "./by_genus_summary.csv")
write_csv(summarise_arm(paired_sp, genus_group, species_plot) %>% arrange(genus_group, species_plot, arm),
          "./by_species_summary.csv")

group_figs <- function(df, gcol, tag) {
  ord <- df %>% count(.data[[gcol]]) %>% arrange(n) %>% pull(gcol)
  d <- df %>% mutate(g = factor(.data[[gcol]], levels = ord))
  h <- 5 + 0.55 * nlevels(d$g)

  tl <- d %>% count(arm, g, tier_class) %>% group_by(arm, g) %>%
    mutate(pct = n / sum(n), n_g = sum(n)) %>% ungroup()
  p_t <- ggplot(tl, aes(pct, g, fill = tier_class)) +
    geom_col(width = 0.75) +
    geom_text(aes(label = ifelse(pct > 0.08, sprintf("%.0f%%", pct * 100), "")),
              position = position_stack(vjust = 0.5), size = LBL, fontface = "bold") +
    geom_text(data = distinct(tl, arm, g, n_g), aes(1.02, g, label = sprintf("n=%s", comma(n_g))),
              inherit.aes = FALSE, hjust = 0, size = LBL) +
    facet_wrap(~ arm) +
    scale_fill_manual(values = tier_class_cols, name = NULL, guide = TIER_GUIDE, drop = FALSE) +
    scale_x_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.28))) +
    labs(x = "Proportion of PDs", y = NULL, title = sprintf("Quality class by %s", tag)) +
    theme_minimal(base_size = BASE) +
    theme(legend.position = "bottom", strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"), axis.text.y = element_text(face = "italic"))
  ggsave(file.path(PLOT_DIR, sprintf("TIER_by_%s.png", tag)), p_t, width = 17, height = h, dpi = 300)

  ml <- d %>% count(arm, g, match_category) %>% group_by(arm, g) %>%
    mutate(pct = n / sum(n)) %>% ungroup()
  p_m <- ggplot(ml, aes(pct, g, fill = match_category)) +
    geom_col(width = 0.75) + facet_wrap(~ arm) +
    scale_fill_manual(values = match_cols, name = NULL) +
    scale_x_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Match rate", y = NULL, title = sprintf("Match rate by %s", tag)) +
    theme_minimal(base_size = BASE) +
    theme(legend.position = "bottom", strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"), axis.text.y = element_text(face = "italic"))
  ggsave(file.path(PLOT_DIR, sprintf("MATCH_by_%s.png", tag)), p_m, width = 17, height = h, dpi = 300)

  p_l <- ggplot(d, aes(Levenshtein, g, fill = arm)) +
    geom_boxplot(alpha = 0.85, outlier.alpha = 0.08, position = position_dodge(width = 0.75)) +
    geom_vline(xintercept = lev_good_thr, linetype = "dashed", colour = "grey30") +
    scale_fill_manual(values = arm_cols, name = NULL) +
    labs(x = "Levenshtein similarity", y = NULL, title = sprintf("Levenshtein by %s", tag),
         subtitle = "Dashed line = good-or-better gate") +
    theme_minimal(base_size = BASE) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"),
          axis.text.y = element_text(face = "italic"))
  ggsave(file.path(PLOT_DIR, sprintf("LEVENSHTEIN_by_%s.png", tag)), p_l, width = 13, height = h, dpi = 300)
}
group_figs(paired_sp, "genus_group",  "genus")
group_figs(paired_sp, "species_plot", "species")

# --------------------------------------------------------------------------- #
#  4. TIER BY PAPER GENE-COUNT BUCKET                                          #
# --------------------------------------------------------------------------- #
paper_load <- paper_gene_load(metadata)
bucketed <- paired %>%
  left_join(paper_load, by = "pmid") %>%
  mutate(gene_bucket = bucket_genes(paper_n_genes)) %>%
  filter(!is.na(gene_bucket))

bucket_tier <- bucketed %>% count(arm, gene_bucket, tier_class) %>%
  group_by(arm, gene_bucket) %>% mutate(pct = n / sum(n), n_b = sum(n)) %>% ungroup()

p_bucket <- ggplot(bucket_tier, aes(gene_bucket, pct, fill = tier_class)) +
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
       title = "Quality class by paper gene-count bucket, commercial versus fine-tuned",
       subtitle = sprintf("Paired cohort: the same %s gene-paper pairs", comma(nrow(paired_keys)))) +
  theme_minimal(base_size = BASE) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold"), axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(PLOT_DIR, "TIER_by_gene_bucket_commercial_vs_finetuned.png"),
       p_bucket, width = 22, height = 9, dpi = 300)

bucketed %>% group_by(arm, gene_bucket) %>%
  summarise(n = n(),
            pct_gold = 100 * mean(tier_class == "Gold (excellent)"),
            pct_good_or_better = 100 * mean(tier_class %in% c("Gold (excellent)", "Silver (good)")),
            .groups = "drop") %>%
  mutate(THRESHOLD_VERSION = THRESHOLD_VERSION) %>%
  write_csv("./tier_by_gene_bucket_summary.csv")

cat("\nDone. Tables in ./ and figures in", PLOT_DIR, "\n")
cat("NOTE: PROVISIONAL thresholds, and the fine-tuned model was trained on curator PDs.\n")
cat("      Run tag_analysis.R before interpreting any tier advantage.\n")
