# =============================================================================
# TAG ANALYSIS: why did PDs change tier between noSUPP and withSUPP?
# -----------------------------------------------------------------------------
# Every PD that changed tier was read and tagged INDIVIDUALLY by an LLM (Claude Opus
# 5) against a fixed rubric - not by a script or rule, and not by a human annotator
# (manual_tags.csv, one row
# per unique curated/noSUPP/withSUPP text triple). This script does NO classifying:
# it joins those manual tags onto the changed pairs, writes the reviewable
# deliverable, and produces the summary tables and figures.
#
# The question it answers: is the churn between the two arms a real quality
# change, or mostly a phrasing convention? The scorer strips gene symbols before
# scoring, which deletes the token the two PDs usually share, so the metrics alone
# cannot tell these apart.
#
# Tags are direction-neutral; tier_change carries the direction.
# =============================================================================
library(tidyverse)
library(scales)

PAIRS_FILE  <- "./paired_pair_level_comparison.csv"
TAGS_FILE   <- "./manual_tags.csv"
NOSUPP_APD  <- "./PD_rows_all_models_full_noSUPP_scored.csv"
WITHSUPP_APD<- "./PD_rows_all_models_full_withSUPP_scored.csv"
NOSUPP_RPD  <- "./PD_rows_all_models_full_noSUPP_for_plots.csv"
WITHSUPP_RPD<- "./PD_rows_all_models_full_withSUPP_for_plots.csv"
THRESH_FILE <- "../../00_Scoring_method_comparison/decision_tree_thresholds_exact_excluded.csv"
PLOT_DIR    <- "./plots/"
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

BASE <- 22   # base font size (>= 20)
LBL  <- 6    # on-plot label size (>= 6)
EXACT_EPS <- 1e-9

tag_levels <- c("symbol_abbreviation_identical", "nomenclature_style_swap",
                "information_gain", "information_loss", "hedge_only",
                "different_entity", "pipeline_failure_meta_text", "other")
tag_cols <- c("symbol_abbreviation_identical" = "#9ECAE1",
              "nomenclature_style_swap"       = "#4292C6",
              "information_gain"              = "#238B45",
              "information_loss"              = "#E6550D",
              "hedge_only"                    = "#BDBDBD",
              "different_entity"              = "#A50F15",
              "pipeline_failure_meta_text"    = "#54278F",
              "other"                         = "#737373")
# tags that carry NO change in biological information
COSMETIC <- c("symbol_abbreviation_identical", "nomenclature_style_swap", "hedge_only")

dt_thr <- read_csv(THRESH_FILE, show_col_types = FALSE)
lev_good_thr <- dt_thr$threshold[dt_thr$rule == "levenshtein_good_or_better"]
bb_exc_thr   <- dt_thr$threshold[dt_thr$rule == "biomedbert_excellent"]
tier_rank <- function(bb, lev) case_when(
  is.na(bb) | is.na(lev) ~ NA_integer_,
  lev >= 1 - EXACT_EPS   ~ 3L,
  lev <  lev_good_thr    ~ 1L,
  bb  >= bb_exc_thr      ~ 3L,
  TRUE                   ~ 2L)

# --------------------------------------------------------------------------- #
#  1. JOIN THE MANUAL TAGS ONTO THE CHANGED PAIRS                              #
# --------------------------------------------------------------------------- #
pairs <- read_csv(PAIRS_FILE, show_col_types = FALSE) %>%
  mutate(pmid = as.character(pmid),
         across(c(Official_Description, RPD_noSUPP, RPD_withSUPP), ~ str_trim(.x)))
tags  <- read_csv(TAGS_FILE, show_col_types = FALSE) %>%
  mutate(across(c(Official_Description, RPD_noSUPP, RPD_withSUPP), ~ str_trim(.x)))

changed <- pairs %>%
  filter(tier_change %in% c("improved", "degraded")) %>%
  left_join(tags, by = c("Official_Description", "RPD_noSUPP", "RPD_withSUPP"))

# The changed-pair count is data-derived and moved from 762 to 694 when the
# BioMedBERT reference-cleaning artefact was corrected: a stranded comma left by
# gene-symbol and "putative" removal had depressed the cosine on ~20% of curated
# references, so some pairs that looked tier-changed no longer are. 688 of the
# 694 carry a v1 manual tag; 6 newly entered the set and have none. Table S5,
# Table S6 and Supplementary Figure 4C are built from the v2 classification,
# which covers all 694, so the v1 tags below are kept for provenance only.
stopifnot(nrow(changed) == 694)
n_untagged <- sum(is.na(changed$Tag))
cat(sprintf("Changed pairs: %d (%d degraded, %d improved); v1-tagged %d, untagged %d\n",
            nrow(changed), sum(changed$tier_change == "degraded"),
            sum(changed$tier_change == "improved"), nrow(changed) - n_untagged, n_untagged))

changed <- changed %>%
  mutate(transition = paste(str_extract(tier_class_noSUPP, "^\\w+"), "->",
                            str_extract(tier_class_withSUPP, "^\\w+")),
         Tag = factor(Tag, levels = tag_levels),
         tier_change = factor(tier_change, levels = c("degraded", "improved")),
         verified_tag = NA_character_, verify_note = NA_character_)

changed %>%
  arrange(tier_change, d_Levenshtein) %>%
  select(pmid, gene_ID, genus_group, species_plot,
         Official_Description, RPD_noSUPP, RPD_withSUPP,
         tier_class_noSUPP, tier_class_withSUPP, transition, tier_change,
         Levenshtein_noSUPP, Levenshtein_withSUPP, d_Levenshtein,
         BioMedBERT_noSUPP, BioMedBERT_withSUPP, d_BioMedBERT,
         Tag, Notes, verified_tag, verify_note) %>%
  write_csv("./changed_PDs_tagged.csv")

# --------------------------------------------------------------------------- #
#  2. SUMMARIES                                                                #
# --------------------------------------------------------------------------- #
by_dir <- changed %>% count(tier_change, Tag) %>% group_by(tier_change) %>%
  mutate(pct = 100 * n / sum(n)) %>% ungroup()
cat("\n---- tag composition by direction ----\n"); print(by_dir, n = 40)

cosmetic_share <- changed %>% group_by(tier_change) %>%
  summarise(n = n(), pct_cosmetic = 100 * mean(Tag %in% COSMETIC),
            pct_information = 100 * mean(Tag %in% c("information_gain", "information_loss")),
            .groups = "drop")
cat("\n---- share of changes carrying no information change ----\n"); print(cosmetic_share)

bind_rows(
  by_dir %>% mutate(level = "direction", group = as.character(tier_change)) %>% select(level, group, Tag, n, pct),
  changed %>% count(transition, Tag) %>% group_by(transition) %>% mutate(pct = 100 * n / sum(n)) %>%
    ungroup() %>% mutate(level = "transition", group = transition) %>% select(level, group, Tag, n, pct),
  changed %>% count(genus_group, Tag) %>% group_by(genus_group) %>% mutate(pct = 100 * n / sum(n)) %>%
    ungroup() %>% mutate(level = "genus", group = genus_group) %>% select(level, group, Tag, n, pct)
) %>% write_csv("./tag_summary.csv")

# --------------------------------------------------------------------------- #
#  3. FIGURES                                                                  #
# --------------------------------------------------------------------------- #
stack_tags <- function(df, xvar, title, subtitle = NULL) {
  d <- df %>% count(.data[[xvar]], Tag) %>% group_by(.data[[xvar]]) %>%
    mutate(pct = n / sum(n), n_grp = sum(n)) %>% ungroup()
  ggplot(d, aes(.data[[xvar]], pct, fill = Tag)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = ifelse(pct > 0.05, sprintf("%.0f%%", pct * 100), "")),
              position = position_stack(vjust = 0.5), size = LBL, fontface = "bold") +
    geom_text(data = distinct(d, .data[[xvar]], n_grp),
              aes(.data[[xvar]], 1.02, label = sprintf("n=%s", comma(n_grp))),
              inherit.aes = FALSE, vjust = 0, size = LBL, fontface = "bold") +
    scale_fill_manual(values = tag_cols, name = NULL, drop = FALSE) +
    scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.10))) +
    labs(x = NULL, y = "Share of changed PDs", title = title, subtitle = subtitle) +
    theme_minimal(base_size = BASE) +
    theme(legend.position = "right", plot.title = element_text(face = "bold"),
          axis.text.x = element_text(angle = 15, hjust = 1))
}

ggsave(file.path(PLOT_DIR, "TAG_composition_by_direction.png"),
       stack_tags(changed, "tier_change", "Why did the PD change tier?",
                  "Manual tag per changed PD; blue tags carry no change in biological information"),
       width = 14, height = 9, dpi = 300)

trans_order <- c("Gold -> Bronze", "Gold -> Silver", "Silver -> Bronze",
                 "Bronze -> Silver", "Silver -> Gold", "Bronze -> Gold")
ggsave(file.path(PLOT_DIR, "TAG_composition_by_transition.png"),
       stack_tags(changed %>% mutate(transition = factor(transition, levels = trans_order)),
                  "transition", "Tag composition per tier transition"),
       width = 18, height = 9, dpi = 300)

ggsave(file.path(PLOT_DIR, "TAG_by_genus.png"),
       stack_tags(changed, "genus_group", "Tag composition per genus"),
       width = 16, height = 9, dpi = 300)

# Delta by tag: how much metric movement do information-neutral tags produce?
delta_long <- changed %>%
  select(Tag, tier_change, Levenshtein = d_Levenshtein, BioMedBERT = d_BioMedBERT) %>%
  pivot_longer(c(Levenshtein, BioMedBERT), names_to = "metric", values_to = "delta") %>%
  filter(!is.na(delta))
p_delta <- ggplot(delta_long, aes(delta, fct_rev(Tag), fill = Tag)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
  geom_boxplot(alpha = 0.85, outlier.alpha = 0.25) +
  facet_wrap(~ metric, scales = "free_x") +
  scale_fill_manual(values = tag_cols, guide = "none", drop = FALSE) +
  labs(x = "withSUPP minus noSUPP (per pair)", y = NULL,
       title = "Metric movement produced by each kind of change",
       subtitle = "Large swings on the information-neutral tags are a property of the metric, not the pipeline") +
  theme_minimal(base_size = BASE) +
  theme(plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"))
ggsave(file.path(PLOT_DIR, "DELTA_by_tag.png"), p_delta, width = 17, height = 9, dpi = 300)

# --------------------------------------------------------------------------- #
#  4. CANDIDATE-SET RECOVERY, WITH THE STABLE PAIRS AS CONTROL                 #
# --------------------------------------------------------------------------- #
best_apd <- function(path, arm) read_csv(path, show_col_types = FALSE) %>%
  transmute(pmid = as.character(pmid), gene_ID = as.character(gene_ID), arm = arm,
            r = tier_rank(SemSim_APD_embed1_cosine, SemSim_APD_levenshtein),
            exact = SemSim_APD_levenshtein >= 1 - EXACT_EPS) %>%
  filter(!is.na(r)) %>% group_by(pmid, gene_ID, arm) %>%
  summarise(apd_gold = any(r == 3), apd_exact = any(exact, na.rm = TRUE), .groups = "drop")

apd <- bind_rows(best_apd(NOSUPP_APD, "noSUPP"), best_apd(WITHSUPP_APD, "withSUPP"))

recovery <- pairs %>%
  mutate(transition = if_else(tier_change == "unchanged", "unchanged (control)",
                              paste(str_extract(tier_class_noSUPP, "^\\w+"), "->",
                                    str_extract(tier_class_withSUPP, "^\\w+")))) %>%
  select(pmid, gene_ID, transition, tier_change) %>%
  left_join(apd %>% filter(arm == "withSUPP"), by = c("pmid", "gene_ID")) %>%
  filter(!is.na(apd_gold)) %>%
  group_by(transition) %>%
  summarise(n = n(), pct_apd_gold = 100 * mean(apd_gold), pct_apd_exact = 100 * mean(apd_exact),
            .groups = "drop") %>% arrange(desc(pct_apd_gold))
cat("\n---- withSUPP candidate-set recovery by transition (control = unchanged) ----\n")
print(recovery)
write_csv(recovery, "./candidate_recovery_by_transition.csv")

p_rec <- recovery %>%
  mutate(transition = fct_reorder(transition, pct_apd_gold)) %>%
  ggplot(aes(pct_apd_gold, transition)) +
  geom_col(fill = "#D4AF37", width = 0.7) +
  geom_text(aes(label = sprintf("%.0f%% (n=%s)", pct_apd_gold, comma(n))),
            hjust = -0.05, size = LBL, fontface = "bold") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.28)), limits = c(0, 100)) +
  labs(x = "Pairs whose withSUPP candidate set contains a Gold-tier PD (%)", y = NULL,
       title = "Is the canonical PD still among the candidates?",
       subtitle = "The unchanged pairs are the control baseline") +
  theme_minimal(base_size = BASE) +
  theme(plot.title = element_text(face = "bold"))
ggsave(file.path(PLOT_DIR, "CANDIDATE_recovery_by_transition.png"), p_rec, width = 15, height = 8, dpi = 300)

# --------------------------------------------------------------------------- #
#  5. SYMBOL-STRIPPING SENSITIVITY (diagnostic; deployed scoring unchanged)     #
# --------------------------------------------------------------------------- #
if (!requireNamespace("stringdist", quietly = TRUE)) {
  message("stringdist not installed - skipping the symbol-sensitivity figure.")
} else {
  raw_of <- function(path, arm) read_csv(path, show_col_types = FALSE) %>%
    transmute(pmid = as.character(pmid), gene_ID = as.character(gene_ID), arm = arm,
              Raw_RPD, Raw_Official_Description)
  raws <- bind_rows(raw_of(NOSUPP_RPD, "noSUPP"), raw_of(WITHSUPP_RPD, "withSUPP")) %>%
    mutate(lev_symbols_kept = stringdist::stringsim(Raw_RPD, Raw_Official_Description, method = "lv")) %>%
    select(pmid, gene_ID, arm, lev_symbols_kept) %>%
    pivot_wider(names_from = arm, values_from = lev_symbols_kept, names_prefix = "keep_")

  sens <- changed %>%
    left_join(raws, by = c("pmid", "gene_ID")) %>%
    filter(!is.na(keep_noSUPP), !is.na(keep_withSUPP)) %>%
    transmute(Tag, tier_change,
              `symbols stripped (deployed)` = d_Levenshtein,
              `symbols retained` = keep_withSUPP - keep_noSUPP) %>%
    pivot_longer(-c(Tag, tier_change), names_to = "scoring", values_to = "delta")

  p_sens <- ggplot(sens, aes(delta, fct_rev(Tag), fill = scoring)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
    geom_boxplot(alpha = 0.85, outlier.alpha = 0.2) +
    scale_fill_manual(values = c("symbols stripped (deployed)" = "#B08D57",
                                 "symbols retained" = "#4292C6"), name = NULL) +
    labs(x = "Levenshtein change (withSUPP minus noSUPP)", y = NULL,
         title = "How much of the movement is the gene-symbol stripping convention?",
         subtitle = "Diagnostic only; the deployed scoring is unchanged") +
    theme_minimal(base_size = BASE) +
    theme(plot.title = element_text(face = "bold"), legend.position = "top")
  ggsave(file.path(PLOT_DIR, "SYMBOL_sensitivity.png"), p_sens, width = 16, height = 9, dpi = 300)
}

cat("\nDone. changed_PDs_tagged.csv, tag_summary.csv and figures in", PLOT_DIR, "\n")
