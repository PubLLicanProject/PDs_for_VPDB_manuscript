# =============================================================================
# TAG ANALYSIS: why does the tier differ between the commercial pipeline and the
# fine-tuned model?
# -----------------------------------------------------------------------------
# Every PD whose tier differs was read and tagged INDIVIDUALLY by an LLM (Claude
# Opus 5) against a fixed rubric - not by a script or rule, and not by a human
# annotator (manual_tags.csv, one
# row per unique curated/commercial/fine-tuned text triple). This script does NO
# classifying: it joins those manual tags, writes the reviewable deliverable, and
# produces the summary tables and figures.
#
# The question it answers: the fine-tuned model posts a higher Gold rate, but it
# was TRAINED on curator-written PDs. Is the advantage better extraction, or is
# it reproducing curator phrasing? The scorer strips gene symbols and rewards
# wording that matches the curator, so the metrics alone cannot tell these apart.
#
# Tags are direction-neutral; tier_change carries the direction.
# =============================================================================
source("../LARGE_SCALE_WITH_SUPP/beta_4tier_config.R")

PAIRS_FILE <- "./paired_pair_level_comparison.csv"
TAGS_FILE  <- "./manual_tags.csv"
PLOT_DIR   <- "./plots/"
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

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
# tags that carry NO gain in biological information
NO_GAIN <- c("symbol_abbreviation_identical", "nomenclature_style_swap", "hedge_only")

# --------------------------------------------------------------------------- #
#  1. JOIN THE MANUAL TAGS ONTO THE CHANGED PAIRS                              #
# --------------------------------------------------------------------------- #
pairs <- read_csv(PAIRS_FILE, show_col_types = FALSE) %>%
  mutate(pmid = as.character(pmid),
         across(c(Official_Description, RPD_commercial, RPD_finetuned), str_trim))
tags <- read_csv(TAGS_FILE, show_col_types = FALSE) %>%
  mutate(across(c(Official_Description, RPD_commercial, RPD_finetuned), str_trim))

changed <- pairs %>%
  filter(tier_change != "same tier") %>%
  left_join(tags, by = c("Official_Description", "RPD_commercial", "RPD_finetuned"))

# The changed set moved from 698 to 632 pairs when the BioMedBERT
# reference-cleaning artefact was corrected (a stranded comma left by
# gene-symbol and "putative" removal depressed the cosine on ~20% of curated
# references). 628 pairs carry a v1 manual tag; 4 newly entered the set and
# have none. Supplementary Figure 7B and Table S5 are built from the v2
# classification, which covers all 632, so the v1 tags are kept for
# provenance and comparison only.
n_untagged <- sum(is.na(changed$Tag))
stopifnot(nrow(changed) == 632)
cat(sprintf("Changed pairs tagged: %d (%d fine-tuned better, %d commercial better)\n",
            nrow(changed), sum(changed$tier_change == "fine-tuned better"),
            sum(changed$tier_change == "commercial better")))

changed <- changed %>%
  mutate(transition = paste(str_extract(tier_class_comm, "^\\w+"), "->",
                            str_extract(tier_class_ft, "^\\w+")),
         Tag = factor(Tag, levels = tag_levels),
         tier_change = factor(tier_change, levels = c("fine-tuned better", "commercial better")),
         verified_tag = NA_character_, verify_note = NA_character_)

changed %>%
  arrange(tier_change, desc(abs(d_Levenshtein))) %>%
  select(pmid, gene_ID, genus_group, species_plot,
         Official_Description, RPD_commercial, RPD_finetuned,
         tier_class_comm, tier_class_ft, transition, tier_change,
         Levenshtein_comm, Levenshtein_ft, d_Levenshtein,
         BioMedBERT_comm, BioMedBERT_ft, d_BioMedBERT,
         Tag, Notes, verified_tag, verify_note) %>%
  write_csv("./changed_PDs_tagged.csv")

# --------------------------------------------------------------------------- #
#  2. SUMMARIES                                                                #
# --------------------------------------------------------------------------- #
by_dir <- changed %>% count(tier_change, Tag) %>% group_by(tier_change) %>%
  mutate(pct = 100 * n / sum(n)) %>% ungroup()
cat("\n---- tag composition by direction ----\n"); print(by_dir, n = 40)

headline <- changed %>% group_by(tier_change) %>%
  summarise(n = n(),
            pct_no_information_gain = 100 * mean(Tag %in% NO_GAIN),
            pct_information_gain    = 100 * mean(Tag == "information_gain"),
            pct_information_loss    = 100 * mean(Tag == "information_loss"),
            pct_wrong_identity      = 100 * mean(Tag == "different_entity"),
            .groups = "drop")
cat("\n---- the headline question ----\n"); print(as.data.frame(headline))
write_csv(headline, "./tag_headline.csv")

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
       stack_tags(changed, "tier_change", "Why does the tier differ?",
                  "Blue tags carry no gain in information; orange is information lost; dark red is a wrong identity"),
       width = 15, height = 9, dpi = 300)

trans_order <- c("Gold -> Bronze", "Gold -> Silver", "Silver -> Bronze", "Bronze -> Failed",
                 "Silver -> Failed", "Bronze -> Silver", "Silver -> Gold", "Bronze -> Gold",
                 "Failed -> Bronze", "Failed -> Silver", "Failed -> Gold")
ggsave(file.path(PLOT_DIR, "TAG_composition_by_transition.png"),
       stack_tags(changed %>% mutate(transition = factor(transition, levels = trans_order)),
                  "transition", "Tag composition per tier transition"),
       width = 20, height = 9, dpi = 300)

ggsave(file.path(PLOT_DIR, "TAG_by_genus.png"),
       stack_tags(changed, "genus_group", "Tag composition per genus"),
       width = 16, height = 9, dpi = 300)

delta_long <- changed %>%
  select(Tag, tier_change, Levenshtein = d_Levenshtein, BioMedBERT = d_BioMedBERT) %>%
  pivot_longer(c(Levenshtein, BioMedBERT), names_to = "metric", values_to = "delta") %>%
  filter(!is.na(delta))
p_delta <- ggplot(delta_long, aes(delta, fct_rev(Tag), fill = Tag)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
  geom_boxplot(alpha = 0.85, outlier.alpha = 0.25) +
  facet_wrap(~ metric, scales = "free_x") +
  scale_fill_manual(values = tag_cols, guide = "none", drop = FALSE) +
  labs(x = "fine-tuned minus commercial (per pair)", y = NULL,
       title = "Metric movement produced by each kind of difference",
       subtitle = "Large positive swings on information-neutral and information-loss tags indict the metric, not the pipeline") +
  theme_minimal(base_size = BASE) +
  theme(plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"))
ggsave(file.path(PLOT_DIR, "DELTA_by_tag.png"), p_delta, width = 17, height = 9, dpi = 300)

cat("\nDone. changed_PDs_tagged.csv, tag_summary.csv, tag_headline.csv and figures in", PLOT_DIR, "\n")
