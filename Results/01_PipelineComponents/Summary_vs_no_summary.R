#!/usr/bin/env Rscript
# Pipeline Variation Comparison - Visualisation
# Explores which pipeline configuration produces best product descriptions

library(tidyverse)
library(ggplot2)
library(patchwork)
library(scales)

# --------------------------------------------------------------------------- #
#                             LOAD DATA                                       #
# --------------------------------------------------------------------------- #

input_file <- "PDs_all_variations_scored_nosummarysubset.csv"
output_dir <- "./new_plots_nosummary"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

df <- read_csv(input_file, show_col_types = FALSE)

# Clean PD_type by extracting just the actual PD type (remove variation prefix)
df <- df %>%
  mutate(
    pd_type_clean = str_extract(PD_type, "(raw_PD|RPD|APD|selected_PD)$")
  ) %>% 
  filter(variation %in% c("no_summary_step", "Option_3_verify_pds"))

# Parse variation and PD_type from scoring_field 
if(!"variation" %in% names(df)) {
  df <- df %>%
    mutate(
      variation = str_extract(scoring_field, "^[^_]+(?:_[^_]+)*(?=_(?:raw_PD|RPD|APD|selected_PD))"),
      PD_type_clean = str_extract(scoring_field, "(?:raw_PD|RPD|APD|selected_PD)$")
    )
}

# Clean up variation names for better display
df <- df %>%
  mutate(
    variation_clean = case_when(
      variation == "Option_1_baseline" ~ "1. Baseline\n(summary → PDs)",
      variation == "Option_2_verify_summary" ~ "2. Verify Summary\n(summary → verify → PDs)",
      variation == "Option_3_verify_pds" ~ "3. Verify PDs\n(summary → PDs → verify)",
      variation == "Option_4_select_pd" ~ "4. Select PD\n(summary → PDs → select)",
      variation == "Option_2+3_combined" ~ "5. Combined 2+3\n(verify summary + verify PDs)",
      variation == "Option_2+4_combined" ~ "6. Combined 2+4\n(verify summary + select)",
      variation == "no_summary_step" ~ "0. No Summary\n(direct from paper)",
      TRUE ~ variation
    ),
    variation_clean = factor(variation_clean, levels = c(
      "0. No Summary\n(direct from paper)",
      "1. Baseline\n(summary → PDs)",
      "2. Verify Summary\n(summary → verify → PDs)",
      "3. Verify PDs\n(summary → PDs → verify)",
      "4. Select PD\n(summary → PDs → select)",
      "5. Combined 2+3\n(verify summary + verify PDs)",
      "6. Combined 2+4\n(verify summary + select)"
    ))
  )


# Map each variation to its final/recommended PD type for fair comparison
# (variations produce different output types; we compare only the "final" one)
final_output_mapping <- tribble(
  ~variation,                    ~final_pd_type,
  "no_summary_step",             "RPD",
  "Option_1_baseline",           "raw_PD",
  "Option_2_verify_summary",     "raw_PD",
  "Option_3_verify_pds",         "RPD",
  "Option_4_select_pd",          "selected_PD",
  "Option_2+3_combined",         "RPD",
  "Option_2+4_combined",         "selected_PD"
)

# Filter to final outputs only
df <- df %>%
  left_join(final_output_mapping, by = "variation") 
df <- df %>%
  filter(final_pd_type == pd_type_clean)


# Restrict to gene_ID × pmid pairs completed across ALL pipeline variations
n_variations <- n_distinct(df$variation_clean)

complete_pairs <- df %>%
  distinct(gene_ID, pmid, variation_clean) %>%
  count(gene_ID, pmid, name = "n_variations_done") %>%
  filter(n_variations_done == n_variations) %>%
  select(gene_ID, pmid)

n_pairs_total    <- df %>% distinct(gene_ID, pmid) %>% nrow()
n_pairs_complete <- nrow(complete_pairs)

message(sprintf(
  "Retaining %d of %d gene-PMID pairs completed across all %d pipeline variations (%d dropped).",
  n_pairs_complete, n_pairs_total, n_variations, n_pairs_total - n_pairs_complete
))

df <- df %>% semi_join(complete_pairs, by = c("gene_ID", "pmid"))

# Key metrics to focus on
key_metrics <- c("SemSim_embed1_cosine", "SemSim_jaccard", "SemSim_levenshtein")


# --------------------------------------------------------------------------- #
#                        1. OVERALL COMPARISON                                #
# --------------------------------------------------------------------------- #

# Reshape to long format for plotting
df_long <- df %>%
  select(variation_clean, PD_type, all_of(key_metrics)) %>%
  pivot_longer(cols = all_of(key_metrics), 
               names_to = "metric", 
               values_to = "score") %>%
  mutate(
    metric_clean = case_when(
      metric == "SemSim_embed1_cosine" ~ "BioMedBERT Cosine (Semantic Similarity)",
      metric == "SemSim_jaccard" ~ "Jaccard (Token Overlap)",
      metric == "SemSim_levenshtein" ~ "Levenshtein (Edit Distance)",
      TRUE ~ metric
    )
  )

# Plot 1: Overall performance by variation
p1 <- ggplot(df_long, aes(x = variation_clean, y = score, fill = variation_clean)) +
  geom_boxplot(outlier.alpha = 0.3) +
  geom_jitter(width = 0.15, alpha = 0.2, size = 0.8, 
              show.legend = FALSE) +
  facet_wrap(~metric_clean, scales = "free_y", ncol = 1) +
  labs(
    title = "Pipeline Variation Performance Comparison",
    subtitle = "Higher scores = better match to curated descriptions",
    x = NULL,
    y = "Similarity Score"
  ) +
  theme_minimal(base_size = 16) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = 14),
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold", size = 14)
  ) +
  scale_fill_brewer(palette = "Set3")
p1
ggsave(file.path(output_dir, "01_overall_comparison.png"), p1, 
       width = 5, height = 12, dpi = 300)

# --------------------------------------------------------------------------- #
#                     2. EXACT MATCH RATES                                    #
# --------------------------------------------------------------------------- #
match_rates <- df %>%
  mutate(
    OneWord_only = if_else(OneWord_clean == 1 & Exact_clean == 0, 1, 0)
  ) %>%
  group_by(variation_clean) %>%
  summarise(
    exact_clean = mean(Exact_clean, na.rm = TRUE),
    oneword_only = mean(OneWord_only, na.rm = TRUE),
    n = n()
  ) %>%
  pivot_longer(
    cols = c(exact_clean, oneword_only),
    names_to = "match_type",
    values_to = "rate"
  ) %>%
  mutate(
    match_type = factor(
      if_else(match_type == "exact_clean",
              "Exact match",
              "One-word-out"),
      levels = c("One-word-out", "Exact match")  # exact on bottom of stack
    )
  )

# Totals for labels on top of each stacked bar
totals <- match_rates %>%
  group_by(variation_clean) %>%
  summarise(total = sum(rate), .groups = "drop")

p2 <- ggplot(match_rates, aes(x = variation_clean, y = rate, fill = match_type)) +
  geom_col() +
  geom_text(aes(label = sprintf("%.1f%%", rate * 100)),
            position = position_stack(vjust = 0.5),
            size = 4, colour = "grey9") +
  geom_text(data = totals,
            aes(x = variation_clean, y = total, label = sprintf("%.1f%%", total * 100)),
            vjust = -0.5, size = 4.5, fontface = "bold",
            inherit.aes = FALSE) +
  labs(
    title = "Match Rates by Pipeline Variation",
    subtitle = "Exact and one-word-out matches vs. curated gold-standard PDs",
    x = NULL,
    y = "Match rate",
    fill = NULL
  ) +
  theme_minimal(base_size = 16) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = 14),
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 14)
  ) +
  scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.08))) +
  scale_fill_manual(values = c("Exact match" = "#377EB8",
                               "One-word-out" = "#A6CEE3"))

p2
ggsave(file.path(output_dir, "02_match_rates_stacked.png"), p2,
       width = 5, height = 7, dpi = 300)




# --------------------------------------------------------------------------- #
#                     6. RANKING VARIATIONS                                   #
# --------------------------------------------------------------------------- #

# Calculate composite score (average of key metrics)
composite_scores <- df %>%
  rowwise() %>%
  mutate(
    composite_score = mean(c(SemSim_embed1_cosine, 
                             SemSim_jaccard, 
                             SemSim_levenshtein), 
                           na.rm = TRUE)
  ) %>%
  ungroup()

p3 <- ggplot(composite_scores,
                        aes(x = variation_clean, y = composite_score, fill = variation_clean)) +
  geom_boxplot(outlier.alpha = 0.3) +
  geom_jitter(width = 0.15, alpha = 0.2, size = 0.8,
              show.legend = FALSE) +
  labs(
    title = "Composite Semantic Similarity by Pipeline Variation",
    subtitle = "Mean of embedding cosine, Jaccard, and Levenshtein (higher = better)",
    x = NULL,
    y = "Composite score"
  ) +
  theme_minimal(base_size = 16) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = 16),
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 14)
  ) +
  scale_fill_brewer(palette = "Set3")

p3
ggsave(file.path(output_dir, "03_composite_score.png"), p3,
       width = 10, height = 6, dpi = 300)



library(patchwork)

# --- p2: match rates (stacked bar) — stripped for combining ---
p2_combined <- ggplot(match_rates, aes(x = variation_clean, y = rate, fill = match_type)) +
  geom_col() +
  geom_text(aes(label = sprintf("%.1f%%", rate * 100)),
            position = position_stack(vjust = 0.5),
            size = 3, colour = "grey9") +
  geom_text(data = totals,
            aes(x = variation_clean, y = total, label = sprintf("%.1f%%", total * 100)),
            vjust = -0.5, size = 3.2, fontface = "bold",
            inherit.aes = FALSE) +
  labs(x = NULL, y = "Match rate", fill = NULL) +
  theme_minimal(base_size = 16) +
  theme(
    axis.text.x  = element_blank(),   # hide x labels on top panel
    axis.ticks.x = element_blank(),
    legend.position = "top"
  ) +
  scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.08))) +
  scale_fill_manual(values = c("Exact match" = "#377EB8",
                               "One-word-out" = "#A6CEE3"))

# --- p3: composite score (boxplot + jitter) — stripped for combining ---
p3_combined <- ggplot(composite_scores,
                      aes(x = variation_clean, y = composite_score, fill = variation_clean)) +
  geom_boxplot(outlier.alpha = 0.3) +
  geom_jitter(width = 0.15, alpha = 0.2, size = 0.8, show.legend = FALSE) +
  labs(x = NULL, y = "Composite score") +
  theme_minimal(base_size = 16) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    legend.position = "none"
  ) +
  scale_fill_brewer(palette = "Set3")

# --- Stack with shared x-axis ---
combined_plot <- p2_combined / p3_combined +
  plot_layout(heights = c(1, 1.1), axes = "collect_x") +
  plot_annotation(tag_levels = "A")

## prefer individual metrics

p1_combined <- ggplot(df_long, aes(x = variation_clean, y = score, fill = variation_clean)) +
  geom_boxplot(outlier.alpha = 0.3) +
  geom_jitter(width = 0.15, alpha = 0.2, size = 0.8, show.legend = FALSE) +
  facet_wrap(~metric_clean, scales = "free_y", ncol = 1) +
  labs(x = NULL, y = "Similarity score") +
  theme_minimal(base_size = 16) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = 14),
    legend.position = "none",
    strip.text  = element_text(face = "bold", size = 14)
  ) +
  scale_fill_brewer(palette = "Set3")

# --- Stack with shared x-axis ---
combined_plot <- p2_combined / p1_combined +
  plot_layout(heights = c(1, 3), axes = "collect_x") +
  plot_annotation(tag_levels = "A")

combined_plot
ggsave(file.path(output_dir, "SupplementaryFigure_1.png"), combined_plot,
       width = 10, height = 12, dpi = 300)
