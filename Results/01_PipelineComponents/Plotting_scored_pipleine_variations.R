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

input_file <- "PDs_all_variations_scored_new.csv"
output_dir <- "./plots_final_June2026"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

df <- read_csv(input_file, show_col_types = FALSE)

# Clean PD_type by extracting just the actual PD type (remove variation prefix)
df <- df %>%
  mutate(
    pd_type_clean = str_extract(PD_type, "(raw_PD|RPD|APD|selected_PD)$")
  )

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
  geom_boxplot(alpha = 0.85, outlier.alpha = 0.4, width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.25, size = 0.8, 
              show.legend = FALSE) +
  facet_wrap(~metric_clean, scales = "free_y", ncol = 1) +
  labs(
    title = "Pipeline Variation Performance Comparison",
    subtitle = "Higher scores = better match to curated descriptions",
    x = NULL,
    y = "Similarity Score"
  ) +
  theme_minimal(base_size = 26) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    legend.position = "none",
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold", size = 14)
  ) +
  scale_fill_brewer(palette = "Set3")
p1
ggsave(file.path(output_dir, "01_overall_comparison.png"), p1, 
       width = 10, height = 12, dpi = 300)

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
    subtitle = "Exact and one-word-out matches vs. the curated reference PDs",
    x = NULL,
    y = "Match rate",
    fill = NULL
  ) +
  theme_minimal(base_size = 26) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = 14),
    legend.position = "top",
    plot.title = element_text(face = "bold", size = 14)
  ) +
  scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.2))) +
  scale_fill_manual(values = c("Exact match" = "#377EB8",
                               "One-word-out" = "#A6CEE3"))

p2
ggsave(file.path(output_dir, "02_match_rates_stacked.png"), p2,
       width = 10, height = 7, dpi = 300)


library(RColorBrewer)
library(scales)
my_colors <- brewer.pal(n = 5, name = "Set3")
print(my_colors)

# 2. Display the colors in a plot window
show_col(my_colors)

# 3. View all available Brewer palettes
display.brewer.all()


# --------------------------------------------------------------------------- #
#                     6. RANKING VARIATIONS                                   #
# --------------------------------------------------------------------------- #

# Calculate composite score (average of key metrics)
composite_scores <- df %>%
  rowwise() %>%
  mutate(
    composite_score = mean(c(SemSim_embed1_cosine,
                             SemSim_levenshtein),
                           na.rm = TRUE)
  ) %>%
  ungroup()

p3 <- ggplot(composite_scores,
                        aes(x = variation_clean, y = composite_score, fill = variation_clean)) +
  geom_boxplot(alpha = 0.85, outlier.alpha = 0.4, width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.25, size = 0.8,
              show.legend = FALSE) +
  labs(
    title = "Composite Semantic Similarity by Pipeline Variation",
    subtitle = "Mean of BioMedBERT cosine and Levenshtein (higher = better)",
    x = NULL,
    y = "Composite score"
  ) +
  theme_minimal(base_size = 26) +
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
            size = 6, colour = "grey9") +
  geom_text(data = totals,
            aes(x = variation_clean, y = total, label = sprintf("%.1f%%", total * 100)),
            vjust = -0.5, size = 6.2, fontface = "bold",
            inherit.aes = FALSE) +
  labs(x = NULL, y = "Match rate", fill = NULL) +
  theme_minimal(base_size = 20) +
  theme(
    axis.text.x  = element_blank(),   # hide x labels on top panel
    axis.ticks.x = element_blank(),
    legend.position = "none"
  ) +
  scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.2))) +
  scale_fill_manual(values = c("Exact match" = "#377EB8",
                               "One-word-out" = "#A6CEE3"))

# --- p3: composite score (boxplot + jitter) — stripped for combining ---
p3_combined <- ggplot(composite_scores,
                      aes(x = variation_clean, y = composite_score, fill = variation_clean)) +
  geom_boxplot(alpha = 0.85, outlier.alpha = 0.4, width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.25, size = 0.8, show.legend = FALSE) +
  labs(x = NULL, y = "Composite score") +
  theme_minimal(base_size = 20) +
  theme(
    axis.text.x = element_text(angle = 20, hjust = 1, size = 16),
    legend.position = "none"
  ) +
  scale_fill_brewer(palette = "Set3")

# --- FINAL pipeline-variation comparison: match rate (top) + composite (bottom) ---
variation_comparison <- p2_combined / p3_combined +
  plot_layout(heights = c(1, 1.1), axes = "collect_x") +
  plot_annotation(tag_levels = "A")

variation_comparison
ggsave(file.path(output_dir, "Figure_pipeline_variation_comparison.png"),
       variation_comparison, width = 12, height = 8, dpi = 300)

## supplementary: match rate (top) + the three individual metrics (bottom)
p1_combined <- ggplot(df_long, aes(x = variation_clean, y = score, fill = variation_clean)) +
  geom_boxplot(alpha = 0.85, outlier.alpha = 0.4, width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.25, size = 0.8, show.legend = FALSE) +
  facet_wrap(~metric_clean, scales = "free_y", ncol = 1) +
  labs(x = NULL, y = "Similarity score") +
  theme_minimal(base_size = 26) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = 14),
    legend.position = "none",
    strip.text  = element_text(face = "bold", size = 14)
  ) +
  scale_fill_brewer(palette = "Set3")

combined_individual <- p2_combined / p1_combined +
  plot_layout(heights = c(1, 3), axes = "collect_x") +
  plot_annotation(tag_levels = "A")
ggsave(file.path(output_dir, "Figure_1_individual_metrics.png"), combined_individual,
       width = 10, height = 12, dpi = 300)

# --------------------------------------------------------------------------- #
#  PIPELINE-VARIATION SUMMARY (4 rows)                                         #
#    A) match rates                                                            #
#    B) BioMedBERT cosine by variation                                         #
#    C) Levenshtein by variation                                              #
#    D) matched-vs-random baselines: BioMedBERT (Excellent gate) +            #
#       Levenshtein (Silver gate), labelled with the % of random pairs each   #
#       gate beats. Row D reuses the real-vs-null-B distributions exported by #
#       Scoring_correlation_to_Curator_assignments.R - run that first (its     #
#       REGENERATE_PAIRS pass) so the CSV exists, else row D is skipped.       #
# --------------------------------------------------------------------------- #
PANEL_BASE <- 24

pA <- ggplot(match_rates, aes(variation_clean, rate, fill = match_type)) +
  geom_col() +
  geom_text(aes(label = sprintf("%.1f%%", rate * 100)),
            position = position_stack(vjust = 0.5), size = 8, colour = "grey9") +
  geom_text(data = totals, aes(x = variation_clean, y = total,
            label = sprintf("%.1f%%", total * 100)),
            vjust = -0.4, size = 8, fontface = "bold", inherit.aes = FALSE) +
  scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.18))) +
  scale_fill_manual(values = c("Exact match" = "#377EB8", "One-word-out" = "#A6CEE3")) +
  labs(x = NULL, y = "Match rate", fill = NULL, title = "Exact and one-word-out matches") +
  theme_minimal(base_size = PANEL_BASE) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "none", plot.title = element_text(face = "bold"))

pB <- ggplot(df, aes(variation_clean, SemSim_embed1_cosine, fill = variation_clean)) +
  geom_boxplot(alpha = 0.85, outlier.alpha = 0.4, width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.25, size = 0.8, show.legend = FALSE) +
  scale_fill_brewer(palette = "Set3") +
  labs(x = NULL, y = "BioMedBERT cosine", title = "Semantic similarity") +
  theme_minimal(base_size = PANEL_BASE) +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        legend.position = "none", plot.title = element_text(face = "bold"))

pC <- ggplot(df, aes(variation_clean, SemSim_levenshtein, fill = variation_clean)) +
  geom_boxplot(alpha = 0.85, outlier.alpha = 0.4, width = 0.6) +
  geom_jitter(width = 0.15, alpha = 0.25, size = 0.8, show.legend = FALSE) +
  scale_fill_brewer(palette = "Set3") +
  labs(x = NULL, y = "Levenshtein similarity", title = "Edit Distance") +
  theme_minimal(base_size = PANEL_BASE) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 24),
        legend.position = "none", plot.title = element_text(face = "bold"))

# Row D: matched-vs-random baseline densities for BioMedBERT (Excellent gate) and
# Levenshtein (Silver gate), from the exported real-vs-null-B distributions.
pairs_csv <- "../00_Scoring_method_comparison/plots_final_Jun2026/real_vs_null_B_pairs.csv"
gate_csv  <- "../00_Scoring_method_comparison/decision_tree_thresholds_exact_excluded.csv"
if (!file.exists(pairs_csv)) {
  message("Row D skipped: ", pairs_csv, " not found. ",
          "Run Scoring_correlation_to_Curator_assignments.R first (it exports this).")
  pipeline_fig <- pA / pB / pC + plot_annotation(tag_levels = "A")
  ggsave(file.path(output_dir, "Figure_pipeline_variation_4panel.png"),
         pipeline_fig, width = 16, height = 20, dpi = 300)
} else {
  # Tree A two-step baseline: gate 1 = Levenshtein good-or-better; gate 2 =
  # BioMedBERT Excellent shown ONLY on the pairs that pass gate 1 (the real
  # Excellent-vs-null, after the Levenshtein gate removes most random pairs).
  pairs_wide <- read_csv(pairs_csv, show_col_types = FALSE) 
  pairs_wide$pool[pairs_wide$pool == "B: LLM vs curated (random)"] <- "LLM vs curated (random)"
  
  pairs_wide <- pairs_wide %>%
    mutate(pool = factor(pool, levels = c("Real (pipeline vs curated)", "LLM vs curated (random)")))
  gates <- read_csv(gate_csv, show_col_types = FALSE)
  lev_gate <- gates$threshold[gates$rule == "levenshtein_good_or_better"]  # gate 1 (Silver floor)
  bb_gate  <- gates$threshold[gates$rule == "biomedbert_excellent"]        # gate 2 (Gold)

  rand_lvl    <- "LLM vs curated (random)"
  beats_below <- function(x, g) 100 * mean(x <= g, na.rm = TRUE)
  lev_beats     <- beats_below(pairs_wide$levenshtein[pairs_wide$pool == rand_lvl], lev_gate)
  surv          <- pairs_wide %>% filter(levenshtein >= lev_gate)          # passed gate 1
  bb_beats_surv <- beats_below(surv$cosine[surv$pool == rand_lvl], bb_gate)

  pool_fill <- c("Real (pipeline vs curated)" = "#7B6FD0", "LLM vs curated (random)" = "#F0C2DA")
  pD1 <- ggplot(pairs_wide, aes(levenshtein, fill = pool)) +
    geom_density(alpha = 0.55, colour = NA) +
    geom_vline(xintercept = lev_gate, colour = "white", linewidth = 2) +
    geom_vline(xintercept = lev_gate, colour = "#7F8C8D", linetype = "dashed", linewidth = 1.5) +
    annotate("text", x = lev_gate, y = Inf, hjust = -0.05, vjust = 1.4,
             label = sprintf(" %.3f\nbeats %.0f%% of random", lev_gate, lev_beats),
             fontface = "bold", size = 8, colour = "grey20") +
    scale_fill_manual(values = pool_fill, name = NULL) +
    labs(x = "Levenshtein similarity", y = "Density", title = "Gate 1: Levenshtein (good-or-better)") +
    theme_minimal(base_size = PANEL_BASE) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
  pD2 <- ggplot(surv, aes(cosine, fill = pool)) +
    geom_density(alpha = 0.55, colour = NA) +
    geom_vline(xintercept = bb_gate, colour = "white", linewidth = 2) +
    geom_vline(xintercept = bb_gate, colour = "#D4AF37", linetype = "dashed", linewidth = 1.5) +
    annotate("text", x = bb_gate, y = Inf, hjust = 1.05, vjust = 1.4,
             label = sprintf(" %.3f\nbeats %.0f%% of \nsurviving random", bb_gate, bb_beats_surv),
             fontface = "bold", size = 8, colour = "grey20") +
    scale_fill_manual(values = pool_fill, name = NULL) +
    labs(x = "BioMedBERT cosine similarity", y = "Density",
         title = "Gate 2: BioMedBERT (Excellent)",
         subtitle = "(good-or-better survivors only)") +
    theme_minimal(base_size = PANEL_BASE) +
    theme(legend.position = "none", plot.title = element_text(face = "bold"))

  pipeline_fig <- pA / pB / pC / (pD1 | pD2) + plot_annotation(tag_levels = "A")
  ggsave(file.path(output_dir, "Figure_pipeline_variation_4panel.png"),
         pipeline_fig, width = 18, height = 24, dpi = 300)
}
