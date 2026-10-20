# =============================================================================
# Multi-Model Product Description Scoring and Visualization
# =============================================================================
# Compares UPD, RPD, and SPD across multiple models on representative test set
# Focus: jaccard, levenshtein, BioMedBERT cosine, exact/one-word-off matches

library(tidyverse)
library(ggplot2)
library(patchwork)
library(corrplot)
library(scales
        )

# Configuration ---------------------------------------------------------------
SCORED_FILE <- "PDs_scored_merged_batches.csv"
SUBSET_FILE <- "harmonized_subset_pair_summary.csv"
OUTPUT_DIR  <- "plots/full_comparison"

# # Historical data files
# HISTORICAL_OLD_PIPELINE <- "./out/all_scores_to_date_07_10_25/GPT_4o_vs_4pt1_vs_4pt5pre_vsHaiku35_Sonnet37_Opus3_old_pipeline_summariesbysonnet37.csv"
# HISTORICAL_V1_PIPELINE <- "./out/all_scores_to_date_07_10_25/GPT4o_VS_Sonnet4_new_pipeline_bothsummaries_and_PDs.csv"
# HISTORICAL_V2_PIPELINE <- "./out/all_scores_to_date_07_10_25/GPT5_new_pipeline_bothsummariesandPDs.csv"

dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Load Data -------------------------------------------------------------------
cat("Loading scored data...\n")
scores_raw <- read_csv(SCORED_FILE, show_col_types = FALSE)

cat("Loading representative subset metadata...\n")
subset_meta <- read_csv(SUBSET_FILE, show_col_types = FALSE) %>%
  select(pmid, gene_ID, pair_type, difficulty_tertile, mean_performance)

# Join metadata to scores
scores <- scores_raw %>%
  left_join(subset_meta, by = c("pmid", "gene_ID"))

cat(sprintf("✅ Loaded %d rows for %d unique paper-gene pairs\n", 
            nrow(scores), 
            n_distinct(paste(scores$pmid, scores$gene_ID))))

# Clean Model Names -----------------------------------------------------------
model_name_map <- c(
  "anthropic/claude-sonnet-4.5" = "Sonnet 4.5",
  "claude-sonnet-4-20250514" = "Sonnet 4",
  "google/gemini-2.5-pro" = "Gemini 2.5 Pro",
  "x-ai/grok-4" = "Grok 4",
  "qwen/qwen3-max" = "Qwen3 Max",
  "z-ai/glm-4.6" = "GLM 4.6",
  "deepseek/deepseek-v3.2-exp" = "DeepSeek v3.2",
  "meta-llama/llama-4-scout:free" = "Llama 4 Scout",
  "meta-llama/llama-4-maverick:free" = "Llama 4 Maverick",
  "deepseek/deepseek-chat-v3.1:free" = "DeepSeek v3.1"
)

scores <- scores %>%
  mutate(model_clean = recode(model, !!!model_name_map, .default = model))
scores$model_clean %>% table
# Define Key Metrics ----------------------------------------------------------
# Primary scores of interest
PRIMARY_METRICS <- c("jaccard", "levenshtein", "embed1_cosine")
METRIC_LABELS <- c(
  jaccard = "Jaccard",
  levenshtein = "Levenshtein",
  embed1_cosine = "BioMedBERT Cosine"
)

# Metric weights for aggregate performance (matching your selection script)
METRIC_WEIGHTS <- c(
  jaccard = 1,
  levenshtein = 1,
  embed1_cosine = 1
)

# =============================================================================
# 1. COMPUTE UNIFIED PERFORMANCE SCORE
# =============================================================================
cat("\n📊 Computing unified performance scores...\n")

compute_performance <- function(df, pd_type) {
  metric_cols <- paste0("SemSim_", pd_type, "_", PRIMARY_METRICS)
  
  df %>%
    rowwise() %>%
    mutate(
      performance = mean(c_across(all_of(metric_cols)), na.rm = TRUE)
    ) %>%
    ungroup()
}

# Compute for each PD type
scores <- scores %>%
  compute_performance("UPD") %>%
  rename(UPD_performance = performance) %>%
  compute_performance("RPD") %>%
  rename(RPD_performance = performance) %>%
  compute_performance("SPD") %>%
  rename(SPD_performance = performance)

cat("✅ Performance scores computed\n")

# =============================================================================
# 2. AGGREGATE STATISTICS BY MODEL
# =============================================================================
cat("\n📈 Computing model-level statistics...\n")

model_stats <- scores %>%
  group_by(model_clean) %>%
  summarise(
    n_pairs = n(),
    # UPD stats
    UPD_mean = mean(UPD_performance, na.rm = TRUE),
    UPD_sd = sd(UPD_performance, na.rm = TRUE),
    UPD_exact = sum(UPD_Exact_clean == 1, na.rm = TRUE),
    UPD_oneword = sum(UPD_OneWord_clean == 1, na.rm = TRUE),
    # RPD stats
    RPD_mean = mean(RPD_performance, na.rm = TRUE),
    RPD_sd = sd(RPD_performance, na.rm = TRUE),
    RPD_exact = sum(RPD_Exact_clean == 1, na.rm = TRUE),
    RPD_oneword = sum(RPD_OneWord_clean == 1, na.rm = TRUE),
    # SPD stats
    SPD_mean = mean(SPD_performance, na.rm = TRUE),
    SPD_sd = sd(SPD_performance, na.rm = TRUE),
    SPD_exact = sum(SPD_Exact_clean == 1, na.rm = TRUE),
    SPD_oneword = sum(SPD_OneWord_clean == 1, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    UPD_combined_pct = 100 * (UPD_exact + UPD_oneword) / n_pairs,
    RPD_combined_pct = 100 * (RPD_exact + RPD_oneword) / n_pairs,
    SPD_combined_pct = 100 * (SPD_exact + SPD_oneword) / n_pairs
  )

write_csv(model_stats, file.path(OUTPUT_DIR, "model_statistics.csv"))
cat("✅ Model statistics saved\n")

# =============================================================================
# 3. PLOT: OVERALL PERFORMANCE BY MODEL (ALL PD TYPES)
# =============================================================================
cat("\n🎨 Creating performance comparison plots...\n")

# Order models by UPD performance
model_order <- model_stats %>%
  arrange(desc(UPD_mean)) %>%
  pull(model_clean)

scores$model_clean <- factor(scores$model_clean, levels = model_order)

# Pivot to long format for plotting
performance_long <- scores %>%
  select(pmid, gene_ID, model_clean, pair_type, difficulty_tertile,
         UPD_performance, RPD_performance, SPD_performance) %>%
  pivot_longer(cols = ends_with("_performance"),
               names_to = "PD_type",
               values_to = "performance") %>%
  mutate(PD_type = str_remove(PD_type, "_performance")) %>%
  filter(!is.na(performance))  # Remove NA performances

# Compute counts for each model + PD_type combination
count_labels <- performance_long %>%
  group_by(model_clean, PD_type) %>%
  summarise(
    n = n(),
    median_y = median(performance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(label = sprintf("n=%d", n))

# Overall performance boxplot with counts
p1 <- ggplot(performance_long, 
             aes(x = model_clean, y = performance, fill = PD_type)) +
  geom_boxplot(alpha = 0.7, outlier.alpha = 0.3, position = position_dodge(0.8)) +
  # Add count labels below median
  geom_text(data = count_labels,
            aes(x = model_clean, y = median_y, label = label, group = PD_type),
            position = position_dodge(0.8),
            vjust = 1.5,  # Position below the median line
            size = 2.5,
            color = "black") +
  scale_fill_brewer(palette = "Set2", name = "PD Type") +
  labs(
    title = "Overall Performance by Model and PD Type",
    subtitle = "Mean of Jaccard, Levenshtein, and BioMedBERT cosine scores | n = number of pairs scored",
    x = NULL,
    y = "Performance Score"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = 14),
    legend.position = "bottom"
  )
p1


ggsave(file.path(OUTPUT_DIR, "overall_performance_by_model.png"),
       p1, width = 12, height = 6, dpi = 300)

# =============================================================================
# 3b. PLOT: RPD-only comparison, Sonnet 4 highlighted as reference
# =============================================================================

# Models to exclude (incomplete results)
EXCLUDE_MODELS <- c("Llama 4 Scout", "DeepSeek v3.1", "DeepSeek v3.2")

# Filter + relabel Sonnet 4 for highlight colouring
# Note: Sonnet 4 results are stored under SPD but conceptually belong to RPD.
# We treat its SPD score as its RPD score for this comparison.
rpd_data <- scores %>%
  filter(!model_clean %in% EXCLUDE_MODELS) %>%
  mutate(
    rpd_score = if_else(model_clean == "Sonnet 4",
                        SPD_performance,
                        RPD_performance),
    model_highlight = if_else(model_clean == "Sonnet 4",
                              "Sonnet 4 (reference)",
                              "Other models")
  ) %>%
  filter(!is.na(rpd_score))

# Re-order models by median RPD performance (highest first), Sonnet 4 kept in place
model_order_rpd <- rpd_data %>%
  group_by(model_clean) %>%
  summarise(med = median(rpd_score, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(med)) %>%
  pull(model_clean)

rpd_data$model_clean <- factor(rpd_data$model_clean, levels = model_order_rpd)

# n-labels per model
rpd_counts <- rpd_data %>%
  group_by(model_clean) %>%
  summarise(
    n = n(),
    median_y = median(rpd_score, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(label = sprintf("n=%d", n))

p1_rpd <- ggplot(rpd_data,
                 aes(x = model_clean, y = rpd_score, fill = model_highlight)) +
  geom_boxplot(alpha = 0.8, outlier.alpha = 0.3) +
  geom_jitter(alpha = 0.2, size = 2) +
  geom_text(data = rpd_counts,
            aes(x = model_clean, y = median_y, label = label),
            vjust = 1.5, size = 9, colour = "black",
            inherit.aes = FALSE) +
  scale_fill_manual(
    name = NULL,
    values = c("Sonnet 4 (reference)" = "#377EB8",   # same blue as match-rate plot
               "Other models"         = "#B3B3B3")   # neutral grey
  ) +
  labs(
    # title    = "RPD Performance by Model",
    # subtitle = "Mean of Jaccard, Levenshtein, and BioMedBERT cosine | n = pairs scored",
    x = NULL,
    y = NULL # "Performance score"
  ) +
  theme_minimal(base_size = 32) +
  theme(
    axis.text.x     = element_text(angle = 30, hjust = 1, size = 28),
    legend.position = "bottom"
  )

p1_rpd

ggsave(file.path(OUTPUT_DIR, "model_comparison_RPD_sonnet_highlighted.png"),
       p1_rpd, width = 10, height = 8, dpi = 300)



# Performance by pair type (split into 4 separate plots)
pair_types <- c("Easy_Anchor", "Hard_Anchor", "Discriminative", "Medium")

for (pair_type_name in pair_types) {
  # Filter data for this pair type
  pair_data <- performance_long %>%
    filter(pair_type == pair_type_name, !is.na(performance))
  
  # Skip if no data for this pair type
  if (nrow(pair_data) == 0) {
    cat(sprintf("  ⚠️  No data for pair type: %s, skipping...\n", pair_type_name))
    next
  }
  
  # Compute counts for this pair type
  count_labels_pair <- pair_data %>%
    group_by(model_clean, PD_type) %>%
    summarise(
      n = n(),
      median_y = median(performance, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(label = sprintf("n=%d", n))
  
  p <- ggplot(pair_data, 
              aes(x = model_clean, y = performance, fill = PD_type)) +
    geom_boxplot(alpha = 0.7, outlier.alpha = 0.3, position = position_dodge(0.8)) +
    # Add count labels below median
    geom_text(data = count_labels_pair,
              aes(x = model_clean, y = median_y, label = label, group = PD_type),
              position = position_dodge(0.8),
              vjust = 1.5,
              size = 2.5,
              color = "black") +
    scale_fill_brewer(palette = "Set2", name = "PD Type") +
    labs(
      title = sprintf("Performance for %s Pairs", gsub("_", " ", pair_type_name)),
      subtitle = "Mean of Jaccard, Levenshtein, and BioMedBERT cosine | n = number of pairs scored",
      x = NULL,
      y = "Performance Score"
    ) +
    theme_minimal(base_size = 20) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "bottom"
    )
  
  # Save individual plot
  filename <- sprintf("performance_%s.png", tolower(pair_type_name))
  ggsave(file.path(OUTPUT_DIR, filename),
         p, width = 10, height = 6, dpi = 300)
  
  cat(sprintf("  ✅ Saved %s plot\n", pair_type_name))
}

cat("✅ Performance by pair type plots saved (4 separate files)\n")

# =============================================================================
# 4. PLOT: INDIVIDUAL METRIC COMPARISONS (UPD ACROSS ALL MODELS)
# =============================================================================
cat("\n🎨 Creating individual metric plots for UPD...\n")

for (metric in PRIMARY_METRICS) {
  metric_col <- paste0("SemSim_UPD_", metric)
  metric_label <- METRIC_LABELS[metric]
  
  # Filter out NA values for this metric
  plot_data <- scores %>%
    filter(!is.na(.data[[metric_col]]))
  
  # Compute counts and median for each model
  count_labels <- plot_data %>%
    group_by(model_clean) %>%
    summarise(
      n = n(),
      median_y = median(.data[[metric_col]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(label = sprintf("n=%d", n))
  
  p <- ggplot(plot_data, aes(x = model_clean, y = .data[[metric_col]])) +
    geom_violin(trim = FALSE, alpha = 0.3, fill = "#66C2A5") +
    geom_boxplot(width = 0.3, outlier.alpha = 0.3, alpha = 0.7) +
    geom_jitter(width = 0.15, size = 0.5, alpha = 0.3) +
    # Add count labels below median
    geom_text(data = count_labels,
              aes(x = model_clean, y = median_y, label = label),
              vjust = 1.5,
              size = 2.5,
              color = "black") +
    labs(
      title = paste("UPD:", metric_label, "by Model"),
      subtitle = "n = number of pairs scored",
      x = NULL,
      y = metric_label
    ) +
    theme_minimal(base_size = 20) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave(file.path(OUTPUT_DIR, paste0("UPD_", metric, "_by_model.png")),
         p, width = 10, height = 6, dpi = 300)
}

cat("✅ UPD metric plots saved\n")

# =============================================================================
# 4B. PLOT: FILTERED UPD METRICS (COMMON PAIRS ACROSS MODELS)
# =============================================================================
cat("\n🎨 Creating filtered UPD metric plots (common pairs only)...\n")

# Define models to exclude
excluded_models <- c("Sonnet 4", "Llama 4 Scout", "DeepSeek v3.1")

# Find pairs that have data across all non-excluded models
models_to_check <- setdiff(unique(scores$model_clean), excluded_models)

common_pairs_upd <- scores %>%
  filter(model_clean %in% models_to_check) %>%
  group_by(pmid, gene_ID) %>%
  summarise(
    n_models_with_upd = sum(!is.na(UPD_performance)),
    .groups = "drop"
  ) %>%
  filter(n_models_with_upd == length(models_to_check)) %>%
  select(pmid, gene_ID)

cat(sprintf("  Found %d pairs with UPD data across all %d models (excluding %s)\n",
            nrow(common_pairs_upd),
            length(models_to_check),
            paste(excluded_models, collapse = ", ")))

# Filter scores to common pairs only
scores_filtered_upd <- scores %>%
  semi_join(common_pairs_upd, by = c("pmid", "gene_ID")) %>%
  filter(model_clean %in% models_to_check)

for (metric in PRIMARY_METRICS) {
  metric_col <- paste0("SemSim_UPD_", metric)
  metric_label <- METRIC_LABELS[metric]
  
  # Filter out NA values for this metric
  plot_data <- scores_filtered_upd %>%
    filter(!is.na(.data[[metric_col]]))
  
  # Compute counts and median for each model
  count_labels <- plot_data %>%
    group_by(model_clean) %>%
    summarise(
      n = n(),
      median_y = median(.data[[metric_col]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(label = sprintf("n=%d", n))
  
  p <- ggplot(plot_data, aes(x = model_clean, y = .data[[metric_col]])) +
    # geom_violin(trim = FALSE, alpha = 0.3, fill = "#66C2A5") +
    geom_boxplot(width = 0.3, outlier.alpha = 0.3, alpha = 0.7) +
    geom_jitter(width = 0.15, size = 0.5, alpha = 0.3) +
    # Add count labels below median
    geom_text(data = count_labels,
              aes(x = model_clean, y = median_y, label = label),
              vjust = 1.5,
              size = 2.5,
              color = "black") +
    labs(
      title = paste("UPD:", metric_label, "by Model (Common Pairs Only)"),
      subtitle = sprintf("Only pairs with data across all models | n = number of pairs scored | Excludes: %s",
                         paste(excluded_models, collapse = ", ")),
      x = NULL,
      y = metric_label
    ) +
    theme_minimal(base_size = 20) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave(file.path(OUTPUT_DIR, paste0("UPD_", metric, "_by_model_filtered.png")),
         p, width = 10, height = 6, dpi = 300)
}

cat("✅ Filtered UPD metric plots saved\n")
# =============================================================================
# 5. PLOT: INDIVIDUAL METRIC COMPARISONS (RPD ACROSS ALL MODELS)
# =============================================================================
cat("\n🎨 Creating individual metric plots for RPD...\n")

for (metric in PRIMARY_METRICS) {
  metric_col <- paste0("SemSim_RPD_", metric)
  metric_label <- METRIC_LABELS[metric]
  
  # Filter out NA values for this metric
  plot_data <- scores %>%
    filter(!is.na(.data[[metric_col]]))
  
  # Compute counts and median for each model
  count_labels <- plot_data %>%
    group_by(model_clean) %>%
    summarise(
      n = n(),
      median_y = median(.data[[metric_col]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(label = sprintf("n=%d", n))
  
  p <- ggplot(plot_data, aes(x = model_clean, y = .data[[metric_col]])) +
    # geom_violin(trim = FALSE, alpha = 0.3, fill = "#FC8D62") +
    geom_boxplot(width = 0.3, outlier.alpha = 0.3, alpha = 0.7) +
    geom_jitter(width = 0.15, size = 0.5, alpha = 0.3) +
    # Add count labels below median
    geom_text(data = count_labels,
              aes(x = model_clean, y = median_y, label = label),
              vjust = 1.5,
              size = 2.5,
              color = "black") +
    labs(
      title = paste("RPD:", metric_label, "by Model"),
      subtitle = "n = number of pairs scored",
      x = NULL,
      y = metric_label
    ) +
    theme_minimal(base_size = 20) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave(file.path(OUTPUT_DIR, paste0("RPD_", metric, "_by_model.png")),
         p, width = 10, height = 6, dpi = 300)
}

cat("✅ RPD metric plots saved\n")

# =============================================================================
# 5B. PLOT: FILTERED RPD METRICS (COMMON PAIRS ACROSS MODELS)
# =============================================================================
cat("\n🎨 Creating filtered RPD metric plots (common pairs only)...\n")

# Find pairs that have data across all non-excluded models for RPD
common_pairs_rpd <- scores %>%
  filter(model_clean %in% models_to_check) %>%
  group_by(pmid, gene_ID) %>%
  summarise(
    n_models_with_rpd = sum(!is.na(RPD_performance)),
    .groups = "drop"
  ) %>%
  filter(n_models_with_rpd == length(models_to_check)) %>%
  select(pmid, gene_ID)

cat(sprintf("  Found %d pairs with RPD data across all %d models (excluding %s)\n",
            nrow(common_pairs_rpd),
            length(models_to_check),
            paste(excluded_models, collapse = ", ")))

# Filter scores to common pairs only
scores_filtered_rpd <- scores %>%
  semi_join(common_pairs_rpd, by = c("pmid", "gene_ID")) %>%
  filter(model_clean %in% models_to_check)

for (metric in PRIMARY_METRICS) {
  metric_col <- paste0("SemSim_RPD_", metric)
  metric_label <- METRIC_LABELS[metric]
  
  # Filter out NA values for this metric
  plot_data <- scores_filtered_rpd %>%
    filter(!is.na(.data[[metric_col]]))
  
  # Compute counts and median for each model
  count_labels <- plot_data %>%
    group_by(model_clean) %>%
    summarise(
      n = n(),
      median_y = median(.data[[metric_col]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(label = sprintf("n=%d", n))
  
  p <- ggplot(plot_data, aes(x = model_clean, y = .data[[metric_col]])) +
    geom_violin(trim = FALSE, alpha = 0.3, fill = "#FC8D62") +
    geom_boxplot(width = 0.3, outlier.alpha = 0.3, alpha = 0.7) +
    geom_jitter(width = 0.15, size = 0.5, alpha = 0.3) +
    # Add count labels below median
    geom_text(data = count_labels,
              aes(x = model_clean, y = median_y, label = label),
              vjust = 1.5,
              size = 2.5,
              color = "black") +
    labs(
      title = paste("RPD:", metric_label, "by Model (Common Pairs Only)"),
      subtitle = sprintf("Only pairs with data across all models | n = number of pairs scored | Excludes: %s",
                         paste(excluded_models, collapse = ", ")),
      x = NULL,
      y = metric_label
    ) +
    theme_minimal(base_size = 20) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave(file.path(OUTPUT_DIR, paste0("RPD_", metric, "_by_model_filtered.png")),
         p, width = 10, height = 6, dpi = 300)
}

cat("✅ Filtered RPD metric plots saved\n")
# =============================================================================
# 6. PLOT: SPD vs RPD vs UPD COMPARISON (SONNET 4.5 + SONNET 4 SPD)
# =============================================================================
cat("\n🎨 Creating SPD vs RPD vs UPD comparison (Sonnet 4.5 + Sonnet 4 SPD)...\n")

# Get Sonnet 4.5 data (UPD and RPD)
sonnet_45_data <- scores %>%
  filter(model_clean == "Sonnet 4.5") %>%
  select(pmid, gene_ID, pair_type, difficulty_tertile,
         starts_with("SemSim_UPD_"), starts_with("SemSim_RPD_"),
         UPD_Exact_clean, UPD_OneWord_clean,
         RPD_Exact_clean, RPD_OneWord_clean,
         UPD_performance, RPD_performance)

# Get Sonnet 4 SPD data (assuming it's labeled as "claude-sonnet-4-20250514" in raw data)
sonnet_4_spd <- scores %>%
  filter(model == "claude-sonnet-4-20250514") %>%  # Use raw model name
  select(pmid, gene_ID,
         starts_with("SemSim_SPD_"),
         SPD_Exact_clean, SPD_OneWord_clean,
         SPD_performance)

# Join the data
comparison_data <- sonnet_45_data %>%
  left_join(sonnet_4_spd, by = c("pmid", "gene_ID"), suffix = c("", "_s4"))

cat(sprintf("  Sonnet 4.5 pairs: %d\n", nrow(sonnet_45_data)))
cat(sprintf("  Sonnet 4 SPD pairs: %d\n", nrow(sonnet_4_spd)))
cat(sprintf("  Overlapping pairs: %d\n", sum(!is.na(comparison_data$SPD_performance))))

# Metric-by-metric comparison
for (metric in PRIMARY_METRICS) {
  upd_col <- paste0("SemSim_UPD_", metric)
  rpd_col <- paste0("SemSim_RPD_", metric)
  spd_col <- paste0("SemSim_SPD_", metric)
  metric_label <- METRIC_LABELS[metric]
  
  plot_data <- comparison_data %>%
    select(pmid, gene_ID, pair_type, !!upd_col, !!rpd_col, !!spd_col) %>%
    pivot_longer(cols = c(!!upd_col, !!rpd_col, !!spd_col),
                 names_to = "PD_type",
                 values_to = "score") %>%
    mutate(PD_type = case_when(
      str_detect(PD_type, "UPD") ~ "Sonnet 4.5 UPD",
      str_detect(PD_type, "RPD") ~ "Sonnet 4.5 RPD",
      str_detect(PD_type, "SPD") ~ "Sonnet 4 SPD"
    )) %>%
    filter(!is.na(score))
  
  # Compute counts and medians
  count_labels <- plot_data %>%
    group_by(PD_type) %>%
    summarise(
      n = n(),
      median_y = median(score, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(label = sprintf("n=%d", n))
  
  # Overall comparison (no faceting)
  p1 <- ggplot(plot_data, aes(x = PD_type, y = score, fill = PD_type)) +
    geom_violin(trim = FALSE, alpha = 0.3) +
    geom_boxplot(width = 0.3, outlier.alpha = 0.3, alpha = 0.7) +
    geom_line(aes(group = paste(pmid, gene_ID)), alpha = 0.15, color = "gray50") +
    # Add count labels
    geom_text(data = count_labels,
              aes(x = PD_type, y = median_y, label = label),
              vjust = 1.5,
              size = 3,
              color = "black") +
    scale_fill_manual(values = c(
      "Sonnet 4.5 UPD" = "#66C2A5",
      "Sonnet 4.5 RPD" = "#FC8D62",
      "Sonnet 4 SPD" = "#8DA0CB"
    )) +
    labs(
      title = paste("Sonnet Comparison:", metric_label),
      subtitle = "Sonnet 4.5 (UPD & RPD) vs Sonnet 4 (SPD for selection) | Lines connect same pair",
      x = NULL,
      y = metric_label
    ) +
    theme_minimal(base_size = 20) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  ggsave(file.path(OUTPUT_DIR, paste0("Sonnet_comparison_", metric, "_overall.png")),
         p1, width = 10, height = 6, dpi = 300)
  
  # By pair type (if we have pair_type data)
  if (sum(!is.na(plot_data$pair_type)) > 0) {
    # Compute counts by pair type
    count_labels_facet <- plot_data %>%
      filter(!is.na(pair_type)) %>%
      group_by(pair_type, PD_type) %>%
      summarise(
        n = n(),
        median_y = median(score, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(label = sprintf("n=%d", n))
    
    p2 <- ggplot(plot_data %>% filter(!is.na(pair_type)), 
                 aes(x = PD_type, y = score, fill = PD_type)) +
      geom_violin(trim = FALSE, alpha = 0.3) +
      geom_boxplot(width = 0.3, outlier.alpha = 0.3, alpha = 0.7) +
      geom_line(aes(group = paste(pmid, gene_ID)), alpha = 0.15, color = "gray50") +
      # Add count labels
      geom_text(data = count_labels_facet,
                aes(x = PD_type, y = median_y, label = label),
                vjust = 1.5,
                size = 2.5,
                color = "black") +
      facet_wrap(~ pair_type, ncol = 2, scales = "free_y") +
      scale_fill_manual(values = c(
        "Sonnet 4.5 UPD" = "#66C2A5",
        "Sonnet 4.5 RPD" = "#FC8D62",
        "Sonnet 4 SPD" = "#8DA0CB"
      )) +
      labs(
        title = paste("Sonnet Comparison by Pair Type:", metric_label),
        subtitle = "Sonnet 4.5 (UPD & RPD) vs Sonnet 4 (SPD for selection)",
        x = NULL,
        y = metric_label
      ) +
      theme_minimal(base_size = 20) +
      theme(
        legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1)
      )
    
    ggsave(file.path(OUTPUT_DIR, paste0("Sonnet_comparison_", metric, "_by_pair_type.png")),
           p2, width = 12, height = 10, dpi = 300)
  }
}

cat("✅ Sonnet comparison plots saved\n")

# =============================================================================
# 7. PLOT: EXACT AND ONE-WORD-OFF MATCHES (UPD vs RPD BY MODEL)
# =============================================================================
cat("\n🎨 Creating exact/one-word-off match plots...\n")

# Prepare match data for UPD and RPD (exclude Sonnet 4)
match_data_main <- scores %>%
  filter(model != "claude-sonnet-4-20250514") %>%  # Exclude Sonnet 4
  group_by(model_clean) %>%
  summarise(
    n_total = n(),
    # UPD matches
    UPD_exact = sum(UPD_Exact_clean == 1, na.rm = TRUE),
    UPD_oneword = sum(UPD_OneWord_clean == 1, na.rm = TRUE),
    # RPD matches
    RPD_exact = sum(RPD_Exact_clean == 1, na.rm = TRUE),
    RPD_oneword = sum(RPD_OneWord_clean == 1, na.rm = TRUE),
    .groups = "drop"
  )

# Pivot to long format for plotting
match_plot_data <- match_data_main %>%
  pivot_longer(
    cols = c(UPD_exact, UPD_oneword, RPD_exact, RPD_oneword),
    names_to = "metric",
    values_to = "count"
  ) %>%
  separate(metric, into = c("PD_type", "match_type"), sep = "_") %>%
  mutate(
    match_type = factor(match_type, levels = c("oneword", "exact"),
                        labels = c("One-word-off", "Exact")),
    PD_type = factor(PD_type, levels = c("UPD", "RPD"))
  )

# Create faceted plot
p_matches <- ggplot(match_plot_data, 
                    aes(x = PD_type, y = count, fill = match_type)) +
  geom_bar(stat = "identity", position = "stack", width = 0.6) +
  # Add total count labels on top of bars
  geom_text(data = match_plot_data %>%
              group_by(model_clean, PD_type) %>%
              summarise(total = sum(count), .groups = "drop"),
            aes(x = PD_type, y = total, label = total, fill = NULL),
            vjust = -0.3, size = 3, color = "black") +
  # Add match type counts within bars
  geom_text(aes(label = ifelse(count > 0, count, "")),
            position = position_stack(vjust = 0.5),
            size = 2.5, color = "white", fontface = "bold") +
  facet_wrap(~ model_clean, ncol = 3) +
  scale_fill_manual(
    values = c("One-word-off" = "#A1D99B", "Exact" = "#31A354"),
    name = "Match Type"
  ) +
  labs(
    title = "Exact and Near-exact Matches: UPD vs RPD by Model",
    subtitle = "Numbers on bars = count of matches | Numbers above bars = total pairs scored",
    x = NULL,
    y = "Number of Matches"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold", size = 9),
    axis.text.x = element_text(size = 9)
  )
p_matches
ggsave(file.path(OUTPUT_DIR, "exact_matches_UPD_vs_RPD_by_model.png"),
       p_matches, width = 14, height = 10, dpi = 300)

cat("✅ UPD vs RPD match plot saved\n")

# =============================================================================
# 7. PLOT: EXACT AND ONE-WORD-OFF MATCHES (UPD vs RPD BY MODEL + SONNET SPD)
# =============================================================================
cat("\n🎨 Creating exact/one-word-off match plots...\n")
scores$model %>% table
# Prepare match data for UPD and RPD (all models except raw Sonnet 4)
match_data_main <- scores %>%
  filter(model %in% c("anthropic/claude-sonnet-4.5",
                     "google/gemini-2.5-pro",
                      "x-ai/grok-4")) %>%  # Exclude raw Sonnet 4
  group_by(model_clean) %>%
  summarise(
    n_total = n(),
    # UPD matches
    UPD_exact = sum(UPD_Exact_clean == 1, na.rm = TRUE),
    UPD_oneword = sum(UPD_OneWord_clean == 1, na.rm = TRUE),
    UPD_neither = n_total - UPD_exact - UPD_oneword,
    # RPD matches
    RPD_exact = sum(RPD_Exact_clean == 1, na.rm = TRUE),
    RPD_oneword = sum(RPD_OneWord_clean == 1, na.rm = TRUE),
    RPD_neither = n_total - RPD_exact - RPD_oneword,
    .groups = "drop"
  )

# Prepare Sonnet 4 SPD data (show as RPD in the plot)
sonnet_4_spd_data <- scores %>%
  filter(model == "claude-sonnet-4-20250514") %>%
  summarise(
    model_clean = "Sonnet 4.5 + SPD",  # Special label for this panel
    n_total = n(),
    # UPD - leave as 0 (no data)
    UPD_exact = 0,
    UPD_oneword = 0,
    UPD_neither = 0,
    # RPD will show SPD data
    RPD_exact = sum(SPD_Exact_clean == 1, na.rm = TRUE),
    RPD_oneword = sum(SPD_OneWord_clean == 1, na.rm = TRUE),
    RPD_neither = n_total - sum(SPD_Exact_clean == 1, na.rm = TRUE) - 
      sum(SPD_OneWord_clean == 1, na.rm = TRUE),
    .groups = "drop"
  )

# Combine all data
match_data_combined <- bind_rows(match_data_main, sonnet_4_spd_data)

# Pivot to long format for plotting
match_plot_data <- match_data_combined %>%
  
  pivot_longer(
    cols = c(UPD_neither, UPD_oneword, UPD_exact, 
             RPD_neither, RPD_oneword, RPD_exact),
    names_to = "metric",
    values_to = "count"
  ) %>%
  separate(metric, into = c("PD_type", "match_type"), sep = "_") %>%
  mutate(
    match_type = factor(match_type, 
                        levels = c("neither", "oneword", "exact"),
                        labels = c("Two-or-more-off", "One-word-off", "Exact")),
    PD_type = factor(PD_type, levels = c("UPD", "RPD"))
  )

# Calculate y-axis maximum for proper spacing
max_count <- max(match_plot_data %>%
                   group_by(model_clean, PD_type) %>%
                   summarise(total = sum(count), .groups = "drop") %>%
                   pull(total))

# Reorder models by descending count of "Two-or-more-off" matches
model_order <- match_plot_data %>%
  filter(match_type == "Two-or-more-off") %>%
  group_by(model_clean) %>%
  summarise(total_two_or_more = sum(count), .groups = "drop") %>%
  arrange(total_two_or_more) %>%
  pull(model_clean)

match_plot_data <- match_plot_data %>%
  mutate(model_clean = factor(model_clean, levels = model_order))

# Create faceted plot with expanded y-axis
p_matches <- ggplot(match_plot_data, 
                    aes(x = PD_type, y = count, fill = match_type)) +
  geom_bar(stat = "identity", position = "stack", width = 0.6) +
  # Add total count labels on top of bars (only if count > 0)
  geom_text(data = match_plot_data %>%
              group_by(model_clean, PD_type) %>%
              summarise(total = sum(count), .groups = "drop") %>%
              filter(total > 0),
            aes(x = PD_type, y = total, label = total, fill = NULL),
            vjust = -0.3, size = 3, color = "black") +
  # Add match type counts within bars (only for non-Neither)
  geom_text(data = match_plot_data %>% filter(match_type != "Neither"),
            aes(label = ifelse(count > 0, count, "")),
            position = position_stack(vjust = 0.5),
            size = 2.5, color = "white", fontface = "bold") +
  # Expand y-axis to show labels
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  facet_wrap(~ model_clean, ncol = 4) +
  scale_fill_manual(
    values = c("Exact" = "#31A354", 
               "One-word-off" = "#A1D99B",
               "Two-or-more-off" = "gray80"),
    name = "Match Type"
  ) +
  guides(fill = guide_legend(reverse = TRUE))+
  labs(
    title = "Exact and Near-exact Matches: UPD vs RPD by Model",
    subtitle = "Numbers on bars = count of matches | Numbers above bars = total pairs scored\nNote: 'Sonnet 4.5 + SPD' panel shows SPD (selection) results in RPD column",
    x = NULL,
    y = "Number of Matches"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold", size = 9),
    axis.text.x = element_text(size = 9),
    panel.spacing = unit(1, "lines")  # Add spacing between facets
  )
p_matches
ggsave(file.path(OUTPUT_DIR, "exact_matches_UPD_vs_RPD_by_model_top_models.png"),
       p_matches, width = 14, height = 10, dpi = 300)

cat("✅ UPD vs RPD match plot saved (including Sonnet 4.5 + SPD panel)\n")

# =============================================================================
# 8. PLOT: MODEL RANKINGS
# =============================================================================
# Compute ranks and pair counts
ranking_data <- scores %>%
  filter(model != "claude-sonnet-4-20250514") %>%
  select(pmid, gene_ID, model_clean, UPD_performance) %>%
  group_by(pmid, gene_ID) %>%
  mutate(rank = rank(-UPD_performance, ties.method = "average")) %>%
  ungroup() %>%
  group_by(model_clean) %>%
  summarise(
    mean_rank = mean(rank, na.rm = TRUE),
    sd_rank   = sd(rank, na.rm = TRUE),
    n_pairs   = sum(!is.na(UPD_performance)),  # count of valid pairs
    .groups = "drop"
  ) %>%
  arrange(mean_rank)

# Create plot
p_rank <- ggplot(ranking_data, aes(x = reorder(model_clean, mean_rank), 
                                   y = mean_rank)) +
  geom_boxplot(size = 3, color = "#2C7BB6") +
  geom_errorbar(aes(ymin = mean_rank - sd_rank, 
                    ymax = mean_rank + sd_rank),
                width = 0.2, color = "gray40") +
  geom_text(aes(label = sprintf("n=%d", n_pairs)), 
            vjust = -1.2, size = 3.2, color = "black") +  # <-- add counts
  scale_y_reverse() +
  labs(
    title = "Model Rankings by UPD Performance",
    subtitle = "Lower rank = better performance | Error bars show ±1 SD | n = number of paper-gene pairs",
    x = NULL,
    y = "Average Rank (1 = best)"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.minor = element_blank()
  )
p_rank
# Save
ggsave(file.path(OUTPUT_DIR, "model_rankings_UPD_with_counts.png"),
       p_rank, width = 10, height = 6, dpi = 300)

cat("✅ Ranking plot saved\n")

# Compute ranks and pair counts
ranking_data <- scores %>%
  filter(model != "claude-sonnet-4-20250514") %>%
  select(pmid, gene_ID, model_clean, RPD_performance) %>%
  group_by(pmid, gene_ID) %>%
  mutate(rank = rank(-RPD_performance, ties.method = "average")) %>%
  ungroup() %>%
  group_by(model_clean) %>%
  summarise(
    mean_rank = mean(rank, na.rm = TRUE),
    sd_rank   = sd(rank, na.rm = TRUE),
    n_pairs   = sum(!is.na(RPD_performance)),  # count of valid pairs
    .groups = "drop"
  ) %>%
  arrange(mean_rank)

# Create plot
p_rank <- ggplot(ranking_data, aes(x = reorder(model_clean, mean_rank), 
                                   y = mean_rank)) +
  geom_boxplot(size = 3, color = "#2C7BB6") +
  geom_errorbar(aes(ymin = mean_rank - sd_rank, 
                    ymax = mean_rank + sd_rank),
                width = 0.2, color = "gray40") +
  geom_text(aes(label = sprintf("n=%d", n_pairs)), 
            vjust = -1.2, size = 3.2, color = "black") +  # <-- add counts
  scale_y_reverse() +
  labs(
    title = "Model Rankings by RPD Performance",
    subtitle = "Lower rank = better performance | Error bars show ±1 SD | n = number of paper-gene pairs",
    x = NULL,
    y = "Average Rank (1 = best)"
  ) +
  theme_minimal(base_size = 20) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.minor = element_blank()
  )
p_rank
# Save
ggsave(file.path(OUTPUT_DIR, "model_rankings_RPD_with_counts.png"),
       p_rank, width = 10, height = 6, dpi = 300)

cat("✅ Ranking plot saved\n")



# =============================================================================
# MATCH RATES: RPD only, Sonnet 4 as reference, aligned with §2 colour scheme
# =============================================================================

# Same exclusions as performance plot
EXCLUDE_MODELS <- c("Llama 4 Scout", "DeepSeek v3.1", "DeepSeek v3.2")

# Build per-model match counts, handling Sonnet 4's SPD-as-RPD substitution
match_data_rpd <- scores %>%
  filter(!model_clean %in% EXCLUDE_MODELS) %>%
  mutate(
    # For Sonnet 4, use SPD columns as the RPD equivalent
    rpd_exact   = if_else(model_clean == "Sonnet 4", SPD_Exact_clean,   RPD_Exact_clean),
    rpd_oneword = if_else(model_clean == "Sonnet 4", SPD_OneWord_clean, RPD_OneWord_clean)
  ) %>%
  group_by(model_clean) %>%
  summarise(
    n_total       = n(),
    n_exact       = sum(rpd_exact == 1, na.rm = TRUE),
    # One-word-out should exclude exact matches (match §2 convention)
    n_oneword_only = sum(rpd_oneword == 1 & rpd_exact == 0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    exact_rate   = n_exact / n_total,
    oneword_rate = n_oneword_only / n_total
  )

# Preserve model order from the performance plot (model_order_rpd)
match_data_rpd$model_clean <- factor(match_data_rpd$model_clean,
                                     levels = model_order_rpd)

# Long format for stacking
match_long_rpd <- match_data_rpd %>%
  select(model_clean, n_total, exact_rate, oneword_rate) %>%
  pivot_longer(c(exact_rate, oneword_rate),
               names_to = "match_type", values_to = "rate") %>%
  mutate(
    match_type = factor(
      if_else(match_type == "exact_rate", "Exact match", "One-word-out"),
      levels = c("One-word-out", "Exact match")   # exact sits at the bottom
    )
  )

# Totals per bar (for the % label above the stack and n= annotation)
totals_rpd <- match_data_rpd %>%
  transmute(
    model_clean,
    total_rate = exact_rate + oneword_rate,
    n_total
  )

p_matches_rpd <- ggplot(match_long_rpd,
                        aes(x = model_clean, y = rate, fill = match_type)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = ifelse(rate > 0, sprintf("%.1f%%", rate * 100), "")),
            position = position_stack(vjust = 0.5),
            size = 6, colour = "white", fontface = "bold") +
  geom_text(data = totals_rpd %>% filter(total_rate > 0),
            aes(x = model_clean, y = total_rate,
                label = sprintf("%.1f%%\n(n=%d)", total_rate * 100, n_total)),
            vjust = -0.3, size = 8, fontface = "bold",
            inherit.aes = FALSE) +
  scale_fill_manual(values = c("Exact match"  = "#377EB8",
                               "One-word-out" = "#A6CEE3"),
                    name = NULL) +
  labs(
    # title    = "RPD Match Rates by Model",
    # subtitle = "Exact and one-word-out matches vs. curated gold-standard PDs",
    x = NULL,
    y = NULL #"Match rate"
  ) +
  theme_minimal(base_size = 32) +
  theme(
    axis.text.x     = element_text(angle = 30, hjust = 1, size = 28),
    legend.position = "bottom"
  ) +
  scale_y_continuous(labels = percent_format(),
                     expand = expansion(mult = c(0, 0.1)))+
  coord_cartesian(expand = TRUE, ylim = c(0,0.64))

p_matches_rpd

ggsave(file.path(OUTPUT_DIR, "match_rates_RPD_by_model.png"),
       p_matches_rpd, width = 10, height = 8, dpi = 300)

scores %>%
  filter(!model_clean %in% EXCLUDE_MODELS) %>%
  group_by(pmid, gene_ID) %>%
  summarise(n_models_NA = sum(is.na(SemSim_RPD_jaccard)),
            .groups = "drop") %>%
  filter(n_models_NA > 0) %>%
  arrange(desc(n_models_NA))
