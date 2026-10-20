# Harmonize multiple pipeline versions and select representative subset
# Handles different pipeline architectures and makes them comparable

library(tidyverse)

# Configuration
RANDOM_SEED <- 42
set.seed(RANDOM_SEED)

# --------------------------------------------------------------------------
# read in pipeline scores and keep only scores of interest
# --------------------------------------------------------------------------
# Define pipeline configurations
# Old 2-step pipeline: Summary (Sonnet 3.7) → PD generation (6 models)
# Compare RPD across 6 different PD generation models
old_data = read_csv(file = "./out/all_scores_to_date_07_10_25/GPT_4o_vs_4pt1_vs_4pt5pre_vsHaiku35_Sonnet37_Opus3_old_pipeline_summariesbysonnet37.csv"
) 
# keep only cols of interest
cols_to_keep_old = c("model", "pmid", "gene_ID", "species", "Official_Description", 
                     "RPD", "SemSim_RPD_jaccard", "SemSim_RPD_levenshtein", "SemSim_RPD_embed1_cosine")
old_data = old_data[, cols_to_keep_old]
old_data$pipeline = "no_verification"
# tidy model names
old_data$summary_model = "Sonnet3.7"
old_data$model <- gsub("claude-3-5-haiku-latest", "Haiku3.5", old_data$model)
old_data$model <- gsub("claude-3-7-sonnet-latest", "Sonnet3.7", old_data$model)
old_data$model <- gsub("claude-3-opus-latest", "Opus3", old_data$model)
old_data$model <- gsub("gpt-4.1-2025-04-14", "GPT4.1", old_data$model)
old_data$model <- gsub("gpt-4.5-preview-2025-02-27", "GPT4.5_preview", old_data$model)
old_data$model <- gsub("gpt-4o-2024-08-06", "GPT4o", old_data$model)
# generate unique ID
old_data$tag = paste(old_data$summary_model, old_data$model, old_data$pipeline, sep = "_" )

# New 3-step pipeline with verification: Summary + verify → Brainstorm → Select
# Compare UPD (rule-based selection)
v1_new_data = read_csv(file = "./out/all_scores_to_date_07_10_25/GPT4o_VS_Sonnet4_new_pipeline_bothsummaries_and_PDs.csv")

cols_to_keep_v1 = c("model", "pmid", "gene_ID", "species", "Official_Description.new", 
                     "UPD", "SemSim_UPD_jaccard", "SemSim_UPD_levenshtein", "SemSim_UPD_embed1_cosine")
v1_new_data = v1_new_data[, cols_to_keep_v1]
v1_new_data$pipeline = "summary&PDverification"
v1_new_data$model <- gsub("claude-sonnet-4-20250514", "Sonnet4", v1_new_data$model)
v1_new_data$model <- gsub("gpt-4o-2024-08-06", "GPT4o", v1_new_data$model)
v1_new_data$summary_model = v1_new_data$model
# Rename Official_Description.new to match
names(v1_new_data)[names(v1_new_data) == "Official_Description.new"] <- "Official_Description"
# generate unique ID
v1_new_data$tag = paste(v1_new_data$summary_model, v1_new_data$model, v1_new_data$pipeline, sep = "_" )

# Latest pipeline with GPT-5
v2_new_data = read_csv(file = "./out/all_scores_to_date_07_10_25/GPT5_new_pipeline_bothsummariesandPDs.csv")
cols_to_keep_v2 = c("model", "pmid", "gene_ID", "Official_Description", 
                    "UPD", "SemSim_UPD_jaccard", "SemSim_UPD_levenshtein", "SemSim_UPD_embed1_cosine")
v2_new_data = v2_new_data[, cols_to_keep_v2]
v2_new_data$pipeline = "summary&PDverification_with_pre-selection"
v2_new_data$model <- gsub("gpt-5", "GPT5", v2_new_data$model)
v2_new_data$summary_model = v2_new_data$model

# generate unique ID
v2_new_data$tag = paste(v2_new_data$summary_model, v2_new_data$model, v2_new_data$pipeline, sep = "_" )


# Create species lookup from combined old and v1 data
species_lookup <- bind_rows(
  old_data %>% select(pmid, gene_ID, species),
  v1_new_data %>% select(pmid, gene_ID, species)
) %>%
  distinct(pmid, gene_ID, .keep_all = TRUE)

# Add species to v2 data
v2_new_data <- v2_new_data %>%
  left_join(species_lookup, by = c("pmid", "gene_ID"))


# Check for missing species
n_missing_species <- sum(is.na(v2_new_data$species))
if (n_missing_species > 0) {
  cat(sprintf("  ⚠️  Warning: %d rows in v2 data have no species match\n", n_missing_species))
} else {
  cat("  ✓ All v2 rows have species information\n")
}


# --------------------------------------------------------------------------
# Compute exact match and one-word-off for all datasets
# --------------------------------------------------------------------------
cat("\nComputing exact match and one-word-off metrics...\n")

# Helper functions
exact_match <- function(a, b) {
  if (is.na(a) || is.na(b) || a == "" || b == "") return(NA)
  return(as.numeric(tolower(trimws(a)) == tolower(trimws(b))))
}

one_word_off <- function(a, b) {
  if (is.na(a) || is.na(b) || a == "" || b == "") return(NA)
  
  a_lower <- tolower(trimws(a))
  b_lower <- tolower(trimws(b))
  
  toks_a <- str_split(a_lower, "\\s+")[[1]]
  toks_b <- str_split(b_lower, "\\s+")[[1]]
  
  # If length difference > 1, can't be one word off
  if (abs(length(toks_a) - length(toks_b)) > 1) return(0)
  
  # Try removing each word from longer string
  if (length(toks_a) <= length(toks_b)) {
    short <- toks_a
    long <- toks_b
  } else {
    short <- toks_b
    long <- toks_a
  }
  
  for (i in seq_along(long)) {
    long_minus_one <- long[-i]
    if (identical(long_minus_one, short)) return(1)
  }
  
  return(0)
}

# Compute for old_data (RPD vs Official_Description)
cat("  → Computing for old pipeline (RPD)...\n")
old_data <- old_data %>%
  rowwise() %>%
  mutate(
    exact_match = exact_match(RPD, Official_Description),
    one_word_off = one_word_off(RPD, Official_Description)
  ) %>%
  ungroup()

# Compute for v1_new_data (UPD vs Official_Description)
cat("  → Computing for v1 pipeline (UPD)...\n")
v1_new_data <- v1_new_data %>%
  rowwise() %>%
  mutate(
    exact_match = exact_match(UPD, Official_Description),
    one_word_off = one_word_off(UPD, Official_Description)
  ) %>%
  ungroup()

# Compute for v2_new_data (UPD vs Official_Description)
cat("  → Computing for v2 pipeline (UPD)...\n")
v2_new_data <- v2_new_data %>%
  rowwise() %>%
  mutate(
    exact_match = exact_match(UPD, Official_Description),
    one_word_off = one_word_off(UPD, Official_Description)
  ) %>%
  ungroup()

cat("  ✓ Exact match and one-word-off computed for all datasets\n")


# --------------------------------------------------------------------------
# Standardize column names for harmonization
# --------------------------------------------------------------------------
cat("\nStandardizing column names...\n")

# Rename to common schema
old_data <- old_data %>%
  rename(
    generated_description = RPD,
    score_jaccard = SemSim_RPD_jaccard,
    score_levenshtein = SemSim_RPD_levenshtein,
    score_PubMedBERT_cosine = SemSim_RPD_embed1_cosine
  )

v1_new_data <- v1_new_data %>%
  rename(
    generated_description = UPD,
    score_jaccard = SemSim_UPD_jaccard,
    score_levenshtein = SemSim_UPD_levenshtein,
    score_PubMedBERT_cosine = SemSim_UPD_embed1_cosine
  )

v2_new_data <- v2_new_data %>%
  rename(
    generated_description = UPD,
    score_jaccard = SemSim_UPD_jaccard,
    score_levenshtein = SemSim_UPD_levenshtein,
    score_PubMedBERT_cosine = SemSim_UPD_embed1_cosine
  )

# --------------------------------------------------------------------------
# Combine all datasets
# --------------------------------------------------------------------------
cat("\nCombining all pipeline data...\n")

harmonized_df <- bind_rows(
  old_data,
  v1_new_data,
  v2_new_data
)

cat(sprintf("✓ Total rows combined: %d\n", nrow(harmonized_df)))
cat(sprintf("✓ Unique model tags: %d\n", length(unique(harmonized_df$tag))))
cat(sprintf("✓ Unique paper-gene pairs: %d\n\n", 
            length(unique(paste(harmonized_df$pmid, harmonized_df$gene_ID)))))

cat("Model tags included:\n")
print(sort(unique(harmonized_df$tag)))
cat("\n")

# --------------------------------------------------------------------------
# Filter to paper-gene pairs present in ALL 3 datasets
# --------------------------------------------------------------------------
# Count how many datasets each pair appears in
pair_dataset_counts <- harmonized_df %>%
  distinct(pmid, gene_ID, pipeline) %>%
  group_by(pmid, gene_ID) %>%
  summarise(n_datasets = n_distinct(pipeline), .groups = "drop")

cat("Distribution of pairs by dataset coverage:\n")
print(table(pair_dataset_counts$n_datasets))
cat("\n")

# Keep only pairs that appear in all 3 datasets
common_pairs <- pair_dataset_counts %>%
  filter(n_datasets == 3) %>%
  select(pmid, gene_ID)

cat(sprintf("Paper-gene pairs present in all 3 datasets: %d\n", nrow(common_pairs)))

# Filter harmonized data
harmonized_df <- harmonized_df %>%
  semi_join(common_pairs, by = c("pmid", "gene_ID"))

cat(sprintf("\nAfter filtering:\n"))
cat(sprintf("  Total rows: %d\n", nrow(harmonized_df)))
cat(sprintf("  Unique paper-gene pairs: %d\n", 
            length(unique(paste(harmonized_df$pmid, harmonized_df$gene_ID)))))
cat(sprintf("  Average models per pair: %.0f\n\n", 
            nrow(harmonized_df) / length(unique(paste(harmonized_df$pmid, harmonized_df$gene_ID)))))

# --------------------------------------------------------------------------
# Compute unified performance score
# --------------------------------------------------------------------------
cat("Computing unified performance scores...\n")

harmonized_df <- harmonized_df %>%
  mutate(
    model_performance = rowMeans(
      select(., score_jaccard, score_levenshtein, score_PubMedBERT_cosine), 
      na.rm = TRUE
    )
  )

cat(sprintf("Performance range: %.3f - %.3f\n\n",
            min(harmonized_df$model_performance, na.rm = TRUE),
            max(harmonized_df$model_performance, na.rm = TRUE)))

# --------------------------------------------------------------------------
# Compute statistics per paper-gene pair across all models
# --------------------------------------------------------------------------
cat("Computing inter-model statistics for paper-gene pairs...\n")

pair_stats <- harmonized_df %>%
  group_by(pmid, gene_ID) %>%
  summarise(
    n_models = n(),
    species = first(species),
    Official_Description = first(Official_Description),
    models_tested = paste(sort(unique(tag)), collapse = "; "),
    mean_performance = mean(model_performance, na.rm = TRUE),
    sd_performance = sd(model_performance, na.rm = TRUE),
    min_performance = min(model_performance, na.rm = TRUE),
    max_performance = max(model_performance, na.rm = TRUE),
    performance_range = max_performance - min_performance,
    cv_performance = sd_performance / mean_performance,
    # Also track exact matches
    n_exact_matches = sum(exact_match == 1, na.rm = TRUE),
    n_one_word_off = sum(one_word_off == 1, na.rm = TRUE),
    .groups = "drop"
  )

cat(sprintf("✓ Analyzed %d unique paper-gene pairs\n", nrow(pair_stats)))
cat(sprintf("  Average models per pair: %.1f\n", mean(pair_stats$n_models)))
cat(sprintf("  Performance range: %.3f - %.3f\n\n",
            min(pair_stats$mean_performance, na.rm = TRUE),
            max(pair_stats$mean_performance, na.rm = TRUE)))

# Add stats back to main data
harmonized_df <- harmonized_df %>%
  left_join(
    pair_stats %>% select(pmid, gene_ID, mean_performance, performance_range, 
                          n_models, n_exact_matches, n_one_word_off),
    by = c("pmid", "gene_ID")
  )

# --------------------------------------------------------------------------
# Categorize pairs by type
# --------------------------------------------------------------------------
cat("Categorizing pairs by type...\n")

HIGH_PERF_THRESHOLD <- quantile(pair_stats$mean_performance, 0.80, na.rm = TRUE)
LOW_PERF_THRESHOLD <- quantile(pair_stats$mean_performance, 0.20, na.rm = TRUE)
HIGH_VAR_THRESHOLD <- quantile(pair_stats$performance_range, 0.75, na.rm = TRUE)

cat(sprintf("  High performance threshold: %.3f\n", HIGH_PERF_THRESHOLD))
cat(sprintf("  Low performance threshold: %.3f\n", LOW_PERF_THRESHOLD))
cat(sprintf("  High variance threshold: %.3f\n\n", HIGH_VAR_THRESHOLD))

pair_stats <- pair_stats %>%
  mutate(
    pair_type = case_when(
      mean_performance >= HIGH_PERF_THRESHOLD & performance_range < HIGH_VAR_THRESHOLD ~ "Easy_Anchor",
      mean_performance <= LOW_PERF_THRESHOLD & performance_range < HIGH_VAR_THRESHOLD ~ "Hard_Anchor",
      performance_range >= HIGH_VAR_THRESHOLD ~ "Discriminative",
      TRUE ~ "Medium"
    ),
    difficulty = 1 - mean_performance,
    difficulty_tertile = cut(
      difficulty,
      breaks = quantile(difficulty, probs = seq(0, 1, 1/3), na.rm = TRUE),
      labels = c("Easy", "Medium", "Hard"),
      include.lowest = TRUE
    )
  )

cat("Distribution of pair types:\n")
print(table(pair_stats$pair_type))
cat("\n")

cat("Cross-tabulation: pair type × difficulty:\n")
print(table(pair_stats$pair_type, pair_stats$difficulty_tertile))
cat("\n")

# --------------------------------------------------------------------------
# Analyze paper reuse for cost optimization
# --------------------------------------------------------------------------
cat("═══════════════════════════════════════════════════════════════\n")
cat("ANALYZING PAPER REUSE POTENTIAL (COST OPTIMIZATION)\n")
cat("═══════════════════════════════════════════════════════════════\n\n")

# Count genes per paper
genes_per_paper <- pair_stats %>%
  group_by(pmid) %>%
  summarise(
    n_genes = n(),
    gene_IDs = paste(gene_ID, collapse = ", "),
    .groups = "drop"
  ) %>%
  arrange(desc(n_genes))

cat("Distribution of genes per paper:\n")
print(table(genes_per_paper$n_genes))
cat("\n")

cat("Papers with multiple genes (top 10):\n")
print(head(genes_per_paper %>% filter(n_genes > 1), 10))
cat("\n")

n_papers_with_multiple <- sum(genes_per_paper$n_genes > 1)
n_reusable_pairs <- sum(genes_per_paper$n_genes[genes_per_paper$n_genes > 1])

cat(sprintf("Papers with multiple genes: %d\n", n_papers_with_multiple))
cat(sprintf("Total reusable pairs from these papers: %d\n", n_reusable_pairs))
cat(sprintf("Cost reduction potential: %.1f%%\n\n", 
            (n_reusable_pairs / nrow(pair_stats)) * 100))

# Add paper-level stats to pair_stats
pair_stats <- pair_stats %>%
  left_join(
    genes_per_paper %>% select(pmid, n_genes_in_paper = n_genes),
    by = "pmid"
  )

# --------------------------------------------------------------------------
# Calculate optimal subset size
# --------------------------------------------------------------------------
cat("═══════════════════════════════════════════════════════════════\n")
cat("CALCULATING OPTIMAL SUBSET SIZE\n")
cat("═══════════════════════════════════════════════════════════════\n\n")

n_pairs <- nrow(pair_stats)
n_unique_papers <- length(unique(pair_stats$pmid))

cat(sprintf("Total available paper-gene pairs: %d\n", n_pairs))
cat(sprintf("Unique papers: %d\n\n", n_unique_papers))

# Calculate optimal size considering cost
# Target: 15-25% of pairs, but prefer papers with multiple genes
OPTIMAL_SIZE <- if (n_pairs <= 30) {
  max(12, ceiling(n_pairs * 0.40))
} else if (n_pairs <= 50) {
  ceiling(n_pairs * 0.30)
} else {
  min(30, ceiling(n_pairs * 0.20))
}

cat(sprintf("🎯 RECOMMENDED SUBSET SIZE: %d pairs (%.1f%% of total)\n", 
            OPTIMAL_SIZE, OPTIMAL_SIZE/n_pairs*100))

# Estimate actual paper cost
# If we prioritize multi-gene papers, how many unique papers needed?
max_possible_savings <- sum(genes_per_paper$n_genes[genes_per_paper$n_genes > 1])
if (max_possible_savings >= OPTIMAL_SIZE) {
  estimated_papers_needed <- ceiling(OPTIMAL_SIZE * 0.5)  # optimistic if we pick well
} else {
  estimated_papers_needed <- ceiling(OPTIMAL_SIZE * 0.8)  # more realistic
}

cat(sprintf("📄 Estimated unique papers needed: %d-%d (%.0f%% cost reduction)\n\n", 
            estimated_papers_needed, 
            min(OPTIMAL_SIZE, n_unique_papers),
            (1 - estimated_papers_needed/OPTIMAL_SIZE) * 100))

N_SUBSET <- OPTIMAL_SIZE

# --------------------------------------------------------------------------
# Allocation strategy
# --------------------------------------------------------------------------
cat("═══════════════════════════════════════════════════════════════\n")
cat("ALLOCATION STRATEGY\n")
cat("═══════════════════════════════════════════════════════════════\n\n")

type_counts <- table(pair_stats$pair_type)
cat("Available pairs by type:\n")
print(type_counts)
cat("\n")

allocation <- data.frame(
  Type = names(type_counts),
  Available = as.numeric(type_counts),
  Target_Pct = c(
    Discriminative = 0.35,
    Easy_Anchor = 0.25,
    Hard_Anchor = 0.25,
    Medium = 0.15
  )[names(type_counts)],
  stringsAsFactors = FALSE
)

allocation <- allocation %>%
  mutate(
    Target_N = round(Target_Pct * N_SUBSET),
    Actual_N = pmin(Target_N, Available)
  )

# Redistribute shortfall
shortfall <- N_SUBSET - sum(allocation$Actual_N)
if (shortfall > 0) {
  surplus_types <- allocation %>% 
    filter(Available > Actual_N) %>%
    arrange(desc(Available - Actual_N))
  
  if (nrow(surplus_types) > 0) {
    allocation$Actual_N[allocation$Type == surplus_types$Type[1]] <- 
      allocation$Actual_N[allocation$Type == surplus_types$Type[1]] + shortfall
  }
}

cat("Allocation plan:\n")
print(allocation %>% select(Type, Available, Target_Pct, Actual_N))
cat("\n")

# --------------------------------------------------------------------------
# Select representative pairs (with cost-aware strategy)
# --------------------------------------------------------------------------
cat("═══════════════════════════════════════════════════════════════\n")
cat("SELECTING REPRESENTATIVE PAIRS (COST-OPTIMIZED)\n")
cat("═══════════════════════════════════════════════════════════════\n\n")

selected_pairs <- data.frame()

for (i in 1:nrow(allocation)) {
  type <- allocation$Type[i]
  n_sample <- allocation$Actual_N[i]
  
  if (n_sample == 0) next
  
  type_data <- pair_stats %>% filter(pair_type == type)
  
  if (type == "Easy_Anchor") {
    # Highest performing, lowest variance
    # PREFER papers with multiple genes (sort by n_genes_in_paper descending)
    type_data <- type_data %>%
      arrange(desc(n_genes_in_paper), desc(mean_performance), performance_range)
    selected <- type_data[1:min(n_sample, nrow(type_data)), ]
    cat(sprintf("  Easy anchors: selected top %d by performance (favoring multi-gene papers)\n", nrow(selected)))
    
  } else if (type == "Hard_Anchor") {
    # Lowest performing, lowest variance
    # PREFER papers with multiple genes
    type_data <- type_data %>%
      arrange(desc(n_genes_in_paper), mean_performance, performance_range)
    selected <- type_data[1:min(n_sample, nrow(type_data)), ]
    cat(sprintf("  Hard anchors: selected bottom %d by performance (favoring multi-gene papers)\n", nrow(selected)))
    
  } else if (type == "Discriminative") {
    # Maximize variance, spread across difficulty
    # PREFER papers with multiple genes within each difficulty tertile
    n_per_tertile <- ceiling(n_sample / 3)
    selected <- type_data %>%
      group_by(difficulty_tertile) %>%
      arrange(desc(n_genes_in_paper), desc(performance_range)) %>%
      slice_head(n = n_per_tertile) %>%
      ungroup() %>%
      slice_head(n = n_sample)
    cat(sprintf("  Discriminative: selected %d with highest variance (favoring multi-gene papers)\n", 
                nrow(selected)))
    
  } else {  # Medium
    # PREFER papers with multiple genes
    selected <- type_data %>%
      arrange(desc(n_genes_in_paper), desc(performance_range)) %>%
      slice_head(n = n_sample)
    cat(sprintf("  Medium: selected %d with moderate characteristics (favoring multi-gene papers)\n", nrow(selected)))
  }
  
  selected_pairs <- bind_rows(selected_pairs, selected)
}

cat("\n✓ Selection complete!\n\n")

# Calculate actual cost savings
n_unique_papers_selected <- length(unique(selected_pairs$pmid))
cost_reduction <- (1 - n_unique_papers_selected / nrow(selected_pairs)) * 100

cat(sprintf("💰 COST ANALYSIS:\n"))
cat(sprintf("   Selected pairs: %d\n", nrow(selected_pairs)))
cat(sprintf("   Unique papers needed: %d\n", n_unique_papers_selected))
cat(sprintf("   Cost reduction: %.1f%%\n\n", cost_reduction))

cat("Papers with multiple selected genes:\n")
multi_gene_papers <- selected_pairs %>%
  group_by(pmid) %>%
  summarise(
    n_selected_genes = n(),
    genes = paste(gene_ID, collapse = ", "),
    .groups = "drop"
  ) %>%
  filter(n_selected_genes > 1) %>%
  arrange(desc(n_selected_genes))

if (nrow(multi_gene_papers) > 0) {
  print(multi_gene_papers)
} else {
  cat("  (No papers with multiple genes in subset)\n")
}
cat("\n")

cat("Final selection by type:\n")
print(table(selected_pairs$pair_type))
cat("\n")

cat("Final selection by difficulty:\n")
print(table(selected_pairs$difficulty_tertile))
cat("\n")

# --------------------------------------------------------------------------
# Get full data for selected pairs
# --------------------------------------------------------------------------
subset_df <- harmonized_df %>%
  semi_join(selected_pairs, by = c("pmid", "gene_ID")) %>%
  arrange(pmid, gene_ID, tag)

# Add pair type info
subset_df <- subset_df %>%
  left_join(
    selected_pairs %>% select(pmid, gene_ID, pair_type, difficulty_tertile),
    by = c("pmid", "gene_ID")
  )

# --------------------------------------------------------------------------
# Detailed summary
# --------------------------------------------------------------------------
cat("═══════════════════════════════════════════════════════════════\n")
cat("║            HARMONIZED SUBSET SUMMARY                        ║\n")
cat("═══════════════════════════════════════════════════════════════\n\n")

cat(sprintf("Selected: %d paper-gene pairs\n", nrow(selected_pairs)))
cat(sprintf("Total rows (all models × pairs): %d\n\n", nrow(subset_df)))

cat("Breakdown by pair type:\n")
type_breakdown <- selected_pairs %>%
  group_by(pair_type) %>%
  summarise(
    Count = n(),
    Mean_Perf = mean(mean_performance),
    SD_Perf = sd(mean_performance),
    Mean_Range = mean(performance_range),
    Max_Range = max(performance_range),
    Exact_Matches = sum(n_exact_matches > 0),
    .groups = "drop"
  ) %>%
  arrange(desc(Mean_Perf))

print(type_breakdown)
cat("\n")

cat("Selected pairs (key information):\n")
selected_display <- selected_pairs %>%
  select(pair_type, difficulty_tertile, pmid, gene_ID, species,
         n_models, mean_performance, performance_range, 
         n_exact_matches, n_one_word_off) %>%
  arrange(pair_type, desc(mean_performance))

print(selected_display)
cat("\n")

cat("Model representation in selected subset:\n")
model_counts <- subset_df %>%
  group_by(tag) %>%
  summarise(n_pairs = n(), .groups = "drop") %>%
  arrange(desc(n_pairs))
print(model_counts)
cat("\n")

# --------------------------------------------------------------------------
# Save outputs
# --------------------------------------------------------------------------
cat("═══════════════════════════════════════════════════════════════\n")
cat("SAVING OUTPUTS\n")
cat("═══════════════════════════════════════════════════════════════\n\n")

output_dir <- "./out/all_scores_to_date_07_10_25/plots"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Save full harmonized subset
output_file <- file.path(output_dir, "harmonized_subset_full.csv")
write_csv(subset_df, output_file)
cat(sprintf("✅ Full harmonized subset: %s\n", output_file))

# Save pair-level summary
pair_summary_file <- file.path(output_dir, "harmonized_subset_pair_summary.csv")
write_csv(selected_pairs, pair_summary_file)
cat(sprintf("✅ Pair summary: %s\n", pair_summary_file))

# Save complete harmonized dataset
full_harmonized_file <- file.path(output_dir, "all_pipelines_harmonized.csv")
write_csv(harmonized_df, full_harmonized_file)
cat(sprintf("✅ Complete harmonized data: %s\n", full_harmonized_file))

# --------------------------------------------------------------------------
# Visualizations
# --------------------------------------------------------------------------
cat("\n═══════════════════════════════════════════════════════════════\n")
cat("GENERATING VISUALIZATIONS\n")
cat("═══════════════════════════════════════════════════════════════\n\n")

library(ggplot2)

# Plot 1: Selection strategy
p1 <- ggplot(pair_stats, aes(x = mean_performance, y = performance_range)) +
  geom_point(aes(color = pair_type), alpha = 0.3, size = 2) +
  geom_point(data = selected_pairs, 
             aes(x = mean_performance, y = performance_range, color = pair_type),
             size = 4, alpha = 0.8, shape = 1, stroke = 1.5) +
  geom_vline(xintercept = HIGH_PERF_THRESHOLD, linetype = "dashed", alpha = 0.5) +
  geom_vline(xintercept = LOW_PERF_THRESHOLD, linetype = "dashed", alpha = 0.5) +
  geom_hline(yintercept = HIGH_VAR_THRESHOLD, linetype = "dashed", alpha = 0.5) +
  labs(
    title = "Harmonized Pipeline Selection: Anchors + Discriminative Cases",
    subtitle = "Circles = selected pairs | Comparing RPD (old) vs UPD (new pipelines)",
    x = "Mean Performance Across All Models & Pipelines",
    y = "Performance Range (Variance)",
    color = "Pair Type"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave(file.path(output_dir, "selection_strategy.png"), 
       p1, width = 12, height = 8)
cat("✅ Selection strategy plot\n")

# Plot 2: Model trajectories (ordered by overall performance)
# First, calculate overall model performance ranking
model_order <- subset_df %>%
  group_by(tag) %>%
  summarise(overall_performance = mean(model_performance, na.rm = TRUE),
            .groups = "drop") %>%
  arrange(overall_performance) %>%
  pull(tag)

# Convert tag to factor with this ordering
subset_df_ordered <- subset_df %>%
  mutate(tag = factor(tag, levels = model_order))

p2 <- ggplot(subset_df_ordered, 
             aes(x = tag, 
                 y = model_performance, 
                 group = paste(pmid, gene_ID),
                 color = pair_type)) +
  geom_line(alpha = 0.4, linewidth = 0.6) +
  geom_point(size = 1.5, alpha = 0.6) +
  facet_wrap(~ pair_type, ncol = 2) +
  labs(
    title = "Model Performance Trajectories by Pair Type",
    subtitle = "Each line = one paper-gene pair | Models ordered worst → best (left to right)",
    x = "Model Configuration (ordered by overall performance)",
    y = "Performance Score",
    color = "Pair Type"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
    legend.position = "none"
  )
p2
ggsave(file.path(output_dir, "model_trajectories.png"), 
       p2, width = 16, height = 10)
cat("✅ Model trajectory plot\n")

# Plot 3: Performance by pipeline (best model combo only)
# For each pipeline, find the best-performing model configuration
best_per_pipeline <- harmonized_df %>%
  group_by(pipeline, tag) %>%
  summarise(avg_performance = mean(model_performance, na.rm = TRUE),
            .groups = "drop") %>%
  group_by(pipeline) %>%
  slice_max(avg_performance, n = 1) %>%
  ungroup()

cat("Best performing model per pipeline:\n")
print(best_per_pipeline %>% select(pipeline, tag, avg_performance))
cat("\n")

# Filter to only these best configurations
harmonized_df_best <- harmonized_df %>%
  semi_join(best_per_pipeline, by = c("pipeline", "tag"))

subset_df_best <- subset_df %>%
  semi_join(best_per_pipeline, by = c("pipeline", "tag"))

p3 <- ggplot(harmonized_df_best, aes(x = pipeline, y = model_performance, fill = pipeline)) +
  geom_boxplot(alpha = 0.7) +
  geom_point(data = subset_df_best, 
             aes(x = pipeline, y = model_performance),
             color = "red", alpha = 0.5, size = 2) +
  geom_text(data = best_per_pipeline,
            aes(x = pipeline, y = -Inf, label = tag),
            vjust = -0.5, size = 3, angle = 0, hjust = 0.5) +
  labs(
    title = "Performance by Pipeline Version (Best Model Configuration Only)",
    subtitle = "Comparing best-performing model from each pipeline | Red points = selected pairs",
    x = "Pipeline Version",
    y = "Performance Score"
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.margin = margin(b = 40)  # Extra space for model labels
  )
p3
ggsave(file.path(output_dir, "pipeline_comparison_best_models.png"), 
       p3, width = 10, height = 6)
cat("✅ Pipeline comparison plot (best models)\n")

# Plot 4: Exact and one-word-off matches by model tag (stacked %)
# Calculate match statistics per model tag (one value per pair)
match_stats <- subset_df %>%
  distinct(tag, pmid, gene_ID, .keep_all = TRUE) %>%  # One row per model-pair combo
  group_by(tag) %>%
  summarise(
    n_total = n(),
    n_exact = sum(exact_match == 1, na.rm = TRUE),
    n_one_word = sum(one_word_off == 1 & exact_match != 1, na.rm = TRUE),  # Exclude if already exact
    .groups = "drop"
  ) %>%
  mutate(
    pct_exact = (n_exact / n_total) * 100,
    pct_one_word = (n_one_word / n_total) * 100,
    pct_neither = 100 - pct_exact - pct_one_word
  ) %>%
  pivot_longer(
    cols = c(pct_neither, pct_one_word, pct_exact),
    names_to = "match_type",
    values_to = "percentage"
  ) %>%
  mutate(
    match_type = factor(match_type, 
                        levels = c("pct_neither", "pct_one_word", "pct_exact"),
                        labels = c("Neither", "One-word-off", "Exact Match"))
  )

# Calculate sorting value for each tag
tag_order <- match_stats %>%
  filter(match_type %in% c("Exact Match", "One-word-off")) %>%
  group_by(tag) %>%
  summarise(total_good = sum(percentage), .groups = "drop") %>%
  arrange(total_good) %>%
  pull(tag)

match_stats$tag <- factor(match_stats$tag, levels = tag_order)

p4 <- ggplot(match_stats, 
             aes(x = tag, y = percentage, fill = match_type)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(
    values = c("Exact Match" = "darkgreen", 
               "One-word-off" = "lightgreen", 
               "Neither" = "gray80"),
    name = "Match Type"
  ) +
  labs(
    title = "Exact and One-Word-Off Match Rates by Model",
    subtitle = "Percentage of paper-gene pairs in selected subset",
    x = "Model Configuration (ordered by match rate)",
    y = "Percentage (%)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
    legend.position = "bottom"
  )
p4
ggsave(file.path(output_dir, "exact_matches_by_model.png"), 
       p4, width = 12, height = 6)

cat("✅ Exact matches plot\n")


# Plot 4b: Exact and one-word-off matches using CLEAN (lemmatized) versions
# Only v1 and v2 have these metrics

v1_clean_matches <- read_csv("./out/all_scores_to_date_07_10_25/GPT4o_VS_Sonnet4_new_pipeline_bothsummaries_and_PDs.csv") %>%
  select(model, pmid, gene_ID, UPD_Exact_clean, UPD_OneWord_clean) %>%
  mutate(
    model = case_when(
      model == "claude-sonnet-4-20250514" ~ "Sonnet4",
      model == "gpt-4o-2024-08-06" ~ "GPT4o",
      TRUE ~ model
    ),
    summary_model = model,
    pipeline = "summary&PDverification",
    tag = paste(summary_model, model, pipeline, sep = "_"),
    exact_match_clean = UPD_Exact_clean,
    one_word_off_clean = UPD_OneWord_clean
  ) %>%
  select(pmid, gene_ID, tag, exact_match_clean, one_word_off_clean)

v2_clean_matches <- read_csv("./out/all_scores_to_date_07_10_25/GPT5_new_pipeline_bothsummariesandPDs.csv") %>%
  select(model, pmid, gene_ID, UPD_Exact_clean, UPD_OneWord_clean) %>%
  mutate(
    model = gsub("gpt-5", "GPT5", model),
    summary_model = model,
    pipeline = "summary&PDverification_with_pre-selection",
    tag = paste(summary_model, model, pipeline, sep = "_"),
    exact_match_clean = UPD_Exact_clean,
    one_word_off_clean = UPD_OneWord_clean
  ) %>%
  select(pmid, gene_ID, tag, exact_match_clean, one_word_off_clean)

# Combine v1 and v2 only
all_clean_matches <- bind_rows(
  v1_clean_matches,
  v2_clean_matches
)

# Join with subset to get only selected pairs
subset_with_clean_matches <- subset_df %>%
  filter(pipeline %in% c("summary&PDverification", "summary&PDverification_with_pre-selection")) %>%
  select(pmid, gene_ID, tag, pair_type) %>%
  distinct() %>%
  left_join(all_clean_matches, by = c("pmid", "gene_ID", "tag"))

# Calculate match statistics using clean versions
match_stats_clean <- subset_with_clean_matches %>%
  group_by(tag) %>%
  summarise(
    n_total = n(),
    n_exact = sum(exact_match_clean == 1, na.rm = TRUE),
    n_one_word = sum(one_word_off_clean == 1 & exact_match_clean != 1, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    pct_exact = (n_exact / n_total) * 100,
    pct_one_word = (n_one_word / n_total) * 100,
    pct_neither = 100 - pct_exact - pct_one_word
  ) %>%
  pivot_longer(
    cols = c(pct_neither, pct_one_word, pct_exact),
    names_to = "match_type",
    values_to = "percentage"
  ) %>%
  mutate(
    match_type = factor(match_type, 
                        levels = c("pct_neither", "pct_one_word", "pct_exact"),
                        labels = c("Neither", "One-word-off", "Exact Match"))
  )

# Order tags by combined match rate
tag_order_clean <- match_stats_clean %>%
  filter(match_type %in% c("Exact Match", "One-word-off")) %>%
  group_by(tag) %>%
  summarise(total_good = sum(percentage), .groups = "drop") %>%
  arrange(total_good) %>%
  pull(tag)

match_stats_clean$tag <- factor(match_stats_clean$tag, levels = tag_order_clean)

p4_clean <- ggplot(match_stats_clean, 
                   aes(x = tag, y = percentage, fill = match_type)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_manual(
    values = c("Exact Match" = "darkgreen", 
               "One-word-off" = "lightgreen", 
               "Neither" = "gray80"),
    name = "Match Type"
  ) +
  labs(
    title = "Exact and One-Word-Off Match Rates (Lemmatized Text)",
    subtitle = "New pipelines only (v1 & v2) | Based on cleaned/lemmatized versions",
    x = "Model Configuration (ordered by match rate)",
    y = "Percentage (%)"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
    legend.position = "bottom"
  )
p4_clean
ggsave(file.path(output_dir, "exact_matches_by_model_clean_newpipelines.png"), 
       p4_clean, width = 10, height = 6)
cat("✅ Exact matches plot (clean/lemmatized, new pipelines only)\n")
# --------------------------------------------------------------------------
# NEW: Paper-level analysis for multi-gene papers
# --------------------------------------------------------------------------
cat("\nGenerating paper-level analysis plots...\n")

# Compute paper-level statistics across all pairs (not just selected)
paper_level_stats <- harmonized_df %>%
  group_by(pmid) %>%
  summarise(
    n_genes = n_distinct(gene_ID),
    n_models = n_distinct(tag),
    mean_performance = mean(model_performance, na.rm = TRUE),
    sd_performance = sd(model_performance, na.rm = TRUE),
    min_performance = min(model_performance, na.rm = TRUE),
    max_performance = max(model_performance, na.rm = TRUE),
    species = first(species),
    .groups = "drop"
  ) %>%
  mutate(
    is_selected = pmid %in% selected_pairs$pmid,
    multi_gene = n_genes > 1
  )

# Plot 5: Paper-level performance for multi-gene papers
multi_gene_papers_data <- paper_level_stats %>%
  filter(multi_gene)

if (nrow(multi_gene_papers_data) > 0) {
  p5 <- ggplot(multi_gene_papers_data, 
               aes(x = reorder(pmid, mean_performance), 
                   y = mean_performance,
                   fill = is_selected)) +
    geom_bar(stat = "identity", alpha = 0.7) +
    geom_errorbar(aes(ymin = min_performance, ymax = max_performance),
                  width = 0.3, alpha = 0.6) +
    geom_text(aes(label = n_genes), vjust = -0.5, size = 3) +
    scale_fill_manual(values = c("TRUE" = "darkred", "FALSE" = "gray70"),
                      labels = c("Not Selected", "Selected")) +
    labs(
      title = "Paper-Level Performance for Multi-Gene Papers",
      subtitle = "Bars = mean performance | Error bars = min-max range | Numbers = gene count",
      x = "PMID",
      y = "Performance Score",
      fill = "Selection Status"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
      legend.position = "bottom"
    )
  p5
  ggsave(file.path(output_dir, "paper_level_performance_multigene.png"), 
         p5, width = 14, height = 6)
  cat("✅ Multi-gene paper performance plot\n")
}

# Plot 6: Gene-level variation within papers (for selected multi-gene papers)
selected_multi_gene_pmids <- selected_pairs %>%
  group_by(pmid) %>%
  filter(n() > 1) %>%
  pull(pmid) %>%
  unique()

if (length(selected_multi_gene_pmids) > 0) {
  multi_gene_subset_data <- subset_df %>%
    filter(pmid %in% selected_multi_gene_pmids)
  
  # Find best-performing tag for each gene (only if no ties)
  best_tags <- multi_gene_subset_data %>%
    group_by(pmid, gene_ID) %>%
    arrange(desc(model_performance)) %>%
    slice_head(n = 2) %>%  # Get top 2
    summarise(
      best_tag = first(tag),
      best_performance = first(model_performance),
      second_performance = ifelse(n() > 1, last(model_performance), NA),
      has_tie = !is.na(second_performance) && abs(best_performance - second_performance) < 0.001,
      .groups = "drop"
    ) %>%
    filter(!has_tie) %>%  # Only keep where there's a clear winner
    mutate(
      # Shorten tag names for display
      best_tag_short = gsub("_summary&PDverification.*", "", best_tag),
      best_tag_short = gsub("_no_verification", "", best_tag_short)
    )
  
  # Add best tag info to plot data
  multi_gene_subset_data <- multi_gene_subset_data %>%
    left_join(
      best_tags %>% select(pmid, gene_ID, best_tag_short, best_performance),
      by = c("pmid", "gene_ID")
    )
  # Calculate y-axis limits with padding for labels
  y_max <- max(multi_gene_subset_data$model_performance, na.rm = TRUE)
  y_min <- min(multi_gene_subset_data$model_performance, na.rm = TRUE)
  y_range <- y_max - y_min
  y_limit_max <- y_max + (y_range * 0.15)  # Add 15% padding at top for labels
  
  p6 <- ggplot(multi_gene_subset_data,
               aes(x = gene_ID, y = model_performance, fill = gene_ID)) +
    geom_boxplot(alpha = 0.7) +
    # Add best tag label at the top of each boxplot
    geom_text(data = multi_gene_subset_data %>% 
                distinct(pmid, gene_ID, best_tag_short, best_performance) %>%
                filter(!is.na(best_tag_short)),
              aes(x = gene_ID, y = best_performance, label = best_tag_short),
              vjust = -0.5, size = 2.5, fontface = "bold", color = "darkblue") +
    facet_wrap(~ pmid, scales = "free_x", ncol = 3) +
    coord_cartesian(ylim = c(y_min, y_limit_max)) +  # Expand y-axis for labels
    labs(
      title = "Gene-Level Performance Variation Within Selected Multi-Gene Papers",
      subtitle = "Each box = one gene's performance across all models | Blue labels = best model (if clear winner)",
      x = "Gene ID",
      y = "Performance Score"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
      legend.position = "none",
      strip.text = element_text(size = 8, face = "bold")
    )
  p6
  ggsave(file.path(output_dir, "gene_variation_within_papers_withTOP.png"), 
         p6, width = 16, height = 10)
  cat("✅ Gene-level variation within papers plot\n")
}
# Plot 7: Identify challenging papers (low mean, high variance)
p7 <- ggplot(paper_level_stats, 
             aes(x = mean_performance, y = sd_performance)) +
  geom_point(aes(color = multi_gene, size = n_genes), alpha = 0.6) +
  geom_point(data = paper_level_stats %>% filter(is_selected),
             aes(x = mean_performance, y = sd_performance),
             shape = 1, size = 6, stroke = 1.5, color = "red") +
  geom_text(data = paper_level_stats %>% 
              filter(mean_performance < quantile(mean_performance, 0.2) | 
                       sd_performance > quantile(sd_performance, 0.8, na.rm = TRUE)),
            aes(label = pmid), 
            size = 2.5, vjust = -1, hjust = 0.5) +
  scale_size_continuous(range = c(2, 8)) +
  scale_color_manual(values = c("TRUE" = "darkblue", "FALSE" = "gray60"),
                     labels = c("Single Gene", "Multi-Gene")) +
  labs(
    title = "Identifying Challenging Papers",
    subtitle = "Red circles = selected papers | Labels = most challenging papers",
    x = "Mean Performance Across All Genes & Models",
    y = "Performance Variability (SD)",
    color = "Paper Type",
    size = "Gene Count"
  ) +
  theme_minimal() +
  theme(legend.position = "right")
p7
ggsave(file.path(output_dir, "challenging_papers_identification.png"), 
       p7, width = 12, height = 8)
cat("✅ Challenging papers identification plot\n")

# Plot 8: Heatmap of paper × model performance (for selected papers)
if (nrow(selected_pairs) > 0) {
  paper_model_matrix <- subset_df %>%
    group_by(pmid, tag) %>%
    summarise(avg_performance = mean(model_performance, na.rm = TRUE),
              .groups = "drop") %>%
    mutate(pmid = as.character(pmid))  # Convert to character first
  
  # Order PMIDs by average performance (worst to best)
  pmid_order <- paper_model_matrix %>%
    group_by(pmid) %>%
    summarise(avg = mean(avg_performance), .groups = "drop") %>%
    arrange(avg) %>%
    pull(pmid)
  
  paper_model_matrix$pmid <- factor(paper_model_matrix$pmid, levels = pmid_order)
  
  p8 <- ggplot(paper_model_matrix,
               aes(x = tag, y = pmid, fill = avg_performance)) +
    geom_tile(color = "white", linewidth = 0.5) +
    scale_fill_gradient2(low = "red", mid = "yellow", high = "darkgreen",
                         midpoint = median(paper_model_matrix$avg_performance),
                         name = "Performance") +
    labs(
      title = "Paper × Model Performance Heatmap (Selected Subset)",
      subtitle = "Reveals papers with consistent challenges across models (red rows)",
      x = "Model Configuration",
      y = "PMID"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7),
      axis.text.y = element_text(size = 6)
    )
  p8
  ggsave(file.path(output_dir, "paper_model_heatmap.png"), 
         p8, width = 14, height = max(8, nrow(selected_pairs) * 0.3))
  cat("✅ Paper × model heatmap\n")
}

# Save paper-level statistics
paper_stats_file <- file.path(output_dir, "paper_level_statistics.csv")
write_csv(paper_level_stats, paper_stats_file)
cat(sprintf("✅ Paper-level statistics saved to: %s\n", paper_stats_file))
