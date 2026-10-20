# disagreement_analysis.R
# Builds two outputs from low_scorers_review_annotated.csv, whose labels were
# assigned by Claude Opus 4.8 and verified by JT on a blind sample of 100:
#   (a) low_scorers_disagreements_worklist.csv  - the No + Review rows for manual curation
#   (b) low_scorers_disagreement_theme_summary.csv - No/Review grouped by theme
# and writes plots/ summarising the agreement + hierarchy results.
# Self-contained: run from this directory (paths are relative).

suppressMessages({
  library(tidyverse)
  library(scales)
})
have_patchwork <- requireNamespace("patchwork", quietly = TRUE)

d <- read_csv("low_scorers_review_annotated.csv", show_col_types = FALSE)

hier_lvls <- c("author_suggested", "specific_function", "structure_or_domain",
               "generic_function", "unknown_function_or_domain")
agree_cols <- c(Yes = "#2c7fb8", Review = "#f0b429", No = "#d7301f")

d <- d %>% mutate(
  LLM_and_groundTruth_agreement = factor(LLM_and_groundTruth_agreement,
                                         levels = c("Yes", "Review", "No")),
  LLM_hierarchy         = factor(LLM_hierarchy, levels = hier_lvls),
  GroundTruth_hierarchy = factor(GroundTruth_hierarchy, levels = hier_lvls))

## ---------------------------------------------------------------------------
## theme assignment for the disagreements (rule-based on failure_type + note)
## ---------------------------------------------------------------------------
note_has <- function(x, pat) str_detect(str_to_lower(x), pat)
assign_theme <- function(failure_type, note) {
  case_when(
    failure_type == "symbol_collapse" | note_has(note, "collapse")   ~ "symbol_collapse (one label, many genes)",
    failure_type == "llm_no_content" |
      note_has(note, "no info|uninformative|rrna fragment")          ~ "extraction_failure (no usable PD)",
    note_has(note, "wrong protein|wrong paralog")                    ~ "wrong_identity",
    note_has(note, "collision")                                      ~ "symbol/name collision",
    note_has(note, "paralog|numbering|reused|ortholog")              ~ "ortholog/paralog ambiguity",
    note_has(note, "conflict|likely correct|misnomer|dual|fucos")    ~ "annotation conflict (LLM vs curator)",
    note_has(note, "vague|expression|not characteri|no function|less specific|only ") ~ "LLM under-specified / vague",
    note_has(note, "unverified|claim|verify|dubious|uncertain|guess")~ "unverifiable LLM claim",
    TRUE                                                             ~ "other"
  )
}

dis <- d %>%
  filter(LLM_and_groundTruth_agreement %in% c("No", "Review")) %>%
  mutate(review_theme = assign_theme(failure_type, agreement_note))

## (a) focused worklist -------------------------------------------------------
worklist <- dis %>%
  select(pmid, gene_ID, genus, species, LLM_PD, ground_truth_PD,
         ground_truth_evidence_code, composite_score, failure_type,
         LLM_hierarchy, GroundTruth_hierarchy,
         LLM_and_groundTruth_agreement, review_theme, agreement_note) %>%
  arrange(LLM_and_groundTruth_agreement, review_theme, genus, ground_truth_PD)
write_csv(worklist, "low_scorers_disagreements_worklist.csv", na = "")
cat("(a) wrote low_scorers_disagreements_worklist.csv :", nrow(worklist), "rows\n")

## (b) theme summary ----------------------------------------------------------
theme_summary <- dis %>%
  group_by(review_theme) %>%
  summarise(
    n_rows          = n(),
    n_No            = sum(LLM_and_groundTruth_agreement == "No"),
    n_Review        = sum(LLM_and_groundTruth_agreement == "Review"),
    n_distinct_pairs= n_distinct(paste(LLM_PD, ground_truth_PD)),
    genera          = paste(sort(unique(genus)), collapse = "/"),
    example         = paste0(first(LLM_PD), "   vs  ", first(ground_truth_PD)),
    .groups = "drop") %>%
  arrange(desc(n_rows))
write_csv(theme_summary, "low_scorers_disagreement_theme_summary.csv", na = "")
cat("(b) wrote low_scorers_disagreement_theme_summary.csv\n\n")
print(theme_summary, width = 200)

## ---------------------------------------------------------------------------
## plots
## ---------------------------------------------------------------------------
dir.create("review_plots", showWarnings = FALSE)
base_thm <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold"))

# 1. overall agreement
p1 <- d %>% count(LLM_and_groundTruth_agreement) %>%
  ggplot(aes(LLM_and_groundTruth_agreement, n, fill = LLM_and_groundTruth_agreement)) +
  geom_col(width = .7) +
  geom_text(aes(label = comma(n)), vjust = -0.3, size = 4) +
  scale_fill_manual(values = agree_cols, guide = "none") +
  labs(title = "LLM vs curator agreement (all low-scoring rows)",
       subtitle = paste0(nrow(d), " rows scored 'Acceptable or worse' / 'No match'"),
       x = NULL, y = "rows") + base_thm

# 2. agreement composition by failure_type (the key figure)
ft_order <- d %>% count(failure_type) %>% arrange(n) %>% pull(failure_type)
p2 <- d %>% mutate(failure_type = factor(failure_type, levels = ft_order)) %>%
  count(failure_type, LLM_and_groundTruth_agreement) %>%
  ggplot(aes(failure_type, n, fill = LLM_and_groundTruth_agreement)) +
  geom_col(width = .7) +
  scale_fill_manual(values = agree_cols, name = "agreement") +
  coord_flip() +
  labs(title = "Genuine mismatches concentrate in two failure types",
       subtitle = "agreement composition within each failure_type",
       x = NULL, y = "rows") + base_thm

# 3. agreement proportion by genus
p3 <- d %>% count(genus, LLM_and_groundTruth_agreement) %>%
  ggplot(aes(reorder(genus, n, sum), n, fill = LLM_and_groundTruth_agreement)) +
  geom_col(position = "fill", width = .7) +
  scale_fill_manual(values = agree_cols, name = "agreement") +
  scale_y_continuous(labels = percent) + coord_flip() +
  labs(title = "Agreement rate by genus", x = NULL, y = "share of rows") + base_thm

# 4. hierarchy crosstab heatmap (who describes which aspect)
p4 <- d %>% count(LLM_hierarchy, GroundTruth_hierarchy) %>%
  ggplot(aes(GroundTruth_hierarchy, LLM_hierarchy, fill = n)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = n), size = 3.4) +
  scale_fill_gradient(low = "#f7fbff", high = "#08519c", name = "rows") +
  labs(title = "What aspect each side describes",
       subtitle = "curator (x) vs LLM (y) product-description hierarchy",
       x = "curator (ground truth)", y = "LLM") +
  base_thm + theme(axis.text.x = element_text(angle = 25, hjust = 1))

# 5. NLP score cannot separate agreement classes (supports 'metric artefact')
p5 <- d %>%
  ggplot(aes(LLM_and_groundTruth_agreement, composite_score,
             fill = LLM_and_groundTruth_agreement)) +
  geom_violin(alpha = .5, colour = NA) +
  geom_boxplot(width = .18, outlier.size = .5) +
  scale_fill_manual(values = agree_cols, guide = "none") +
  labs(title = "The NLP score does not separate real errors from wording differences",
       x = NULL, y = "composite_score") + base_thm

# 6. disagreement themes
p6 <- dis %>% count(review_theme, LLM_and_groundTruth_agreement) %>%
  ggplot(aes(reorder(review_theme, n, sum), n, fill = LLM_and_groundTruth_agreement)) +
  geom_col(width = .7) +
  scale_fill_manual(values = agree_cols, name = NULL) +
  coord_flip() +
  labs(title = "Themes among the 141 disagreements",
       x = NULL, y = "rows") + base_thm

ggsave("review_plots/01_agreement_overall.png",   p1, width = 6,  height = 4,  dpi = 150)
ggsave("review_plots/02_agreement_by_failuretype.png", p2, width = 8, height = 4, dpi = 150)
ggsave("review_plots/03_agreement_by_genus.png",  p3, width = 7,  height = 4,  dpi = 150)
ggsave("review_plots/04_hierarchy_crosstab.png",  p4, width = 7.5,height = 5,  dpi = 150)
ggsave("review_plots/05_score_vs_agreement.png",  p5, width = 6,  height = 4,  dpi = 150)
ggsave("review_plots/06_disagreement_themes.png", p6, width = 8,  height = 4,  dpi = 150)

if (have_patchwork) {
  library(patchwork)
  panel <- (p1 | p5) / (p2 | p6) +
    patchwork::plot_annotation(title = "Low-scorer classification: agreement vs failure type")
  ggsave("review_plots/00_summary_panel.png", panel, width = 14, height = 9, dpi = 150)
  cat("\nwrote review_plots/00_summary_panel.png (+ 6 individual plots)\n")
} else {
  cat("\npatchwork not installed - wrote 6 individual plots to review_plots/\n")
}
