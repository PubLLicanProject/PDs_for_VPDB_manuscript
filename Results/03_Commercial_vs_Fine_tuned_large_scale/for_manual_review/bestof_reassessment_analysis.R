# bestof_reassessment_analysis.R
# Plots for the re-assessment of the best-of-candidate (swapped-in) LLM PDs.
# Reads low_scorers_bestof_reassessed.csv (1,049 rows where the best candidate PD
# differs from the originally-assessed low scorer) and writes plots to review_plots/.
# Self-contained; run from this directory.

suppressMessages({ library(tidyverse); library(scales) })
have_patchwork <- requireNamespace("patchwork", quietly = TRUE)

d <- read_csv("low_scorers_bestof_reassessed.csv", show_col_types = FALSE)
agree_cols <- c(Yes = "#2c7fb8", Review = "#f0b429", No = "#d7301f")
abbr_cols  <- c(no_abbreviation = "#bdbdbd", LLM_abbreviates_GT = "#1b7837",
                GT_abbreviates_LLM = "#762a83", abbreviation_mismatch = "#d7301f")
d <- d %>% mutate(
  prev_agreement = factor(prev_agreement, levels = c("Yes","Review","No")),
  agreement_new  = factor(agreement_new,  levels = c("Yes","Review","No")),
  abbreviation_category = factor(abbreviation_category,
      levels = c("no_abbreviation","LLM_abbreviates_GT","GT_abbreviates_LLM","abbreviation_mismatch")))
dir.create("review_plots", showWarnings = FALSE)
thm <- theme_minimal(base_size = 12) + theme(panel.grid.minor = element_blank(),
                                             plot.title = element_text(face = "bold"))

# 1. before vs after agreement (these 1,049 rows)
p1 <- d %>% select(prev_agreement, agreement_new) %>%
  pivot_longer(everything(), names_to = "when", values_to = "agreement") %>%
  mutate(when = recode(when, prev_agreement = "original low scorer", agreement_new = "best-of candidate")) %>%
  mutate(when = factor(when, levels = c("original low scorer","best-of candidate"))) %>%
  count(when, agreement) %>%
  ggplot(aes(when, n, fill = agreement)) +
  geom_col(position = "stack", width = .6) +
  scale_fill_manual(values = agree_cols, name = "agreement") +
  labs(title = "Agreement before vs after swapping in the best candidate PD",
       subtitle = "same 1,049 gene-paper rows", x = NULL, y = "rows") + thm

# 2. transition heatmap prev -> new
p2 <- d %>% count(prev_agreement, agreement_new) %>%
  ggplot(aes(agreement_new, prev_agreement, fill = n)) +
  geom_tile(colour = "white") + geom_text(aes(label = n), size = 4) +
  scale_fill_gradient(low = "#f7fbff", high = "#08519c", name = "rows") +
  labs(title = "Agreement transition (original -> best-of)",
       x = "best-of candidate", y = "original low scorer") + thm

# 3. abbreviation category
p3 <- d %>% count(abbreviation_category) %>%
  ggplot(aes(fct_rev(abbreviation_category), n, fill = abbreviation_category)) +
  geom_col(width = .7) + geom_text(aes(label = comma(n)), hjust = -0.1, size = 3.6) +
  scale_fill_manual(values = abbr_cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, .15))) +
  coord_flip() +
  labs(title = "Abbreviation relationship between LLM PD and ground truth",
       subtitle = "how the shared gene symbol / acronym maps across the two descriptions",
       x = NULL, y = "rows") + thm

# 4. abbreviation category x agreement (non-trivial categories only)
p4 <- d %>% filter(abbreviation_category != "no_abbreviation") %>%
  count(abbreviation_category, agreement_new) %>%
  ggplot(aes(abbreviation_category, n, fill = agreement_new)) +
  geom_col(width = .7) +
  scale_fill_manual(values = agree_cols, name = "agreement") +
  coord_flip() +
  labs(title = "Agreement within each abbreviation relationship",
       subtitle = "excluding no_abbreviation", x = NULL, y = "rows") + thm

ggsave("review_plots/bestof_01_agreement_before_after.png", p1, width = 6.5, height = 4, dpi = 150)
ggsave("review_plots/bestof_02_agreement_transition.png",   p2, width = 6,   height = 4, dpi = 150)
ggsave("review_plots/bestof_03_abbreviation_category.png",  p3, width = 8,   height = 4, dpi = 150)
ggsave("review_plots/bestof_04_abbrev_by_agreement.png",    p4, width = 7.5, height = 3.5, dpi = 150)

if (have_patchwork) {
  library(patchwork)
  panel <- (p1 | p2) / (p3 | p4) +
    patchwork::plot_annotation(title = "Best-of-candidate swap-in: re-assessment + abbreviation analysis")
  ggsave("review_plots/bestof_00_summary_panel.png", panel, width = 14, height = 9, dpi = 150)
  cat("wrote review_plots/bestof_00_summary_panel.png (+ 4 individual plots)\n")
} else cat("patchwork not installed - wrote 4 individual plots\n")
