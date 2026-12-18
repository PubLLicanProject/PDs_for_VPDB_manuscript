# Supplementary Figure 4C and 7B, redrawn on the v2 classification.
#
# Both panels previously plotted the eight-category v1 taxonomy. The seven
# cells realised in the rebuilt Table S5 are mutually exclusive and exhaustive,
# so each panel stays a single stacked bar and keeps its x-axis: genus for 4C
# over the supplementary comparison, and which arm scored better for 7B over
# the fine-tuned comparison.
#
# Input is written by build_panel_data.py. Run that first.
#
#   py build_panel_data.py
#   Rscript plot_panels.R

library(tidyverse)
library(scales)

# Paths are relative to this script's directory, as elsewhere in the repo:
# open it in that directory and source it.
HERE <- "."
PLOT_DIR <- file.path(HERE, "plots")
dir.create(PLOT_DIR, showWarnings = FALSE)

# Okabe-Ito. Related classes sit together: blues for same protein with no
# directional change, green and orange for the two directions, vermillion for
# a wrong protein, and the paler pair for refusals.
PAL <- c(
  "same_none"     = "#56B4E9",
  "same_exchange" = "#0072B2",
  "same_gain"     = "#009E73",
  "same_loss"     = "#E69F00",
  "different"     = "#D55E00",
  "refusal_gain"  = "#F0E442",
  "refusal_loss"  = "#CC79A7"
)

read_panel <- function(f) {
  read_csv(file.path(HERE, f), show_col_types = FALSE) %>%
    mutate(class_label = fct_reorder(class_label, class_order))
}

# the labels name the arms, so the colour lookup is built per panel
fill_for <- function(d) {
  k <- d %>% distinct(class_key, class_label) %>%
    arrange(class_label)
  setNames(unname(PAL[k$class_key]), as.character(k$class_label))
}

stack_panel <- function(d, group_col, title, subtitle, xlab) {
  d <- d %>%
    rename(group = all_of(group_col)) %>%
    group_by(group) %>%
    mutate(total = sum(n_pairs), pct = n_pairs / total) %>%
    ungroup()

  tot <- d %>% distinct(group, total)

  ggplot(d, aes(x = group, y = pct, fill = class_label)) +
    geom_col(width = 0.72) +
    # Percentage alone misleads where a genus carries few pairs: 62% of
    # Amoebozoa is 5 pairs. The count goes beside it.
    geom_text(aes(label = ifelse(pct >= 0.05,
                                 sprintf("%s (%d)", percent(pct, accuracy = 1), n_pairs),
                                 "")),
              position = position_stack(vjust = 0.5),
              size = 6, fontface = "bold", colour = "grey10") +
    geom_text(data = tot, inherit.aes = FALSE,
              aes(x = group, y = 1.03, label = paste0("n=", comma(total))),
              size = 6, fontface = "bold") +
    scale_fill_manual(values = fill_for(d), name = NULL) +
    scale_y_continuous(labels = percent_format(accuracy = 1),
                       breaks = seq(0, 1, 0.25),
                       limits = c(0, 1.07), expand = c(0, 0)) +
    labs(title = title, subtitle = subtitle, x = xlab,
         y = "Share of changed PDs") +
    theme_minimal(base_size = 20) +
    theme(legend.position = "right",
          legend.text = element_text(size = 17),
          legend.key.height = unit(1.5, "lines"),
          plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(size = 16, colour = "grey30"),
          panel.grid.major.x = element_blank(),
          panel.grid.minor = element_blank(),
          axis.text.x = element_text(size = 18))
}

# ---------------------------------------------------------------- 4C
d4 <- read_panel("panel_4C_data.csv")
p4 <- stack_panel(
  d4, "genus_group",
  "What changed between the two descriptions?",
  paste("Supplementary material comparison, 689 changed pairs.",
        "Identity and information are classified separately;",
        "\nthe seven combinations below are the ones that occur."),
  NULL)
ggsave(file.path(PLOT_DIR, "Supp_Fig_4C_v2.png"), p4,
       width = 17, height = 9, dpi = 300, bg = "white")

# ---------------------------------------------------------------- 7B
d7 <- read_panel("panel_7B_data.csv") %>%
  mutate(tier_change = factor(tier_change,
                              levels = c("fine-tuned better", "commercial better")))
p7 <- stack_panel(
  d7, "tier_change",
  "Why does the tier differ?",
  paste("Fine-tuned comparison, 630 changed pairs.",
        "A wrong protein accounts for 24% of the pairs where the commercial",
        "\npipeline scored better, against 4% where the fine-tuned model did."),
  NULL)
ggsave(file.path(PLOT_DIR, "Supp_Fig_7B_v2.png"), p7,
       width = 15, height = 9, dpi = 300, bg = "white")

cat("wrote", file.path(PLOT_DIR, "Supp_Fig_4C_v2.png"), "\n")
cat("wrote", file.path(PLOT_DIR, "Supp_Fig_7B_v2.png"), "\n")
