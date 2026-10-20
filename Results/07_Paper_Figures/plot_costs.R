# =============================================================================
# COST AND THROUGHPUT OF THE DEPLOYED PIPELINE
# -----------------------------------------------------------------------------
# Input   cost_calls.csv, written by extract_costs.py. Run that first.
# Output  plots/cost_figure.png plus the three panels separately, and
#         cost_table_for_editor.csv
#
# WHAT THE PANELS SAY
#   A  per-call cost by stage, on a log axis because the stages differ by an
#      order of magnitude and a linear axis hides Stage 2 entirely.
#   B  where the money goes: total by stage, which is not the same ranking as
#      the per-call cost, because Stage 1 runs once per pair and the later
#      stages run once per surviving pair.
#   C  cost per gene-paper pair, the number a reader wants, with the median
#      marked.
#
# ONE CAVEAT TO CARRY INTO ANY CAPTION
#   Anthropic-direct cost is reconstructed from token counts at list price and is
#   an upper bound; OpenRouter cost is the amount actually billed. The split is
#   in cost_by_route_run_stage.csv.
#
# Run from this directory:  source("plot_costs.R")
# =============================================================================
library(tidyverse)
library(scales)
library(patchwork)

BASE <- 22   # house style: base_size >= 20
LBL  <- 6    # house style: on-plot labels >= 6
OUT  <- "plots"; dir.create(OUT, showWarnings = FALSE)

COL_STAGE <- c("1 Information extraction"   = "#0072B2",
               "2 Candidate generation"     = "#56B4E9",
               "3 Verification and ranking" = "#E69F00")

theme_c <- function() theme_minimal(base_size = BASE) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "none",
        plot.title.position = "plot",
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = BASE * 0.6))

calls <- read_csv("cost_calls.csv", show_col_types = FALSE) %>%
  filter(is_llm, !is.na(usd), usd > 0, stage %in% names(COL_STAGE)) %>%
  mutate(stage = factor(stage, levels = names(COL_STAGE)))

stopifnot(nrow(calls) > 0)

per_pair <- calls %>%
  group_by(run, pmid, gene) %>% summarise(usd = sum(usd), .groups = "drop")

med_pair <- median(per_pair$usd)

# --------------------------------------------------------------------------- #
#  A  PER-CALL COST BY STAGE                                                   #
# --------------------------------------------------------------------------- #
lab_a <- calls %>%
  group_by(stage) %>%
  summarise(med = median(usd), n = n(), .groups = "drop")

pA <- ggplot(calls, aes(fct_rev(stage), usd, fill = stage)) +
  geom_violin(colour = NA, alpha = 0.55, scale = "width", width = 0.85) +
  geom_boxplot(width = 0.16, outlier.shape = NA, fill = "white", linewidth = 0.6) +
  geom_text(data = lab_a,
            aes(fct_rev(stage), med, label = dollar(med, accuracy = 0.001)),
            inherit.aes = FALSE, vjust = -1.9, size = LBL, fontface = "bold") +
  coord_flip() +
  scale_fill_manual(values = COL_STAGE) +
  scale_y_log10(labels = dollar_format(accuracy = 0.001)) +
  labs(title = "A  Cost per API call, by pipeline stage",
       subtitle = sprintf("%s calls; log axis, median labelled", comma(nrow(calls))),
       x = NULL, y = "USD per call (log scale)") +
  theme_c()

# --------------------------------------------------------------------------- #
#  B  WHERE THE MONEY GOES                                                     #
# --------------------------------------------------------------------------- #
tot <- calls %>%
  group_by(stage) %>%
  summarise(total = sum(usd), n = n(), .groups = "drop") %>%
  mutate(pct = 100 * total / sum(total))

pB <- ggplot(tot, aes(fct_rev(stage), total, fill = stage)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%s  (%.0f%%)  %s calls",
                                dollar(total, accuracy = 1), pct, comma(n))),
            hjust = -0.06, size = LBL, fontface = "bold") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = COL_STAGE) +
  scale_y_continuous(labels = dollar, expand = expansion(mult = c(0, 0.45))) +
  labs(title = "B  Total spend, by pipeline stage",
       subtitle = "extraction dominates because it runs once per pair and carries the paper text",
       x = NULL, y = "Total USD") +
  theme_c()

# --------------------------------------------------------------------------- #
#  C  COST PER GENE-PAPER PAIR                                                 #
# --------------------------------------------------------------------------- #
pC <- ggplot(per_pair, aes(usd)) +
  geom_histogram(bins = 60, fill = "#0072B2", colour = NA) +
  geom_vline(xintercept = med_pair, linetype = "dashed", linewidth = 0.9) +
  annotate("text", x = med_pair, y = Inf,
           label = sprintf("  median %s", dollar(med_pair, accuracy = 0.0001)),
           hjust = 0, vjust = 2, size = LBL, fontface = "bold") +
  scale_x_log10(labels = dollar_format(accuracy = 0.001)) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.08))) +
  labs(title = "C  Cost per gene-paper pair",
       subtitle = sprintf("%s pairs, all stages summed; %s in total",
                          comma(nrow(per_pair)), dollar(sum(per_pair$usd), accuracy = 1)),
       x = "USD per gene-paper pair (log scale)", y = "Gene-paper pairs") +
  theme_c()

fig <- (pA / pB / pC) +
  plot_annotation(
    title = "What it costs to generate a product description",
    subtitle = sprintf(
      "Claude Sonnet 4 and 4.5. Anthropic-direct cost is reconstructed at list price and is an upper bound; OpenRouter cost is as billed. Median %s per pair.",
      dollar(med_pair, accuracy = 0.0001)),
    theme = theme(plot.title = element_text(size = BASE * 1.25, face = "bold"),
                  plot.subtitle = element_text(size = BASE * 0.62)))

ggsave(file.path(OUT, "cost_figure.png"), fig,
       width = 14, height = 16, dpi = 300, bg = "white")
ggsave(file.path(OUT, "cost_panel_A.png"), pA, width = 13, height = 6, dpi = 300, bg = "white")
ggsave(file.path(OUT, "cost_panel_B.png"), pB, width = 13, height = 6, dpi = 300, bg = "white")
ggsave(file.path(OUT, "cost_panel_C.png"), pC, width = 13, height = 6, dpi = 300, bg = "white")

# --------------------------------------------------------------------------- #
#  THE TABLE FOR THE EDITOR                                                    #
# --------------------------------------------------------------------------- #
tbl <- calls %>%
  group_by(Stage = stage) %>%
  summarise(
    `API calls`          = comma(n()),
    `Median input tokens` = comma(round(median(input_tokens + cache_write + cache_read))),
    `Median output tokens` = comma(round(median(output_tokens))),
    `Median USD per call` = dollar(median(usd), accuracy = 0.0001),
    `Total USD`          = dollar(sum(usd), accuracy = 1),
    `Share of spend`     = sprintf("%.0f%%", 100 * sum(usd) / sum(calls$usd)),
    `Median seconds`     = sprintf("%.1f", median(seconds)),
    .groups = "drop")

secs_per_pair <- calls %>%
  group_by(run, pmid, gene) %>% summarise(s = sum(seconds), .groups = "drop")

# The final row is per PAIR, not per call: the cost and the time a reader cares
# about are what one description costs end to end.
tbl <- bind_rows(tbl, tibble(
  Stage = "All stages, per gene-paper pair",
  `API calls` = comma(nrow(calls)),
  `Median input tokens` = "",
  `Median output tokens` = "",
  `Median USD per call` = dollar(med_pair, accuracy = 0.0001),
  `Total USD` = dollar(sum(calls$usd), accuracy = 1),
  `Share of spend` = "100%",
  `Median seconds` = sprintf("%.1f", median(secs_per_pair$s))))

write_csv(tbl, "cost_table_for_editor.csv")
print(as.data.frame(tbl))

cat(sprintf("\nMedian cost per gene-paper pair: %s\n", dollar(med_pair, accuracy = 0.0001)))
cat(sprintf("Total across %s pairs: %s\n", comma(nrow(per_pair)),
            dollar(sum(per_pair$usd), accuracy = 1)))
cat(sprintf("Figures in %s/, table in cost_table_for_editor.csv\n", OUT))
