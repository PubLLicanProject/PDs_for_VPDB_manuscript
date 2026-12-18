# =============================================================================
# PANELS FOR THE v2 FIGURE PLAN (editor, 2026-10-10)
# -----------------------------------------------------------------------------
# Every panel at one width and one style, letter baked into a title of at most
# three words, no explanatory text anywhere on the panel: the legends carry it.
#
# NEW IN v2, against render_panels.R
#   2A-2C  pipeline variations, rebuilt from the scored variation table rather
#          than sliced out of the hand-made composite, so the fonts match the
#          rest of the figure. Axis labels shortened to "1 Baseline" etc.; the
#          step sequences belong in the legend.
#   2D     metric against CURATOR GRADE on the development set, with the two
#          Youden thresholds as dashed lines. This replaces the null-density
#          panels, which do not show what the text cites them for.
#   3B     the same plot for the 100 re-graded Bronze PDs, which is what
#          supports "neither metric orders the grades within the tier". Grade
#          counts are on the axis labels, so the old bar chart is not needed.
#
# Panels are written to panels_v2/. Figures are assembled by
# build_figures_v2.py, which also handles the interface screenshots.
#
# Run from this directory:  source("render_panels_v2.R")
# =============================================================================
library(tidyverse)
library(scales)

# geom_jitter is used in the curator-grade panels, so the build is seeded:
# without this, re-running moves every point and the components stop
# matching the assembled figures byte for byte.
set.seed(2026)

BASE    <- 20
LBL     <- 6
PANEL_W <- 9
DPI     <- 300

# Two-up panels are scaled to half the figure width when the figures are
# assembled, so at PANEL_W their text lands around 5 pt in print: under what the
# journal allows, and far smaller than the decision tree beside them. Rendering
# the canvas smaller at the same base size makes the text a larger fraction of
# the panel, so more of it survives that scaling. Width and height are both
# multiplied, so every panel keeps its aspect ratio and the assembly is
# unchanged. Figure 4A is exempt: it is full width and deliberately rendered
# oversized so its text matches the screenshots beside it.
TWO_UP_K <- 0.625

REPO <- normalizePath("../..", mustWork = TRUE)
OUT  <- "panels_v2"; dir.create(OUT, showWarnings = FALSE)

PC <- file.path(REPO, "Results", "01_PipelineComponents")
SC <- file.path(REPO, "Results", "00_Scoring_method_comparison")
BR <- file.path(REPO, "Results", "Bronze tier curator scores")
LS <- file.path(REPO, "Results", "03_Commercial_vs_Fine_tuned_large_scale")
UC <- file.path(REPO, "Results", "04_User_Comment_Application")

TIERS <- c("Gold (excellent)", "Silver (good)",
           "Bronze (acceptable or worse)", "Failed (unusable)")
COL_TIER <- c("Gold (excellent)" = "#E1A100", "Silver (good)" = "#7F8C8D",
              "Bronze (acceptable or worse)" = "#B07D3A", "Failed (unusable)" = "#3B3B3B")
GRADES <- c("Excellent", "Good", "Acceptable", "Poor")
COL_GRADE <- c(Excellent = "#E1A100", Good = "#7F8C8D",
               Acceptable = "#B07D3A", Poor = "#3B3B3B")

# Deployed gates, from decision_tree_thresholds.csv (the file of record).
THR_LEV <- 0.5493230174081238
THR_BB  <- 0.9166175127029418

theme_p <- function() theme_minimal(base_size = BASE) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom", legend.title = element_blank(),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(4, "pt"),
        plot.title.position = "plot",
        plot.title = element_text(face = "bold", size = BASE * 1.05),
        plot.margin = margin(6, 10, 4, 6),
        strip.text = element_text(face = "bold", size = BASE * 0.85))

save_panel <- function(p, name, h, k = TWO_UP_K) {
  ggsave(file.path(OUT, paste0(name, ".png")), p,
         width = PANEL_W * k, height = h * k, dpi = DPI, bg = "white")
  cat(sprintf("  %-26s %g x %g in\n", name, PANEL_W * k, h * k))
}

cat("rendering v2 panels\n")

# =========================================================================== #
#  FIGURE 2A-2C   PIPELINE VARIATIONS                                         #
# =========================================================================== #
SHORT <- c("Option_1_baseline" = "1 Baseline",
           "Option_2_verify_summary" = "2 Verify summary",
           "Option_3_verify_pds" = "3 Verify PDs",
           "Option_4_select_pd" = "4 Select PD",
           "Option_2+3_combined" = "5 Combined 2+3",
           "Option_2+4_combined" = "6 Combined 2+4")
FINAL <- c("Option_1_baseline" = "raw_PD", "Option_2_verify_summary" = "raw_PD",
           "Option_3_verify_pds" = "RPD", "Option_4_select_pd" = "selected_PD",
           "Option_2+3_combined" = "RPD", "Option_2+4_combined" = "selected_PD")

v <- read_csv(file.path(PC, "PDs_all_variations_scored_new.csv"), show_col_types = FALSE) %>%
  filter(variation %in% names(SHORT)) %>%
  mutate(pd_type_clean = str_remove(PD_type, paste0("^", str_replace_all(variation, "([+])", "\\\\\\1"), "_"))) %>%
  filter(pd_type_clean == FINAL[variation]) %>%
  mutate(variation = factor(unname(SHORT[variation]), levels = unname(SHORT)))

# Keep only pairs completed in every variation, as the original analysis does.
# Count DISTINCT VARIATIONS per pair, not rows: the baseline and verify-summary
# configurations emit several raw PDs per pair, so counting rows gives 9 or so
# per pair and the filter keeps almost nothing.
complete_pairs <- v %>% distinct(pmid, gene_ID, variation) %>%
  count(pmid, gene_ID) %>% filter(n == length(SHORT))
v <- semi_join(v, complete_pairs, by = c("pmid", "gene_ID"))
cat(sprintf("  variations: %d pairs complete across all %d configurations\n",
            nrow(complete_pairs), length(SHORT)))

m <- v %>%
  group_by(variation) %>%
  summarise(exact = 100 * mean(Exact_clean > 0, na.rm = TRUE),
            oneword = 100 * mean(OneWord_clean > 0 & Exact_clean == 0, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(total = exact + oneword) %>%
  pivot_longer(c(exact, oneword), names_to = "kind", values_to = "pct") %>%
  mutate(kind = factor(if_else(kind == "exact", "Exact match", "One word out"),
                       levels = c("One word out", "Exact match")))

p2a <- ggplot(m, aes(variation, pct, fill = kind)) +
  geom_col(width = 0.68) +
  geom_text(aes(label = sprintf("%.1f", pct)), position = position_stack(vjust = 0.5),
            size = LBL - 1.4, fontface = "bold") +
  geom_text(data = distinct(m, variation, total),
            aes(variation, total, label = sprintf("%.1f%%", total)),
            inherit.aes = FALSE, vjust = -0.5, size = LBL - 0.5, fontface = "bold") +
  scale_fill_manual(values = c("Exact match" = "#0072B2", "One word out" = "#9ECAE9"),
                    breaks = c("Exact match", "One word out")) +
  # Headroom for the total above the tallest bar. The labels are larger relative
  # to the panel since the canvas shrank, so 0.14 clipped the 60.6%.
  scale_y_continuous(labels = label_percent(scale = 1),
                     expand = expansion(mult = c(0, 0.22))) +
  labs(title = "A  Match rate", x = NULL, y = NULL) +
  theme_p() +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_panel(p2a, "p2a_match_rate", 5.4)

box_by_variation <- function(col, ttl, name) {
  d <- v %>% filter(!is.na(.data[[col]]))
  p <- ggplot(d, aes(variation, .data[[col]], fill = variation)) +
    geom_jitter(width = 0.18, alpha = 0.22, size = 0.8, colour = "grey25") +
    geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.85) +
    scale_fill_brewer(palette = "Set3", guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.04))) +
    labs(title = ttl, x = NULL, y = NULL) +
    theme_p() +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))
  save_panel(p, name, 5.4)
  p
}
p2b <- box_by_variation("SemSim_embed1_cosine", "B  BioMedBERT cosine", "p2b_biomedbert")
p2c <- box_by_variation("SemSim_levenshtein",   "C  Levenshtein similarity", "p2c_levenshtein")

# =========================================================================== #
#  METRIC AGAINST CURATOR GRADE   (2D development set, 3B Bronze re-score)     #
# =========================================================================== #
cal <- read_csv(file.path(BR, "calibration_set_combined.csv"), show_col_types = FALSE)

grade_panel <- function(src, ttl, name, counts_in_labels, drop_exact = FALSE) {
  d <- cal %>% filter(source == src, curator_grade %in% GRADES)
  # Figure 2D plots the 55 PDs the thresholds were actually fitted on. The
  # 41 exact matches are Gold by rule and were excluded from the fit, so
  # plotting them put the Good median (0.974) above Excellent (0.970) and
  # hid the real ordering. On the 55 both metrics order the grades, and the
  # weak Excellent/Good separation shows as box overlap rather than as a
  # reversal. Bronze (3B) keeps all 100 rows.
  if (drop_exact)
    d <- d %>% filter(is.na(exact_clean) | exact_clean == 0)
  lab <- d %>% count(curator_grade)
  d <- d %>%
    mutate(grade = factor(curator_grade, levels = GRADES)) %>%
    pivot_longer(c(Levenshtein, BioMedBERT), names_to = "metric", values_to = "value") %>%
    mutate(metric = factor(metric, levels = c("Levenshtein", "BioMedBERT")))
  thr <- tibble(metric = factor(c("Levenshtein", "BioMedBERT"),
                                levels = c("Levenshtein", "BioMedBERT")),
                y = c(THR_LEV, THR_BB))

  # The counts go above the boxes, not into the tick labels. Carrying "(n=81)"
  # on an angled label made it long enough to push the whole panel to the right.
  # Each facet has its own y scale, so the headroom is computed per metric.
  top <- d %>% group_by(metric) %>%
    summarise(hi = max(value, na.rm = TRUE), lo = min(value, na.rm = TRUE),
              .groups = "drop") %>%
    mutate(y = hi + (hi - lo) * 0.09)
  cnt <- tidyr::crossing(lab, top) %>%
    mutate(grade = factor(curator_grade, levels = GRADES))

  p <- ggplot(d, aes(grade, value, fill = curator_grade)) +
    geom_hline(data = thr, aes(yintercept = y), linetype = "dashed", linewidth = 0.8) +
    geom_jitter(width = 0.16, alpha = 0.3, size = 0.9, colour = "grey25") +
    geom_boxplot(width = 0.5, outlier.shape = NA, alpha = 0.85) +
    facet_wrap(~metric, scales = "free_y") +
    scale_fill_manual(values = COL_GRADE, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.14))) +
    labs(title = ttl, x = NULL, y = NULL) +
    theme_p() +
    # Four grade names across two facets still do not sit side by side once the
    # panel is scaled to half the figure width, so they stay angled.
    theme(axis.text.x = element_text(angle = 25, hjust = 1),
          plot.margin = margin(6, 10, 4, 14))
  if (counts_in_labels)
    p <- p + geom_text(data = cnt, aes(grade, y, label = n), inherit.aes = FALSE,
                       size = LBL - 1.6, colour = "grey25")
  save_panel(p, name, 5.6)
  p
}
p2d <- grade_panel("development_set", "D  Metric by curator grade", "p2d_grade_dev", FALSE,
                   drop_exact = TRUE)
p3b <- grade_panel("bronze_rescore",  "B  Metric by curator grade", "p3b_grade_bronze", TRUE)

# =========================================================================== #
#  FIGURE 3A   TIER BY GENUS                                                   #
# =========================================================================== #
a <- read_csv(file.path(LS, "LARGE_SCALE_WITH_SUPP", "analysis_set_RPD.csv"),
              show_col_types = FALSE)
gen <- a %>%
  mutate(tier_class = factor(tier_class, levels = TIERS)) %>%
  count(genus_group, tier_class, .drop = FALSE) %>%
  group_by(genus_group) %>% mutate(pct = 100 * n / sum(n), tot = sum(n)) %>%
  ungroup() %>% filter(tot > 0) %>%
  mutate(genus_group = fct_reorder(genus_group, tot))

p3a <- ggplot(gen, aes(genus_group, pct, fill = tier_class)) +
  geom_col(width = 0.7, position = position_stack(reverse = TRUE)) +
  geom_text(aes(label = if_else(pct >= 7, sprintf("%.0f%%", pct), "")),
            position = position_stack(vjust = 0.5, reverse = TRUE),
            size = LBL - 1, fontface = "bold") +
  geom_text(data = distinct(gen, genus_group, tot),
            aes(genus_group, 101, label = sprintf("n=%s", comma(tot))),
            inherit.aes = FALSE, hjust = 0, size = LBL - 1) +
  coord_flip(clip = "off") +
  # One row of four short names. The two-word keys did not fit two-up at any
  # legible size; the curator grade each tier maps to belongs in the figure
  # legend rather than repeated in the panel key.
  scale_fill_manual(values = COL_TIER, drop = FALSE,
                    labels = c("Gold", "Silver", "Bronze", "Failed"),
                    guide = guide_legend(nrow = 1)) +
  # The n= labels sit outside the bars, so the right expansion has to hold them
  # at the larger relative text size.
  scale_y_continuous(labels = label_percent(scale = 1), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0, 0.26))) +
  labs(title = "A  Tier by genus", x = NULL, y = NULL) +
  theme_p() +
  theme(panel.grid.major.y = element_blank(),
        # Four two-word keys will not fit two-up at full size; the key is the
        # one place the text can drop without losing a number.
        legend.text = element_text(size = BASE * 0.72))
save_panel(p3a, "p3a_tier_genus", 6.2)

# =========================================================================== #
#  FIGURE 3C   SPECIFICITY                                                     #
# =========================================================================== #
H <- c("Specific function", "Structure or domain", "Generic function",
       "Unknown function", "Author suggested")
hx <- read_csv(file.path(LS, "for_manual_review", "bronze_panels",
                         "specificity_cross_classification.csv"), show_col_types = FALSE) %>%
  mutate(LLM_hierarchy = factor(LLM_hierarchy, levels = H),
         GroundTruth_hierarchy = factor(GroundTruth_hierarchy, levels = H))

p3c <- ggplot(hx, aes(GroundTruth_hierarchy, fct_rev(LLM_hierarchy), fill = n)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = comma(n), colour = n > max(hx$n) * 0.5),
            size = LBL - 1, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15")) +
  scale_fill_gradient(low = "#EEF3FA", high = "#0072B2", labels = comma,
                      breaks = c(0, 700, 1400), name = "PDs",
                      guide = guide_colourbar(barwidth = unit(3.5, "mm"),
                                              barheight = unit(26, "mm"))) +
  labs(title = "C  Specificity", x = "Curated", y = "Generated") +
  theme_p() +
  # Colourbar to the right: at the bottom it sat on top of the x-axis title.
  theme(legend.position = "right", legend.title = element_text(size = BASE * 0.7),
        panel.grid.major = element_blank(),
        # 38 degrees, not 22: at the narrower canvas the four level names run
        # into one another on a shallower slant.
        axis.text.x = element_text(angle = 38, hjust = 1),
        axis.title = element_text(size = BASE * 0.8))
save_panel(p3c, "p3c_specificity", 6.2)

# =========================================================================== #
#  FIGURE 3D   FAILURE TYPE                                                    #
# =========================================================================== #
AG <- c("Yes", "Review", "No")
fc <- read_csv(file.path(LS, "for_manual_review", "bronze_panels",
                         "failure_type_by_agreement.csv"), show_col_types = FALSE) %>%
  mutate(agreement = factor(agreement, levels = rev(AG)),
         failure_type = recode(failure_type,
                               "llm too terse"           = "Too terse",
                               "llm no content"          = "No usable content",
                               "naming divergence"       = "Naming divergence",
                               "symbol collapse"         = "Symbol collapse"),
         failure_type = fct_reorder(failure_type, tot))

p3d <- ggplot(fc, aes(failure_type, n, fill = agreement)) +
  geom_col(width = 0.7) +
  geom_text(data = distinct(fc, failure_type, tot),
            aes(failure_type, tot, label = comma(tot)),
            inherit.aes = FALSE, hjust = -0.15, size = LBL, fontface = "bold") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = c(Yes = "#0072B2", Review = "#E69F00", No = "#D55E00"),
                    breaks = AG) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.28))) +
  labs(title = "D  Failure type", x = NULL, y = NULL) +
  theme_p() + theme(panel.grid.major.y = element_blank())
save_panel(p3d, "p3d_failure_type", 6.2)

# =========================================================================== #
#  FIGURE 4A   OUTPUT CATEGORY BY TIER                                         #
#  Methods terms, no title: the legend names the categories.                   #
# =========================================================================== #
RELABEL <- c("substantive description" = "Substantive",
             "compartment-only string" = "Compartment-only",
             "placeholder string"      = "Placeholder",
             "blocked by pipeline guardrail" = "Withheld")
COL_TYPE <- c(Substantive = "#0072B2", `Compartment-only` = "#56B4E9",
              Placeholder = "#BBBBBB", Withheld = "#3B3B3B")

ct <- read_csv(file.path(UC, "04_2_Results", "llm_judge", "plots_v2",
                         "category_by_tier.csv"), show_col_types = FALSE) %>%
  mutate(category = factor(unname(RELABEL[category]), levels = rev(names(COL_TYPE)))) %>%
  group_by(tier) %>% mutate(tot = sum(n)) %>% ungroup() %>%
  mutate(tier_lab = str_replace(tier, "^(\\d) ", "Tier \\1\n"))

p4a <- ggplot(ct, aes(fct_rev(tier_lab), pct, fill = category)) +
  geom_col(width = 0.82) +
  geom_text(aes(label = if_else(pct > 5, comma(n), "")),
            position = position_stack(vjust = 0.5), size = LBL - 1.4, fontface = "bold") +
  geom_text(data = distinct(ct, tier_lab, tot),
            aes(fct_rev(tier_lab), 101, label = sprintf("n=%s", comma(tot))),
            inherit.aes = FALSE, hjust = 0, size = LBL - 1.4) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = COL_TYPE,
                    guide = guide_legend(reverse = TRUE, nrow = 1)) +
  scale_y_continuous(labels = label_percent(scale = 1), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0, 0.12))) +
  labs(x = NULL, y = NULL) +
  theme_p() + theme(panel.grid.major.y = element_blank())

# Rendered WIDER than the other panels, at the same base size, so that when it is
# scaled to the figure width its text comes out smaller and matches the screenshot
# panels beside it. The editor asked for the oversized fonts to be reduced.
# The height is 3.2 rather than 5.6 in: three bars did not need 70 mm of the
# figure, and the room goes to the screenshot panels, which needed it. Scaling
# depends on the width alone, so the text size is unchanged.
ggsave(file.path(OUT, "p4a_output_tier.png"), p4a,
       width = 14, height = 3.2, dpi = DPI, bg = "white")
cat("  p4a_output_tier            14 x 3.2 in (wide render, small text)
")

cat(sprintf("\nPanels in %s/\n", OUT))

# =========================================================================== #
#  SUPPLEMENTARY FIGURE 5   PROCESSED PAIRS BY DATABASE AND BY GENUS           #
#  Rebuilt in R rather than re-exported from the slide, so the panel letter is
#  drawn rather than masked and the fonts match the other figures. The baked
#  title "Impact: LLM-generated PDs by daughter database and by genus" is gone;
#  the legend carries it.
#
#  Population: the 5,287 pairs that produced a recommended description AND join
#  the scope table. The 33 processed pairs that do not join are the citation-key
#  mismatch documented in judge_dashboard_v2.R, not out-of-scope pairs.
# =========================================================================== #
TIER_COLS <- c("1 Needs a description"          = "#D55E00",
               "2 Potential for alternative PD" = "#0072B2",
               "3 Already covered"              = "#BBBBBB")
GENUS_MIN <- 20   # stated in the legend

scope <- read_tsv(file.path(UC, "04_1_Scope", "scope_tiers.tsv"),
                  col_types = cols(.default = "c")) %>%
  distinct(gene_id, pmid, .keep_all = TRUE)
rpd <- read_csv(file.path(UC, "04_2_Results", "PD_rows_user_comments.csv"),
                col_types = cols(.default = "c")) %>%
  filter(PD_type == "RPD", !is.na(description), str_squish(description) != "") %>%
  transmute(gene_id = str_trim(gene_ID), pmid = str_trim(pmid)) %>%
  distinct()

proc <- rpd %>%
  inner_join(scope %>% select(gene_id, pmid, database, genus, tier),
             by = c("gene_id", "pmid")) %>%
  mutate(tier = factor(tier, levels = names(TIER_COLS)))
cat(sprintf("  SuppFig5 population: %s processed pairs joining scope\n",
            comma(nrow(proc))))

keep <- proc %>% count(genus) %>% filter(n >= GENUS_MIN) %>% pull(genus)
cat(sprintf("  genera shown: %d of %d (>= %d pairs), covering %s of %s pairs\n",
            length(keep), n_distinct(proc$genus), GENUS_MIN,
            comma(sum(proc$genus %in% keep)), comma(nrow(proc))))

stack_panel <- function(d, col, ttl) {
  dd <- d %>% count(.data[[col]], tier, .drop = FALSE) %>%
    group_by(.data[[col]]) %>% mutate(pct = 100 * n / sum(n), tot = sum(n)) %>%
    ungroup() %>% filter(tot > 0) %>%
    mutate(grp = fct_reorder(.data[[col]], tot))
  ggplot(dd, aes(grp, pct, fill = tier)) +
    geom_col(width = 0.72, position = position_stack(reverse = TRUE)) +
    geom_text(aes(label = if_else(pct >= 9, sprintf("%.0f", pct), "")),
              position = position_stack(vjust = 0.5, reverse = TRUE),
              size = LBL - 1.6, fontface = "bold") +
    geom_text(data = distinct(dd, grp, tot),
              aes(grp, 101, label = sprintf("n=%s", comma(tot))),
              inherit.aes = FALSE, hjust = 0, size = LBL - 1.6) +
    coord_flip(clip = "off") +
    # No key on the panel: the two panels of Supplementary Figure 5 share one,
    # drawn once by build_figures_v2.py, so it is not printed twice.
    scale_fill_manual(values = TIER_COLS, drop = FALSE, guide = "none") +
    scale_y_continuous(labels = label_percent(scale = 1), breaks = seq(0, 100, 50),
                       expand = expansion(mult = c(0, 0.20))) +
    labs(title = ttl, x = NULL, y = NULL) +
    theme_p() + theme(panel.grid.major.y = element_blank())
}

ps6a <- stack_panel(proc, "database", "A  Component database")
ps6b <- stack_panel(proc %>% filter(genus %in% keep) %>%
                      mutate(genus = fct_drop(factor(genus))), "genus", "B  Genus")
save_panel(ps6a, "ps6a_database", 5.8)
save_panel(ps6b, "ps6b_genus", 6.6)


# =========================================================================== #
#  COMPONENT EXPORT                                                            #
#  Individual panels for re-arrangement in PowerPoint, under                    #
#  EDITS_ONLY/figure_components/<Fig>/. Each plot panel is written in up to     #
#  four variants so a panel can be dropped into a different layout without      #
#  re-rendering:                                                                #
#      <name>.png          as used in the assembled figure
#      <name>_noT.png      title and panel letter removed
#      <name>_noL.png      key removed            (only where the panel has one)
#      <name>_noTnoL.png   neither                (only where the panel has one)
# =========================================================================== #
COMP <- file.path(REPO, "EDITS_ONLY", "figure_components")

export_component <- function(p, fig, label, h, has_legend) {
  dir <- file.path(COMP, fig); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  wide <- identical(label, "Fig4A")
  w <- if (wide) 14 else PANEL_W * TWO_UP_K
  hh <- if (wide) h else h * TWO_UP_K
  put <- function(obj, suffix)
    ggsave(file.path(dir, paste0(label, suffix, ".png")), obj,
           width = w, height = hh, dpi = DPI, bg = "white")
  put(p, "")
  put(p + labs(title = NULL), "_noT")
  if (has_legend) {
    put(p + theme(legend.position = "none"), "_noL")
    put(p + labs(title = NULL) + theme(legend.position = "none"), "_noTnoL")
  }
  cat(sprintf("  %-8s %-26s %s
", fig, label, if (has_legend) "4 variants" else "2 variants"))
}

cat("
exporting components
")
export_component(p2a,  "Fig2",  "Fig2A", 5.4, TRUE)
export_component(p2b,  "Fig2",  "Fig2B", 5.4, FALSE)
export_component(p2c,  "Fig2",  "Fig2C", 5.4, FALSE)
export_component(p2d,  "Fig2",  "Fig2D", 5.6, FALSE)
export_component(p3a,  "Fig3",  "Fig3A", 6.2, TRUE)
export_component(p3b,  "Fig3",  "Fig3B", 5.6, FALSE)
export_component(p3c,  "Fig3",  "Fig3C", 6.2, TRUE)
export_component(p3d,  "Fig3",  "Fig3D", 6.2, TRUE)
export_component(p4a,  "Fig4",  "Fig4A", 3.2, TRUE)
export_component(ps6a, "FigS5", "FigS5A", 5.8, FALSE)
export_component(ps6b, "FigS5", "FigS5B", 6.6, FALSE)
