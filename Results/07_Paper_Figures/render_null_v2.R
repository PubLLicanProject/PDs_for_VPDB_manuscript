# =============================================================================
# NULL-BASELINE PANELS, CLEAN VERSIONS FOR SUPPLEMENTARY FIGURE 2E-F
# -----------------------------------------------------------------------------
# WHY A NEW VERSION
#   Not because the old ones are wrong. plots_final_Jun2026/ was already built on
#   8,593 real and 9,998 random pairs, which is exactly the current data, and both
#   of its on-panel annotations check out (see below). The only thing that needs
#   to change is the house-style rule that no explanatory text sits on a panel.
#   The June outputs are left untouched as provenance.
#
# THE ANNOTATIONS, VERIFIED, AND WHICH NUMBER TO REPORT
#   "0.549 beats 96% of random"           -> 95.8% of random pairs fall below
#                                            gate 1. Correct; gate 1 alone.
#   "0.917 beats 50% of surviving random" -> 50.4% of the 417 random pairs that
#                                            pass gate 1 fall below gate 2.
#                                            Correct; gate 2 alone, conditional.
#   "beats 98% of random"                 -> 97.9%. BOTH GATES TOGETHER, and the
#                                            one to report.
#
#   The BioMedBERT gate only ever fires after the Levenshtein gate, so what a
#   reader needs is what the PATH excludes, not what either gate does alone. Of
#   9,998 random pairs, 417 pass gate 1 and 207 of those pass gate 2, so 207
#   would be assigned Gold and the tree excludes 97.9%. That also derives the
#   Results sentence "Gold assignments scored above 97.9% of randomly paired
#   PDs", which had no recorded derivation. Exact matches are Gold by rule and
#   are not in this pool.
#
# PANEL F IS CONDITIONAL, AND THAT MATTERS
#   The BioMedBERT gate is only ever applied to pairs that already passed the
#   Levenshtein gate, so panel F shows that subset: 6,116 of 8,591 real pairs and
#   417 of 9,998 random. Plotting it against all pairs would put the gate in a
#   place the deployed tree never evaluates. The conditioning must be stated in
#   the legend now that it cannot be stated on the panel.
#
# Run from this directory:  source("render_null_v2.R")
# =============================================================================
library(tidyverse)
library(scales)

BASE    <- 20
PANEL_W  <- 9
# Matches render_panels_v2.R; see the note there.
TWO_UP_K <- 0.625
DPI     <- 300

REPO <- normalizePath("../..", mustWork = TRUE)
OUT  <- "panels_v2"; dir.create(OUT, showWarnings = FALSE)
SC   <- file.path(REPO, "Results", "00_Scoring_method_comparison")
LS   <- file.path(REPO, "Results", "03_Commercial_vs_Fine_tuned_large_scale")

THR_LEV <- 0.5493230174081238
THR_BB  <- 0.9166175127029418

COL_POOL <- c("Matched"  = "#6A51A3",
              "Random"   = "#F4B8D0")

theme_p <- function() theme_minimal(base_size = BASE) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom", legend.title = element_blank(),
        legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(4, "pt"),
        plot.title.position = "plot",
        plot.title = element_text(face = "bold", size = BASE * 1.05),
        plot.margin = margin(6, 10, 4, 6))

# --------------------------------------------------------------------------- #
#  DATA                                                                        #
# --------------------------------------------------------------------------- #
real <- read_csv(file.path(LS, "PD_rows_all_models_full_scored_for_plots.csv"),
                 show_col_types = FALSE) %>%
  transmute(lev = SemSim_RPD_levenshtein, bb = SemSim_RPD_embed1_cosine)

rnd <- read_csv(file.path(SC, "biomedbert_null_pairs_B_llm_vs_gold_scored2.csv"),
                show_col_types = FALSE) %>%
  mutate(ta = str_squish(str_to_lower(text_a)), tb = str_squish(str_to_lower(text_b))) %>%
  filter(gene_a != gene_b, ta != tb) %>%
  transmute(lev = levenshtein, bb = cosine_score)

cat(sprintf("real pairs %s, random pairs %s\n", comma(nrow(real)), comma(nrow(rnd))))

dens <- function(dr, dn, var, thr, ttl, name, h = 5.4) {
  d <- bind_rows(tibble(value = dr[[var]], pool = "Matched"),
                 tibble(value = dn[[var]], pool = "Random")) %>%
    filter(!is.na(value)) %>%
    mutate(pool = factor(pool, levels = c("Matched", "Random")))
  below <- 100 * mean(dn[[var]] < thr, na.rm = TRUE)
  cat(sprintf("  %-14s gate %.4f: %.1f%% of random below; matched n=%d random n=%d\n",
              name, thr, below, sum(!is.na(dr[[var]])), sum(!is.na(dn[[var]]))))
  p <- ggplot(d, aes(value, fill = pool)) +
    geom_density(alpha = 0.62, colour = NA, adjust = 1.1) +
    geom_vline(xintercept = thr, linetype = "dashed", linewidth = 0.9) +
    scale_fill_manual(values = COL_POOL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(title = ttl, x = NULL, y = "Density") +
    theme_p()
  # Same canvas shrink as the other two-up panels, see render_panels_v2.R.
  ggsave(file.path(OUT, paste0(name, ".png")), p,
         width = PANEL_W * TWO_UP_K, height = h * TWO_UP_K, dpi = DPI, bg = "white")

  # Components for re-arrangement in PowerPoint, same four variants as the other
  # panels. These are Supplementary Figure 2 panels E and F.
  dir <- file.path(REPO, "EDITS_ONLY", "figure_components", "FigS2")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  lbl <- if (grepl("levenshtein", name)) "FigS2E" else "FigS2F"
  put <- function(obj, suffix)
    ggsave(file.path(dir, paste0(lbl, suffix, ".png")), obj,
           width = PANEL_W * TWO_UP_K, height = h * TWO_UP_K, dpi = DPI, bg = "white")
  put(p, "")
  put(p + labs(title = NULL), "_noT")
  put(p + theme(legend.position = "none"), "_noL")
  put(p + labs(title = NULL) + theme(legend.position = "none"), "_noTnoL")
  cat(sprintf("  component %s, 4 variants
", lbl))
  p
}

# Gate 1 is evaluated on everything.
dens(real, rnd, "lev", THR_LEV, "E  Levenshtein gate", "ps2e_null_levenshtein")

# Gate 2 is evaluated only on what passed gate 1.
dens(filter(real, lev >= THR_LEV), filter(rnd, lev >= THR_LEV),
     "bb", THR_BB, "F  BioMedBERT gate", "ps2f_null_biomedbert")

cat(sprintf("\nPanels in %s/. June originals left untouched in %s\n",
            OUT, file.path("00_Scoring_method_comparison", "plots_final_Jun2026")))
