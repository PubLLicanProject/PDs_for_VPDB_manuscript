# =============================================================================
# DECISION-TREE CLASSIFICATION OF PRODUCT DESCRIPTIONS  -  EXACT-EXCLUDED VARIANT
# -----------------------------------------------------------------------------
# Identical to decision_tree_PD_scoring.R EXCEPT the metric thresholds are fit on
# NON-EXACT-MATCH PDs only. Rationale:
#   * An exact string match to the curator PD is trivially "Excellent" and does
#     not need a learned metric threshold to be recognised. Such PDs sit at
#     Levenshtein = 1 and BioMedBERT cosine ~ 1, pile up at the top of the score
#     distribution, and pull the BioMedBERT "excellent" gate higher than it
#     should be for separating the genuinely-excellent-but-not-identical PDs from
#     merely-good ones.
#   * We therefore (i) PEEL OFF exact matches as automatic Gold/Excellent, and
#     (ii) fit the two-step tree on the remaining NON-EXACT PDs - the population
#     the thresholds are actually applied to at deployment.
#
# CONSISTENCY: the large-scale scorer must use the same rule - exact match ->
# auto-Gold, thresholds applied to the rest. See
# ScorePlotter_LargeScaleAssessment_tidy_v3_exact_excluded.R.
#
# CAVEAT (sample size): removing exact matches shrinks the Excellent class used
# for fitting, so the BioMedBERT cut is noisier and its bootstrap CI wider. The
# counts of (exact excluded / non-exact excellent remaining) are printed below so
# the stability of the cut can be judged.
#
# "exact" is defined as normalised Levenshtein == 1 (<=> identical cleaned
# strings <=> Exact_clean == 1), so no extra column is required.
#
# NOTE ON SCORING CONSISTENCY (inherited): thresholds are fit on the curator dev set
# scored by the CURRENT patched pipeline (PD_rows_all_models_full_scored_for_plots.csv
# in this folder), the SAME scoring used at deployment - as in decision_tree_PD_scoring.R.
# =============================================================================

library(tidyverse)
library(pROC)
library(patchwork)

# --------------------------------------------------------------------------- #
#  CONFIG                                                                      #
# --------------------------------------------------------------------------- #
CURATOR_FILE        <- "./Curator_scores.csv"
CURATOR_SCORES_FILE <- "./PD_rows_all_models_full_scored_for_plots.csv"   # patched dev re-score; RPDs match curator grades
LEV_COL             <- "SemSim_RPD_levenshtein"
BB_COL              <- "SemSim_RPD_embed1_cosine"
OUTPUT_DIR          <- "./decision_tree_approach_plots_exact_excluded/"
THRESH_OUT          <- "./decision_tree_thresholds_exact_excluded.csv"
EXACT_EPS           <- 1e-9        # normalised Levenshtein == 1 -> exact (Exact_clean)
BASE                <- 20
N_BOOT              <- 2000
SEED                <- 42
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

class_cols <- c("Excellent" = "#D4AF37",            # gold
                "Good" = "#7F8C8D",                 # silver
                "Acceptable or worse" = "#C0626A")  # muted red (curator review)
class_levels <- c("Acceptable or worse", "Good", "Excellent")

# Full curator scale, kept for DISPLAY ONLY in the confusion matrices + decision
# regions (the classifier/gates stay 3-class; only the curator 'truth' is shown in
# full, so a curator can see where 'Poor' PDs fall under the gating).
cat_label   <- c("1" = "Excellent", "2" = "Good", "3" = "Acceptable",
                 "4" = "Unacceptable", "5" = "Poor")
full_levels <- c("Poor", "Unacceptable", "Acceptable", "Good", "Excellent")  # worst -> best
full_cols   <- c("Excellent" = "#D4AF37", "Good" = "#7F8C8D", "Acceptable" = "#E0A458",
                 "Unacceptable" = "#C0626A", "Poor" = "#6E1B1B")

# --------------------------------------------------------------------------- #
#  LOAD CURATOR GRADES + METRICS                                              #
# --------------------------------------------------------------------------- #
curator <- read_csv(CURATOR_FILE, show_col_types = FALSE) %>% rename_with(trimws)

scores <- read_csv(CURATOR_SCORES_FILE, show_col_types = FALSE) %>%
  select(pmid, gene_ID, lev = all_of(LEV_COL), bb = all_of(BB_COL)) %>%
  mutate(pmid = as.character(pmid), gene_ID = as.character(gene_ID))

dat <- curator %>%
  mutate(pmid = as.character(pmid), gene_ID = as.character(gene_ID)) %>%
  inner_join(scores, by = c("pmid", "gene_ID")) %>%
  filter(!is.na(lev), !is.na(bb), !is.na(`Assigned Category`)) %>%
  mutate(
    curator3 = factor(case_when(
      `Assigned Category` == 1 ~ "Excellent",
      `Assigned Category` == 2 ~ "Good",
      TRUE                     ~ "Acceptable or worse"),
      levels = class_levels),
    good_or_better = `Assigned Category` <= 2,   # Excellent or Good
    is_excellent   = `Assigned Category` == 1,
    is_exact       = lev >= 1 - EXACT_EPS,       # NEW: exact string match (auto-Gold)
    curator_full   = fct_drop(factor(cat_label[as.character(`Assigned Category`)],
                                     levels = full_levels))   # full grade for display
  )

cat(sprintf("Matched %d curator-graded PDs.\n", nrow(dat)))
cat("Three-class curator distribution:\n"); print(table(dat$curator3))

# --------------------------------------------------------------------------- #
#  EXACT-MATCH PEEL-OFF + FITTING SUBSET                                       #
# --------------------------------------------------------------------------- #
n_exact     <- sum(dat$is_exact)
n_exc       <- sum(dat$is_excellent)
n_exc_exact <- sum(dat$is_excellent &  dat$is_exact)
n_exc_ne    <- sum(dat$is_excellent & !dat$is_exact)

cat("\n--- Exact-match peel-off ---\n")
cat(sprintf("  exact matches (auto-Gold, excluded from fit): %d / %d (%.0f%%)\n",
            n_exact, nrow(dat), 100 * n_exact / nrow(dat)))
cat(sprintf("  curator-Excellent PDs: %d total -> %d exact / %d NON-exact (used to fit the BioMedBERT gate)\n",
            n_exc, n_exc_exact, n_exc_ne))
if (n_exc_ne < 10)
  cat("  ** WARNING: < 10 non-exact Excellent PDs - the BioMedBERT gate will be unstable (wide CI). **\n")

dat_fit <- dat %>% filter(!is_exact)          # thresholds fit on NON-exact PDs only
cat(sprintf("  non-exact PDs used for threshold fitting: %d\n", nrow(dat_fit)))

# --------------------------------------------------------------------------- #
#  THRESHOLD DERIVATION (Youden's J, bootstrap CI) - on the NON-EXACT subset   #
# --------------------------------------------------------------------------- #
youden_cut <- function(label, score, n_boot = N_BOOT, seed = SEED) {
  ok <- !is.na(label) & !is.na(score)
  l <- label[ok]; s <- score[ok]
  roc_obj <- pROC::roc(l, s, direction = "<", quiet = TRUE)
  bc <- as.data.frame(pROC::coords(roc_obj, "best", best.method = "youden",
                                   ret = c("threshold", "sensitivity", "specificity"),
                                   transpose = FALSE))[1, ]
  set.seed(seed)
  boot <- replicate(n_boot, {
    idx <- sample(length(s), replace = TRUE)
    if (length(unique(l[idx])) < 2) return(NA_real_)
    r <- pROC::roc(l[idx], s[idx], direction = "<", quiet = TRUE)
    as.data.frame(pROC::coords(r, "best", best.method = "youden",
                               ret = "threshold", transpose = FALSE))[1, 1]
  })
  list(threshold = bc$threshold, sensitivity = bc$sensitivity, specificity = bc$specificity,
       auc = as.numeric(pROC::auc(roc_obj)),
       ci_low = unname(quantile(boot, .025, na.rm = TRUE)),
       ci_high = unname(quantile(boot, .975, na.rm = TRUE)))
}

# --- Tree A: Levenshtein gates good-or-better, then BioMedBERT promotes to excellent
lev_fit <- youden_cut(dat_fit$good_or_better, dat_fit$lev)
lev_thr <- lev_fit$threshold
gb      <- dat_fit %>% filter(good_or_better)
bb_fit  <- youden_cut(gb$is_excellent, gb$bb)
bb_thr  <- bb_fit$threshold

cat(sprintf("\n[Tree A] STEP 1 Levenshtein (good-or-better): %.3f  [95%% CI %.3f-%.3f]  AUC=%.2f\n",
            lev_thr, lev_fit$ci_low, lev_fit$ci_high, lev_fit$auc))
cat(sprintf("[Tree A] STEP 2 BioMedBERT (excellent | good+): %.3f  [95%% CI %.3f-%.3f]  AUC=%.2f\n",
            bb_thr, bb_fit$ci_low, bb_fit$ci_high, bb_fit$auc))

# --- Tree B (DEPLOYED): BioMedBERT pulls out excellent first, then Levenshtein
bb_exc_fit   <- youden_cut(dat_fit$is_excellent, dat_fit$bb)               # excellent vs rest
non_exc      <- dat_fit %>% filter(`Assigned Category` >= 2)               # curator: good or worse
lev_good_fit <- youden_cut(non_exc$`Assigned Category` == 2, non_exc$lev)  # good vs acc-worse
bb_exc_thr   <- bb_exc_fit$threshold
lev_good_thr <- lev_good_fit$threshold

cat(sprintf("\n[Tree B] STEP 1 BioMedBERT (excellent): %.3f  [95%% CI %.3f-%.3f]  AUC=%.2f\n",
            bb_exc_thr, bb_exc_fit$ci_low, bb_exc_fit$ci_high, bb_exc_fit$auc))
cat(sprintf("[Tree B] STEP 2 Levenshtein (good vs acc-worse): %.3f  [95%% CI %.3f-%.3f]  AUC=%.2f\n",
            lev_good_thr, lev_good_fit$ci_low, lev_good_fit$ci_high, lev_good_fit$auc))
cat(sprintf("  (compare original all-hits Tree B: BioMedBERT 0.913, Levenshtein 0.559)\n"))

# --------------------------------------------------------------------------- #
#  DEPLOYMENT RULE = exact -> Excellent (auto-Gold), else the tree            #
# --------------------------------------------------------------------------- #
# Wrap any metric-based prediction so exact matches are forced to "Excellent".
apply_exact <- function(pred)
  factor(if_else(dat$is_exact, "Excellent", as.character(pred)), levels = class_levels)

dt_classify <- function(lev, bb, lev_thr, bb_thr) factor(case_when(
  is.na(lev) | is.na(bb) ~ NA_character_,
  lev <  lev_thr         ~ "Acceptable or worse",
  bb  >= bb_thr          ~ "Excellent",
  TRUE                   ~ "Good"),
  levels = class_levels)

dat <- dat %>% mutate(dt_pred = apply_exact(dt_classify(lev, bb, lev_thr, bb_thr)),
                      composite = rowMeans(cbind(lev, bb), na.rm = TRUE))

confusion <- dat %>% count(curator_full, dt_pred) %>% complete(curator_full, dt_pred, fill = list(n = 0))
accuracy  <- mean(dat$curator3 == dat$dt_pred, na.rm = TRUE)
acc_ne    <- mean(dat$curator3[!dat$is_exact] == dat$dt_pred[!dat$is_exact], na.rm = TRUE)
cat(sprintf("\nDeployment rule (Tree A + exact-auto-Gold) 3-class accuracy: %.1f%% overall; %.1f%% on non-exact only\n",
            100 * accuracy, 100 * acc_ne))

# --------------------------------------------------------------------------- #
#  TREE A FIGURES (fit on non-exact; exact matches shown as auto-Gold)        #
# --------------------------------------------------------------------------- #
# (1) STEP 1: Levenshtein by good-or-better vs acceptable-or-worse (fit subset)
p1_df <- dat_fit %>% mutate(grp = factor(if_else(good_or_better, "Good or better", "Acceptable or worse"),
                                         levels = c("Acceptable or worse", "Good or better")))
p1 <- ggplot(p1_df, aes(grp, lev, fill = grp)) +
  geom_boxplot(alpha = 0.85, width = 0.6, outlier.alpha = 0.4) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  geom_hline(yintercept = lev_thr, linetype = "dashed", linewidth = 1.2, colour = "grey20") +
  annotate("text", x = 0.6, y = lev_thr, vjust = -0.6, hjust = 0,
           label = sprintf("cut = %.2f", lev_thr), fontface = "bold", size = 5) +
  scale_fill_manual(values = c("Acceptable or worse" = "#C0626A", "Good or better" = "#7F8C8D"), guide = "none") +
  labs(x = NULL, y = "Levenshtein similarity",
       title = "Step 1 - Levenshtein gates 'good or better'") +
  theme_minimal(base_size = BASE) + theme(plot.title = element_text(face = "bold"))

# (2) STEP 2: BioMedBERT among good-or-better (fit subset), excellent vs good
p2_df <- gb %>% mutate(grp = factor(if_else(is_excellent, "Excellent", "Good"), levels = c("Good", "Excellent")))
p2 <- ggplot(p2_df, aes(grp, bb, fill = grp)) +
  geom_boxplot(alpha = 0.85, width = 0.6, outlier.alpha = 0.4) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  geom_hline(yintercept = bb_thr, linetype = "dashed", linewidth = 1.2, colour = "grey20") +
  annotate("text", x = 0.6, y = bb_thr, vjust = -0.6, hjust = 0,
           label = sprintf("cut = %.2f", bb_thr), fontface = "bold", size = 5) +
  scale_fill_manual(values = c("Good" = "#7F8C8D", "Excellent" = "#D4AF37"), guide = "none") +
  labs(x = NULL, y = "BioMedBERT cosine",
       title = "Step 2 - BioMedBERT promotes to 'excellent'") +
  theme_minimal(base_size = BASE) + theme(plot.title = element_text(face = "bold"))

# (3) Decision regions (Tree A): exact matches marked distinctly (auto-Gold)
p3 <- ggplot(dat, aes(lev, bb)) +
  annotate("rect", xmin = -Inf, xmax = lev_thr, ymin = -Inf, ymax = Inf, fill = "#C0626A", alpha = 0.06) +
  annotate("rect", xmin = lev_thr, xmax = Inf, ymin = -Inf, ymax = bb_thr, fill = "#7F8C8D", alpha = 0.06) +
  annotate("rect", xmin = lev_thr, xmax = Inf, ymin = bb_thr, ymax = Inf, fill = "#D4AF37", alpha = 0.10) +
  geom_vline(xintercept = lev_thr, linetype = "dashed", linewidth = 1.2, colour = "grey20") +
  annotate("segment", x = lev_thr, xend = max(dat$lev, na.rm = TRUE), y = bb_thr, yend = bb_thr,
           linetype = "dashed", linewidth = 1.2, colour = "grey20") +
  geom_point(aes(colour = curator_full, shape = is_exact), size = 2.4, alpha = 0.85) +
  scale_colour_manual(values = full_cols, name = "Curator grade") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4), name = NULL,
                     labels = c(`FALSE` = "non-exact (fit)", `TRUE` = "exact (auto-Gold)")) +
  labs(x = "Levenshtein similarity", y = "BioMedBERT cosine",
       title = "Decision regions vs curator grades") +
  theme_minimal(base_size = BASE) +
  # Legends sit below the panel: side by side above, they overflow its
  # width and clip when patchwork composes the overview. The fit subset
  # and the auto-Gold rule are described in the figure caption.
  theme(legend.position = "bottom", legend.box = "vertical",
        legend.margin = margin(0, 0, 0, 0),
        plot.title = element_text(face = "bold"))

# (4) Confusion matrix (deployment rule)
p4 <- ggplot(confusion, aes(dt_pred, curator_full, fill = n)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = n), fontface = "bold", size = 7) +
  scale_fill_gradient(low = "grey95", high = "#377EB8", guide = "none") +
  labs(x = "Predicted (exact->Gold + Tree A)", y = "Curator grade",
       title = sprintf("Confusion (accuracy = %.0f%%)", 100 * accuracy)) +
  theme_minimal(base_size = BASE) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), plot.title = element_text(face = "bold"))

ggsave(file.path(OUTPUT_DIR, "step1_levenshtein_gate.png"), p1, width = 8, height = 7, dpi = 300)
ggsave(file.path(OUTPUT_DIR, "step2_biomedbert_gate.png"),  p2, width = 8, height = 7, dpi = 300)
ggsave(file.path(OUTPUT_DIR, "decision_regions.png"),       p3, width = 10, height = 8, dpi = 300)
ggsave(file.path(OUTPUT_DIR, "confusion_matrix.png"),       p4, width = 8, height = 7, dpi = 300)
combined <- (p1 | p2) / (p3 | p4) + plot_annotation(tag_levels = "A")
ggsave(file.path(OUTPUT_DIR, "decision_tree_overview.png"), combined, width = 18, height = 15, dpi = 300)

# =============================================================================
#  APPROACH COMPARISON (5 classifiers; all fit on non-exact + exact->auto-Gold)
# =============================================================================
confusion_plot <- function(pred, title, truth_full = dat$curator_full, truth3 = dat$curator3) {
  cm  <- tibble(truth = truth_full, pred = pred) %>%
    count(truth, pred) %>% complete(truth, pred, fill = list(n = 0))
  acc <- mean(truth3 == pred, na.rm = TRUE)
  list(acc = acc,
       plot = ggplot(cm, aes(pred, truth, fill = n)) +
         geom_tile(colour = "white", linewidth = 1) +
         geom_text(aes(label = n), fontface = "bold", size = 6) +
         scale_fill_gradient(low = "grey95", high = "#377EB8", guide = "none") +
         labs(x = "Predicted", y = "Curator",
              title = sprintf("%s\n(accuracy = %.0f%%)", title, 100 * acc)) +
         theme_minimal(base_size = BASE) +
         theme(axis.text.x = element_text(angle = 20, hjust = 1),
               plot.title = element_text(face = "bold", size = BASE - 2)))
}

classify_3 <- function(metric, t_lower, t_upper) factor(case_when(
  is.na(metric)     ~ NA_character_,
  metric >= t_upper ~ "Excellent",
  metric >= t_lower ~ "Good",
  TRUE              ~ "Acceptable or worse"),
  levels = class_levels)
# single-metric cuts fit on the non-exact subset, then exact -> auto-Gold
single_metric_preds <- function(metric) {
  keep    <- !dat$is_exact
  t_lower <- youden_cut(dat$good_or_better[keep], metric[keep], n_boot = 1)$threshold
  t_upper <- youden_cut(dat$is_excellent[keep],   metric[keep], n_boot = 1)$threshold
  apply_exact(classify_3(metric, t_lower, max(t_upper, t_lower)))
}

pred_B <- apply_exact(factor(case_when(
  is.na(dat$bb) | is.na(dat$lev) ~ NA_character_,
  dat$bb  >= bb_exc_thr          ~ "Excellent",
  dat$lev >= lev_good_thr        ~ "Good",
  TRUE                           ~ "Acceptable or worse"),
  levels = class_levels))

c_treeA <- confusion_plot(dat$dt_pred,                  "Tree A: Levenshtein -> BioMedBERT")
c_treeB <- confusion_plot(pred_B,                        "Tree B: BioMedBERT -> Levenshtein")
c_lev   <- confusion_plot(single_metric_preds(dat$lev), "Levenshtein only")
c_bb    <- confusion_plot(single_metric_preds(dat$bb),  "BioMedBERT only")
c_comp  <- confusion_plot(single_metric_preds(dat$composite), "Composite only")

acc_ne_of <- function(pred) mean(dat$curator3[!dat$is_exact] == pred[!dat$is_exact], na.rm = TRUE)
acc_tbl <- tibble(
  approach          = c("Tree A (Lev->BB)", "Tree B (BB->Lev)", "Levenshtein only",
                        "BioMedBERT only", "Composite only"),
  accuracy_overall  = c(c_treeA$acc, c_treeB$acc, c_lev$acc, c_bb$acc, c_comp$acc),
  accuracy_nonexact = c(acc_ne_of(dat$dt_pred), acc_ne_of(pred_B),
                        acc_ne_of(single_metric_preds(dat$lev)),
                        acc_ne_of(single_metric_preds(dat$bb)),
                        acc_ne_of(single_metric_preds(dat$composite)))
) %>% arrange(desc(accuracy_nonexact))
cat("\n--- 3-class accuracy by approach (exact-excluded fit) ---\n"); print(acc_tbl)
write_csv(acc_tbl, file.path(OUTPUT_DIR, "approach_accuracy.csv"))

comparison <- (c_treeA$plot | c_treeB$plot) /
              (c_lev$plot | c_bb$plot | c_comp$plot) +
  plot_annotation(title = "Classification approach comparison (3-class, exact-excluded fit)",
                  theme = theme(plot.title = element_text(face = "bold", size = BASE)))
ggsave(file.path(OUTPUT_DIR, "approach_comparison_confusion.png"),
       comparison, width = 20, height = 13, dpi = 300)

# =============================================================================
#  TREE B FIGURES (BioMedBERT -> Levenshtein) - the DEPLOYED tree
# =============================================================================
# (1) STEP 1: BioMedBERT separates excellent from rest (non-exact fit subset)
pB1_df <- dat_fit %>% mutate(grp = factor(if_else(is_excellent, "Excellent", "Good or worse"),
                                          levels = c("Good or worse", "Excellent")))
pB1 <- ggplot(pB1_df, aes(grp, bb, fill = grp)) +
  geom_boxplot(alpha = 0.85, width = 0.6, outlier.alpha = 0.4) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  geom_hline(yintercept = bb_exc_thr, linetype = "dashed", linewidth = 1.2, colour = "grey20") +
  annotate("text", x = 0.6, y = bb_exc_thr, vjust = -0.6, hjust = 0,
           label = sprintf("cut = %.2f", bb_exc_thr), fontface = "bold", size = 5) +
  scale_fill_manual(values = c("Good or worse" = "#7F8C8D", "Excellent" = "#D4AF37"), guide = "none") +
  labs(x = NULL, y = "BioMedBERT cosine",
       title = "Step 1 - BioMedBERT gates 'excellent'",
       subtitle = sprintf("non-exact PDs only (excellent n = %d of %d)", n_exc_ne, nrow(dat_fit))) +
  theme_minimal(base_size = BASE) + theme(plot.title = element_text(face = "bold"))

# (2) STEP 2: among non-excellent (non-exact), Levenshtein splits good vs acc-worse
pB2_df <- non_exc %>% mutate(grp = factor(if_else(`Assigned Category` == 2, "Good", "Acceptable or worse"),
                                          levels = c("Acceptable or worse", "Good")))
pB2 <- ggplot(pB2_df, aes(grp, lev, fill = grp)) +
  geom_boxplot(alpha = 0.85, width = 0.6, outlier.alpha = 0.4) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  geom_hline(yintercept = lev_good_thr, linetype = "dashed", linewidth = 1.2, colour = "grey20") +
  annotate("text", x = 0.6, y = lev_good_thr, vjust = -0.6, hjust = 0,
           label = sprintf("cut = %.2f", lev_good_thr), fontface = "bold", size = 5) +
  scale_fill_manual(values = c("Acceptable or worse" = "#C0626A", "Good" = "#7F8C8D"), guide = "none") +
  labs(x = NULL, y = "Levenshtein similarity",
       title = "Step 2 - Levenshtein splits the remainder") +
  theme_minimal(base_size = BASE) + theme(plot.title = element_text(face = "bold"))

# (3) Tree B decision regions: exact matches marked distinctly (auto-Gold)
pB3 <- ggplot(dat, aes(lev, bb)) +
  annotate("rect", xmin = -Inf, xmax = Inf,          ymin = bb_exc_thr, ymax = Inf,        fill = "#D4AF37", alpha = 0.10) +
  annotate("rect", xmin = lev_good_thr, xmax = Inf,  ymin = -Inf,       ymax = bb_exc_thr, fill = "#7F8C8D", alpha = 0.06) +
  annotate("rect", xmin = -Inf, xmax = lev_good_thr, ymin = -Inf,       ymax = bb_exc_thr, fill = "#C0626A", alpha = 0.06) +
  geom_hline(yintercept = bb_exc_thr, linetype = "dashed", linewidth = 1.2, colour = "grey20") +
  annotate("segment", x = lev_good_thr, xend = lev_good_thr,
           y = min(dat$bb, na.rm = TRUE), yend = bb_exc_thr,
           linetype = "dashed", linewidth = 1.2, colour = "grey20") +
  geom_point(aes(colour = curator_full, shape = is_exact), size = 2.4, alpha = 0.85) +
  scale_colour_manual(values = full_cols, name = "Curator grade") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 4), name = NULL,
                     labels = c(`FALSE` = "non-exact (fit)", `TRUE` = "exact (auto-Gold, excluded from fit)")) +
  labs(x = "Levenshtein similarity", y = "BioMedBERT cosine",
       title = "Tree B decision regions vs curator grades (exact-excluded fit)",
       subtitle = sprintf("above %.2f BioMedBERT = excellent; else right of %.2f Levenshtein = good",
                          bb_exc_thr, lev_good_thr)) +
  theme_minimal(base_size = BASE) +
  theme(legend.position = "top", plot.title = element_text(face = "bold"))

ggsave(file.path(OUTPUT_DIR, "treeB_step1_biomedbert_gate.png"), pB1, width = 8,  height = 7, dpi = 300)
ggsave(file.path(OUTPUT_DIR, "treeB_step2_levenshtein_gate.png"), pB2, width = 8,  height = 7, dpi = 300)
ggsave(file.path(OUTPUT_DIR, "treeB_decision_regions.png"),       pB3, width = 10, height = 8, dpi = 300)
overview_B <- (pB1 | pB2) / (pB3 | c_treeB$plot) + plot_annotation(tag_levels = "A")
ggsave(file.path(OUTPUT_DIR, "treeB_overview.png"), overview_B, width = 18, height = 15, dpi = 300)

# =============================================================================
#  EXPORT THRESHOLDS (both trees) for the large-scale curator-review script
#  Same schema + rule names as decision_tree_thresholds.csv (so the scoreplotter
#  reads them unchanged) + extra source columns.
# =============================================================================
tibble(
  tree           = c("A", "A", "B", "B"),
  step           = c(1L, 2L, 1L, 2L),
  rule           = c("levenshtein_good_or_better", "biomedbert_excellent",
                     "biomedbert_excellent_gate", "levenshtein_good_gate"),
  metric         = c(LEV_COL, BB_COL, BB_COL, LEV_COL),
  threshold      = c(lev_thr, bb_thr, bb_exc_thr, lev_good_thr),
  ci_low         = c(lev_fit$ci_low, bb_fit$ci_low, bb_exc_fit$ci_low, lev_good_fit$ci_low),
  ci_high        = c(lev_fit$ci_high, bb_fit$ci_high, bb_exc_fit$ci_high, lev_good_fit$ci_high),
  exact_excluded = TRUE,
  n_fit          = nrow(dat_fit),
  n_excellent_nonexact = n_exc_ne
) %>% write_csv(THRESH_OUT)
cat(sprintf("\nThresholds (exact-excluded, both trees) exported -> %s\n", THRESH_OUT))

cat("\nDone. Figures written to", OUTPUT_DIR, "\n")
