# =============================================================================
# DECISION-TREE CLASSIFICATION OF PRODUCT DESCRIPTIONS
# -----------------------------------------------------------------------------
# Collaborator-driven revision of the threshold approach.
#
# Rationale:
#   * A separate "Poor" box rests on only ~2 curator-graded PDs and is
#     misleading, so the ordinal curator scale is collapsed to THREE classes:
#         Excellent (1)  |  Good (2)  |  Acceptable or worse (3-5).
#   * Two-step decision tree (rather than one composite threshold):
#         STEP 1  Levenshtein  -> is the PD "good or better"?      (Lev >= lev_thr)
#         STEP 2  BioMedBERT    -> of those, which are "excellent"? (BB  >= bb_thr)
#     i.e. Levenshtein gates good-or-better, BioMedBERT then promotes to excellent.
#   * Bronze / "acceptable+" is dropped entirely (no sound basis: 2 Poor PDs).
#
# Each split threshold is the ROC-optimal (Youden's J) cut on the curator data,
# with a bootstrap CI. Thresholds are exported for the large-scale application
# (../03_.../*for_manual_review*).
#
# NOTE ON SCORING CONSISTENCY: thresholds are now fit on the curator dev set as
# scored by the CURRENT patched pipeline (PD_rows_all_models_full_scored_for_plots.csv
# in this folder: Greek->Latin + ", putative" comma stripping, multi-reference
# best-match) - the SAME scoring used for large-scale deployment, so calibration and
# deployment are on identical footing. The dev RPDs in this file exactly match the
# curator-graded PDs (validated 96/96).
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
OUTPUT_DIR          <- "./decision_tree_approach_plots_final/"
THRESH_OUT          <- "./decision_tree_thresholds.csv"
BASE                <- 22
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
full_cols   <- c("Excellent" = "#D4AF37", "Good" = "#7F8C8D", "Acceptable" = "#B08D57",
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
    curator_full   = fct_drop(factor(cat_label[as.character(`Assigned Category`)],
                                     levels = full_levels))   # full grade for display
  )

cat(sprintf("Matched %d curator-graded PDs.\n", nrow(dat)))
cat("Three-class curator distribution:\n"); print(table(dat$curator3))

# --------------------------------------------------------------------------- #
#  THRESHOLD DERIVATION (Youden's J, with bootstrap CI)                       #
# --------------------------------------------------------------------------- #
# Optimal cut separating a binary label by `score` (higher score = positive).
youden_cut <- function(label, score, n_boot = N_BOOT, seed = SEED) {
  ok <- !is.na(label) & !is.na(score)
  l <- label[ok]; s <- score[ok]
  roc_obj <- pROC::roc(l, s, direction = "<", quiet = TRUE)
  bc <- as.data.frame(pROC::coords(roc_obj, "best", best.method = "youden",
                                   ret = c("threshold", "sensitivity", "specificity"),
                                   transpose = FALSE))[1, ]
  auc_ci <- as.numeric(pROC::ci.auc(roc_obj))   # DeLong 95% CI: c(low, auc, high)
  set.seed(seed)
  boot <- replicate(n_boot, {
    idx <- sample(length(s), replace = TRUE)
    if (length(unique(l[idx])) < 2) return(NA_real_)
    r <- pROC::roc(l[idx], s[idx], direction = "<", quiet = TRUE)
    as.data.frame(pROC::coords(r, "best", best.method = "youden",
                               ret = "threshold", transpose = FALSE))[1, 1]
  })
  list(threshold = bc$threshold, sensitivity = bc$sensitivity, specificity = bc$specificity,
       auc = as.numeric(pROC::auc(roc_obj)), auc_low = auc_ci[1], auc_high = auc_ci[3],
       n_pos = sum(as.logical(l)), n_neg = sum(!as.logical(l)),
       boot = boot[!is.na(boot)], roc = roc_obj,
       ci_low = unname(quantile(boot, .025, na.rm = TRUE)),
       ci_high = unname(quantile(boot, .975, na.rm = TRUE)))
}

# STEP 1 - Levenshtein gates "good or better" (vs acceptable or worse)
lev_fit <- youden_cut(dat$good_or_better, dat$lev)
lev_thr <- lev_fit$threshold

# lev_fit <- youden_cut(dat$is_excellent, dat$lev)
# lev_thr <- lev_fit$threshold

# STEP 2 - BioMedBERT promotes "good or better" to "excellent" (vs good)
gb <- dat %>% filter(good_or_better)
bb_fit <- youden_cut(gb$is_excellent, gb$bb)
bb_thr <- bb_fit$threshold

cat(sprintf("\nSTEP 1  Levenshtein cut (good-or-better): %.3f  [95%% CI %.3f-%.3f]  AUC=%.2f  sens=%.2f spec=%.2f\n",
            lev_thr, lev_fit$ci_low, lev_fit$ci_high, lev_fit$auc, lev_fit$sensitivity, lev_fit$specificity))
cat(sprintf("STEP 2  BioMedBERT cut (excellent | good+): %.3f  [95%% CI %.3f-%.3f]  AUC=%.2f  sens=%.2f spec=%.2f\n",
            bb_thr, bb_fit$ci_low, bb_fit$ci_high, bb_fit$auc, bb_fit$sensitivity, bb_fit$specificity))

# --------------------------------------------------------------------------- #
#  APPLY THE DECISION TREE + EVALUATE                                         #
# --------------------------------------------------------------------------- #
dt_classify <- function(lev, bb, lev_thr, bb_thr) factor(case_when(
  is.na(lev) | is.na(bb) ~ NA_character_,
  lev <  lev_thr         ~ "Acceptable or worse",
  bb  >= bb_thr          ~ "Excellent",
  TRUE                   ~ "Good"),
  levels = class_levels)

dat <- dat %>% mutate(dt_pred = dt_classify(lev, bb, lev_thr, bb_thr))

confusion <- dat %>% count(curator_full, dt_pred) %>% complete(curator_full, dt_pred, fill = list(n = 0))
accuracy  <- mean(dat$curator3 == dat$dt_pred, na.rm = TRUE)
cat(sprintf("\nDecision-tree 3-class accuracy on curator set: %.1f%%\n", 100 * accuracy))
cat("Confusion (rows = curator, cols = predicted):\n")
print(pivot_wider(confusion, names_from = dt_pred, values_from = n))

# (Thresholds for BOTH trees are exported together near the end, once Tree B
#  has also been fitted.)

# --------------------------------------------------------------------------- #
#  FIGURES                                                                     #
# --------------------------------------------------------------------------- #
dash <- function(...) geom_hline(..., linetype = "dashed", linewidth = 1.2, colour = "grey20")

# (1) STEP 1: Levenshtein by good-or-better vs acceptable-or-worse
p1_df <- dat %>% mutate(grp = factor(if_else(good_or_better, "Good or better", "Acceptable or worse"),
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
  theme_minimal(base_size = BASE) +
  theme(plot.title = element_text(face = "bold"))

# (2) STEP 2: BioMedBERT among good-or-better, excellent vs good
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
  theme_minimal(base_size = BASE) +
  theme(plot.title = element_text(face = "bold"))

# (3) Decision regions: Levenshtein (x) vs BioMedBERT (y), coloured by curator class
p3 <- ggplot(dat, aes(lev, bb, colour = curator_full)) +
  annotate("rect", xmin = -Inf, xmax = lev_thr, ymin = -Inf, ymax = Inf, fill = "#C0626A", alpha = 0.06) +
  annotate("rect", xmin = lev_thr, xmax = Inf, ymin = -Inf, ymax = bb_thr, fill = "#7F8C8D", alpha = 0.06) +
  annotate("rect", xmin = lev_thr, xmax = Inf, ymin = bb_thr, ymax = Inf, fill = "#D4AF37", alpha = 0.10) +
  geom_vline(xintercept = lev_thr, linetype = "dashed", linewidth = 1.2, colour = "grey20") +
  annotate("segment", x = lev_thr, xend = max(dat$lev, na.rm = TRUE), y = bb_thr, yend = bb_thr,
           linetype = "dashed", linewidth = 1.2, colour = "grey20") +
  geom_point(size = 2.4, alpha = 0.8) +
  scale_colour_manual(values = full_cols, name = "Curator grade") +
  labs(x = "Levenshtein similarity", y = "BioMedBERT cosine",
       title = "Decision regions vs curator grades",
       subtitle = sprintf("left of %.2f = acceptable-or-worse; right + above %.2f = excellent; else good",
                          lev_thr, bb_thr)) +
  theme_minimal(base_size = BASE) +
  theme(legend.position = "top", plot.title = element_text(face = "bold"))

# (4) Confusion matrix
p4 <- ggplot(confusion, aes(dt_pred, curator_full, fill = n)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = n), fontface = "bold", size = 7) +
  scale_fill_gradient(low = "grey95", high = "#377EB8", guide = "none") +
  labs(x = "Decision-tree prediction", y = "Curator grade",
       title = sprintf("Confusion (accuracy = %.0f%%)", 100 * accuracy)) +
  theme_minimal(base_size = BASE) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), plot.title = element_text(face = "bold"))

ggsave(file.path(OUTPUT_DIR, "step1_levenshtein_gate.png"), p1, width = 8, height = 7, dpi = 300)
ggsave(file.path(OUTPUT_DIR, "step2_biomedbert_gate.png"),  p2, width = 8, height = 7, dpi = 300)
ggsave(file.path(OUTPUT_DIR, "decision_regions.png"),       p3, width = 10, height = 8, dpi = 300)
ggsave(file.path(OUTPUT_DIR, "confusion_matrix.png"),       p4, width = 8, height = 7, dpi = 300)

combined <- (p1 | p2) / (p3 | p4) + plot_annotation(tag_levels = "A")
ggsave(file.path(OUTPUT_DIR, "decision_tree_overview.png"), combined, width = 19, height = 15, dpi = 300)

# =============================================================================
#  ALTERNATIVE TREE + SINGLE-METRIC / COMPOSITE COMPARISON
#  All classifiers are 3-class (acceptable-or-worse / good / excellent) and are
#  judged by their confusion matrix + accuracy against the curator grades.
# =============================================================================
dat <- dat %>% mutate(composite = rowMeans(cbind(lev, bb), na.rm = TRUE))

# 3-class confusion tile + accuracy for any predicted factor
confusion_plot <- function(pred, title, truth_full = dat$curator_full, truth3 = dat$curator3) {
  cm  <- tibble(truth = truth_full, pred = pred) %>%
    count(truth, pred) %>% complete(truth, pred, fill = list(n = 0))
  acc <- mean(truth3 == pred, na.rm = TRUE)
  list(acc = acc,
       plot = ggplot(cm, aes(pred, truth, fill = n)) +
         geom_tile(colour = "white", linewidth = 1) +
         geom_text(aes(label = n), fontface = "bold", size = 8) +
         scale_fill_gradient(low = "grey95", high = "#377EB8", guide = "none") +
         labs(x = "Predicted", y = "Curator") + #,
              # title = sprintf("%s\n(accuracy = %.0f%%)", title, 100 * acc)) +
         theme_minimal(base_size = BASE + 2) +
         theme(axis.text.x = element_text(angle = 20, hjust = 1),
               plot.title = element_text(face = "bold", size = BASE - 2)))
}

# Single-metric 3-class classifier: two ordinal cuts on one metric
classify_3 <- function(metric, t_lower, t_upper) factor(case_when(
  is.na(metric)     ~ NA_character_,
  metric >= t_upper ~ "Excellent",
  metric >= t_lower ~ "Good",
  TRUE              ~ "Acceptable or worse"),
  levels = class_levels)
single_metric_preds <- function(metric) {
  t_lower <- youden_cut(dat$good_or_better, metric, n_boot = 1)$threshold  # good+ vs acc-worse
  t_upper <- youden_cut(dat$is_excellent,   metric, n_boot = 1)$threshold  # excellent vs rest
  classify_3(metric, t_lower, max(t_upper, t_lower))                       # enforce upper >= lower
}

# --- Tree B: BioMedBERT pulls out 'excellent' first, then Levenshtein splits
#             the remainder into good vs acceptable-or-worse --------------------
bb_exc_fit   <- youden_cut(dat$is_excellent, dat$bb)                       # excellent vs rest
non_exc      <- dat %>% filter(`Assigned Category` >= 2)                   # curator: good or worse
lev_good_fit <- youden_cut(non_exc$`Assigned Category` == 2, non_exc$lev)  # good vs acc-worse
bb_exc_thr   <- bb_exc_fit$threshold
lev_good_thr <- lev_good_fit$threshold
cat(sprintf("\nTree B  STEP 1 BioMedBERT cut (excellent): %.3f  [95%% CI %.3f-%.3f]  AUC=%.2f [%.2f-%.2f]  (n=%d: %d excellent / %d not)\n",
            bb_exc_thr, bb_exc_fit$ci_low, bb_exc_fit$ci_high,
            bb_exc_fit$auc, bb_exc_fit$auc_low, bb_exc_fit$auc_high,
            bb_exc_fit$n_pos + bb_exc_fit$n_neg, bb_exc_fit$n_pos, bb_exc_fit$n_neg))
cat(sprintf("Tree B  STEP 2 Levenshtein cut (good vs acc-worse): %.3f  [95%% CI %.3f-%.3f]  AUC=%.2f [%.2f-%.2f]  (n=%d: %d good / %d acc-worse)\n",
            lev_good_thr, lev_good_fit$ci_low, lev_good_fit$ci_high,
            lev_good_fit$auc, lev_good_fit$auc_low, lev_good_fit$auc_high,
            lev_good_fit$n_pos + lev_good_fit$n_neg, lev_good_fit$n_pos, lev_good_fit$n_neg))

pred_B <- factor(case_when(
  is.na(dat$bb) | is.na(dat$lev) ~ NA_character_,
  dat$bb  >= bb_exc_thr          ~ "Excellent",
  dat$lev >= lev_good_thr        ~ "Good",
  TRUE                           ~ "Acceptable or worse"),
  levels = class_levels)

# --- Build all five classifiers ---------------------------------------------
c_treeA <- confusion_plot(dat$dt_pred,                  "Tree A: Levenshtein -> BioMedBERT")
c_treeB <- confusion_plot(pred_B,                        "Tree B: BioMedBERT -> Levenshtein")
c_lev   <- confusion_plot(single_metric_preds(dat$lev), "Levenshtein only")
c_bb    <- confusion_plot(single_metric_preds(dat$bb),  "BioMedBERT only")
c_comp  <- confusion_plot(single_metric_preds(dat$composite), "Composite only")

acc_tbl <- tibble(
  approach = c("Tree A (Lev->BB)", "Tree B (BB->Lev)", "Levenshtein only",
               "BioMedBERT only", "Composite only"),
  accuracy = c(c_treeA$acc, c_treeB$acc, c_lev$acc, c_bb$acc, c_comp$acc)
) %>% arrange(desc(accuracy))
cat("\n--- 3-class accuracy by approach ---\n"); print(acc_tbl)
write_csv(acc_tbl, file.path(OUTPUT_DIR, "approach_accuracy.csv"))

comparison <- (c_treeA$plot | c_treeB$plot) /
              (c_lev$plot | c_bb$plot | c_comp$plot) +
  plot_annotation(title = "Classification approach comparison (3-class)",
                  theme = theme(plot.title = element_text(face = "bold", size = BASE)))
ggsave(file.path(OUTPUT_DIR, "approach_comparison_confusion.png"),
       comparison, width = 20, height = 13, dpi = 300)

# =============================================================================
#  TREE B FIGURES (BioMedBERT -> Levenshtein) - ALTERNATIVE tree, NOT deployed
#  Best 3-class accuracy, so this is the ordering the curator-review script uses.
# =============================================================================
# (1) STEP 1: BioMedBERT separates excellent from everything else (all PDs)
pB1_df <- dat %>% mutate(grp = factor(if_else(is_excellent, "Excellent", "Good or worse"),
                                      levels = c("Good or worse", "Excellent")))
pB1 <- ggplot(pB1_df, aes(grp, bb, fill = grp)) +
  geom_boxplot(alpha = 0.85, width = 0.6, outlier.alpha = 0.4) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  geom_hline(yintercept = bb_exc_thr, linetype = "dashed", linewidth = 1.2, colour = "grey20") +
  annotate("text", x = 0.6, y = bb_exc_thr, vjust = -0.6, hjust = 0,
           label = sprintf("cut = %.2f", bb_exc_thr), fontface = "bold", size = 8) +
  scale_fill_manual(values = c("Good or worse" = "#7F8C8D", "Excellent" = "#D4AF37"), guide = "none") +
  labs(x = NULL, y = "BioMedBERT cosine",
       title = "Step 1 - BioMedBERT gates 'excellent'") +
  theme_minimal(base_size = BASE) +
  theme(plot.title = element_text(face = "bold"))

# (2) STEP 2: among the non-excellent, Levenshtein splits good vs acceptable-or-worse
pB2_df <- non_exc %>% mutate(grp = factor(if_else(`Assigned Category` == 2, "Good", "Acceptable or worse"),
                                          levels = c("Acceptable or worse", "Good")))
pB2 <- ggplot(pB2_df, aes(grp, lev, fill = grp)) +
  geom_boxplot(alpha = 0.85, width = 0.6, outlier.alpha = 0.4) +
  geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
  geom_hline(yintercept = lev_good_thr, linetype = "dashed", linewidth = 1.2, colour = "grey20") +
  annotate("text", x = 0.6, y = lev_good_thr, vjust = -0.6, hjust = 0,
           label = sprintf("cut = %.2f", lev_good_thr), fontface = "bold", size = 8) +
  scale_fill_manual(values = c("Acceptable or worse" = "#C0626A", "Good" = "#7F8C8D"), guide = "none") +
  labs(x = NULL, y = "Levenshtein similarity",
       title = "Step 2 - Levenshtein splits the remainder") +
  theme_minimal(base_size = BASE) +
  theme(plot.title = element_text(face = "bold"))

# (3) Decision regions: BB gate is horizontal (full width); below it the Lev gate is vertical
pB3 <- ggplot(dat, aes(lev, bb, colour = curator_full)) +
  annotate("rect", xmin = -Inf, xmax = Inf,          ymin = bb_exc_thr, ymax = Inf,        fill = "#D4AF37", alpha = 0.10) +
  annotate("rect", xmin = lev_good_thr, xmax = Inf,  ymin = -Inf,       ymax = bb_exc_thr, fill = "#7F8C8D", alpha = 0.06) +
  annotate("rect", xmin = -Inf, xmax = lev_good_thr, ymin = -Inf,       ymax = bb_exc_thr, fill = "#C0626A", alpha = 0.06) +
  geom_hline(yintercept = bb_exc_thr, linetype = "dashed", linewidth = 1.2, colour = "grey20") +
  annotate("segment", x = lev_good_thr, xend = lev_good_thr,
           y = min(dat$bb, na.rm = TRUE), yend = bb_exc_thr,
           linetype = "dashed", linewidth = 1.2, colour = "grey20") +
  geom_point(size = 2.4, alpha = 0.8) +
  scale_colour_manual(values = full_cols, name = "Curator grade") +
  labs(x = "Levenshtein similarity", y = "BioMedBERT cosine") + #,
       # title = "Tree B decision regions vs curator grades",
       # subtitle = sprintf("above %.2f BioMedBERT = excellent; else right of %.2f Levenshtein = good",
                          # bb_exc_thr, lev_good_thr)) +
  theme_minimal(base_size = BASE) +
  theme(legend.position = "none", plot.title = element_text(face = "bold"))

ggsave(file.path(OUTPUT_DIR, "treeB_step1_biomedbert_gate.png"), pB1, width = 8,  height = 7, dpi = 300)
ggsave(file.path(OUTPUT_DIR, "treeB_step2_levenshtein_gate.png"), pB2, width = 8,  height = 7, dpi = 300)
ggsave(file.path(OUTPUT_DIR, "treeB_decision_regions.png"),       pB3, width = 10, height = 8, dpi = 300)

overview_B <- (pB1 | pB2) / (pB3 | c_treeB$plot) + plot_annotation(tag_levels = "A")
ggsave(file.path(OUTPUT_DIR, "treeB_overview.png"), overview_B, width = 18, height = 15, dpi = 300)

# =============================================================================
#  TREE A DIAGNOSTICS (DEPLOYED tree) - gate AUCs, ROC curves, and the
#  bootstrap distribution of each Youden threshold. Together these show the
#  "full picture" of how well-determined the two DEPLOYED gates are on the
#  curator set: gate 1 = Levenshtein good-or-better (n = 96, AUC ~0.92, robust);
#  gate 2 = BioMedBERT excellent among good-or-better (n = 88).
# =============================================================================
gate1_lab <- sprintf("Gate 1: Levenshtein -> good-or-better  (AUC %.2f [%.2f-%.2f]; n=%d)",
                     lev_fit$auc, lev_fit$auc_low, lev_fit$auc_high,
                     lev_fit$n_pos + lev_fit$n_neg)
gate2_lab <- sprintf("Gate 2: BioMedBERT -> excellent | good-or-better  (AUC %.2f [%.2f-%.2f]; n=%d)",
                     bb_fit$auc, bb_fit$auc_low, bb_fit$auc_high,
                     bb_fit$n_pos + bb_fit$n_neg)

# (a) bootstrap threshold distributions (stability of the deployed cut)
boot_df  <- bind_rows(tibble(gate = gate1_lab, value = lev_fit$boot),
                      tibble(gate = gate2_lab, value = bb_fit$boot))
boot_lab <- bind_rows(
  tibble(gate = gate1_lab, point = lev_thr, lo = lev_fit$ci_low, hi = lev_fit$ci_high),
  tibble(gate = gate2_lab, point = bb_thr,  lo = bb_fit$ci_low,  hi = bb_fit$ci_high))

p_boot <- ggplot(boot_df, aes(value)) +
  geom_histogram(bins = 40, fill = "#377EB8", colour = "white", alpha = 0.85) +
  geom_vline(data = boot_lab, aes(xintercept = lo), colour = "#C0626A", linewidth = 0.9) +
  geom_vline(data = boot_lab, aes(xintercept = hi), colour = "#C0626A", linewidth = 0.9) +
  geom_vline(data = boot_lab, aes(xintercept = point), colour = "grey20",
             linetype = "dashed", linewidth = 1.2) +
  geom_text(data = boot_lab, aes(x = point, y = Inf, label = sprintf("cut = %.3f", point)),
            vjust = 1.6, hjust = -0.05, fontface = "bold", size = 5) +
  facet_wrap(~ gate, scales = "free", ncol = 2) +
  labs(x = "Bootstrap Youden-optimal threshold", y = "Bootstrap resamples",
       title = "Tree A gate stability (2000-resample bootstrap)",
       subtitle = "dashed grey = deployed cut; red = 95% percentile interval") +
  theme_minimal(base_size = BASE) +
  theme(plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"))
ggsave(file.path(OUTPUT_DIR, "treeA_threshold_bootstrap.png"), p_boot, width = 17, height = 7, dpi = 300)

# (b) ROC curves with the Youden operating point marked
roc_pts <- function(fit, gate) {
  co <- as.data.frame(pROC::coords(fit$roc, x = "all",
                                   ret = c("specificity", "sensitivity"), transpose = FALSE))
  tibble(gate = gate, fpr = 1 - co$specificity, tpr = co$sensitivity) %>% arrange(fpr, tpr)
}
roc_df    <- bind_rows(roc_pts(lev_fit, gate1_lab), roc_pts(bb_fit, gate2_lab))
youden_pt <- bind_rows(
  tibble(gate = gate1_lab, fpr = 1 - lev_fit$specificity, tpr = lev_fit$sensitivity),
  tibble(gate = gate2_lab, fpr = 1 - bb_fit$specificity,  tpr = bb_fit$sensitivity))

p_roc <- ggplot(roc_df, aes(fpr, tpr)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dotted", colour = "grey60") +
  geom_path(linewidth = 1.2, colour = "#377EB8") +
  geom_point(data = youden_pt, size = 4, colour = "#D4AF37") +
  geom_text(data = youden_pt, aes(label = "Youden cut"), vjust = -0.9, fontface = "bold", size = 5) +
  facet_wrap(~ gate, ncol = 2) + coord_equal() +
  labs(x = "False-positive rate (1 - specificity)", y = "True-positive rate (sensitivity)",
       title = "Tree A gate ROC curves (curator development set)") +
  theme_minimal(base_size = BASE) +
  theme(plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"))
ggsave(file.path(OUTPUT_DIR, "treeA_roc_curves.png"), p_roc, width = 17, height = 8, dpi = 300)

# =============================================================================
#  EXPORT THRESHOLDS (both trees) for the large-scale curator-review script
#  The review script now consumes the Tree A rules (Levenshtein -> BioMedBERT).
# =============================================================================
tibble(
  tree      = c("A", "A", "B", "B"),
  step      = c(1L, 2L, 1L, 2L),
  rule      = c("levenshtein_good_or_better", "biomedbert_excellent",
                "biomedbert_excellent_gate", "levenshtein_good_gate"),
  metric    = c(LEV_COL, BB_COL, BB_COL, LEV_COL),
  threshold = c(lev_thr, bb_thr, bb_exc_thr, lev_good_thr),
  ci_low    = c(lev_fit$ci_low, bb_fit$ci_low, bb_exc_fit$ci_low, lev_good_fit$ci_low),
  ci_high   = c(lev_fit$ci_high, bb_fit$ci_high, bb_exc_fit$ci_high, lev_good_fit$ci_high),
  auc       = c(lev_fit$auc, bb_fit$auc, bb_exc_fit$auc, lev_good_fit$auc),
  auc_low   = c(lev_fit$auc_low, bb_fit$auc_low, bb_exc_fit$auc_low, lev_good_fit$auc_low),
  auc_high  = c(lev_fit$auc_high, bb_fit$auc_high, bb_exc_fit$auc_high, lev_good_fit$auc_high),
  n_pos     = c(lev_fit$n_pos, bb_fit$n_pos, bb_exc_fit$n_pos, lev_good_fit$n_pos),
  n_neg     = c(lev_fit$n_neg, bb_fit$n_neg, bb_exc_fit$n_neg, lev_good_fit$n_neg)
) %>% write_csv(THRESH_OUT)
cat(sprintf("\nThresholds (both trees) exported -> %s\n", THRESH_OUT))

cat("\nDone. Figures written to", OUTPUT_DIR, "\n")
