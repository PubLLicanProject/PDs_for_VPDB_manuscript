# =============================================================================
# SCORING-METHOD VALIDATION:  NLP metrics  vs  expert-curator judgement
# =============================================================================
#
# TWO GOALS
# ---------
# GOAL 1.  Can our automated NLP similarity metrics (Jaccard, Levenshtein,
#          BioMedBERT cosine) recover the quality judgement an expert curator
#          assigned to each Sonnet-4 product description (PD)?  And what metric
#          thresholds would reproduce the curator's categories?
#          Two complications handled explicitly:
#            (a) CLASS IMBALANCE: ~2 Poor / ~6 Acceptable / ~10 Good / ~78
#                Excellent. A stable 4-class threshold model is impossible with
#                2 points in a class, so we lead with a robust BINARY
#                "Excellent vs not" cut (Youden + bootstrap CI) and treat finer
#                cuts as EXPLORATORY only.
#            (b) SUBJECTIVITY CEILING: the metric measures similarity to ONE
#                curated PD. A correct, excellent PD emphasising a different (also
#                valid) function scores LOW on the metric yet HIGH with the
#                curator. We quantify and export these discordant cases instead
#                of treating them as noise.
#
# GOAL 2.  BioMedBERT cosine is NOT effectively on 0-1: all PDs sit in a narrow
#          biomedical embedding sub-space (observed range here ~0.73-1.0). We
#          build an empirical NULL from random PD pairs, confirm the real
#          pipeline-vs-curated distribution sits above it, and use the null to
#          RESCALE the cosine before deriving thresholds. Three null definitions:
#              A: LLM PD  <-> other LLM PD      (random, different genes)
#              B: LLM PD  <-> curated PD           (random, different genes) <- mirrors real eval
#              C: curated PD <-> other curated PD     (random, different genes)
#          KEY FIX: pairs that by chance land on the SAME gene are real matches,
#          not random, and are excluded from every null.
#
# DATA SOURCES (two, with DIFFERENT column schemas — do not mix them up)
#   * scores_raw  : ../01_PipelineComponents/PDs_all_variations_scored_new.csv
#                   filtered to the Sonnet-4 RPD pipeline the curator graded
#                   (~100 rows). Cosine col = SemSim_embed1_cosine.
#   * scored_sp   : ../03_.../PD_rows_all_models_full_scored_for_plots.csv
#                   (PATCHED large-scale Sonnet-4 RPD run, 8647 rows; the same file
#                   the deployment plotter uses). Cosine = SemSim_RPD_embed1_cosine,
#                   null text cols = NoSym_RPD / NoSym_Official_Description (the
#                   representation BioMedBERT actually scores - matches the real cosine).
#   The null is built from scored_sp; both are Sonnet-4 RPD-vs-curated, so the
#   null is matched to the curator pipeline.
#
# WORKFLOW (two passes around an external Python BioMedBERT scoring step)
#   PASS 1 : REGENERATE_PAIRS = TRUE  -> writes *_pairs.csv, then STOP & score.
#   PASS 2 : REGENERATE_PAIRS = FALSE -> reads *_scored.csv, rescales, thresholds.
#   Default is FALSE so Part 3 runs immediately on existing scored files; the
#   filter-time gene guard makes that safe even for pre-fix scored files.
#
# A consolidated DECISIONS LOG (pros/cons of each choice) is at the bottom.
# =============================================================================

library(tidyverse)
library(pROC)
library(patchwork)
# NB: never `library(MASS)` here — its select() masks dplyr::select().
#     MASS::polr() is called via namespace, guarded by requireNamespace().

# --------------------------------------------------------------------------- #
#  CONFIG                                                                      #
# --------------------------------------------------------------------------- #
OUTPUT_DIR <- "./plots_final_Jun2026"
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

SEED             <- 42
N_NULL_PAIRS     <- 10000        # per pool; oversampled then de-duplicated
NULL_FOR_RESCALE <- "B"         # null that anchors the rescaling (see DECISIONS LOG)
REGENERATE_PAIRS <- FALSE        # TRUE = rebuild pair CSVs (then re-run Python scorer); set back to FALSE after scoring
TARGET_CONF      <- 0.95        # confidence level for a quality call
MAX_FPR          <- 1 - TARGET_CONF  # threshold lets through <= (1-TARGET_CONF) of the NEGATIVE class

# Column names per source (edit here if a schema changes)
P1_COSINE  <- "SemSim_embed1_cosine"        # curator CSV (scores_raw)
SP_COSINE  <- "SemSim_RPD_embed1_cosine"    # scored_sp.Rds

PAIR_FILES <- c(
  A = "biomedbert_null_pairs_A_llm_vs_llm.csv",
  B = "biomedbert_null_pairs_B_llm_vs_gold.csv",
  C = "biomedbert_null_pairs_C_gold_vs_gold.csv"
)
SCORED_FILES <- c(
  A = "biomedbert_null_pairs_A_llm_vs_llm_scored2.csv",
  B = "biomedbert_null_pairs_B_llm_vs_gold_scored2.csv",
  C = "biomedbert_null_pairs_C_gold_vs_gold_scored2.csv"
)

gc()

# --------------------------------------------------------------------------- #
#  MEDAL THRESHOLD LINE HELPERS                                               #
# --------------------------------------------------------------------------- #
# Each dashed medal line gets a white "casing" drawn underneath so it stays
# visible over density-fill overlaps / boxplots. casing linewidth 2 (thin halo),
# coloured dashed line 1.5. valcol/tiercol are column-name strings so the same
# helper works whether the threshold column is `thr`/`value`/`threshold`.
medal_vlines <- function(df, valcol, tiercol) list(
  geom_vline(data = df, aes(xintercept = .data[[valcol]]),
             colour = "white", linewidth = 2, inherit.aes = FALSE),
  geom_vline(data = df, aes(xintercept = .data[[valcol]], colour = .data[[tiercol]]),
             linetype = "dashed", linewidth = 1.5, inherit.aes = FALSE)
)
medal_hlines <- function(df, valcol, tiercol) list(
  geom_hline(data = df, aes(yintercept = .data[[valcol]]),
             colour = "white", linewidth = 2, inherit.aes = FALSE),
  geom_hline(data = df, aes(yintercept = .data[[valcol]], colour = .data[[tiercol]]),
             linetype = "dashed", linewidth = 1.5, inherit.aes = FALSE)
)
# Legend: one tier per row, best-first (gold -> silver -> bronze).
MEDAL_GUIDE <- guide_legend(ncol = 1, reverse = TRUE)

# =============================================================================
#  PART 1 — CURATOR JUDGEMENT vs NLP METRICS   (source: scores_raw CSV)
# =============================================================================
curator_scores <- read_csv("./Curator_scores.csv", show_col_types = FALSE) %>%
  rename_with(trimws)        # 'Curator Notes ' has a trailing space in the header
cat("Curator category counts (1=Excellent ... 5=Poor):\n")
print(table(curator_scores$`Assigned Category`))

scores_raw <- read_csv("../01_PipelineComponents/PDs_all_variations_scored_new.csv",
                       show_col_types = FALSE) %>%
  filter(model == "claude-sonnet-4-20250514",
         PD_type == "Option_3_verify_pds_RPD")

curator_with_metrics <- curator_scores %>%
  inner_join(
    scores_raw %>%
      select(pmid, gene_ID,
             SemSim_jaccard, SemSim_levenshtein, SemSim_embed1_cosine,
             Exact_clean, OneWord_clean),
    by = c("pmid", "gene_ID")
  )
cat(sprintf("\nMatched curator<->metric rows: %d of %d curator grades\n",
            nrow(curator_with_metrics), nrow(curator_scores)))

# --------------------------------------------------------------------------- #
#  DEPLOYED-METRIC vs CURATOR-RATING BOXPLOT (Tree A gates; 3-class collapse)  #
#  Like metric_vs_curator_score.png but ONLY the two deployed metrics (raw     #
#  Levenshtein, raw BioMedBERT) vs the curator rating collapsed to 3 classes   #
#  (Excellent / Good / Acceptable or worse). The 2 'Poor' PDs are drawn as     #
#  larger, distinct-coloured dots so they are still visible. Each facet shows  #
#  ONLY its deployed Tree A gate, coloured by the tier it gates (Levenshtein   #
#  -> Silver floor; BioMedBERT -> Gold). Built from the PATCHED curator        #
#  scoring so the gates line up with deployment. Stand-alone panel.            #
# --------------------------------------------------------------------------- #
dep_gates <- read_csv("./decision_tree_thresholds_exact_excluded.csv", show_col_types = FALSE)
gate_lev  <- dep_gates$threshold[dep_gates$rule == "levenshtein_good_or_better"]  # good-or-better (Silver floor)
gate_bb   <- dep_gates$threshold[dep_gates$rule == "biomedbert_excellent"]        # excellent (Gold)

curator_tier <- read_csv("./PD_rows_all_models_full_scored_for_plots.csv", show_col_types = FALSE) %>%
  transmute(pmid = as.character(pmid), gene_ID = as.character(gene_ID),
            Levenshtein = SemSim_RPD_levenshtein, `BioMedBERT cosine` = SemSim_RPD_embed1_cosine) %>%
  inner_join(curator_scores %>%
               transmute(pmid = as.character(pmid), gene_ID = as.character(gene_ID), `Assigned Category`),
             by = c("pmid", "gene_ID")) %>%
  mutate(curator3 = factor(case_when(`Assigned Category` == 1 ~ "Excellent",
                                     `Assigned Category` == 2 ~ "Good",
                                     TRUE                     ~ "Acceptable or worse"),
                           levels = c("Acceptable or worse", "Good", "Excellent")),
         pt_grp   = if_else(`Assigned Category` == 5, "Poor PD (n=2)", "other PD"))
cat(sprintf("Curator-rating boxplot: %d PDs (Acceptable-or-worse %d [Poor %d] / Good %d / Excellent %d)\n",
            nrow(curator_tier), sum(curator_tier$curator3 == "Acceptable or worse"),
            sum(curator_tier$`Assigned Category` == 5),
            sum(curator_tier$curator3 == "Good"), sum(curator_tier$curator3 == "Excellent")))

# Per-facet deployed gate, coloured by the tier it gates; gate value in title.
lev_lab <- sprintf("Levenshtein\n(good-or-better gate %.3f)", gate_lev)
bb_lab  <- sprintf("BioMedBERT cosine\n(excellent gate %.3f)", gate_bb)
tier_long <- curator_tier %>%
  pivot_longer(c(Levenshtein, `BioMedBERT cosine`), names_to = "metric", values_to = "value") %>%
  mutate(metric = factor(if_else(metric == "Levenshtein", lev_lab, bb_lab), levels = c(lev_lab, bb_lab)))
tier_gate <- tibble(metric   = factor(c(lev_lab, bb_lab), levels = c(lev_lab, bb_lab)),
                    gate     = c(gate_lev, gate_bb),
                    gate_grp = c("Silver gate (good-or-better)", "Gold gate (excellent)"))

class_cols3   <- c("Excellent" = "#D4AF37", "Good" = "#7F8C8D", "Acceptable or worse" = "#B08D57")
# ONE colour scale shared by the Poor/other dots AND the tier-coloured gates.
dot_gate_cols <- c("Poor PD (n=2)" = "#6E1B1B", "other PD" = "grey35",
                   "Silver gate (good-or-better)" = "#7F8C8D", "Gold gate (excellent)" = "#D4AF37")

p_tier_metric <- ggplot(tier_long, aes(curator3, value)) +
  geom_boxplot(aes(fill = curator3), alpha = 0.75, outlier.shape = NA, width = 0.6) +
  geom_jitter(aes(colour = pt_grp, size = pt_grp), width = 0.15, alpha = 0.75) +
  geom_hline(data = tier_gate, aes(yintercept = gate), colour = "white", linewidth = 2.2) +
  geom_hline(data = tier_gate, aes(yintercept = gate, colour = gate_grp),
             linetype = "dashed", linewidth = 1.4) +
  facet_wrap(~ metric, scales = "free_y") +
  scale_fill_manual(values = class_cols3, guide = "none") +
  scale_colour_manual(values = dot_gate_cols, name = NULL,
                      breaks = c("Poor PD (n=2)", "Silver gate (good-or-better)", "Gold gate (excellent)")) +
  scale_size_manual(values = c("Poor PD (n=2)" = 2.8, "other PD" = 1.4), guide = "none") +
  labs(x = "Curator rating", y = "Metric value",
       title = "Deployed metrics vs curator rating, with the Tree A gates") +
  theme_minimal(base_size = 26) +
  theme(strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"),
        legend.position = "top")
ggsave(file.path(OUTPUT_DIR, "panelD_metric_vs_curator_tier.png"), p_tier_metric, width = 14, height = 8, dpi = 300)

# --- Direction-correct curator scales ----------------------------------------
# Assigned Category is 1=Excellent (best) ... 5=Poor (worst), so a higher=better
# metric correlates NEGATIVELY with it. Build curator_quality (higher = better)
# so positive correlation == agreement, fixing the original inverted desc() sort.
cat_labels <- c(`1`="Excellent", `2`="Good", `3`="Acceptable",
                `4`="Unacceptable", `5`="Poor")
curator_with_metrics <- curator_with_metrics %>%
  mutate(
    curator_quality   = 6 - `Assigned Category`,      # 5=Excellent ... 1=Poor
    curator_excellent = `Assigned Category` == 1,
    `Curator Score`   = factor(recode(as.character(`Assigned Category`), !!!cat_labels),
                               levels = c("Poor","Unacceptable","Acceptable","Good","Excellent")),
    composite = rowMeans(cbind(SemSim_levenshtein, SemSim_embed1_cosine),
                         na.rm = TRUE)   # mean of Levenshtein + BioMedBERT (Jaccard dropped)
  )
curator_with_metrics$`Curator Score` <- droplevels(curator_with_metrics$`Curator Score`)
cat("\nObserved curator classes (worst -> best):\n")
print(table(curator_with_metrics$`Curator Score`))
# TODO(jordan): confirm this matches your ~2/6/10/78 notes. Any class with <5
#               observations -> treat its thresholds as indicative only.

metrics_to_test <- c("SemSim_jaccard", "SemSim_levenshtein",
                     "SemSim_embed1_cosine", "composite")

# --- 1A. Spearman correlation (direction-correct) ----------------------------
spearman_results <- map_dfr(metrics_to_test, function(m) {
  ct <- suppressWarnings(cor.test(curator_with_metrics[[m]],
                                  curator_with_metrics$curator_quality,
                                  method = "spearman", exact = FALSE))
  tibble(metric = m, spearman_rho = unname(ct$estimate), p_value = ct$p.value,
         n = sum(!is.na(curator_with_metrics[[m]]) &
                   !is.na(curator_with_metrics$curator_quality)))
}) %>% arrange(desc(spearman_rho))
cat("\n--- Spearman rho vs curator_quality (higher = better agreement) ---\n")
print(spearman_results)

# --- 1B. AUC for "Excellent vs not" ------------------------------------------
# direction = "<": Excellent (case) expected to score HIGHER than controls.
auc_results <- map_dfr(metrics_to_test, function(m) {
  roc_obj <- pROC::roc(curator_with_metrics$curator_excellent,
                       curator_with_metrics[[m]], direction = "<", quiet = TRUE)
  ci <- pROC::ci.auc(roc_obj)
  tibble(metric = m, auc = as.numeric(pROC::auc(roc_obj)),
         ci_low = ci[1], ci_high = ci[3])
}) %>% arrange(desc(auc))
cat("\n--- AUC for predicting 'Excellent' (raw metrics) ---\n")
print(auc_results)

# --- Reusable: optimal binary threshold (Youden's J) + bootstrap CI ----------
find_excellent_threshold <- function(df, metric_col, label_col = "curator_excellent",
                                     n_boot = 2000, seed = SEED) {
  ok <- !is.na(df[[metric_col]]) & !is.na(df[[label_col]])
  d  <- df[ok, , drop = FALSE]
  if (length(unique(d[[label_col]])) < 2)
    return(tibble(metric = metric_col, auc = NA, threshold = NA,
                  sensitivity = NA, specificity = NA, thr_ci_low = NA, thr_ci_high = NA))
  roc_obj <- pROC::roc(d[[label_col]], d[[metric_col]], direction = "<", quiet = TRUE)
  bc <- as.data.frame(pROC::coords(roc_obj, "best", best.method = "youden",
                                   ret = c("threshold","sensitivity","specificity"),
                                   transpose = FALSE))[1, ]
  set.seed(seed)
  thr_boot <- replicate(n_boot, {
    db <- d[sample(nrow(d), replace = TRUE), , drop = FALSE]
    if (length(unique(db[[label_col]])) < 2) return(NA_real_)
    r <- pROC::roc(db[[label_col]], db[[metric_col]], direction = "<", quiet = TRUE)
    as.data.frame(pROC::coords(r, "best", best.method = "youden",
                               ret = "threshold", transpose = FALSE))[1, 1]
  })
  tibble(metric = metric_col, auc = as.numeric(pROC::auc(roc_obj)),
         threshold = bc$threshold, sensitivity = bc$sensitivity,
         specificity = bc$specificity,
         thr_ci_low  = unname(quantile(thr_boot, .025, na.rm = TRUE)),
         thr_ci_high = unname(quantile(thr_boot, .975, na.rm = TRUE)))
}

# --- Reusable: false-positive-controlled threshold ---------------------------
# threshold_at_fpr(metric, positive, 0.05) = the value that AT MOST 5% of the
# NEGATIVE class (PDs NOT in the target band) may exceed -> specificity >= 95%.
# It is the (1 - max_fpr) quantile of the NEGATIVE class's scores.
#
# Why this and not "keep 95% of the positives"? A sensitivity-based cut sits at
# the BOTTOM of the positive distribution, so high-scoring poor PDs slip above
# it. Controlling false positives places the bar ABOVE (1-max_fpr) of the
# negatives, which is what a quality gate needs: "if a PD clears this line, we
# are confident it really belongs in the band."
#
# QUANTILE TYPE (matters here): we use type = 7 (interpolating, R's default), NOT
# type = 1 (inverse-ECDF). type = 1 snaps to an actual data point, so with tiny
# negative classes (18 / 8 / 2) the 0.95 and 0.99 quantiles both round to the
# SAME point (the max negative) and TARGET_CONF appears to do nothing.
# Interpolation lets the cut respond continuously to TARGET_CONF.
#
# Small-n caveat: the threshold can never exceed the largest negative, so the
# REALISED FPR cannot drop below 1/n_neg (~5.6% for Excellent, 50% for the
# 2-Poor "acceptable+" cut). So raising TARGET_CONF moves the line but cannot
# literally deliver 99% from 18 negatives — see realised_FPR in qual_raw. For a
# confidence that is well resolved at 99%, anchor on the thousands-of-points null
# instead (the null_FPR column already reports that view).
threshold_at_fpr <- function(metric, positive, max_fpr = MAX_FPR) {
  nv <- metric[!positive & !is.na(metric)]
  if (length(nv) == 0) return(NA_real_)       # no negatives -> FPR undefined
  as.numeric(quantile(nv, 1 - max_fpr, type = 7, na.rm = TRUE))
}

# Thresholds for nested quality targets (Excellent / Good+ / Acceptable+) on one
# metric. Reports the realised FPR (should be <= max_fpr), the SENSITIVITY cost
# (fraction of in-band PDs we keep), the PPV ("confidence" that a PD above the
# line is truly in-band), and the null FPR (fraction of random pairs above it).
quality_thresholds <- function(df, metric_col, null_dist, max_fpr = MAX_FPR) {
  targets <- c(`Excellent` = 1, `Good or better` = 2, `Acceptable or better` = 3)
  m <- df[[metric_col]]
  map_dfr(names(targets), function(nm) {
    pos   <- df$`Assigned Category` <= targets[[nm]]
    thr   <- threshold_at_fpr(m, pos, max_fpr)
    above <- m >= thr
    tibble(target = nm,
           n_pos = sum(pos, na.rm = TRUE), n_neg = sum(!pos, na.rm = TRUE),
           threshold    = thr,
           realised_FPR = mean(m[!pos] >= thr, na.rm = TRUE),   # <= max_fpr by construction
           sensitivity  = mean(m[pos]  >= thr, na.rm = TRUE),   # cost: in-band PDs retained
           PPV          = mean(pos[above], na.rm = TRUE),       # confidence above the line
           null_FPR     = mean(null_dist >= thr, na.rm = TRUE))
  })
}

raw_thresholds <- map_dfr(metrics_to_test,
                          ~ find_excellent_threshold(curator_with_metrics, .x))
cat("\n--- 'Excellent' Youden thresholds on RAW metrics (CI = bootstrap) ---\n")
print(raw_thresholds)
# TODO(jordan): the WIDTH of these bootstrap CIs is the headline about how few
#               low-grade points we have. Report it, don't hide it.

# --- 1C. Discordance analysis (the subjectivity ceiling) ---------------------
# Lists cases where metric and curator DISAGREE, with full text + curator notes
# so they can be eyeballed. FN = excellent-but-low-metric (the subjectivity
# problem); FP = surface-similar-but-not-excellent.
discordance_table <- function(df, metric_col, threshold) {
  df %>%
    transmute(
      pmid, gene_ID,
      curator = as.character(`Curator Score`), curator_excellent,
      metric_value = .data[[metric_col]],
      predicted_excellent = .data[[metric_col]] >= threshold,
      disagreement = case_when(
        curator_excellent & !predicted_excellent ~ "FN_excellent_but_low_metric",
        !curator_excellent &  predicted_excellent ~ "FP_similar_but_not_excellent",
        TRUE ~ "agree"),
      LLM_PD  = LLM_description,
      gold_PD = `VEuPathDB product description`,
      curator_notes = .data[["Curator Notes"]]
    ) %>%
    filter(disagreement != "agree") %>%
    arrange(disagreement, metric_value)
}

raw_cos_thr <- raw_thresholds$threshold[raw_thresholds$metric == "SemSim_embed1_cosine"]
disc_raw <- discordance_table(curator_with_metrics, "SemSim_embed1_cosine", raw_cos_thr)
cat(sprintf("\n--- Discordant cases at raw-cosine cut %.3f: %d rows ---\n",
            raw_cos_thr, nrow(disc_raw)))
print(count(disc_raw, disagreement))
write_csv(disc_raw, file.path(OUTPUT_DIR, "discordant_cases_raw_cosine.csv"))

n_excellent <- sum(curator_with_metrics$curator_excellent, na.rm = TRUE)
n_fn <- sum(disc_raw$disagreement == "FN_excellent_but_low_metric")
cat(sprintf("Subjectivity ceiling: %d/%d (%.0f%%) of Excellent PDs fall below the metric cut.\n",
            n_fn, n_excellent, 100 * n_fn / max(n_excellent, 1)))

# --- 1D. Visualisation -------------------------------------------------------
# The curator-vs-metric boxplot now shows the RESCALED BioMedBERT cosine and
# overlays threshold lines, so it is built in Part 3 (after the null exists).
# Colour palette kept here for reuse across all figures.
class_cols <- c(Poor="#E31A1C", Unacceptable="#FF7F00", Acceptable="#FDBF6F",
                Good="#A6CEE3", Excellent="#377EB8")

# =============================================================================
#  PART 2 — BUILD THE BioMedBERT NULL / BASELINE   (source: scored_sp.Rds)
# =============================================================================
# Patched large-scale Sonnet-4 RPD scoring (single model: anthropic/claude-sonnet-4),
# the same file the deployment plotter uses. Drop-in replacement for the old, STALE
# scored_sp.Rds: carries the patched cosine + NoSym_* / Clean_* / Raw_* text columns.
scored_sp <- read_csv("../03_Commercial_vs_Fine_tuned_large_scale/PD_rows_all_models_full_scored_for_plots.csv",
                      show_col_types = FALSE)

# Helper: draw n_target RANDOM pairs, GUARANTEED different genes.
#   within-pool (pool_b = NULL): pairs two rows of the same pool.
#   cross-pool  (pool_b given):  pairs a row of A with a row of B.
# Gene IDs are globally unique, so "same gene" == gene_a == gene_b; excluded.
# Oversample candidate index pairs then filter+dedupe (cheap vs rejection loops).
make_random_pairs <- function(pool_a, pool_b = NULL, n_target = N_NULL_PAIRS,
                              label = "pool", seed = SEED, oversample = 4) {
  set.seed(seed)
  within <- is.null(pool_b)
  a <- pool_a; b <- if (within) pool_a else pool_b
  m  <- n_target * oversample
  ia <- sample.int(nrow(a), m, replace = TRUE)
  ib <- sample.int(nrow(b), m, replace = TRUE)
  cand <- tibble(ia, ib, gene_a = a$gene_ID[ia], gene_b = b$gene_ID[ib]) %>%
    filter(gene_a != gene_b)                     # <-- KEY FIX: never pair a gene with itself
  if (within) cand <- filter(cand, ia != ib)     # implied, kept explicit
  cand <- cand %>%
    mutate(key = ifelse(ia < ib, paste(ia, ib), paste(ib, ia))) %>%
    distinct(key, .keep_all = TRUE) %>%
    slice_head(n = n_target)
  if (nrow(cand) < n_target)
    warning(sprintf("%s: only %d unique different-gene pairs (< %d requested).",
                    label, nrow(cand), n_target))
  tibble(pool = label, pair_idx = seq_len(nrow(cand)),
         pmid_a = a$pmid[cand$ia], gene_a = a$gene_ID[cand$ia], text_a = a$text[cand$ia],
         pmid_b = b$pmid[cand$ib], gene_b = b$gene_ID[cand$ib], text_b = b$text[cand$ib])
}

# Build pools from the NoSym_* representation - the text BioMedBERT actually
# embeds for the real scores + the deployed gate (NOT the lemmatised Clean_*).
pool_llm <- scored_sp %>%
  filter(!is.na(NoSym_RPD), NoSym_RPD != "") %>%
  select(pmid, gene_ID, text = NoSym_RPD) %>% distinct()
pool_gold <- scored_sp %>%
  filter(!is.na(NoSym_Official_Description), NoSym_Official_Description != "") %>%
  select(pmid, gene_ID, text = NoSym_Official_Description) %>% distinct()

if (REGENERATE_PAIRS || !all(file.exists(PAIR_FILES))) {
  write_csv(make_random_pairs(pool_llm,  NULL,      label = "A_llm_vs_llm"),   PAIR_FILES["A"])
  write_csv(make_random_pairs(pool_llm,  pool_gold, label = "B_llm_vs_gold"),  PAIR_FILES["B"])
  write_csv(make_random_pairs(pool_gold, NULL,      label = "C_gold_vs_gold"), PAIR_FILES["C"])
  cat("\nWrote gene-safe null pair CSVs (A/B/C).\n")
  message(">>> Re-run the Python BioMedBERT scorer on the *_pairs.csv files, then ",
          "set REGENERATE_PAIRS = FALSE and re-source this script.")
} else {
  cat("\nUsing existing null pair CSVs (REGENERATE_PAIRS = FALSE).\n")
}

# =============================================================================
#  CHECKPOINT — everything below needs the Python-scored files
# =============================================================================
have_scores <- all(file.exists(SCORED_FILES)) && !REGENERATE_PAIRS
if (!have_scores) {
  message(">>> Stopping before rescaling: score the *_pairs.csv files first, ",
          "then set REGENERATE_PAIRS = FALSE and re-source.")
} else {

  # --- 2A. Load + GUARD against same-gene and identical-text contamination ---
  # The gene_a != gene_b filter here is what makes Part 3 correct even on
  # scored files produced by the OLD (pre-fix) pairing logic.
  filter_null_pairs <- function(scored_df, label) {
    n0 <- nrow(scored_df)
    out <- scored_df %>%
      mutate(ta = str_squish(str_to_lower(text_a)),
             tb = str_squish(str_to_lower(text_b))) %>%
      filter(gene_a != gene_b) %>%        # same gene is never a "null" pair
      filter(ta != tb) %>%                # drop exact-text duplicates
      select(-ta, -tb)
    message(sprintf("%-16s kept %d / %d (removed %d same-gene/identical).",
                    label, nrow(out), n0, n0 - nrow(out)))
    out
  }
  null_A_clean <- filter_null_pairs(read_csv(SCORED_FILES["A"], show_col_types = FALSE), "A LLM<->LLM")
  null_B_clean <- filter_null_pairs(read_csv(SCORED_FILES["B"], show_col_types = FALSE), "B LLM<->gold")
  null_C_clean <- filter_null_pairs(read_csv(SCORED_FILES["C"], show_col_types = FALSE), "C gold<->gold")

  # --- 2B. Real distribution (pipeline PD vs its OWN matched gold) ------------
  real_cosines <- scored_sp %>%
    filter(!is.na(.data[[SP_COSINE]])) %>% pull(.data[[SP_COSINE]])

  all_dist <- bind_rows(
    tibble(cosine_score = real_cosines,                 pool = "Real (pipeline <-> curated)"),
    null_B_clean %>% transmute(cosine_score, pool = "B: LLM <-> curated (random)"),
    null_A_clean %>% transmute(cosine_score, pool = "A: LLM <-> LLM (random)"),
    null_C_clean %>% transmute(cosine_score, pool = "C: curated <-> curated (random)")
  ) %>% mutate(pool = factor(pool, levels = c(
    "Real (pipeline <-> curated)", "B: LLM <-> curated (random)",
    "A: LLM <-> LLM (random)",  "C: curated <-> curated (random)")))

  summary_stats <- all_dist %>%
    group_by(pool) %>%
    summarise(n = n(),
              p1 = quantile(cosine_score, .01, na.rm = TRUE),
              p5 = quantile(cosine_score, .05, na.rm = TRUE),
              median = median(cosine_score, na.rm = TRUE),
              mean = mean(cosine_score, na.rm = TRUE),
              p95 = quantile(cosine_score, .95, na.rm = TRUE),
              p99 = quantile(cosine_score, .99, na.rm = TRUE), .groups = "drop")
  cat("\n--- BioMedBERT distribution summary (nulls gene-safe + deduped) ---\n")
  print(summary_stats)
  write_csv(summary_stats, file.path(OUTPUT_DIR, "biomedbert_null_summary.csv"))

  # (Density plots are generated in the PLOTS section below, after the
  #  good-or-better threshold has been computed, so it can be drawn on them.)

  # ===========================================================================
  #  PART 3 — RESCALE COSINE AGAINST THE NULL, THEN DERIVE THRESHOLDS
  # ===========================================================================
  # Anchor on pool B (LLM<->gold): same text-type asymmetry as the real eval
  # (machine text vs curator text), differing only by removing the gene match.
  null_lookup  <- list(A = null_A_clean, B = null_B_clean, C = null_C_clean)
  null_cosines <- null_lookup[[NULL_FOR_RESCALE]]$cosine_score
  null_cosines <- null_cosines[!is.na(null_cosines)]
  null_median  <- median(null_cosines)
  cat(sprintf("\nRescaling anchor = pool %s (n=%d, median=%.3f)\n",
              NULL_FOR_RESCALE, length(null_cosines), null_median))

  # Two rescalings (both computed; we deploy the empirical-percentile one):
  #   empirical percentile : fraction of random pairs scoring below x  -> [0,1]
  #   linear               : (x - null_median)/(1 - null_median), floored at 0
  rescale_quantile <- function(x, null_dist)
    vapply(x, function(xi) mean(null_dist <= xi, na.rm = TRUE), numeric(1))
  rescale_linear <- function(x, null_median)
    pmax((x - null_median) / (1 - null_median), 0)

  # Apply to the large-scale scored_sp (SP_COSINE) and to the curator set (P1_COSINE).
  scored_sp <- scored_sp %>%
    mutate(embed_pct    = rescale_quantile(.data[[SP_COSINE]], null_cosines),
           embed_linear = rescale_linear(.data[[SP_COSINE]], null_median))
  curator_with_metrics <- curator_with_metrics %>%
    mutate(embed_pct    = rescale_quantile(.data[[P1_COSINE]], null_cosines),
           embed_linear = rescale_linear(.data[[P1_COSINE]], null_median),
           composite_rescaled = rowMeans(cbind(SemSim_levenshtein, embed_pct),
                                         na.rm = TRUE))   # Levenshtein + rescaled BioMedBERT

  # --- 3A. Re-derive 'Excellent' thresholds on the RESCALED metrics ----------
  rescaled_thresholds <- map_dfr(c("embed_pct", "embed_linear", "composite_rescaled"),
                                 ~ find_excellent_threshold(curator_with_metrics, .x))
  cat("\n--- 'Excellent' Youden thresholds on RESCALED metrics ---\n")
  print(rescaled_thresholds)

  # Translate a rescaled cut back to a raw-cosine value (for reporting).
  raw_equiv <- function(thr, method) {
    if (method == "embed_pct")    return(as.numeric(quantile(null_cosines, thr, na.rm = TRUE)))
    if (method == "embed_linear") return(null_median + thr * (1 - null_median))
    NA_real_
  }
  thr_pct <- rescaled_thresholds$threshold[rescaled_thresholds$metric == "embed_pct"]
  cat(sprintf("Excellent cut at percentile %.2f  <->  raw cosine ~ %.3f\n",
              thr_pct, raw_equiv(thr_pct, "embed_pct")))

  # --- 3A-bis. Confidence thresholds (Excellent / Good+ / Accept+) -----------
  # On the RAW BioMedBERT cosine (so the cut maps directly onto the null plots).
  # Each cut lets through <= MAX_FPR of the NON-band PDs (>= TARGET_CONF
  # specificity): "a PD above this line is confidently in the band".
  qual_raw <- quality_thresholds(curator_with_metrics, P1_COSINE, null_cosines, MAX_FPR)
  cat(sprintf("\n--- Quality thresholds on RAW cosine @ <=%.0f%% false positives (null = pool %s) ---\n",
              100 * MAX_FPR, NULL_FOR_RESCALE))
  print(qual_raw)
  gb_thr_raw <- qual_raw$threshold[qual_raw$target == "Good or better"]
  gb_fpr     <- qual_raw$null_FPR[qual_raw$target == "Good or better"]

  # ANSWER: is an 'acceptable or better' cut possible despite only 2 Poor pairs?
  cat("\nNOTE on the false-positive-controlled cuts (which classes are stable):\n",
      " The cut now sits ABOVE 95% of the NEGATIVE class, so its reliability\n",
      " depends on how many negatives we have:\n",
      "   * Excellent            -> 18 non-excellent PDs  -> well estimated (poor PDs fall below).\n",
      "   * Good or better       ->  8 negatives          -> usable, coarser.\n",
      "   * Acceptable or better ->  2 Poor PDs only       -> rests on 2 points -> PROVISIONAL.\n",
      " So 'acceptable or better' IS computable (sit just above the 2 Poor PDs) but\n",
      " its exact value would move if either Poor PD's score changed; flag it as such.\n",
      " The well-supported headline number is the EXCELLENT cut.\n", sep = "")

  # --- 3A-ter. EXPORT per-metric gold/silver/bronze thresholds (project-wide) -
  # Saved on the RAW metric scales (jaccard, levenshtein, BioMedBERT cosine, and
  # the raw composite = mean of Levenshtein + BioMedBERT) so any downstream script can
  # draw the same medal thresholds. gold = Excellent, silver = Good+, bronze =
  # Acceptable+; each cut lets through <= MAX_FPR of the non-band PDs.
  export_metrics <- c(jaccard = "SemSim_jaccard", levenshtein = "SemSim_levenshtein",
                      biomedbert_cosine = P1_COSINE, composite = "composite")
  tier_cat <- c(gold = 1, silver = 2, bronze = 3)   # category cutoff for <=

  # Pool-B null distribution PER metric, so every threshold can also report the
  # fraction of random pairs it beats. cosine is always present; jaccard /
  # levenshtein appear once the updated null scorer has run (PART 4 guards on
  # them), so this is built defensively -> null_FPR is NA until they exist.
  null_vec <- list(biomedbert_cosine = null_B_clean$cosine_score)
  if (all(c("jaccard", "levenshtein") %in% names(null_B_clean))) {
    null_vec$jaccard     <- null_B_clean$jaccard
    null_vec$levenshtein <- null_B_clean$levenshtein
    null_vec$composite   <- rowMeans(cbind(null_B_clean$cosine_score,
                                           null_B_clean$levenshtein), na.rm = TRUE)
  }
  null_fpr_for <- function(mname, thr) {
    v <- null_vec[[mname]]
    if (is.null(v) || is.na(thr)) return(NA_real_)
    mean(v >= thr, na.rm = TRUE)
  }

  thresholds_by_metric <- map_dfr(names(export_metrics), function(mname) {
    col <- export_metrics[[mname]]
    map_dfr(names(tier_cat), function(tname) {
      pos <- curator_with_metrics$`Assigned Category` <= tier_cat[[tname]]
      thr <- threshold_at_fpr(curator_with_metrics[[col]], pos, MAX_FPR)
      fpr <- null_fpr_for(mname, thr)
      tibble(metric = mname, tier = tname, threshold = thr,
             null_FPR = fpr,                       # fraction of random pairs ABOVE the cut
             beats_random_pct = 100 * (1 - fpr))   # threshold's percentile in the null
    })
  })
  write_csv(thresholds_by_metric, "quality_thresholds_by_metric.csv")
  cat("\n--- Exported per-metric medal thresholds -> quality_thresholds_by_metric.csv ---\n")
  cat("    (threshold value + 'beats X% of random pairs' = its null percentile)\n")
  print(thresholds_by_metric %>%
          mutate(across(c(threshold, beats_random_pct), ~ round(.x, 2))) %>%
          arrange(metric, factor(tier, levels = c("bronze", "silver", "gold"))))

  # --- 3B. Refined discordance on the deployed (rescaled) metric -------------
  disc_rescaled <- discordance_table(curator_with_metrics, "embed_pct", thr_pct)
  write_csv(disc_rescaled, file.path(OUTPUT_DIR, "discordant_cases_rescaled.csv"))
  cat(sprintf("\nDiscordant cases at rescaled cut %.2f: %d (see discordant_cases_rescaled.csv)\n",
              thr_pct, nrow(disc_rescaled)))

  # --- 3C. EXPLORATORY multi-class thresholds (HEAVILY CAVEATED) -------------
  # With ~2 Poor / ~6 Acceptable we CANNOT fit stable 4-class cutoffs. Report
  # per-class central tendency on the rescaled metric + indicative midpoint cuts
  # between adjacent class medians. Narrative only, NOT for deployment.
  cat_summary <- curator_with_metrics %>%
    group_by(`Curator Score`) %>%
    summarise(n = n(),
              median_pct = median(embed_pct, na.rm = TRUE),
              q25 = quantile(embed_pct, .25, na.rm = TRUE),
              q75 = quantile(embed_pct, .75, na.rm = TRUE), .groups = "drop") %>%
    arrange(`Curator Score`)
  cat("\n--- Per-class rescaled-cosine summary (EXPLORATORY) ---\n")
  print(cat_summary)

  indicative_cuts <- cat_summary %>%
    mutate(boundary = paste(`Curator Score`, "->", lead(`Curator Score`)),
           cut_pct  = (median_pct + lead(median_pct)) / 2) %>%
    filter(!is.na(lead(median_pct))) %>%
    select(boundary, cut_pct, n_in_lower_class = n)
  cat("\n--- Indicative boundary cuts (midpoint of adjacent medians; NOT for deployment) ---\n")
  print(indicative_cuts)
  write_csv(indicative_cuts, file.path(OUTPUT_DIR, "indicative_category_thresholds.csv"))

  # Optional ordinal model — only if MASS present and every class has >=2 obs.
  if (requireNamespace("MASS", quietly = TRUE) &&
      min(table(curator_with_metrics$`Curator Score`)) >= 2) {
    ord_fit <- try(MASS::polr(`Curator Score` ~ embed_pct,
                              data = curator_with_metrics, Hess = TRUE), silent = TRUE)
    if (!inherits(ord_fit, "try-error")) {
      cat("\n--- Ordinal logistic (proportional-odds) fit — interpret with caution ---\n")
      print(summary(ord_fit))
    } else cat("\nOrdinal model did not converge (expected with this imbalance).\n")
  }

  # ===========================================================================
  #  PLOTS — all carry THREE quality thresholds as colour-coded dashed lines
  #  (acceptable-or-better / good-or-better / excellent), each at <=MAX_FPR
  #  false positives (>= TARGET_CONF specificity).
  # ===========================================================================
  # Medal palette: GOLD = Excellent, SILVER = Good+, BRONZE = Acceptable+.
  # Metallic tones chosen for visual appeal and separated in LIGHTNESS as well as
  # hue (gold bright-yellow, silver mid-grey, bronze warm-brown) so they remain
  # distinguishable, including for most colour-vision deficiencies. Logic names
  # stay canonical (to match qual_raw); medal names appear only in the legend.
  thr_levels <- c("Acceptable or better", "Good or better", "Excellent")
  thr_cat    <- c(`Acceptable or better` = 3, `Good or better` = 2, `Excellent` = 1)
  thr_cols   <- c(`Acceptable or better` = "#B08D57",   # bronze
                  `Good or better`       = "#7F8C8D",   # silver (darkened for contrast)
                  `Excellent`            = "#D4AF37")    # gold
  thr_medal  <- c(`Acceptable or better` = "Bronze - acceptable+",
                  `Good or better`       = "Silver - good+",
                  `Excellent`            = "Gold - excellent")
  thr_caption <- sprintf("dashed lines = quality thresholds at <=%.0f%% false positives (%.0f%% confidence)",
                         100 * MAX_FPR, 100 * TARGET_CONF)

  # For one metric vector, the three nested-target thresholds (long form).
  metric_target_thr <- function(metric_vec) {
    imap_dfr(thr_cat, ~ tibble(
      target = factor(.y, levels = thr_levels),
      thr    = threshold_at_fpr(metric_vec,
                                curator_with_metrics$`Assigned Category` <= .x, MAX_FPR)))
  }

  # Pool fills use blue/purple/teal tones that AVOID gold/silver/bronze (no
  # yellow, grey, or brown), so the medal threshold lines stay legible over the
  # density fills. Revert here if desired.
  pool_cols <- c("Real (pipeline <-> curated)"  = "#7B6FD0",   # vibrant violet (Set3 #BEBADA family)
                 "B: LLM <-> curated (random)"  = "#F0C2DA",   # pale rose (recedes)
                 "A: LLM <-> LLM (random)"   = "#56B4E9",   # sky blue
                 "C: curated <-> curated (random)" = "#44AA99")   # teal
  x_lo <- floor(min(all_dist$cosine_score, na.rm = TRUE) * 10) / 10

  # Threshold line on the raw-cosine scale (for the density plots): plot ONLY the
  # 'Excellent' gate, since that is the single BioMedBERT cut the deployed decision
  # tree uses. Value = the EXACT-EXCLUDED BioMedBERT excellent gate (the more
  # defensible calibration - exact matches removed before fitting), read from the
  # decision-tree thresholds so this plot stays in lock-step with deployment.
  dt_excellent_gate <- read_csv("./decision_tree_thresholds_exact_excluded.csv",
                                show_col_types = FALSE) %>%
    filter(rule == "biomedbert_excellent") %>% pull(threshold)
  thr_lines_raw <- tibble(target = factor("Excellent", levels = thr_levels),
                          value  = dt_excellent_gate)

  # (i) MAIN curator-correlation boxplot: BioMedBERT is RESCALED; each facet gets
  #     all three quality thresholds (computed on that metric's own scale).
  display_metrics <- c(Jaccard = "SemSim_jaccard", Levenshtein = "SemSim_levenshtein",
                       `BioMedBERT (rescaled)` = "embed_pct",
                       `Composite (rescaled)`  = "composite_rescaled")
  facet_thr <- imap_dfr(display_metrics, ~ metric_target_thr(curator_with_metrics[[.x]]) %>%
                          mutate(metric = factor(.y, levels = names(display_metrics))))
  label_stats <- imap_dfr(display_metrics, function(col, pretty) {
    v   <- curator_with_metrics[[col]]
    rho <- suppressWarnings(cor(v, curator_with_metrics$curator_quality,
                                method = "spearman", use = "complete.obs"))
    rg  <- pROC::roc(curator_with_metrics$`Assigned Category` <= 2, v, direction = "<", quiet = TRUE)
    tibble(metric = pretty,
           label = sprintf("%s\nrho=%.2f | AUC(good+)=%.2f", pretty, rho, as.numeric(pROC::auc(rg))))
  })
  metric_labels <- setNames(label_stats$label, label_stats$metric)
  metrics_long <- curator_with_metrics %>%
    select(`Curator Score`, all_of(unname(display_metrics))) %>%
    rename(!!!setNames(unname(display_metrics), names(display_metrics))) %>%
    pivot_longer(-`Curator Score`, names_to = "metric", values_to = "score") %>%
    mutate(metric = factor(metric, levels = names(display_metrics)))

  p_curator_corr <- ggplot(metrics_long,
                           aes(`Curator Score`, score, fill = `Curator Score`)) +
    geom_boxplot(alpha = 0.85, outlier.alpha = 0.4, width = 0.6) +
    geom_jitter(width = 0.15, alpha = 0.25, size = 0.8) +
    medal_hlines(facet_thr, "thr", "target") +
    facet_wrap(~ metric, scales = "free_y", ncol = 4,
               labeller = labeller(metric = metric_labels)) +
    scale_fill_manual(values = class_cols, guide = "none", drop = TRUE) +
    scale_colour_manual(values = thr_cols, labels = thr_medal,
                        name = "Quality tier", drop = FALSE, guide = MEDAL_GUIDE) +
    labs(x = "Curator rating", y = "Metric value", caption = thr_caption) +
    theme_minimal(base_size = 26) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          strip.text = element_text(face = "bold"),
          panel.spacing.x = unit(0.6, "lines"), legend.position = "top")
  ggsave(file.path(OUTPUT_DIR, "metric_vs_curator_score.png"),
         p_curator_corr, width = 16, height = 8, dpi = 300)

  # (ii) Before/after rescaling boxplot, with all three thresholds on each scale
  rescale_long <- curator_with_metrics %>%
    select(`Curator Score`, `Raw cosine` = all_of(P1_COSINE),
           `Rescaled (percentile)` = embed_pct) %>%
    pivot_longer(-`Curator Score`, names_to = "version", values_to = "score")
  rescale_thr <- bind_rows(
    metric_target_thr(curator_with_metrics[[P1_COSINE]]) %>% mutate(version = "Raw cosine"),
    metric_target_thr(curator_with_metrics$embed_pct)    %>% mutate(version = "Rescaled (percentile)"))
  p_rescale <- ggplot(rescale_long, aes(`Curator Score`, score, fill = `Curator Score`)) +
    geom_boxplot(alpha = 0.85, width = 0.6, outlier.alpha = 0.4) +
    geom_jitter(width = 0.15, alpha = 0.25, size = 0.8) +
    medal_hlines(rescale_thr, "thr", "target") +
    facet_wrap(~ version, scales = "free_y") +
    scale_fill_manual(values = class_cols, guide = "none", drop = TRUE) +
    scale_colour_manual(values = thr_cols, labels = thr_medal,
                        name = "Quality tier", drop = FALSE, guide = MEDAL_GUIDE) +
    labs(x = "Curator rating", y = "Score", caption = thr_caption) +
    theme_minimal(base_size = 26) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1),
          strip.text = element_text(face = "bold"), legend.position = "top")
  ggsave(file.path(OUTPUT_DIR, "cosine_raw_vs_rescaled_by_curator.png"),
         p_rescale, width = 12, height = 7, dpi = 300)

  # (iii) MAIN null figure: Real pipeline-vs-curated  vs  pool B (LLM<->gold) only,
  #       with all three quality thresholds as colour-coded dashed lines.
  rb <- all_dist %>%
    filter(pool %in% c("Real (pipeline <-> curated)", "B: LLM <-> curated (random)")) %>%
    droplevels()

  # Sanity read: why does the Excellent gate let some RANDOM pairs through?
  # BioMedBERT cosine is compressed (~0.73-1.0), so even unrelated biomedical PDs
  # score high. Quantify how much of each pool the gate actually separates.
  rb_real <- rb$cosine_score[rb$pool == "Real (pipeline <-> curated)"]
  rb_rand <- rb$cosine_score[rb$pool == "B: LLM <-> curated (random)"]
  gate_beats_random <- 100 * mean(rb_rand <= dt_excellent_gate, na.rm = TRUE)  # random below gate
  gate_pass_random  <- 100 - gate_beats_random                                  # random ABOVE gate (false pass)
  gate_pass_real    <- 100 * mean(rb_real >= dt_excellent_gate, na.rm = TRUE)   # real classed Excellent
  cat(sprintf("\nExcellent gate %.3f: beats %.1f%% of random-B (%.1f%% still pass); passes %.1f%% of real.\n",
              dt_excellent_gate, gate_beats_random, gate_pass_random, gate_pass_real))

  p_real_vs_B <- ggplot(rb, aes(cosine_score)) +
    geom_density(aes(fill = pool), alpha = 0.55, colour = NA) +
    medal_vlines(thr_lines_raw, "value", "target") +
    annotate("text", x = dt_excellent_gate, y = Inf, hjust = 1.05, vjust = 1.5,
             label = sprintf("beats %.0f%% of random\n(%.0f%% still pass)",
                             gate_beats_random, gate_pass_random),
             fontface = "bold", size = 5, colour = "grey20") +
    scale_fill_manual(values = pool_cols[levels(rb$pool)], name = NULL) +
    scale_colour_manual(values = thr_cols, labels = thr_medal,
                        name = "Quality tier", drop = TRUE, guide = MEDAL_GUIDE) +
    scale_x_continuous(breaks = seq(x_lo, 1, 0.05), limits = c(x_lo, 1)) +
    labs(x = "BioMedBERT cosine similarity", y = "Density",
         subtitle = sprintf("Excellent gate (BioMedBERT) = %.3f", dt_excellent_gate),
         caption = sprintf("Gate passes %.0f%% of real PDs but also %.0f%% of random pairs - BioMedBERT cosine is compressed (~0.73-1.0), so even unrelated biomedical PDs score high",
                           gate_pass_real, gate_pass_random)) +
    theme_minimal(base_size = 26) +
    theme(legend.position = "top",
          plot.caption = element_text(size = 13, colour = "grey35"))
  ggsave(file.path(OUTPUT_DIR, "real_vs_B_null_thresholds.png"),
         p_real_vs_B, width = 12, height = 7.5, dpi = 300)

  # Export the real-vs-random-B distribution so downstream figures (e.g. the
  # pipeline-variation 4-panel in 01_PipelineComponents) can reuse it as the
  # BioMedBERT baseline panel without rebuilding the null.
  write_csv(rb, file.path(OUTPUT_DIR, "real_vs_null_B_distribution.csv"))

  # (iv) SUPPLEMENTARY: all baselines (A/B/C + real), same three thresholds.
  p_null_ABC <- ggplot(all_dist, aes(cosine_score)) +
    geom_density(aes(fill = pool), alpha = 0.55, colour = NA) +
    medal_vlines(thr_lines_raw, "value", "target") +
    scale_fill_manual(values = pool_cols, name = NULL) +
    scale_colour_manual(values = thr_cols, labels = thr_medal,
                        name = "Quality tier", drop = TRUE, guide = MEDAL_GUIDE) +
    scale_x_continuous(breaks = seq(x_lo, 1, 0.05), limits = c(x_lo, 1)) +
    labs(x = "BioMedBERT cosine similarity", y = "Density",
         caption = "Supplementary: all three null definitions. Nulls exclude same-gene pairs and exact-text duplicates") +
    theme_minimal(base_size = 26) +
    theme(legend.position = "top",
          plot.caption = element_text(size = 9, colour = "grey40"))
  ggsave(file.path(OUTPUT_DIR, "SUPP_biomedbert_null_distributions_ABC.png"),
         p_null_ABC, width = 13, height = 7.5, dpi = 300)

  # ===========================================================================
  #  PART 4 — COMPOSITE-CENTRED STORY: real vs null for ALL metrics
  # ===========================================================================
  # The null pairs are scored by the Python pipeline (BioMedBERT_baseline_
  # generation.py) for cosine, Jaccard AND Levenshtein using the SAME functions
  # as the main scorer (06_v2_PD_scoring.py), so we read those columns directly.
  tier_cols   <- c(bronze = "#B08D57", silver = "#7F8C8D", gold = "#D4AF37")
  tier_labels <- c(bronze = "Bronze - acceptable+", silver = "Silver - good+",
                   gold   = "Gold - excellent")
  metric_lvls <- c("BioMedBERT cosine", "Jaccard", "Levenshtein", "Composite")

  if (!all(c("jaccard", "levenshtein") %in% names(null_B_clean)))
    stop("Null scored file lacks 'jaccard'/'levenshtein' columns. Re-run the ",
         "updated BioMedBERT_baseline_generation.py on the *_pairs.csv files.")

  # --- Assemble real vs pool-B distributions for all four metrics ------------
  real_long <- scored_sp %>%
    transmute(`BioMedBERT cosine` = .data[[SP_COSINE]],
              Jaccard = SemSim_RPD_jaccard, Levenshtein = SemSim_RPD_levenshtein,
              Composite = rowMeans(cbind(.data[[SP_COSINE]],
                                         SemSim_RPD_levenshtein), na.rm = TRUE)) %>%
    pivot_longer(everything(), names_to = "metric", values_to = "value") %>%
    mutate(pool = "Real (pipeline vs curated)")

  nullB_long <- null_B_clean %>%
    transmute(`BioMedBERT cosine` = cosine_score,
              Jaccard = jaccard, Levenshtein = levenshtein) %>%
    mutate(Composite = rowMeans(cbind(`BioMedBERT cosine`, Levenshtein), na.rm = TRUE)) %>%
    pivot_longer(everything(), names_to = "metric", values_to = "value") %>%
    mutate(pool = "B: LLM vs curated (random)")

  metric_dist <- bind_rows(real_long, nullB_long) %>%
    filter(!is.na(value)) %>%
    mutate(metric = factor(metric, levels = metric_lvls))

  # --- Tree A two-step baseline (Levenshtein gate, then BioMedBERT on survivors)
  # WIDE per-pair export so the pipeline-variation panel D can filter cosine by
  # Levenshtein; plus a stand-alone methods figure of the two-step null.
  dt_lev_gate <- read_csv("./decision_tree_thresholds_exact_excluded.csv", show_col_types = FALSE) %>%
    filter(rule == "levenshtein_good_or_better") %>% pull(threshold)

  pairs_wide <- bind_rows(
    scored_sp    %>% transmute(pool = "Real (pipeline vs curated)",  cosine = .data[[SP_COSINE]], levenshtein = SemSim_RPD_levenshtein),
    null_B_clean %>% transmute(pool = "B: LLM vs curated (random)",  cosine = cosine_score,       levenshtein = levenshtein)
  ) %>% mutate(pool = factor(pool, levels = c("Real (pipeline vs curated)", "B: LLM vs curated (random)")))
  write_csv(pairs_wide, file.path(OUTPUT_DIR, "real_vs_null_B_pairs.csv"))

  beats_below <- function(x, gate) 100 * mean(x <= gate, na.rm = TRUE)
  rand_lvl <- "B: LLM vs curated (random)"
  lev_beats_random <- beats_below(pairs_wide$levenshtein[pairs_wide$pool == rand_lvl], dt_lev_gate)
  surv <- pairs_wide %>% filter(levenshtein >= dt_lev_gate)                       # pairs that pass gate 1
  bb_beats_surv    <- beats_below(surv$cosine[surv$pool == rand_lvl], dt_excellent_gate)
  cat(sprintf("\nTree A two-step null: Lev gate %.3f beats %.0f%% of random; among survivors the BB gate %.3f beats %.0f%% of the remaining random.\n",
              dt_lev_gate, lev_beats_random, dt_excellent_gate, bb_beats_surv))

  twostep_fill <- c("Real (pipeline vs curated)" = "#7B6FD0", "B: LLM vs curated (random)" = "#F0C2DA")
  pL <- ggplot(pairs_wide, aes(levenshtein, fill = pool)) +
    geom_density(alpha = 0.55, colour = NA) +
    geom_vline(xintercept = dt_lev_gate, colour = "white", linewidth = 2) +
    geom_vline(xintercept = dt_lev_gate, colour = "#7F8C8D", linetype = "dashed", linewidth = 1.5) +
    annotate("text", x = Inf, y = Inf, hjust = 1.03, vjust = 1.25,
             label = sprintf("Good-or-better gate %.3f\nbeats %.0f%% of random", dt_lev_gate, lev_beats_random),
             fontface = "bold", size = 8, colour = "grey20") +
    scale_fill_manual(values = twostep_fill, name = NULL) +
    labs(x = "Levenshtein similarity", y = "Density",
         title = "Gate 1: Levenshtein",
         subtitle = "all pairs") +
    theme_minimal(base_size = 26) +
    theme(legend.position = "none", plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(size = 20, colour = "grey30"))

  pR <- ggplot(surv, aes(cosine, fill = pool)) +
    geom_density(alpha = 0.55, colour = NA) +
    geom_vline(xintercept = dt_excellent_gate, colour = "white", linewidth = 2) +
    geom_vline(xintercept = dt_excellent_gate, colour = "#D4AF37", linetype = "dashed", linewidth = 1.5) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.03, vjust = 1.25,
             label = sprintf("Excellent gate %.3f\nbeats %.0f%% of surviving random", dt_excellent_gate, bb_beats_surv),
             fontface = "bold", size = 8, colour = "grey20") +
    scale_fill_manual(values = twostep_fill, name = NULL) +
    labs(x = "BioMedBERT cosine similarity", y = "Density",
         title = "Gate 2: BioMedBERT",
         subtitle = "good-or-better survivors only") +
    theme_minimal(base_size = 26) +
    theme(legend.position = "none", plot.title = element_text(face = "bold"),
          plot.subtitle = element_text(size = 20, colour = "grey30"))

  # No overall title and no legend: this goes onto the Supplementary Figure 2
  # slide as panels E and F, where the caption carries both.
  p_treeA_twostep <- (pL | pR)
  ggsave(file.path(OUTPUT_DIR, "real_vs_B_null_treeA_twostep.png"), p_treeA_twostep, width = 18, height = 8, dpi = 300)

  dens_cols <- c("Real (pipeline vs curated)" = "#7B6FD0",      # vibrant violet (Set3 #BEBADA family)
                 "B: LLM vs curated (random)" = "#F0C2DA")      # pale rose (recedes)

  # Per-metric medal threshold lines (raw scales), keyed to the facet labels.
  thr_facets <- thresholds_by_metric %>%
    mutate(metric = factor(recode(metric,
                                  biomedbert_cosine = "BioMedBERT cosine", jaccard = "Jaccard",
                                  levenshtein = "Levenshtein", composite = "Composite"),
                           levels = metric_lvls),
           tier = factor(tier, levels = c("bronze", "silver", "gold")))

  # --- FIGURE: real vs B null density for every metric -----------------------
  # Each dashed medal line is annotated with the % of random (null) pairs it
  # beats -> its null percentile, the well-resolved "vs chance" interpretation.
  p_metric_null <- ggplot(metric_dist, aes(value, fill = pool)) +
    geom_density(alpha = 0.5, colour = NA) +
    medal_vlines(thr_facets, "threshold", "tier") +
    geom_text(data = thr_facets, inherit.aes = FALSE,
              aes(x = threshold, y = Inf, colour = tier,
                  label = sprintf("beats %.0f%%", beats_random_pct)),
              angle = 90, hjust = 1.05, vjust = -0.25, size = 4.5, show.legend = FALSE) +
    facet_wrap(~ metric, scales = "free", nrow = 1) +
    scale_fill_manual(values = dens_cols, name = NULL) +
    scale_colour_manual(values = tier_cols, labels = tier_labels, name = "Quality tier",
                        guide = MEDAL_GUIDE) +
    labs(x = "Similarity score", y = "Density",
         caption = "Dashed = medal thresholds; 'beats X%' = fraction of random (null) pairs each exceeds") +
    theme_minimal(base_size = 26) +
    theme(legend.position = "top", strip.text = element_text(face = "bold"),
          plot.caption = element_text(size = 12, colour = "grey40"))
  ggsave(file.path(OUTPUT_DIR, "real_vs_B_null_by_metric.png"),
         p_metric_null, width = 18, height = 6.5, dpi = 300)

  # ===========================================================================
  #  PART 5 — COMPOSITE FOCUS PANEL (curator boxplot + real-vs-null density)
  # ===========================================================================
  comp_thr <- thr_facets %>% filter(metric == "Composite")

  # Composite-specific legend labels carrying each tier's null percentile.
  comp_tier_labels <- comp_thr %>%
    mutate(lab = sprintf("%s (beats %.0f%% random)",
                         tier_labels[as.character(tier)], beats_random_pct)) %>%
    { setNames(.$lab, as.character(.$tier)) }

  # (left) curator-rating boxplot of the composite, with medal threshold lines
  p_comp_curator <- ggplot(curator_with_metrics %>% filter(!is.na(composite)),
                           aes(`Curator Score`, composite, fill = `Curator Score`)) +
    geom_boxplot(alpha = 0.85, outlier.alpha = 0.4, width = 0.6) +
    geom_jitter(width = 0.15, alpha = 0.3, size = 1) +
    medal_hlines(comp_thr, "threshold", "tier") +
    scale_fill_manual(values = class_cols, guide = "none", drop = TRUE) +
    scale_colour_manual(values = tier_cols, labels = comp_tier_labels, name = "Quality tier",
                        guide = MEDAL_GUIDE) +
    labs(x = "Curator rating", y = "Composite similarity score") +
    theme_minimal(base_size = 26) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1), legend.position = "top")

  # (right) composite density: real vs B null, with the same medal lines
  p_comp_null <- ggplot(metric_dist %>% filter(metric == "Composite"),
                        aes(value, fill = pool)) +
    geom_density(alpha = 0.5, colour = NA) +
    medal_vlines(comp_thr, "threshold", "tier") +
    geom_text(data = comp_thr, inherit.aes = FALSE,
              aes(x = threshold, y = Inf, colour = tier,
                  label = sprintf("beats %.0f%%", beats_random_pct)),
              angle = 90, hjust = 1.05, vjust = -0.25, size = 12, show.legend = FALSE) +
    scale_fill_manual(values = dens_cols, name = NULL) +
    scale_colour_manual(values = tier_cols, labels = comp_tier_labels, name = "Quality tier",
                        guide = MEDAL_GUIDE) +
    labs(x = "Composite similarity score", y = "Density") +
    theme_minimal(base_size = 26) +
    theme(legend.position = "top")

  p_composite_story <- p_comp_curator + p_comp_null +
    plot_layout(widths = c(1, 1.1), guides = "collect") +
    plot_annotation(tag_levels = "A") & theme(legend.position = "top")
  ggsave(file.path(OUTPUT_DIR, "composite_curator_and_null.png"),
         p_composite_story, width = 18, height = 10, dpi = 300)

  cat("\nPASS 2 complete. Outputs written to", OUTPUT_DIR, "\n")
}




# =============================================================================
#  EXPLORE: curator-"Good" PDs with surprisingly high Levenshtein (~1)
#  Why would a near-exact string match be graded "Good", not "Excellent"?
#  Look at: matched_is_alternate (matched an alternate curated PD, not the
#  primary) and clean_identical (cleaning collapsed a real wording difference).
# =============================================================================
LEV_MIN_EXPLORE <- 0.90        # tweak: how "high" a Levenshtein counts as ~1
CURATOR_CAT     <- 2           # 1=Excellent, 2=Good, 3=Acceptable, 4=Unacceptable, 5=Poor

explore <- read_csv("./PD_rows_all_models_full_scored_for_plots.csv", show_col_types = FALSE) %>%
  transmute(pmid = as.character(pmid), gene_ID = as.character(gene_ID),
            RPD, Official_Description, all_curated_PDs, n_curated_PDs,
            matched_is_alternate, Clean_RPD, Clean_Official_Description,
            lev = SemSim_RPD_levenshtein, bb = SemSim_RPD_embed1_cosine) %>%
  inner_join(curator_scores %>%
               transmute(pmid = as.character(pmid), gene_ID = as.character(gene_ID),
                         curator = `Assigned Category`, notes = `Curator Notes`),
             by = c("pmid", "gene_ID")) %>%
  filter(curator == CURATOR_CAT, lev >= LEV_MIN_EXPLORE) %>%
  arrange(desc(lev))

cat(sprintf("\n=== %d curator-cat-%d PDs with Levenshtein >= %.2f ===\n",
            nrow(explore), CURATOR_CAT, LEV_MIN_EXPLORE))
explore %>%
  transmute(gene_ID, pmid, lev = round(lev, 3), bb = round(bb, 3),
            matched_is_alternate, n_curated_PDs,
            clean_identical = (Clean_RPD == Clean_Official_Description)) %>%
  print(n = Inf)

# Full text for each case so you can read RPD vs the curated reference(s) + notes.
for (i in seq_len(nrow(explore))) {
  r <- explore[i, ]
  cat("\n--------------------------------------------------------------\n")
  cat(sprintf("[%d] gene %s | PMID %s | Lev=%.3f BB=%.3f | matched_alternate=%s | n_curated=%s\n",
              i, r$gene_ID, r$pmid, r$lev, r$bb, r$matched_is_alternate, r$n_curated_PDs))
  cat(sprintf("  LLM PD (RPD)         : %s\n", r$RPD))
  cat(sprintf("  Primary curated      : %s\n", r$Official_Description))
  cat(sprintf("  All curated PDs      : %s\n", r$all_curated_PDs))
  cat(sprintf("  Clean RPD            : %s\n", r$Clean_RPD))
  cat(sprintf("  Clean curated (prim) : %s\n", r$Clean_Official_Description))
  cat(sprintf("  Curator notes        : %s\n", ifelse(is.na(r$notes), "", r$notes)))
}

write_csv(explore, file.path(OUTPUT_DIR, "explore_good_highLev.csv"))
cat(sprintf("\nWrote %s\n", file.path(OUTPUT_DIR, "explore_good_highLev.csv")))

# =============================================================================
#  DECISIONS LOG — why these methods (and what we rejected)
# =============================================================================
# [D1] Two data sources, kept separate. Part 1 (curator correlation) uses the
#      ~100-row Sonnet-4 CSV the curator actually graded; Part 2/3 (null +
#      rescaling) use the 8647-row scored_sp.Rds. Both are Sonnet-4 RPD-vs-curated
#      so the null is matched to the curator pipeline; the only catch is the
#      column names differ (SemSim_embed1_cosine vs SemSim_RPD_embed1_cosine),
#      handled via the P1_COSINE / SP_COSINE constants.
#
# [D2] Excluding same-gene pairs from the null (gene_a != gene_b), enforced at
#      generation AND after scoring. Pools A/B/C are all drawn from the same
#      gene set, so random pairing hits a gene's own counterpart often; those
#      are REAL matches that pull the null toward the real distribution and
#      destroy the contrast. Gene IDs are globally unique so equality is a sound
#      identity test. The post-scoring guard means Part 3 is correct even on
#      scored files made by the old pairing logic.
#      Rejected: excluding only identical pmid+gene (misses same gene under a
#      different PMID — the dominant leak in pool B).
#
# [D3] Rescaling anchor = pool B (LLM<->gold). Matches the real eval's text mix
#      and isolates exactly the gene-match signal. A and C are reported as
#      sensitivity checks. Switch via NULL_FOR_RESCALE; if thresholds move a lot
#      between anchors, report that.
#
# [D4] Rescaling = empirical percentile (deployed) + linear (reported).
#      Percentile: non-parametric, naturally [0,1], robust to the narrow band,
#      reads as "more similar than X% of random pairs"; con: non-linear and
#      granularity limited by null n. Linear: keeps a "distance-to-perfect"
#      reading; con: sensitive to null_median, floors sub-median values to 0.
#      Rejected z-score as the headline (unbounded, hard to communicate).
#
# [D5] curator_quality = 6 - Assigned Category so higher = better, fixing the
#      original inverted desc(rho) sort (1=Excellent meant good metrics
#      correlated negatively).
#
# [D6] Deployed thresholds = FALSE-POSITIVE-CONTROLLED (threshold_at_fpr): the
#      cut sits above (1-MAX_FPR)=95% of the NEGATIVE (non-band) PDs, so a PD
#      that clears it is confidently in the band and known-poor PDs fall below.
#      Rejected the earlier "keep 95% of positives" (sensitivity) cut: it sits at
#      the BOTTOM of the positive distribution, so high-scoring Poor PDs leaked
#      above it (the exact failure we saw). Trade-off: FPR-control depends on the
#      NEGATIVE class size, so 'Excellent' (18 negatives) is well estimated while
#      'Acceptable or better' (2 Poor) is provisional — reported, not hidden.
#      Youden + bootstrap CI (find_excellent_threshold) and the EXPLORATORY
#      4-class midpoints are kept as secondary/diagnostic views. Rejected SMOTE
#      (fabricates curator judgements in the classes we lack signal for).
#
# [D7] Subjectivity ceiling made explicit via discordance_table: FN (excellent-
#      but-low-metric) and FP cases are exported WITH text + curator notes, and
#      the FN fraction is reported as the irreducible bound on any threshold's
#      recall — disagreement is measured, not dismissed.
#
# OPEN TODOs FOR JORDAN
#  - Confirm TARGET pipeline = the exact one the curator graded.
#  - Confirm class counts (~2/6/10/78); 'Unacceptable' is dropped if absent.
#  - Decide deployable target: 'Excellent' vs 'Good-or-better'.
#  - Re-run with NULL_FOR_RESCALE = "A" and "C"; report threshold sensitivity.
#  - For a maximally clean/large null, set REGENERATE_PAIRS = TRUE, re-score in
#    Python, then set it back to FALSE.
# =============================================================================
