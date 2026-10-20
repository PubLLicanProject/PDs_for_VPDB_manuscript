# =============================================================================
# PREPARE THE CURATOR RE-SCORING BATCH (100 PDs: 60 pred-Poor + 40 pred-Acc)
# -----------------------------------------------------------------------------
# Samples from the large-scale scored set (master_review.csv), stratified on the
# CURRENT predicted tier, to enrich the rare Poor/Acceptable categories. The
# predicted-Poor / predicted-Acceptable split is the Levenshtein bottom quartile
# within the "Acceptable or worse" bucket (lev-only; the low-BB refinement was
# tested and dropped - it did not purify Poor).
#
# Writes TWO files:
#   new_to_score.csv      - BLINDED, curator-facing (no predicted tier / metrics,
#                           so the curator's judgement is not anchored). Curator
#                           fills 'Assigned Category' (1=Excellent..5=Poor) + notes.
#   new_to_score_key.csv  - internal key (row_id -> predicted tier + metrics) for
#                           the later two-phase reweighted threshold re-fit.
#
# Reproducible (fixed SEED). Excludes PDs already in the 96-curator dev set.
# Rows are shuffled so the two strata are interleaved (no order cue).
# =============================================================================
library(tidyverse)

SEED   <- 2026
N_POOR <- 60
N_ACC  <- 40

MASTER    <- "../03_Commercial_vs_Fine_tuned_large_scale/for_manual_review/master_review.csv"
CURATED   <- "./Curator_scores.csv"
OUT_SCORE <- "../03_Commercial_vs_Fine_tuned_large_scale/for_manual_review/new_to_score.csv"
OUT_KEY   <- "../03_Commercial_vs_Fine_tuned_large_scale/for_manual_review/new_to_score_key.csv"

master  <- read_csv(MASTER, show_col_types = FALSE) %>%
  mutate(pmid = as.character(pmid), gene_ID = as.character(gene_ID))
already <- read_csv(CURATED, show_col_types = FALSE) %>%
  transmute(pmid = as.character(pmid), gene_ID = as.character(gene_ID))

# Acceptable-or-worse pool, minus PDs the curator already graded.
accw <- master %>%
  filter(quality_category == "Acceptable or worse", !is.na(Levenshtein)) %>%
  anti_join(already, by = c("pmid", "gene_ID"))

q1_lev <- quantile(accw$Levenshtein, 0.25, na.rm = TRUE)
cat(sprintf("q1_lev (Levenshtein 25th pct within acc-or-worse) = %.3f\n", q1_lev))
cat(sprintf("Available acc-or-worse PDs (excl. already-scored) = %d\n", nrow(accw)))

pool_poor <- accw %>% filter(Levenshtein <  q1_lev) %>% mutate(predicted_tier = "Poor")
pool_acc  <- accw %>% filter(Levenshtein >= q1_lev) %>% mutate(predicted_tier = "Acceptable")
cat(sprintf("Sampling frame: pred-Poor pool = %d, pred-Acceptable pool = %d\n",
            nrow(pool_poor), nrow(pool_acc)))
stopifnot(nrow(pool_poor) >= N_POOR, nrow(pool_acc) >= N_ACC)

set.seed(SEED)
batch <- bind_rows(
  slice_sample(pool_poor, n = N_POOR),   # uniform across the pool's range
  slice_sample(pool_acc,  n = N_ACC)
) %>%
  slice_sample(prop = 1) %>%             # shuffle so tiers are interleaved (blind order)
  mutate(row_id = row_number())

# BLINDED curator-facing file.
batch %>% transmute(
  row_id, pmid, gene_ID, genus, species,
  LLM_product_description = LLM_PD,
  curator_ground_truth    = ground_truth_PD,
  ground_truth_evidence_code, curated_is_putative,
  `Assigned Category` = NA_integer_,     # curator fills: 1=Excellent .. 5=Poor
  `Curator Notes`     = NA_character_
) %>% write_csv(OUT_SCORE)

# Internal key for the reweighted re-fit (do NOT send to the curator).
batch %>% transmute(row_id, pmid, gene_ID, predicted_tier,
                    Levenshtein, BioMedBERT) %>% write_csv(OUT_KEY)

cat(sprintf("\nWrote %d PDs (%d pred-Poor + %d pred-Acceptable):\n  %s (blinded, to curator)\n  %s (internal key)\n",
            nrow(batch), N_POOR, N_ACC, OUT_SCORE, OUT_KEY))
