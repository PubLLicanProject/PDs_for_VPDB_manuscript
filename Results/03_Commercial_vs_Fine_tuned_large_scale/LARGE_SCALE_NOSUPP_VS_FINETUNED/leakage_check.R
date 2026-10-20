# =============================================================================
# TRAIN / TEST LEAKAGE CHECK for the fine-tuned arm
# -----------------------------------------------------------------------------
# The fine-tuned model scores HIGHER than the commercial pipeline on this paired
# cohort. That is only interpretable if the evaluation gene-paper pairs were not
# in its fine-tuning data, so this script checks.
#
# WHAT IS CHECKED
#   1. The archived VPDB fine-tuning split
#      fine_tuning/Jordan_fine_tuning_archive/data_splits_VPDB_summaries/Llama/
#      training_dataset.json - 3,538 records, each carrying PMID and Gene_ID.
#      Matched at gene-paper pair level, and also at gene level.
#   2. curated_data/UniProt_PD_data/UniProt_PDs_withPMID.csv - the UniProt source
#      CLAUDE.md records Tianhui as having used. It has no VPDB gene IDs, so this
#      can only be matched by PMID and is a weaker, upper-bound signal.
#
# IMPORTANT CAVEAT, stated in the output as well as here: the archived split is
# JORDAN's and may not be the exact set Tianhui trained on. A clean result here
# lowers the risk but does not eliminate it. The definitive check is Tianhui's
# own training manifest, which is not in this repository.
# =============================================================================
suppressPackageStartupMessages(library(tidyverse))
library(scales)

FT_FILE     <- "./Tianhui_results_final_scored_for_plots.csv"
COMM_FILE   <- "./PD_rows_all_models_full_noSUPP_for_plots.csv"
TRAIN_JSON  <- "../../../fine_tuning/Jordan_fine_tuning_archive/data_splits_VPDB_summaries/Llama/training_dataset.json"
UNIPROT_CSV <- "./UniProt_PDs_withPMID.csv"

# --------------------------------------------------------------------------- #
#  THE EVALUATION COHORT                                                       #
# --------------------------------------------------------------------------- #
keys <- function(path) read_csv(path, show_col_types = FALSE) %>%
  filter(!is.na(SemSim_RPD_levenshtein), !is.na(SemSim_RPD_embed1_cosine)) %>%
  distinct(pmid = as.character(pmid), gene_ID = as.character(gene_ID))

eval_pairs <- inner_join(keys(COMM_FILE), keys(FT_FILE), by = c("pmid", "gene_ID"))
cat(sprintf("Evaluation cohort: %s gene-paper pairs (%s distinct genes, %s distinct PMIDs)\n",
            comma(nrow(eval_pairs)), comma(n_distinct(eval_pairs$gene_ID)),
            comma(n_distinct(eval_pairs$pmid))))

result <- tibble()

# --------------------------------------------------------------------------- #
#  1. ARCHIVED VPDB FINE-TUNING SPLIT (pair-level)                             #
# --------------------------------------------------------------------------- #
if (!requireNamespace("jsonlite", quietly = TRUE)) {
  cat("\n[UNRESOLVED] jsonlite is not installed, so the training split could not be read.\n",
      "            The leakage check did NOT run. Do not treat this as a clean result.\n", sep = "")
  result <- bind_rows(result, tibble(source = "Llama training split", status = "UNRESOLVED - jsonlite missing"))
} else if (!file.exists(TRAIN_JSON)) {
  cat(sprintf("\n[UNRESOLVED] training split not found at %s\n            The leakage check did NOT run.\n", TRAIN_JSON))
  result <- bind_rows(result, tibble(source = "Llama training split", status = "UNRESOLVED - file not found"))
} else {
  cat("\nReading the archived training split (large file, please wait) ...\n")
  tr <- jsonlite::fromJSON(TRAIN_JSON, simplifyDataFrame = TRUE)
  train <- tibble(pmid = as.character(tr$PMID), gene_ID = as.character(tr$Gene_ID)) %>%
    filter(!is.na(pmid), !is.na(gene_ID)) %>% distinct()
  cat(sprintf("Training split: %s records -> %s distinct gene-paper pairs, %s distinct genes\n",
              comma(nrow(tr)), comma(nrow(train)), comma(n_distinct(train$gene_ID))))

  pair_hit <- inner_join(eval_pairs, train, by = c("pmid", "gene_ID"))
  gene_hit <- eval_pairs %>% filter(gene_ID %in% train$gene_ID)
  pmid_hit <- eval_pairs %>% filter(pmid    %in% train$pmid)

  cat(sprintf("\n  gene-paper pairs also in training: %s / %s (%.2f%%)   <- the decisive number\n",
              comma(nrow(pair_hit)), comma(nrow(eval_pairs)), 100 * nrow(pair_hit) / nrow(eval_pairs)))
  cat(sprintf("  eval pairs whose GENE appears in training: %s (%.2f%%)\n",
              comma(nrow(gene_hit)), 100 * nrow(gene_hit) / nrow(eval_pairs)))
  cat(sprintf("  eval pairs whose PMID appears in training: %s (%.2f%%)\n",
              comma(nrow(pmid_hit)), 100 * nrow(pmid_hit) / nrow(eval_pairs)))

  result <- bind_rows(result, tibble(
    source = "Llama training split (archived, VPDB)",
    status = "checked",
    n_eval = nrow(eval_pairs),
    n_pair_overlap = nrow(pair_hit), pct_pair_overlap = 100 * nrow(pair_hit) / nrow(eval_pairs),
    n_gene_overlap = nrow(gene_hit), pct_gene_overlap = 100 * nrow(gene_hit) / nrow(eval_pairs),
    n_pmid_overlap = nrow(pmid_hit), pct_pmid_overlap = 100 * nrow(pmid_hit) / nrow(eval_pairs)))

  eval_pairs %>%
    mutate(in_training_pair = paste(pmid, gene_ID) %in% paste(pair_hit$pmid, pair_hit$gene_ID),
           gene_in_training = gene_ID %in% train$gene_ID,
           pmid_in_training = pmid    %in% train$pmid) %>%
    write_csv("./leakage_flags_per_pair.csv")

  if (nrow(pair_hit) > 0) {
    cat("\n  ACTION REQUIRED: recompute the headline on the clean subset\n",
        "  (filter finetuned_comparison_analysis.R inputs with leakage_flags_per_pair.csv,\n",
        "   keeping in_training_pair == FALSE) before quoting any tier advantage.\n", sep = "")
  } else {
    cat("\n  No gene-paper pair overlap with the archived split.\n")
  }
}

# --------------------------------------------------------------------------- #
#  2. UNIPROT SOURCE (PMID-level only - weaker, upper bound)                    #
# --------------------------------------------------------------------------- #
if (!file.exists(UNIPROT_CSV)) {
  cat(sprintf("\n[UNRESOLVED] UniProt source not found at %s\n", UNIPROT_CSV))
  result <- bind_rows(result, tibble(source = "UniProt PD source", status = "UNRESOLVED - file not found"))
} else {
  up <- read_csv(UNIPROT_CSV, show_col_types = FALSE) %>%
    transmute(pmid = as.character(pmid)) %>% filter(!is.na(pmid), pmid != "") %>% distinct()
  up_hit <- eval_pairs %>% filter(pmid %in% up$pmid)
  cat(sprintf("\nUniProt source: %s distinct PMIDs\n", comma(nrow(up))))
  cat(sprintf("  eval pairs whose PMID appears in the UniProt source: %s / %s (%.2f%%)\n",
              comma(nrow(up_hit)), comma(nrow(eval_pairs)), 100 * nrow(up_hit) / nrow(eval_pairs)))
  cat("  NOTE: PMID-level only - the UniProt file carries accessions, not VPDB gene IDs,\n",
      "        so this is an upper bound and not evidence that those genes were trained on.\n", sep = "")
  result <- bind_rows(result, tibble(
    source = "UniProt PD source (PMID-level only)", status = "checked",
    n_eval = nrow(eval_pairs),
    n_pmid_overlap = nrow(up_hit), pct_pmid_overlap = 100 * nrow(up_hit) / nrow(eval_pairs)))
}

write_csv(result, "./leakage_check.csv")

cat("\n-------------------------------------------------------------------\n")
cat("CAVEAT: the split checked above is Jordan's archived VPDB split. It may\n")
cat("not be the exact data Tianhui fine-tuned on. A clean result lowers the\n")
cat("risk but does not eliminate it; the definitive check is Tianhui's own\n")
cat("training manifest, which is not in this repository.\n")
cat("-------------------------------------------------------------------\n")
