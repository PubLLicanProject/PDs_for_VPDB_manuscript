# =============================================================================
# BUILD THE LARGE-SCALE ANALYSIS SET (union: withSUPP, falling back to noSUPP)
# -----------------------------------------------------------------------------
# The definitive large-scale cohort is every gene-paper pair we have a PD for:
# the withSUPP output where supplementary information produced one, and the
# noSUPP output otherwise. This includes the pairs supplementary UNLOCKED (no
# gene mentions in the main text, so no noSUPP PD exists at all).
#
# Provenance is carried as a COLUMN for traceability only. Nothing downstream
# plots or facets on it: the union is simply the cohort.
#
# Emits:
#   analysis_set_RPD.csv - one row per gene-paper pair
#   analysis_set_APD.csv - alternate PDs, routed to whichever arm supplied the RPD
#
# The APD candidates need NO re-scoring: the per-arm scored APD files already
# cover the union once each pair is routed to its own arm.
# =============================================================================
source("./beta_4tier_config.R")

UNION_SCORED <- "./PD_rows_all_models_for_large_scale_analysis_v2_for_plots.csv"
UNION_LONG   <- "./PD_rows_all_models_for_large_scale_analysis_v2.csv"   # carries the withSUPP flag
APD_WITH     <- "./PD_rows_all_models_full_withSUPP_scored.csv"
APD_NO       <- "./PD_rows_all_models_full_noSUPP_scored.csv"

# --------------------------------------------------------------------------- #
#  1. UNION RPD SET + PROVENANCE COLUMN                                        #
# --------------------------------------------------------------------------- #
scored <- read_csv(UNION_SCORED, show_col_types = FALSE) %>%
  mutate(pmid = as.character(pmid), gene_ID = as.character(gene_ID))
cat(sprintf("Union scored file: %s rows\n", comma(nrow(scored))))
stopifnot(!any(duplicated(scored[c("pmid", "gene_ID")])))

flag <- read_csv(UNION_LONG, show_col_types = FALSE) %>%
  transmute(pmid = as.character(pmid), gene_ID = as.character(gene_ID),
            withSUPP = as.character(withSUPP)) %>%
  distinct(pmid, gene_ID, .keep_all = TRUE)

scored <- scored %>%
  left_join(flag, by = c("pmid", "gene_ID")) %>%
  mutate(provenance = if_else(withSUPP == "TRUE", "withSUPP", "noSUPP fallback"))
cat("Provenance (traceability column only, never plotted):\n"); print(count(scored, provenance))

# --------------------------------------------------------------------------- #
#  2. SPECIES / GENUS, METRICS, MATCH CATEGORY, BETA 4-TIER CLASS              #
# --------------------------------------------------------------------------- #
metadata <- read_csv(META_FILE, show_col_types = FALSE)
gene_species <- metadata %>%
  select(gene_ID = `Gene ID`, Organism) %>%
  distinct() %>%
  group_by(gene_ID) %>% filter(n() == 1) %>% ungroup() %>%   # drop ambiguous mappings
  mutate(gene_ID = as.character(gene_ID))

scored <- scored %>% left_join(gene_species, by = "gene_ID")
cat(sprintf("Species assigned: %d / %d pairs (%.1f%%)\n",
            sum(!is.na(scored$Organism)), nrow(scored), 100 * mean(!is.na(scored$Organism))))

analysis <- scored %>%
  mutate(
    species_short   = recode(Organism, !!!species_map, .default = Organism),
    genus_group     = recode(species_short, !!!genus_group_map, .default = "Other"),
    Levenshtein     = SemSim_RPD_levenshtein,
    BioMedBERT      = SemSim_RPD_embed1_cosine,
    Jaccard         = SemSim_RPD_jaccard,
    composite_score = rowMeans(cbind(SemSim_RPD_embed1_cosine, SemSim_RPD_levenshtein), na.rm = TRUE),
    rpd_nop = strip_putative(Clean_RPD),
    off_nop = strip_putative(Clean_Official_Description),
    exact_nop   = as.integer(!is.na(rpd_nop) & !is.na(off_nop) & rpd_nop != "" & rpd_nop == off_nop),
    oneword_nop = as.integer(map2_lgl(rpd_nop, off_nop, is_one_word_out)),
    match_category = factor(case_when(
      exact_nop == 1                      ~ "Exact match",
      oneword_nop == 1 & exact_nop == 0   ~ "One-word-out",
      TRUE                                ~ "No match"),
      levels = c("No match", "One-word-out", "Exact match")),
    # exact-match flag used by the decision rule (Levenshtein == 1)
    exact_match = !is.na(Levenshtein) & Levenshtein >= 1 - EXACT_EPS,
    tier_class     = classify_4tier(RPD, Official_Description, Levenshtein, BioMedBERT),
    failed_reason  = failed_reason(RPD, Official_Description, Levenshtein, BioMedBERT),
    llm_uninformative = is_uninformative(RPD),
    gt_uninformative  = is_uninformative(Official_Description),
    # NOT Failed: the gene is genuinely uncharacterised and the model said so correctly
    correct_uncharacterised = llm_uninformative & gt_uninformative,
    THRESHOLD_VERSION = THRESHOLD_VERSION
  )

# Pool small species once, so every downstream split agrees
small_species <- analysis %>% filter(!is.na(species_short)) %>%
  count(species_short) %>% filter(n < MIN_PER_SPECIES) %>% pull(species_short)

analysis <- analysis %>%
  mutate(species_plot = if_else(species_short %in% small_species,
                                paste0("Other ", genus_group), species_short),
         in_species_panel = !is.na(species_plot) & !(species_plot %in% DROP_SPECIES) &
                            genus_group %in% unique(genus_group_map) & !is.na(composite_score))

cat(sprintf("\nExact matches auto-classed Gold: %d / %d (%.1f%%)\n",
            sum(analysis$exact_match, na.rm = TRUE), nrow(analysis),
            100 * mean(analysis$exact_match, na.rm = TRUE)))
cat("\nBeta 4-tier composition (whole union):\n")
print(analysis %>% count(tier_class) %>% mutate(pct = round(100 * n / sum(n), 1)))
cat("\nFailed reasons:\n"); print(analysis %>% filter(!is.na(failed_reason)) %>% count(failed_reason))
cat(sprintf("\nCorrectly uninformative (LLM and curator PD both uninformative; NOT Failed): %d\n",
            sum(analysis$correct_uncharacterised, na.rm = TRUE)))
cat("\n[for the record] generating model, not a grouping variable:\n"); print(count(analysis, model))

analysis %>%
  select(pmid, gene_ID, provenance, model, Organism, species_short, species_plot, genus_group, in_species_panel,
         RPD, Official_Description, Clean_RPD, Clean_Official_Description,
         Levenshtein, BioMedBERT, Jaccard, composite_score,
         exact_match, match_category, tier_class, failed_reason,
         llm_uninformative, gt_uninformative, correct_uncharacterised,
         n_curated_PDs, all_curated_PDs, THRESHOLD_VERSION) %>%
  write_csv("./analysis_set_RPD.csv")

# --------------------------------------------------------------------------- #
#  3. ARM-ROUTED APD CANDIDATES                                                #
#     Each pair takes the APDs from whichever arm supplied its RPD, so the      #
#     candidate set matches the deployed PD. No re-scoring needed.              #
# --------------------------------------------------------------------------- #
read_apd <- function(path, arm) read_csv(path, show_col_types = FALSE) %>%
  transmute(pmid = as.character(pmid), gene_ID = as.character(gene_ID), apd_arm = arm,
            APD_rank, APD,
            APD_Levenshtein = SemSim_APD_levenshtein,
            APD_BioMedBERT  = SemSim_APD_embed1_cosine)

route <- analysis %>% transmute(pmid, gene_ID, provenance, RPD_Official = Official_Description)

apd <- bind_rows(read_apd(APD_WITH, "withSUPP"), read_apd(APD_NO, "noSUPP fallback")) %>%
  inner_join(route, by = c("pmid", "gene_ID")) %>%
  filter(apd_arm == provenance) %>%                       # keep only the matching arm
  mutate(apd_tier = classify_4tier(APD, RPD_Official, APD_Levenshtein, APD_BioMedBERT),
         apd_rank_tier = as.integer(apd_tier),
         apd_composite = rowMeans(cbind(APD_BioMedBERT, APD_Levenshtein), na.rm = TRUE),
         THRESHOLD_VERSION = THRESHOLD_VERSION)

covered <- n_distinct(paste(apd$pmid, apd$gene_ID))
cat(sprintf("\nAPD candidates: %s rows covering %s of %s pairs (%.1f%%). Uncovered pairs cannot be rescued.\n",
            comma(nrow(apd)), comma(covered), comma(nrow(analysis)), 100 * covered / nrow(analysis)))

apd %>% select(-RPD_Official) %>% write_csv("./analysis_set_APD.csv")

cat("\nDone. Wrote analysis_set_RPD.csv and analysis_set_APD.csv\n")
cat("NOTE: outputs are stamped PROVISIONAL. Re-run after the curator re-calibration.\n")
