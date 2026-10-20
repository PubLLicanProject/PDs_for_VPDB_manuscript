# =============================================================================
# DOES THE SUMMARY-VERIFICATION STEP EVER HELP?
# -----------------------------------------------------------------------------
# The pipeline comparison showed summary verification (Option 2) does not improve
# average PD quality. This quick check asks the sharper question: holding the
# rest of the pipeline fixed, are there ANY gene-paper pairs where adding summary
# verification produced a BETTER PD than the equivalent run without it? If it is
# never (or almost never) beneficial, dropping it entirely is justified.
#
# We assess ONLY the END-PRODUCT PD (does the recommended/selected PD improve?),
# NOT the intermediate brainstormed raw_PDs. Both arms of each comparison pass
# through the SAME final guardrail (verify-PDs or select-PD); the only difference
# is whether the gene summary was verified first. So this asks: does the extra /
# improved summary information actually carry forward through the guardrail into a
# better final PD? Two matched isolations (each is ONE final PD per gene-paper
# pair, so no aggregation is involved):
#   verify-PDs  : Option_2+3_combined_RPD              vs Option_3_verify_pds_RPD
#   select-PD   : Option_2+4_combined_selected_PD      vs Option_4_select_pd_selected_PD
#
# Performance = composite similarity to the curator PD (mean of BioMedBERT cosine
# + normalised Levenshtein). Exact / one-word match status is also tracked.
# =============================================================================
library(tidyverse)

IN_FILE      <- "./PDs_all_variations_scored_new.csv"
OUT_DIR      <- "./verification_benefit/"
TARGET_MODEL <- "claude-sonnet-4-20250514"
EPS          <- 1e-6     # strict improvement threshold (composite is continuous)
MATERIAL     <- 0.05     # |delta composite| above this = a 'material' (non-noise) change
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

comparisons <- tribble(
  ~comparison,            ~with_type,                         ~without_type,
  "verify-PDs (RPD)",     "Option_2+3_combined_RPD",          "Option_3_verify_pds_RPD",
  "select-PD (selected)", "Option_2+4_combined_selected_PD",  "Option_4_select_pd_selected_PD"
)

# --------------------------------------------------------------------------- #
raw <- read_csv(IN_FILE, show_col_types = FALSE) %>%
  filter(model == TARGET_MODEL) %>%
  mutate(
    composite = rowMeans(cbind(SemSim_embed1_cosine, SemSim_levenshtein), na.rm = TRUE),
    is_match  = (!is.na(Exact_clean)   & Exact_clean   == 1) |
                (!is.na(OneWord_clean) & OneWord_clean == 1)
  )

# the single end-product PD per (pmid, gene_ID) for a given PD_type
# (RPD and selected_PD are 1-per-pair; distinct() is just a defensive guard)
arm <- function(pd_type) raw %>%
  filter(PD_type == pd_type, !is.na(composite)) %>%
  distinct(pmid, gene_ID, .keep_all = TRUE) %>%
  select(pmid, gene_ID, Official_Description, description,
         composite, bb = SemSim_embed1_cosine, lev = SemSim_levenshtein,
         is_match)

compare_one <- function(comparison, with_type, without_type) {
  wo <- arm(without_type)
  w  <- arm(with_type)
  inner_join(wo, w, by = c("pmid", "gene_ID"), suffix = c("_wo", "_with")) %>%
    mutate(
      comparison  = comparison,
      d_composite = composite_with - composite_wo,
      d_bb        = bb_with  - bb_wo,
      d_lev       = lev_with - lev_wo,
      status = case_when(d_composite >  EPS ~ "improved",
                         d_composite < -EPS ~ "worse",
                         TRUE               ~ "tied"),
      material = abs(d_composite) > MATERIAL,
      match_change = case_when( is_match_with & !is_match_wo ~ "gained match",
                               !is_match_with &  is_match_wo ~ "lost match",
                               TRUE                          ~ "no change")
    )
}

all_cmp <- pmap_dfr(comparisons, compare_one)

# --------------------------------------------------------------------------- #
#  SUMMARY                                                                     #
# --------------------------------------------------------------------------- #
summary_tbl <- all_cmp %>%
  group_by(comparison) %>%
  summarise(
    n_pairs        = n(),
    improved       = sum(status == "improved"),
    worse          = sum(status == "worse"),
    tied           = sum(status == "tied"),
    improved_material = sum(status == "improved" & material),
    worse_material    = sum(status == "worse" & material),
    mean_delta     = round(mean(d_composite), 4),
    median_delta   = round(median(d_composite), 4),
    match_gained   = sum(match_change == "gained match"),
    match_lost     = sum(match_change == "lost match"),
    .groups = "drop")

cat("=== Summary verification: WITH vs WITHOUT, per gene-paper pair (best PD per pair) ===\n")
print(summary_tbl, width = Inf)

overall <- all_cmp %>% summarise(
  n = n(), improved = sum(status == "improved"), worse = sum(status == "worse"),
  tied = sum(status == "tied"),
  improved_material = sum(status == "improved" & material),
  worse_material = sum(status == "worse" & material),
  match_gained = sum(match_change == "gained match"),
  match_lost = sum(match_change == "lost match"))
cat(sprintf(
  "\nOVERALL (%d pairs): improved %d (material %d) | worse %d (material %d) | tied %d\n",
  overall$n, overall$improved, overall$improved_material,
  overall$worse, overall$worse_material, overall$tied))
cat(sprintf("            exact/one-word match: gained %d | lost %d\n",
            overall$match_gained, overall$match_lost))

write_csv(summary_tbl, file.path(OUT_DIR, "verification_summary.csv"))

# --------------------------------------------------------------------------- #
#  IMPROVED CASES (with PD text, so we can see what verification fixed)        #
# --------------------------------------------------------------------------- #
improved <- all_cmp %>% filter(status == "improved") %>%
  arrange(comparison, desc(d_composite)) %>%
  transmute(comparison, pmid, gene_ID,
            Official       = Official_Description_wo,
            PD_without     = description_wo,
            PD_with        = description_with,
            composite_wo   = round(composite_wo, 3),
            composite_with = round(composite_with, 3),
            d_composite    = round(d_composite, 3),
            d_bb = round(d_bb, 3), d_lev = round(d_lev, 3),
            material, match_change)
write_csv(improved, file.path(OUT_DIR, "verification_improved_cases.csv"))
cat(sprintf("\n%d improved cases (%d material) written -> %s\n",
            nrow(improved), sum(improved$material),
            file.path(OUT_DIR, "verification_improved_cases.csv")))

# full per-pair table too (for auditing worse/tied cases)
write_csv(all_cmp, file.path(OUT_DIR, "verification_all_pairs.csv"))

# --------------------------------------------------------------------------- #
#  PAIRED SCATTER  (points above the line = verification helped)              #
# --------------------------------------------------------------------------- #
p <- ggplot(all_cmp, aes(composite_wo, composite_with, colour = status)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_point(size = 2, alpha = 0.6) +
  facet_wrap(~comparison) +
  scale_colour_manual(values = c(improved = "#1B7837", worse = "#B2182B", tied = "grey60")) +
  coord_equal() +
  labs(x = "composite WITHOUT summary verification",
       y = "composite WITH summary verification",
       title = "Does summary verification improve the FINAL PD? (above the dashed line = improved)",
       subtitle = "final RPD / selected PD per gene-paper pair; each panel holds the rest of the pipeline fixed",
       colour = NULL) +
  theme_minimal(base_size = 14) +
  theme(legend.position = "top")
ggsave(file.path(OUT_DIR, "verification_paired_scatter.png"), p, width = 11, height = 6, dpi = 300)

cat("\nDone. Outputs in", OUT_DIR, "\n")
