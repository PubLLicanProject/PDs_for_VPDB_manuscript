# =============================================================================
# 4-TIER CONFIG - the tier classifier and shared styling, defined once
# -----------------------------------------------------------------------------
# Sourced by build_analysis_set.R, which writes analysis_set_RPD.csv: the input
# behind main text Figure 3A, Supplementary Table S4 and the fungal concentration analysis.
#
# The Gold/Silver/Bronze gates were fitted on the curator-graded development set
# and were NOT re-fitted afterwards. A later round of 100 Bronze-stratified
# curator grades was treated as post-hoc validation, not re-calibration: that
# sample was selected on its metric scores and so cannot serve as an unbiased
# basis for re-fitting. See ../../Bronze tier curator scores/ and Supplementary
# Methods S5. The Failed tier is a content rule over placeholders, refusals and
# unscorable output rather than a metric threshold.
#
# Gate VALUES live in the external thresholds CSV, so a re-fit would be a file
# swap, not a code change.
# =============================================================================
library(tidyverse)
library(scales)
library(patchwork)
library(ggh4x)

THRESHOLD_VERSION <- "Tree A gates, fitted on the curator-graded development set; Failed is a content rule"
THRESH_FILE <- "../../00_Scoring_method_comparison/decision_tree_thresholds_exact_excluded.csv"
META_FILE   <- "../all_PDs_with_PMID_2026.csv"

BASE            <- 22        # base font size (>= 20)
LBL             <- 6         # on-plot label size (>= 6)
MIN_PER_SPECIES <- 30        # pool smaller species into "Other [genus]"
DROP_SPECIES    <- c("Other Fungi", "Other Amoebozoa")
EXACT_EPS       <- 1e-9      # Levenshtein == 1 -> exact match (auto-Gold)

dt_thr <- read_csv(THRESH_FILE, show_col_types = FALSE)
lev_good_thr <- dt_thr$threshold[dt_thr$rule == "levenshtein_good_or_better"]  # gate 1: good-or-better
bb_exc_thr   <- dt_thr$threshold[dt_thr$rule == "biomedbert_excellent"]        # gate 2: excellent

class_levels    <- c("Failed (unusable)", "Bronze (acceptable or worse)", "Silver (good)", "Gold (excellent)")
tier_class_cols <- c("Gold (excellent)"             = "#D4AF37",   # gold
                     "Silver (good)"                = "#7F8C8D",   # silver
                     "Bronze (acceptable or worse)" = "#B08D57",   # bronze
                     "Failed (unusable)"            = "#3B3B3B")   # near-black
TIER_GUIDE <- guide_legend(reverse = TRUE)   # gold first

match_cols <- c("Exact match" = "#377EB8", "One-word-out" = "#A6CEE3", "No match" = "grey85")

# Fixed buckets for genes-curated-per-paper, used on every gene-count axis in
# place of the raw count. Shared so the large-scale and SUPP_vs_noSUPP figures
# bucket identically.
GENE_BUCKETS <- c("1 (single)", "2-5", "6-10", "11-20", "21-50", "51-100", ">100")
bucket_genes <- function(n) factor(case_when(
  is.na(n) ~ NA_character_,
  n <= 1   ~ "1 (single)",
  n <= 5   ~ "2-5",
  n <= 10  ~ "6-10",
  n <= 20  ~ "11-20",
  n <= 50  ~ "21-50",
  n <= 100 ~ "51-100",
  TRUE     ~ ">100"), levels = GENE_BUCKETS)

# distinct genes curated against each PMID in the curation master, INCLUDING
# genes later dropped by the gene-in-text filter
paper_gene_load <- function(metadata) metadata %>%
  transmute(pmid = as.character(PMID_clean), gene_ID = `Gene ID`) %>%
  filter(!is.na(pmid), pmid != "", pmid != "NA", !is.na(gene_ID), gene_ID != "") %>%
  distinct() %>%
  group_by(pmid) %>%
  summarise(paper_n_genes = n_distinct(gene_ID), .groups = "drop")

# Dashed gate lines (one metric each) with a white casing for legibility.
gate_cols <- c("Excellent gate (BioMedBERT)" = "#D4AF37", "Good gate (Levenshtein)" = "#7F8C8D")
gate_vlines <- function(df, lw = 1.5) list(
  geom_vline(data = df, aes(xintercept = threshold),
             colour = "white", linewidth = lw + 0.5, inherit.aes = FALSE),
  geom_vline(data = df, aes(xintercept = threshold, colour = gate),
             linetype = "dashed", linewidth = lw, inherit.aes = FALSE)
)

# --------------------------------------------------------------------------- #
#  UNINFORMATIVE / FAILED OUTPUT DETECTION                                     #
#  Matches placeholder annotations and pipeline refusals. Deliberately narrow:  #
#  it must not catch real descriptions that merely contain the word "protein".  #
# --------------------------------------------------------------------------- #
UNINFORMATIVE_RE <- paste0(
  "\\bhypothetical\\b|\\buncharacteri[sz]ed\\b|\\bunknown function\\b|\\bunspecified\\b|",
  "^\\s*conserved protein\\b|\\bconserved protein, unknown\\b|",
  "no relevant gene info|cannot be recommended|\\bno information\\b|",
  "^\\s*duf[0-9]+\\s*$|^\\s*protein\\s*$|^\\s*conserved\\s*$"
)
is_uninformative <- function(x) {
  x2 <- str_squish(str_to_lower(replace_na(as.character(x), "")))
  x2 == "" | str_detect(x2, UNINFORMATIVE_RE)
}

# --------------------------------------------------------------------------- #
#  BETA 4-TIER CLASSIFIER                                                      #
#  Failed is a PRE-GATE checked before the metric tree: an unusable annotation  #
#  is a failure even if it happens to score well. But an uninformative LLM PD   #
#  that matches an equally uninformative curator PD is CORRECT, not a failure,  #
#  so Failed additionally requires the curator PD to carry real content.        #
#  Below that, the deployed exact-excluded Tree A is unchanged.                 #
# --------------------------------------------------------------------------- #
classify_4tier <- function(llm_pd, gt_pd, lev, bb) {
  llm_bad <- is_uninformative(llm_pd)
  gt_bad  <- is_uninformative(gt_pd)
  factor(case_when(
    llm_bad & !gt_bad          ~ "Failed (unusable)",              # model missed real content
    is.na(lev) | is.na(bb)     ~ "Failed (unusable)",              # no scorable PD produced
    lev >= 1 - EXACT_EPS       ~ "Gold (excellent)",               # exact match -> auto-Gold
    lev <  lev_good_thr        ~ "Bronze (acceptable or worse)",   # fails the Levenshtein gate
    bb  >= bb_exc_thr          ~ "Gold (excellent)",               # passed Lev AND high BioMedBERT
    TRUE                       ~ "Silver (good)"),                 # passed Lev, not promoted
    levels = class_levels)
}

# why a PD was called Failed (diagnostic, not a tier)
failed_reason <- function(llm_pd, gt_pd, lev, bb) {
  llm_bad <- is_uninformative(llm_pd); gt_bad <- is_uninformative(gt_pd)
  txt <- str_to_lower(replace_na(as.character(llm_pd), ""))
  case_when(
    str_squish(txt) == ""                                          ~ "no PD produced",
    str_detect(txt, "no relevant gene info|cannot be recommended") ~ "model refused / meta-text",
    llm_bad & !gt_bad                                              ~ "uninformative placeholder",
    is.na(lev) | is.na(bb)                                         ~ "unscorable",
    TRUE                                                           ~ NA_character_)
}

# --------------------------------------------------------------------------- #
#  MATCH FLAGS after stripping "putative" from both sides                      #
# --------------------------------------------------------------------------- #
strip_putative <- function(text) {
  out <- text; ok <- !is.na(text)
  out[ok] <- text[ok] %>% tolower() %>% str_replace_all("\\bputative\\b", "") %>% str_squish()
  out
}
is_one_word_out <- function(a, b) {
  if (is.na(a) || is.na(b) || a == "" || b == "" || a == b) return(FALSE)
  ta <- str_split(a, "\\s+")[[1]]; tb <- str_split(b, "\\s+")[[1]]
  if (abs(length(ta) - length(tb)) > 1) return(FALSE)
  sa <- unique(ta); sb <- unique(tb)
  if (length(ta) == length(tb)) {
    length(union(setdiff(sa, sb), setdiff(sb, sa))) == 2
  } else {
    smaller <- if (length(ta) < length(tb)) sa else sb
    larger  <- if (length(ta) < length(tb)) sb else sa
    all(smaller %in% larger) && length(setdiff(larger, smaller)) == 1
  }
}

# --------------------------------------------------------------------------- #
#  SPECIES / GENUS MAPPING (GeneID-linked)                                     #
# --------------------------------------------------------------------------- #
species_map <- c(
  "Plasmodium falciparum 3D7" = "P. falciparum", "Plasmodium berghei ANKA" = "P. berghei",
  "Plasmodium chabaudi chabaudi" = "P. chabaudi", "Plasmodium knowlesi strain H" = "P. knowlesi",
  "Plasmodium reichenowi CDC" = "P. reichenowi", "Plasmodium relictum SGS1-like" = "P. relictum",
  "Plasmodium vivax P01" = "P. vivax", "Plasmodium malariae UG01" = "P. malariae",
  "Plasmodium ovale curtisi GH01" = "P. ovale", "Plasmodium yoelii yoelii 17X" = "P. yoelii",
  "Plasmodium gallinaceum 8A" = "P. gallinaceum",
  "Trypanosoma brucei brucei TREU927" = "T. brucei", "Trypanosoma brucei gambiense DAL972" = "T. brucei gambiense",
  "Trypanosoma cruzi CL Brener Non-Esmeraldo-like" = "T. cruzi", "Trypanosoma cruzi CL Brener Esmeraldo-like" = "T. cruzi",
  "Trypanosoma cruzi strain CL Brener" = "T. cruzi", "Trypanosoma congolense IL3000" = "T. congolense",
  "Trypanosoma vivax Y486" = "T. vivax",
  "Leishmania mexicana MHOM/GT/2001/U1103" = "L. mexicana", "Leishmania braziliensis MHOM/BR/75/M2904" = "L. braziliensis",
  "Leishmania donovani BPK282A1" = "L. donovani", "Leishmania major strain Friedlin" = "L. major",
  "Toxoplasma gondii ME49" = "T. gondii", "Toxoplasma gondii GT1" = "T. gondii",
  "Cryptococcus neoformans var. grubii H99" = "C. neoformans", "Cryptococcus neoformans var. neoformans JEC21" = "C. neoformans",
  "Aspergillus fumigatus Af293" = "A. fumigatus", "Aspergillus nidulans FGSC A4" = "A. nidulans",
  "Neurospora crassa OR74A" = "N. crassa", "Pyricularia oryzae 70-15" = "P. oryzae",
  "Fusarium graminearum PH-1" = "F. graminearum",
  "Acanthamoeba castellanii str. Neff" = "A. castellanii", "Naegleria fowleri ATCC 30863" = "N. fowleri"
)
genus_group_map <- c(
  "P. falciparum"="Plasmodium","P. berghei"="Plasmodium","P. chabaudi"="Plasmodium","P. knowlesi"="Plasmodium",
  "P. reichenowi"="Plasmodium","P. relictum"="Plasmodium","P. vivax"="Plasmodium","P. malariae"="Plasmodium",
  "P. ovale"="Plasmodium","P. yoelii"="Plasmodium","P. gallinaceum"="Plasmodium",
  "T. brucei"="Trypanosoma","T. brucei gambiense"="Trypanosoma","T. cruzi"="Trypanosoma",
  "T. congolense"="Trypanosoma","T. vivax"="Trypanosoma",
  "L. mexicana"="Leishmania","L. braziliensis"="Leishmania","L. donovani"="Leishmania","L. major"="Leishmania",
  "T. gondii"="Toxoplasma",
  "C. neoformans"="Fungi","A. fumigatus"="Fungi","A. nidulans"="Fungi","N. crassa"="Fungi",
  "P. oryzae"="Fungi","F. graminearum"="Fungi",
  "A. castellanii"="Amoebozoa","N. fowleri"="Amoebozoa"
)
genus_label_map <- c(Plasmodium="Plasmodium", Fungi="Fungi", Trypanosoma="Trypanosoma",
                     Leishmania="Leishmania", Toxoplasma="Toxoplasma", Amoebozoa="Amoebozoa")

# --------------------------------------------------------------------------- #
#  TIER SUMMARY (shared)                                                       #
# --------------------------------------------------------------------------- #
summarise_tier <- function(df, ...) df %>%
  group_by(...) %>%
  summarise(n = n(),
            n_gold   = sum(tier_class == "Gold (excellent)"),
            n_silver = sum(tier_class == "Silver (good)"),
            n_bronze = sum(tier_class == "Bronze (acceptable or worse)"),
            n_failed = sum(tier_class == "Failed (unusable)"),
            pct_gold           = 100 * n_gold / n,
            pct_silver         = 100 * n_silver / n,
            pct_bronze         = 100 * n_bronze / n,
            pct_failed         = 100 * n_failed / n,
            pct_good_or_better = 100 * (n_gold + n_silver) / n,
            .groups = "drop") %>%
  mutate(THRESHOLD_VERSION = THRESHOLD_VERSION)

cat(sprintf("Beta 4-tier config loaded. Levenshtein gate %.3f, BioMedBERT gate %.3f\n  %s\n",
            lev_good_thr, bb_exc_thr, THRESHOLD_VERSION))
