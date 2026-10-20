# =============================================================================
# SUPPLEMENTARY INFORMATION: noSUPP vs withSUPP on the BOOSTED PAIRED SET
# -----------------------------------------------------------------------------
# The pipeline was re-run using supplementary information from the papers. This
# script asks, for gene-paper pairs processed BOTH ways (the "boosted" pairs):
# does supplementary text actually produce a better product description?
#
# Reported, exactly as in the other large-scale scripts:
#   * exact / one-word-out match rate
#   * Levenshtein (primary metric), BioMedBERT (the Tree A gate), composite
#   * Gold / Silver / Bronze decision-tree class (exact-excluded Tree A)
#   * the APD best-of-candidates (oracle) rescue, computed per arm
# overall, then by genus and by species.
#
# COHORT: pairs present and scorable in BOTH arms (paired, within-pair comparison).
# Pairs unlocked by supplementary alone (no noSUPP counterpart) are out of scope.
#
# ARMS are defined purely by supplementary use. The generating model differs
# between arms and is deliberately NOT a grouping variable and NOT shown on any
# figure; it is printed once below for the record and is written up in the paper.
# =============================================================================
library(tidyverse)
library(scales)
library(patchwork)

# --------------------------------------------------------------------------- #
#  CONFIG                                                                      #
# --------------------------------------------------------------------------- #
NOSUPP_RPD   <- "./PD_rows_all_models_full_noSUPP_for_plots.csv"
WITHSUPP_RPD <- "./PD_rows_all_models_full_withSUPP_for_plots.csv"
NOSUPP_APD   <- "./PD_rows_all_models_full_noSUPP_scored.csv"
WITHSUPP_APD <- "./PD_rows_all_models_full_withSUPP_scored.csv"
THRESH_FILE  <- "../../00_Scoring_method_comparison/decision_tree_thresholds_exact_excluded.csv"
META_FILE    <- "../all_PDs_with_PMID_2026.csv"
PLOT_DIR     <- "./plots/"
dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

BASE            <- 22     # base font size (>= 20)
LBL             <- 6      # on-plot label text size (>= 6)
MIN_PER_SPECIES <- 30
DROP_SPECIES    <- c("Other Fungi", "Other Amoebozoa")
EXACT_EPS       <- 1e-9

ARM_LEVELS <- c("noSUPP", "withSUPP")
arm_cols   <- c(noSUPP = "#9E9E9E", withSUPP = "#1B7837")

class_levels    <- c("Bronze (acceptable or worse)", "Silver (good)", "Gold (excellent)")
tier_class_cols <- c("Gold (excellent)" = "#D4AF37", "Silver (good)" = "#7F8C8D",
                     "Bronze (acceptable or worse)" = "#B08D57")
TIER_GUIDE   <- guide_legend(reverse = TRUE)
match_levels <- c("No match", "One-word-out", "Exact match")
match_cols   <- c("Exact match" = "#377EB8", "One-word-out" = "#A6CEE3", "No match" = "grey85")

# --------------------------------------------------------------------------- #
#  THRESHOLDS + Tree A classifier (exact-excluded; same as the v3/v4 scripts)   #
# --------------------------------------------------------------------------- #
dt_thr <- read_csv(THRESH_FILE, show_col_types = FALSE)
lev_good_thr <- dt_thr$threshold[dt_thr$rule == "levenshtein_good_or_better"]
bb_exc_thr   <- dt_thr$threshold[dt_thr$rule == "biomedbert_excellent"]
cat(sprintf("Tree A (exact-excluded): exact -> Gold; Levenshtein < %.3f -> Bronze; BioMedBERT >= %.3f -> Gold; else Silver\n",
            lev_good_thr, bb_exc_thr))

classify_tree <- function(bb, lev) factor(case_when(
  is.na(bb) | is.na(lev) ~ NA_character_,
  lev >= 1 - EXACT_EPS   ~ "Gold (excellent)",
  lev <  lev_good_thr    ~ "Bronze (acceptable or worse)",
  bb  >= bb_exc_thr      ~ "Gold (excellent)",
  TRUE                   ~ "Silver (good)"),
  levels = class_levels)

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
  if (length(ta) == length(tb)) length(union(setdiff(sa, sb), setdiff(sb, sa))) == 2
  else { smaller <- if (length(ta) < length(tb)) sa else sb
         larger  <- if (length(ta) < length(tb)) sb else sa
         all(smaller %in% larger) && length(setdiff(larger, smaller)) == 1 }
}

# --------------------------------------------------------------------------- #
#  SPECIES / GENUS MAPPING (GeneID-linked; same as the other scripts)          #
# --------------------------------------------------------------------------- #
species_map <- c(
  "Plasmodium falciparum 3D7"="P. falciparum","Plasmodium berghei ANKA"="P. berghei",
  "Plasmodium chabaudi chabaudi"="P. chabaudi","Plasmodium knowlesi strain H"="P. knowlesi",
  "Plasmodium reichenowi CDC"="P. reichenowi","Plasmodium relictum SGS1-like"="P. relictum",
  "Plasmodium vivax P01"="P. vivax","Plasmodium malariae UG01"="P. malariae",
  "Plasmodium ovale curtisi GH01"="P. ovale","Plasmodium yoelii yoelii 17X"="P. yoelii",
  "Plasmodium gallinaceum 8A"="P. gallinaceum",
  "Trypanosoma brucei brucei TREU927"="T. brucei","Trypanosoma brucei gambiense DAL972"="T. brucei gambiense",
  "Trypanosoma cruzi CL Brener Non-Esmeraldo-like"="T. cruzi","Trypanosoma cruzi CL Brener Esmeraldo-like"="T. cruzi",
  "Trypanosoma cruzi strain CL Brener"="T. cruzi","Trypanosoma congolense IL3000"="T. congolense",
  "Trypanosoma vivax Y486"="T. vivax",
  "Leishmania mexicana MHOM/GT/2001/U1103"="L. mexicana","Leishmania braziliensis MHOM/BR/75/M2904"="L. braziliensis",
  "Leishmania donovani BPK282A1"="L. donovani","Leishmania major strain Friedlin"="L. major",
  "Toxoplasma gondii ME49"="T. gondii","Toxoplasma gondii GT1"="T. gondii",
  "Cryptococcus neoformans var. grubii H99"="C. neoformans","Cryptococcus neoformans var. neoformans JEC21"="C. neoformans",
  "Aspergillus fumigatus Af293"="A. fumigatus","Aspergillus nidulans FGSC A4"="A. nidulans",
  "Neurospora crassa OR74A"="N. crassa","Pyricularia oryzae 70-15"="P. oryzae",
  "Fusarium graminearum PH-1"="F. graminearum","Acanthamoeba castellanii str. Neff"="A. castellanii",
  "Naegleria fowleri ATCC 30863"="N. fowleri"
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
  "P. oryzae"="Fungi","F. graminearum"="Fungi","A. castellanii"="Amoebozoa","N. fowleri"="Amoebozoa"
)

# --------------------------------------------------------------------------- #
#  LOAD + BUILD THE PAIRED (BOOSTED) COHORT                                    #
# --------------------------------------------------------------------------- #
read_arm <- function(path, arm) read_csv(path, show_col_types = FALSE) %>%
  transmute(pmid = as.character(pmid), gene_ID = as.character(gene_ID), arm = arm,
            model, RPD, Official_Description, Clean_RPD, Clean_Official_Description,
            Levenshtein = SemSim_RPD_levenshtein,
            BioMedBERT  = SemSim_RPD_embed1_cosine) %>%
  filter(!is.na(Levenshtein), !is.na(BioMedBERT))

no_arm   <- read_arm(NOSUPP_RPD,   "noSUPP")
with_arm <- read_arm(WITHSUPP_RPD, "withSUPP")
cat(sprintf("Scorable pairs: noSUPP %s, withSUPP %s\n",
            comma(nrow(no_arm)), comma(nrow(with_arm))))

paired_keys <- inner_join(distinct(no_arm, pmid, gene_ID),
                          distinct(with_arm, pmid, gene_ID), by = c("pmid", "gene_ID"))
cat(sprintf("BOOSTED paired cohort (scorable in both arms): %s gene-paper pairs\n", comma(nrow(paired_keys))))

metadata <- read_csv(META_FILE, show_col_types = FALSE)
gene_species <- metadata %>% transmute(gene_ID = `Gene ID`, Organism) %>% distinct() %>%
  group_by(gene_ID) %>% filter(n() == 1) %>% ungroup()

paired <- bind_rows(no_arm, with_arm) %>%
  semi_join(paired_keys, by = c("pmid", "gene_ID")) %>%
  left_join(gene_species, by = "gene_ID") %>%
  mutate(
    arm             = factor(arm, levels = ARM_LEVELS),
    species_short   = recode(Organism, !!!species_map, .default = Organism),
    genus_group     = recode(species_short, !!!genus_group_map, .default = "Other"),
    composite_score = rowMeans(cbind(BioMedBERT, Levenshtein), na.rm = TRUE),
    rpd_nop = strip_putative(Clean_RPD), off_nop = strip_putative(Clean_Official_Description),
    exact_nop   = !is.na(rpd_nop) & !is.na(off_nop) & rpd_nop != "" & rpd_nop == off_nop,
    oneword_nop = map2_lgl(rpd_nop, off_nop, is_one_word_out),
    match_category = factor(case_when(exact_nop ~ "Exact match",
                                      oneword_nop & !exact_nop ~ "One-word-out",
                                      TRUE ~ "No match"), levels = match_levels),
    near_match = match_category %in% c("Exact match", "One-word-out"),
    tier_class = classify_tree(BioMedBERT, Levenshtein),
    tier_rank  = as.integer(tier_class))

# one row per pair per arm
stopifnot(!any(duplicated(paired[c("pmid", "gene_ID", "arm")])))
stopifnot(all(!is.na(paired$tier_class)), all(!is.na(paired$match_category)))
stopifnot(nrow(paired) == 2 * nrow(paired_keys))

# Model composition: for the record only, never shown on a figure.
cat("\n[for the record] generating model within each arm of the paired cohort:\n")
print(count(paired, arm, model))

# species pooling (shared across arms so the two are directly comparable)
sp_n <- paired %>% filter(arm == "noSUPP") %>% count(species_short)
small <- sp_n %>% filter(n < MIN_PER_SPECIES) %>% pull(species_short)
paired <- paired %>%
  mutate(species_plot = if_else(species_short %in% small, paste0("Other ", genus_group), species_short))
paired_sp <- paired %>%
  filter(!is.na(species_plot), !(species_plot %in% DROP_SPECIES),
         genus_group %in% unique(genus_group_map))

# --------------------------------------------------------------------------- #
#  WIDE (per-pair) VIEW FOR THE WITHIN-PAIR COMPARISON                         #
# --------------------------------------------------------------------------- #
wide <- paired %>%
  select(pmid, gene_ID, genus_group, species_plot, arm,
         Levenshtein, BioMedBERT, composite_score,
         exact_nop, near_match, tier_rank, tier_class, RPD, Official_Description) %>%
  pivot_wider(names_from = arm,
              values_from = c(Levenshtein, BioMedBERT, composite_score,
                              exact_nop, near_match, tier_rank, tier_class, RPD),
              names_sep = "_") %>%
  mutate(d_Levenshtein = Levenshtein_withSUPP - Levenshtein_noSUPP,
         d_BioMedBERT  = BioMedBERT_withSUPP  - BioMedBERT_noSUPP,
         d_composite   = composite_score_withSUPP - composite_score_noSUPP,
         d_tier        = tier_rank_withSUPP - tier_rank_noSUPP)

# --------------------------------------------------------------------------- #
#  1. HEADLINE: FOR HOW MANY PAIRS IS withSUPP BETTER?                         #
# --------------------------------------------------------------------------- #
metric_delta_stats <- function(d, label) {
  d <- d[!is.na(d)]
  tibble(metric = label, n = length(d),
         n_better = sum(d > 0), n_worse = sum(d < 0), n_tied = sum(d == 0),
         pct_better = 100 * mean(d > 0), pct_worse = 100 * mean(d < 0),
         median_delta = median(d), mean_delta = mean(d),
         wilcoxon_p = tryCatch(wilcox.test(d, mu = 0)$p.value, error = function(e) NA_real_))
}
delta_summary <- bind_rows(
  metric_delta_stats(wide$d_Levenshtein, "Levenshtein"),
  metric_delta_stats(wide$d_BioMedBERT,  "BioMedBERT"),
  metric_delta_stats(wide$d_composite,   "Composite"))
cat("\n================ withSUPP minus noSUPP, per pair ================\n")
print(as.data.frame(delta_summary))

# McNemar on the binary match flags
mcnemar_flag <- function(a, b, label) {
  tb <- table(noSUPP = factor(a, c(FALSE, TRUE)), withSUPP = factor(b, c(FALSE, TRUE)))
  tibble(flag = label,
         noSUPP_pct  = 100 * mean(a), withSUPP_pct = 100 * mean(b),
         gained = tb["FALSE", "TRUE"], lost = tb["TRUE", "FALSE"],
         mcnemar_p = tryCatch(mcnemar.test(tb)$p.value, error = function(e) NA_real_))
}
match_summary <- bind_rows(
  mcnemar_flag(wide$exact_nop_noSUPP,  wide$exact_nop_withSUPP,  "Exact match"),
  mcnemar_flag(wide$near_match_noSUPP, wide$near_match_withSUPP, "Exact or one-word-out"))
cat("\n---- match flags (McNemar, paired) ----\n"); print(as.data.frame(match_summary))

# Tier transitions
tier_tab <- table(noSUPP = wide$tier_class_noSUPP, withSUPP = wide$tier_class_withSUPP)
cat("\n---- tier transition matrix (rows noSUPP, cols withSUPP) ----\n"); print(tier_tab)
n_up <- sum(wide$d_tier > 0, na.rm = TRUE); n_dn <- sum(wide$d_tier < 0, na.rm = TRUE)
sign_p <- tryCatch(binom.test(n_up, n_up + n_dn, 0.5)$p.value, error = function(e) NA_real_)
cat(sprintf("\nTier improved in %d pairs, degraded in %d, unchanged in %d (sign test p = %.3g)\n",
            n_up, n_dn, sum(wide$d_tier == 0, na.rm = TRUE), sign_p))

arm_tier_pct <- paired %>% count(arm, tier_class) %>% group_by(arm) %>%
  mutate(pct = 100 * n / sum(n)) %>% ungroup()
cat("\n---- tier composition per arm (paired cohort) ----\n")
print(arm_tier_pct %>% select(arm, tier_class, n, pct) %>% arrange(arm, tier_class))

write_csv(bind_rows(
  delta_summary %>% mutate(block = "metric_delta") %>% rename(item = metric),
  match_summary %>% mutate(block = "match_flag")  %>% rename(item = flag),
  as_tibble(as.data.frame(tier_tab)) %>%
    transmute(block = "tier_transition", item = paste(noSUPP, "->", withSUPP), n = Freq),
  tibble(block = "tier_sign_test", item = "improved/degraded", n_better = n_up, n_worse = n_dn,
         wilcoxon_p = sign_p)
), "./supplementary_comparison_summary.csv")

# --------------------------------------------------------------------------- #
#  2. OVERALL FIGURES                                                          #
# --------------------------------------------------------------------------- #
match_overall <- paired %>% count(arm, match_category) %>%
  group_by(arm) %>% mutate(pct = n / sum(n), n_arm = sum(n)) %>% ungroup()
p_match <- ggplot(match_overall, aes(arm, pct, fill = match_category)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = ifelse(pct > 0.04, sprintf("%.0f%%", pct * 100), "")),
            position = position_stack(vjust = 0.5), size = LBL, fontface = "bold") +
  scale_fill_manual(values = match_cols, name = NULL) +
  scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Match rate", title = "Match rate") +
  theme_minimal(base_size = BASE) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

tier_overall <- paired %>% count(arm, tier_class) %>%
  group_by(arm) %>% mutate(pct = n / sum(n), n_arm = sum(n)) %>% ungroup()
p_tier <- ggplot(tier_overall, aes(arm, pct, fill = tier_class)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = ifelse(pct > 0.04, sprintf("%.0f%%", pct * 100), "")),
            position = position_stack(vjust = 0.5), size = LBL, fontface = "bold") +
  geom_text(data = distinct(tier_overall, arm, n_arm),
            aes(arm, 1.02, label = sprintf("n=%s", comma(n_arm))),
            inherit.aes = FALSE, vjust = 0, size = LBL, fontface = "bold") +
  scale_fill_manual(values = tier_class_cols, name = NULL, guide = TIER_GUIDE) +
  scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Proportion of PDs", title = "Gold / Silver / Bronze") +
  theme_minimal(base_size = BASE) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

ggsave(file.path(PLOT_DIR, "MATCH_noSUPP_vs_withSUPP.png"), p_match, width = 9, height = 8, dpi = 300)
ggsave(file.path(PLOT_DIR, "TIER_noSUPP_vs_withSUPP.png"),  p_tier,  width = 9, height = 8, dpi = 300)

metric_levels <- c("Levenshtein", "BioMedBERT", "Composite")
metric_long <- paired %>%
  transmute(arm, Levenshtein, BioMedBERT, Composite = composite_score) %>%
  pivot_longer(-arm, names_to = "metric", values_to = "score") %>%
  mutate(metric = factor(metric, levels = metric_levels))
gate_df <- tibble(metric = factor(c("Levenshtein", "BioMedBERT"), levels = metric_levels),
                  gate = c(lev_good_thr, bb_exc_thr))
med_lab <- metric_long %>% group_by(arm, metric) %>%
  summarise(med = median(score, na.rm = TRUE), .groups = "drop")
p_metrics <- ggplot(metric_long, aes(arm, score, fill = arm)) +
  geom_violin(alpha = 0.25, colour = NA) +
  geom_boxplot(width = 0.35, alpha = 0.85, outlier.alpha = 0.08) +
  geom_hline(data = gate_df, aes(yintercept = gate), linetype = "dashed", colour = "grey30") +
  geom_text(data = med_lab, aes(arm, 1.06, label = sprintf("%.2f", med)),
            inherit.aes = FALSE, size = LBL, fontface = "bold") +
  facet_wrap(~ metric, nrow = 1) +
  scale_fill_manual(values = arm_cols, guide = "none") +
  coord_cartesian(ylim = c(0, 1.12)) +
  labs(x = NULL, y = "Similarity score",
       title = "Levenshtein, BioMedBERT and composite",
       subtitle = "Dashed lines = decision-tree gates; on-plot numbers = median") +
  theme_minimal(base_size = BASE) +
  theme(strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))
ggsave(file.path(PLOT_DIR, "METRICS_noSUPP_vs_withSUPP.png"), p_metrics, width = 15, height = 8, dpi = 300)

# per-pair delta distributions
delta_long <- wide %>%
  transmute(Levenshtein = d_Levenshtein, BioMedBERT = d_BioMedBERT, Composite = d_composite) %>%
  pivot_longer(everything(), names_to = "metric", values_to = "delta") %>%
  filter(!is.na(delta)) %>% mutate(metric = factor(metric, levels = metric_levels))
delta_lab <- delta_summary %>%
  mutate(metric = factor(metric, levels = metric_levels),
         label = sprintf("better in %s of %s (%.0f%%)\nmedian %+.3f",
                         comma(n_better), comma(n), pct_better, median_delta))
p_delta <- ggplot(delta_long, aes(delta)) +
  geom_histogram(bins = 60, fill = arm_cols[["withSUPP"]], alpha = 0.85) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey20", linewidth = 1) +
  geom_text(data = delta_lab, aes(x = -Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = -0.05, vjust = 1.2, size = LBL, fontface = "bold") +
  facet_wrap(~ metric, nrow = 1, scales = "free_y") +
  labs(x = "withSUPP minus noSUPP (per pair)", y = "Gene-paper pairs",
       title = "Per-pair change with supplementary information",
       subtitle = "Right of the dashed line = supplementary improved the score") +
  theme_minimal(base_size = BASE) +
  theme(strip.text = element_text(face = "bold"), plot.title = element_text(face = "bold"))
ggsave(file.path(PLOT_DIR, "DELTA_distributions.png"), p_delta, width = 16, height = 7.5, dpi = 300)

# tier transition heatmap
trans_df <- as.data.frame(tier_tab) %>%
  mutate(noSUPP = factor(noSUPP, levels = class_levels),
         withSUPP = factor(withSUPP, levels = class_levels),
         pct = 100 * Freq / sum(Freq))
p_trans <- ggplot(trans_df, aes(withSUPP, noSUPP, fill = pct)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%s\n%.1f%%", comma(Freq), pct)), size = LBL, fontface = "bold") +
  scale_fill_gradient(low = "white", high = "#1B7837", guide = "none") +
  labs(x = "withSUPP class", y = "noSUPP class",
       title = "Tier transitions with supplementary information",
       subtitle = "Above the diagonal = improved, below = degraded") +
  theme_minimal(base_size = BASE) +
  theme(plot.title = element_text(face = "bold"), panel.grid = element_blank(),
        axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(file.path(PLOT_DIR, "TIER_transition_heatmap.png"), p_trans, width = 12, height = 9, dpi = 300)

# --------------------------------------------------------------------------- #
#  3. BY GENUS / BY SPECIES                                                    #
# --------------------------------------------------------------------------- #
summarise_arm <- function(df, ...) df %>% group_by(arm, ...) %>% summarise(
  n = n(),
  exact_pct = 100 * mean(match_category == "Exact match"),
  near_pct  = 100 * mean(near_match),
  median_levenshtein = median(Levenshtein, na.rm = TRUE),
  median_biomedbert  = median(BioMedBERT,  na.rm = TRUE),
  median_composite   = median(composite_score, na.rm = TRUE),
  pct_gold   = 100 * mean(tier_class == "Gold (excellent)"),
  pct_silver = 100 * mean(tier_class == "Silver (good)"),
  pct_bronze = 100 * mean(tier_class == "Bronze (acceptable or worse)"),
  pct_good_or_better = 100 * mean(tier_class != "Bronze (acceptable or worse)"),
  .groups = "drop")

write_csv(summarise_arm(paired), "./overall_summary.csv")
write_csv(summarise_arm(paired_sp, genus_group) %>% arrange(genus_group, arm), "./by_genus_summary.csv")
write_csv(summarise_arm(paired_sp, genus_group, species_plot) %>% arrange(genus_group, species_plot, arm),
          "./by_species_summary.csv")

group_figs <- function(df, gcol, tag) {
  ord <- df %>% count(.data[[gcol]]) %>% arrange(n) %>% pull(gcol)
  d <- df %>% mutate(g = factor(.data[[gcol]], levels = ord))
  h <- 5 + 0.55 * nlevels(d$g)

  tl <- d %>% count(arm, g, tier_class) %>% group_by(arm, g) %>%
    mutate(pct = n / sum(n), n_g = sum(n)) %>% ungroup()
  p_t <- ggplot(tl, aes(pct, g, fill = tier_class)) +
    geom_col(width = 0.75) +
    geom_text(aes(label = ifelse(pct > 0.08, sprintf("%.0f%%", pct * 100), "")),
              position = position_stack(vjust = 0.5), size = LBL, fontface = "bold") +
    geom_text(data = distinct(tl, arm, g, n_g), aes(1.02, g, label = sprintf("n=%s", comma(n_g))),
              inherit.aes = FALSE, hjust = 0, size = LBL) +
    facet_wrap(~ arm) +
    scale_fill_manual(values = tier_class_cols, name = NULL, guide = TIER_GUIDE) +
    scale_x_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.28))) +
    labs(x = "Proportion of PDs", y = NULL, title = sprintf("Gold / Silver / Bronze by %s", tag)) +
    theme_minimal(base_size = BASE) +
    theme(legend.position = "bottom", strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"), axis.text.y = element_text(face = "italic"))
  ggsave(file.path(PLOT_DIR, sprintf("TIER_by_%s.png", tag)), p_t, width = 17, height = h, dpi = 300)

  ml <- d %>% count(arm, g, match_category) %>% group_by(arm, g) %>%
    mutate(pct = n / sum(n)) %>% ungroup()
  p_m <- ggplot(ml, aes(pct, g, fill = match_category)) +
    geom_col(width = 0.75) +
    facet_wrap(~ arm) +
    scale_fill_manual(values = match_cols, name = NULL) +
    scale_x_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.05))) +
    labs(x = "Match rate", y = NULL, title = sprintf("Match rate by %s", tag)) +
    theme_minimal(base_size = BASE) +
    theme(legend.position = "bottom", strip.text = element_text(face = "bold"),
          plot.title = element_text(face = "bold"), axis.text.y = element_text(face = "italic"))
  ggsave(file.path(PLOT_DIR, sprintf("MATCH_by_%s.png", tag)), p_m, width = 17, height = h, dpi = 300)

  p_l <- ggplot(d, aes(Levenshtein, g, fill = arm)) +
    geom_boxplot(alpha = 0.85, outlier.alpha = 0.08, position = position_dodge(width = 0.75)) +
    geom_vline(xintercept = lev_good_thr, linetype = "dashed", colour = "grey30") +
    scale_fill_manual(values = arm_cols, name = NULL) +
    labs(x = "Levenshtein similarity", y = NULL,
         title = sprintf("Levenshtein by %s", tag),
         subtitle = "Dashed line = good-or-better gate") +
    theme_minimal(base_size = BASE) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"),
          axis.text.y = element_text(face = "italic"))
  ggsave(file.path(PLOT_DIR, sprintf("LEVENSHTEIN_by_%s.png", tag)), p_l, width = 13, height = h, dpi = 300)
}
group_figs(paired_sp, "genus_group",  "genus")
group_figs(paired_sp, "species_plot", "species")

# --------------------------------------------------------------------------- #
#  4. APD RESCUE (ORACLE BEST-OF-CANDIDATES) PER ARM                           #
#     Oracle = best tier over {RPD} + {all APDs}. It uses the curator PD to     #
#     pick the winner, so it is an UPPER BOUND on selection, not deployable.    #
# --------------------------------------------------------------------------- #
read_apd <- function(path, arm) read_csv(path, show_col_types = FALSE) %>%
  transmute(pmid = as.character(pmid), gene_ID = as.character(gene_ID), arm = arm, APD_rank, APD,
            APD_Levenshtein = SemSim_APD_levenshtein,
            APD_BioMedBERT  = SemSim_APD_embed1_cosine) %>%
  mutate(apd_tier = classify_tree(APD_BioMedBERT, APD_Levenshtein),
         apd_rank_tier = as.integer(apd_tier),
         apd_composite = rowMeans(cbind(APD_BioMedBERT, APD_Levenshtein), na.rm = TRUE))

apd_all <- bind_rows(read_apd(NOSUPP_APD, "noSUPP"), read_apd(WITHSUPP_APD, "withSUPP")) %>%
  semi_join(paired_keys, by = c("pmid", "gene_ID")) %>%
  mutate(arm = factor(arm, levels = ARM_LEVELS))
cat(sprintf("\nAPD candidates in the paired cohort: %s (noSUPP %s, withSUPP %s)\n",
            comma(nrow(apd_all)), comma(sum(apd_all$arm == "noSUPP")),
            comma(sum(apd_all$arm == "withSUPP"))))

best_apd <- apd_all %>% filter(!is.na(apd_rank_tier)) %>%
  group_by(pmid, gene_ID, arm) %>%
  arrange(desc(apd_rank_tier), desc(apd_composite), .by_group = TRUE) %>%
  slice(1) %>% ungroup() %>%
  select(pmid, gene_ID, arm, best_APD = APD, best_apd_rank_tier = apd_rank_tier,
         best_APD_Levenshtein = APD_Levenshtein, best_APD_BioMedBERT = APD_BioMedBERT)

oracle <- paired %>%
  select(pmid, gene_ID, arm, genus_group, species_plot, RPD, Official_Description,
         Levenshtein, BioMedBERT, tier_class, tier_rank) %>%
  left_join(best_apd, by = c("pmid", "gene_ID", "arm")) %>%
  mutate(oracle_rank     = pmax(tier_rank, best_apd_rank_tier, na.rm = TRUE),
         oracle_class    = factor(class_levels[oracle_rank], levels = class_levels),
         rescued_by_APD  = oracle_rank > tier_rank)
stopifnot(all(oracle$oracle_rank >= oracle$tier_rank))

oracle_comp <- oracle %>%
  select(arm, deployed = tier_class, oracle = oracle_class) %>%
  pivot_longer(c(deployed, oracle), names_to = "view", values_to = "class") %>%
  mutate(view = factor(recode(view, deployed = "Deployed (RPD)", oracle = "Oracle (best of RPD + APDs)"),
                       levels = c("Deployed (RPD)", "Oracle (best of RPD + APDs)"))) %>%
  count(arm, view, class) %>% group_by(arm, view) %>%
  mutate(pct = n / sum(n), n_grp = sum(n)) %>% ungroup()

cat("\n---- APD rescue rate per arm (share of non-Gold lifted by an APD) ----\n")
rescue_rate <- oracle %>% group_by(arm) %>%
  summarise(n = n(),
            n_non_gold = sum(tier_class != "Gold (excellent)"),
            n_rescued  = sum(rescued_by_APD),
            pct_of_non_gold_rescued = 100 * n_rescued / n_non_gold,
            pct_gold_deployed = 100 * mean(tier_class == "Gold (excellent)"),
            pct_gold_oracle   = 100 * mean(oracle_class == "Gold (excellent)"),
            pct_good_or_better_deployed = 100 * mean(tier_class != "Bronze (acceptable or worse)"),
            pct_good_or_better_oracle   = 100 * mean(oracle_class != "Bronze (acceptable or worse)"),
            .groups = "drop")
print(as.data.frame(rescue_rate))

oracle_wide <- oracle %>% select(pmid, gene_ID, arm, oracle_rank, oracle_class) %>%
  pivot_wider(names_from = arm, values_from = c(oracle_rank, oracle_class), names_sep = "_")
orc_tab <- table(noSUPP = oracle_wide$oracle_class_noSUPP, withSUPP = oracle_wide$oracle_class_withSUPP)
cat("\n---- ORACLE tier transitions (rows noSUPP, cols withSUPP) ----\n"); print(orc_tab)
o_up <- sum(oracle_wide$oracle_rank_withSUPP > oracle_wide$oracle_rank_noSUPP, na.rm = TRUE)
o_dn <- sum(oracle_wide$oracle_rank_withSUPP < oracle_wide$oracle_rank_noSUPP, na.rm = TRUE)
o_p  <- tryCatch(binom.test(o_up, o_up + o_dn, 0.5)$p.value, error = function(e) NA_real_)
cat(sprintf("\nUnder the oracle, withSUPP beats noSUPP in %d pairs, loses in %d (sign test p = %.3g)\n",
            o_up, o_dn, o_p))

write_csv(bind_rows(
  rescue_rate %>% mutate(block = "rescue_rate"),
  as_tibble(as.data.frame(orc_tab)) %>%
    transmute(block = "oracle_transition", arm = paste(noSUPP, "->", withSUPP), n = Freq),
  tibble(block = "oracle_sign_test", arm = "withSUPP better / worse",
         n_rescued = o_up, n_non_gold = o_dn, pct_of_non_gold_rescued = o_p)
), "./apd_rescue_comparison.csv")

p_rescue <- ggplot(oracle_comp, aes(view, pct, fill = class)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = ifelse(pct > 0.04, sprintf("%.0f%%", pct * 100), "")),
            position = position_stack(vjust = 0.5), size = LBL, fontface = "bold") +
  geom_text(data = distinct(oracle_comp, arm, view, n_grp),
            aes(view, 1.02, label = sprintf("n=%s", comma(n_grp))),
            inherit.aes = FALSE, vjust = 0, size = LBL, fontface = "bold") +
  facet_wrap(~ arm) +
  scale_fill_manual(values = tier_class_cols, name = NULL, guide = TIER_GUIDE) +
  scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.10))) +
  labs(x = NULL, y = "Proportion of PDs",
       title = "APD best-of-candidates rescue, per arm",
       subtitle = "Oracle uses the curator PD to pick the best candidate, so it is an upper bound on selection") +
  theme_minimal(base_size = BASE) +
  theme(legend.position = "bottom", strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold"), axis.text.x = element_text(angle = 15, hjust = 1))
ggsave(file.path(PLOT_DIR, "APD_RESCUE_noSUPP_vs_withSUPP.png"), p_rescue, width = 15, height = 9, dpi = 300)

# per-pair record for spot-checking the improved pairs
wide %>%
  mutate(tier_change = case_when(d_tier > 0 ~ "improved", d_tier < 0 ~ "degraded", TRUE ~ "unchanged")) %>%
  arrange(desc(d_tier), desc(d_Levenshtein)) %>%
  select(pmid, gene_ID, genus_group, species_plot, Official_Description,
         RPD_noSUPP, RPD_withSUPP, tier_class_noSUPP, tier_class_withSUPP, tier_change,
         Levenshtein_noSUPP, Levenshtein_withSUPP, d_Levenshtein,
         BioMedBERT_noSUPP, BioMedBERT_withSUPP, d_BioMedBERT) %>%
  write_csv("./paired_pair_level_comparison.csv")

cat("\nDone. Tables in ./ and figures in", PLOT_DIR, "\n")
