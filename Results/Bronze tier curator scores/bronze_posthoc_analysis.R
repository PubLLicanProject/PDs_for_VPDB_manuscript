# =============================================================================
# POST HOC: WHAT IS ACTUALLY IN THE BRONZE TIER
# -----------------------------------------------------------------------------
# The deployed decision tree assigns Bronze to anything below the Levenshtein
# gate. That tier was never validated against a curator, and it is a quarter of
# the corpus. An expert curator has now graded 100 descriptions drawn from inside
# it, so this script asks the only question that matters: is Bronze a quality
# class, or an artefact of the metric?
#
# Input : bronze_rescores.csv, corpus_tier_counts.csv   (prepare_bronze_data.py)
# Output: plots/ and the numbers behind each panel as CSV
#
# The sample is stratified within Bronze, so every population estimate here is
# design-weighted. Unweighted counts are shown alongside because the difference
# is itself a finding.
#
# Run from this directory:  source("bronze_posthoc_analysis.R")
# =============================================================================
library(tidyverse)
library(scales)
library(patchwork)

BASE <- 22   # house style: base_size >= 20
LBL  <- 6    # house style: on-plot labels >= 6
OUT  <- "plots"; dir.create(OUT, showWarnings = FALSE)

theme_b <- function() theme_minimal(base_size = BASE) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom", legend.title = element_blank(),
        plot.title.position = "plot",
        plot.title = element_text(face = "bold"))

GRADES  <- c("Excellent", "Good", "Acceptable", "Unacceptable", "Poor")
COL_GR  <- c(Excellent = "#E1A100", Good = "#7F8C8D", Acceptable = "#B07D3A",
             Unacceptable = "#8C4A4A", Poor = "#3B3B3B")

d <- read_csv("bronze_rescores.csv", show_col_types = FALSE) %>%
  mutate(curator_grade = factor(curator_grade, levels = GRADES),
         predicted_stratum = factor(predicted_stratum, levels = c("Poor", "Acceptable")),
         good_or_better = curator_grade %in% c("Excellent", "Good"))

corpus <- read_csv("corpus_tier_counts.csv", show_col_types = FALSE)
n_bronze <- corpus %>% filter(tier_class == "Bronze (acceptable or worse)") %>% pull(n)
W <- sum(d$design_weight)

cat(sprintf("\n%d graded descriptions, all inside the Bronze tier (%s in the corpus).\n",
            nrow(d), comma(n_bronze)))
cat(sprintf("Design weights sum to %s, which should match the Bronze total.\n\n", comma(round(W))))

# --------------------------------------------------------------------------- #
#  A. WHAT THE CURATOR FOUND                                                   #
# --------------------------------------------------------------------------- #
a_df <- d %>%
  group_by(curator_grade, .drop = FALSE) %>%
  summarise(n = n(), w = sum(design_weight), .groups = "drop") %>%
  filter(n > 0) %>%
  mutate(pct_unw = 100 * n / sum(n), pct_w = 100 * w / sum(w))

pA <- ggplot(a_df, aes(fct_rev(curator_grade), pct_w, fill = curator_grade)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%  (n=%d)", pct_w, n)),
            hjust = -0.08, size = LBL, fontface = "bold") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = COL_GR, guide = "none") +
  scale_y_continuous(labels = label_percent(scale = 1), expand = expansion(mult = c(0, 0.35))) +
  # No letter in the title: this panel is Figure 3A in the v4 layout and the letter
  # is added by build_paper_figures.R, which would otherwise give it two.
  labs(title = "Curator grades within the Bronze tier",
       subtitle = sprintf("%d descriptions graded, weighted to the %s in the tier",
                          nrow(d), comma(n_bronze)),
       x = NULL, y = NULL) +
  theme_b()

gob_unw <- 100 * mean(d$good_or_better)
gob_w   <- 100 * sum(d$design_weight[d$good_or_better]) / W
cat(sprintf("Good or better inside Bronze: %.1f%% unweighted, %.1f%% weighted.\n",
            gob_unw, gob_w))
write_csv(a_df, file.path(OUT, "A_curator_grades_in_bronze.csv"))

# --------------------------------------------------------------------------- #
#  B. DID THE WITHIN-BRONZE SPLIT SEPARATE ANYTHING?                           #
#     The batch was stratified on the bottom Levenshtein quartile, on the        #
#     hypothesis that it would enrich for genuinely poor descriptions.           #
# --------------------------------------------------------------------------- #
b_df <- d %>%
  count(predicted_stratum, curator_grade, .drop = FALSE) %>%
  filter(n > 0) %>%
  group_by(predicted_stratum) %>% mutate(pct = 100 * n / sum(n), tot = sum(n)) %>% ungroup()

pB <- ggplot(b_df, aes(fct_rev(predicted_stratum), pct, fill = curator_grade)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = ifelse(pct > 4, n, "")),
            position = position_stack(vjust = 0.5), size = LBL, fontface = "bold") +
  geom_text(data = distinct(b_df, predicted_stratum, tot),
            aes(fct_rev(predicted_stratum), 101, label = sprintf("n=%d", tot)),
            inherit.aes = FALSE, hjust = 0, size = LBL - 1) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = COL_GR) +
  scale_y_continuous(labels = label_percent(scale = 1), expand = expansion(mult = c(0, 0.18))) +
  labs(title = "B  The within-Bronze split did not enrich for poor descriptions",
       subtitle = "sampling strata: bottom Levenshtein quartile versus the rest of Bronze",
       x = NULL, y = NULL) +
  theme_b()
write_csv(b_df, file.path(OUT, "B_stratum_by_grade.csv"))

# --------------------------------------------------------------------------- #
#  C. DO THE METRICS SEPARATE THE GRADES INSIDE BRONZE?                        #
#     If they do, a lower gate would recover these descriptions. If they do      #
#     not, no threshold on these metrics can, and that is the finding.          #
# --------------------------------------------------------------------------- #
c_df <- d %>%
  select(curator_grade, Levenshtein, BioMedBERT) %>%
  pivot_longer(-curator_grade, names_to = "metric", values_to = "value")

pC <- ggplot(c_df, aes(curator_grade, value, fill = curator_grade)) +
  geom_boxplot(width = 0.55, alpha = 0.85, outlier.alpha = 0.35) +
  geom_jitter(width = 0.12, alpha = 0.4, size = 1.6) +
  facet_wrap(~metric, scales = "free_y") +
  scale_fill_manual(values = COL_GR, guide = "none") +
  labs(title = "C  Neither metric separates curator grades inside Bronze",
       subtitle = "every description here already scored below the deployed Levenshtein gate",
       x = NULL, y = "Metric value") +
  theme_b() + theme(axis.text.x = element_text(angle = 20, hjust = 1))

metric_sep <- d %>%
  group_by(curator_grade) %>%
  summarise(n = n(),
            lev_median = median(Levenshtein), lev_min = min(Levenshtein), lev_max = max(Levenshtein),
            bb_median = median(BioMedBERT), bb_min = min(BioMedBERT), bb_max = max(BioMedBERT),
            .groups = "drop")
cat("\nMetric distributions by curator grade inside Bronze:\n")
print(as.data.frame(metric_sep))
write_csv(metric_sep, file.path(OUT, "C_metric_separation.csv"))

# Can BioMedBERT alone pick out the Poor descriptions? Report the best achievable
# separation rather than asserting one either way.
if (requireNamespace("pROC", quietly = TRUE)) {
  roc_poor <- pROC::roc(d$curator_grade == "Poor", -d$BioMedBERT,
                        direction = "<", quiet = TRUE)
  cat(sprintf("\nBioMedBERT identifying Poor inside Bronze: AUC = %.3f (n Poor = %d)\n",
              as.numeric(pROC::auc(roc_poor)), sum(d$curator_grade == "Poor")))
} else {
  cat("\nInstall pROC for the Poor-detection AUC.\n")
}

# --------------------------------------------------------------------------- #
#  D. WHAT THIS DOES TO THE CORPUS HEADLINE                                    #
#     Gold and Silver are carried at face value; only Bronze is re-expressed     #
#     using the curator grades, which is the one tier we now have evidence for.  #
# --------------------------------------------------------------------------- #
gold   <- corpus %>% filter(tier_class == "Gold (excellent)")   %>% pull(n)
silver <- corpus %>% filter(tier_class == "Silver (good)")      %>% pull(n)
failed <- corpus %>% filter(tier_class == "Failed (unusable)")  %>% pull(n)
total  <- gold + silver + n_bronze + failed

p_hat <- sum(d$design_weight[d$good_or_better]) / W
se    <- sqrt(p_hat * (1 - p_hat) / nrow(d))          # conservative: uses n, not W
lo    <- max(0, p_hat - 1.96 * se); hi <- min(1, p_hat + 1.96 * se)

headline <- tibble(
  Estimate = c("As reported (Gold + Silver)",
               "Adding the good-or-better share of Bronze",
               "Lower bound of that estimate",
               "Upper bound of that estimate"),
  Descriptions = c(gold + silver,
                   round(gold + silver + p_hat * n_bronze),
                   round(gold + silver + lo * n_bronze),
                   round(gold + silver + hi * n_bronze))) %>%
  mutate(`% of corpus` = round(100 * Descriptions / total, 1))

cat("\nEffect on the corpus headline:\n"); print(as.data.frame(headline))
write_csv(headline, file.path(OUT, "D_corpus_headline.csv"))

pD <- ggplot(headline %>% slice(1:2),
             aes(fct_rev(factor(Estimate, levels = Estimate)), `% of corpus`)) +
  geom_col(width = 0.6, fill = c("#0072B2", "#009E73")) +
  geom_errorbar(data = headline %>% slice(2) %>%
                  mutate(lo = 100 * (gold + silver + lo * n_bronze) / total,
                         hi = 100 * (gold + silver + hi * n_bronze) / total),
                aes(ymin = lo, ymax = hi), width = 0.15, linewidth = 0.9) +
  geom_text(aes(label = sprintf("%.1f%%", `% of corpus`)),
            hjust = -0.15, size = LBL, fontface = "bold") +
  coord_flip(clip = "off") +
  scale_y_continuous(labels = label_percent(scale = 1), limits = c(0, 118),
                     expand = expansion(mult = c(0, 0))) +
  labs(title = "D  Descriptions a curator would accept as good or better",
       subtitle = sprintf("of %s scored against curated ground truth", comma(total)),
       x = NULL, y = NULL) +
  theme_b()

# --------------------------------------------------------------------------- #
#  SAVE                                                                        #
# --------------------------------------------------------------------------- #
for (nm in c("A", "B", "C", "D")) {
  p <- get(paste0("p", nm))
  ggsave(file.path(OUT, sprintf("bronze_panel_%s.png", nm)), p,
         width = 12, height = 7, dpi = 300, bg = "white")
}
combined <- (pA | pB) / (pC | pD) +
  plot_annotation(
    title = "The Bronze tier re-examined against expert curator judgement",
    subtitle = sprintf("%d descriptions from inside Bronze, graded blind to the metric scores; estimates weighted to the %s descriptions in the tier",
                       nrow(d), comma(n_bronze)),
    theme = theme(plot.title = element_text(size = BASE * 1.2, face = "bold"),
                  plot.subtitle = element_text(size = BASE * 0.62)))
ggsave(file.path(OUT, "bronze_posthoc.png"), combined,
       width = 24, height = 15, dpi = 300, bg = "white")

cat(sprintf("\nDone. Panels and numbers in %s/\n", OUT))
