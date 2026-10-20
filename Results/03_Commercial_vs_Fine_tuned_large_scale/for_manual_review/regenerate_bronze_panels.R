# =============================================================================
# REGENERATE THE BRONZE-DIVERGENCE PANELS ON THE CURRENT TIER ASSIGNMENTS
# -----------------------------------------------------------------------------
# WHY THIS EXISTS
#   assemble_manual_review.R built the review set from
#   PD_rows_all_models_full_scored_for_plots.csv, which predates supplementary
#   material processing. The 2,475 descriptions were therefore selected as low
#   scorers under the noSUPP scoring, and 308 of them are no longer Bronze under
#   the deployed scoring: 214 are now Gold, 57 Silver and 37 Failed.
#
#   BOTH PANELS NOW USE THE WHOLE 2,475-ROW REVIEW SET.
#   Filtering to the 2,167 still in Bronze was the earlier behaviour. It was
#   dropped because the review set is what was actually read to characterise
#   Bronze, and supplementary processing moves descriptions between tiers without
#   changing what that reading found. Reporting the filtered subset also carried a
#   79.5%-coverage caveat for no gain, since the 560 descriptions it could never
#   reach were not reviewed either way.
#
#   The still-Bronze count is still computed and printed, because the drift
#   between the review set and the deployed tiers is worth seeing, but no panel
#   is built from it.
#
# Inputs  low_scorers_review_annotated.csv
#         ../LARGE_SCALE_WITH_SUPP/analysis_set_RPD.csv
# Outputs bronze_panels/ - the two panels plus the numbers behind them
#
# Run from this directory:  source("regenerate_bronze_panels.R")
# =============================================================================
library(tidyverse)
library(scales)
library(patchwork)

BASE <- 22   # house style: base_size >= 20
LBL  <- 6    # house style: on-plot labels >= 6
OUT  <- "bronze_panels"; dir.create(OUT, showWarnings = FALSE)

REVIEW  <- "low_scorers_review_annotated.csv"
CURRENT <- "../LARGE_SCALE_WITH_SUPP/analysis_set_RPD.csv"
BRONZE  <- "Bronze (acceptable or worse)"

theme_b <- function() theme_minimal(base_size = BASE) +
  theme(panel.grid.minor = element_blank(),
        plot.title.position = "plot",
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = BASE * 0.6),
        legend.position = "bottom")

# --------------------------------------------------------------------------- #
#  LOAD AND FILTER TO WHAT IS STILL BRONZE                                     #
# --------------------------------------------------------------------------- #
review <- read_csv(REVIEW, col_types = cols(.default = "c")) %>%
  mutate(gene_ID = str_trim(gene_ID), pmid = str_trim(pmid))

current <- read_csv(CURRENT, col_types = cols(.default = "c")) %>%
  transmute(gene_ID = str_trim(gene_ID), pmid = str_trim(pmid),
            tier_now = tier_class) %>%
  distinct(gene_ID, pmid, .keep_all = TRUE)

joined <- review %>%
  left_join(current, by = c("gene_ID", "pmid")) %>%
  mutate(tier_now = replace_na(tier_now, "not in current set"))

cat(sprintf("\nReviewed descriptions: %s\n", comma(nrow(joined))))
cat("Current tier of those descriptions:\n")
print(joined %>% count(tier_now, sort = TRUE))

bronze <- joined %>% filter(tier_now == BRONZE)
n_bronze_total <- sum(current$tier_now == BRONZE)

cat(sprintf("\nStill Bronze and reviewed : %s\n", comma(nrow(bronze))))
cat(sprintf("Bronze in the corpus      : %s\n", comma(n_bronze_total)))
cat(sprintf("Coverage of Bronze        : %.1f%%\n\n",
            100 * nrow(bronze) / n_bronze_total))

write_csv(joined %>% count(tier_now, name = "descriptions"),
          file.path(OUT, "reviewed_by_current_tier.csv"))

# --------------------------------------------------------------------------- #
#  SPECIFICITY OF THE GENERATED AGAINST THE CURATED DESCRIPTION  (main 3C)     #
#  Both axes use the SAME ordering, most specific first, and are labelled in    #
#  full. The published panel abbreviated the x axis and reversed its order      #
#  relative to the data, which inverted the meaning of every cell.             #
# --------------------------------------------------------------------------- #
H_LEVELS <- c("specific_function", "structure_or_domain", "generic_function",
              "unknown_function_or_domain", "author_suggested")
H_LABEL  <- c(specific_function          = "Specific function",
              structure_or_domain        = "Structure or domain",
              generic_function           = "Generic function",
              unknown_function_or_domain = "Unknown function",
              author_suggested           = "Author suggested")

hx <- joined %>%
  filter(LLM_hierarchy %in% H_LEVELS, GroundTruth_hierarchy %in% H_LEVELS) %>%
  count(LLM_hierarchy, GroundTruth_hierarchy, name = "n") %>%
  mutate(llm_rank = match(LLM_hierarchy, H_LEVELS),
         gt_rank  = match(GroundTruth_hierarchy, H_LEVELS),
         LLM_hierarchy = factor(unname(H_LABEL[LLM_hierarchy]),
                                levels = unname(H_LABEL[H_LEVELS])),
         GroundTruth_hierarchy = factor(unname(H_LABEL[GroundTruth_hierarchy]),
                                        levels = unname(H_LABEL[H_LEVELS])))

n_cells  <- sum(hx$n)
same     <- sum(hx$n[hx$llm_rank == hx$gt_rank])
llm_more <- sum(hx$n[hx$llm_rank <  hx$gt_rank])
gt_more  <- sum(hx$n[hx$llm_rank >  hx$gt_rank])

cat(sprintf("Specificity, n = %s: same level %s (%.1f%%), generated more specific %s, curated more specific %s, ratio %.1f to 1\n",
            comma(n_cells), comma(same), 100 * same / n_cells,
            comma(llm_more), comma(gt_more), llm_more / max(gt_more, 1)))

pB <- ggplot(hx, aes(GroundTruth_hierarchy, fct_rev(LLM_hierarchy), fill = n)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = comma(n), colour = n > max(hx$n) * 0.5),
            size = LBL, fontface = "bold", show.legend = FALSE) +
  scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "grey15")) +
  # Explicit breaks and a wide bar: the default picked labels that collided into an
  # unreadable "500,000" once the panel was scaled to column width. Every cell is
  # also labelled with its count, so the bar only needs to convey direction.
  scale_fill_gradient(low = "#EEF3FA", high = "#0072B2", labels = comma,
                      breaks = c(0, 750, 1500), name = "descriptions",
                      guide = guide_colourbar(barwidth = unit(40, "mm"),
                                              barheight = unit(4, "mm"),
                                              title.position = "top")) +
  labs(title = "Specificity of the generated against the curated description",
       subtitle = sprintf("%s reviewed descriptions read against their curated counterpart",
                          comma(n_cells)),
       x = "Curated description", y = "Generated description") +
  theme_b() +
  theme(panel.grid.major = element_blank(),
        axis.text.x = element_text(angle = 20, hjust = 1))

write_csv(hx %>% select(-llm_rank, -gt_rank),
          file.path(OUT, "specificity_cross_classification.csv"))

# --------------------------------------------------------------------------- #
#  FAILURE TYPE, AND WHETHER THE REVIEWER JUDGED AGREEMENT ANYWAY  (main 3D)    #
# --------------------------------------------------------------------------- #
AG     <- c("Yes", "Review", "No")
COL_AG <- c(Yes = "#0072B2", Review = "#E69F00", No = "#D55E00")

# This panel is built on the WHOLE review set, not the still-Bronze subset.
# The review set is what was read to characterise Bronze, and supplementary
# processing moves descriptions between tiers without changing what that reading
# found. The specificity panel above is built on the same 2,475.
#
# nomenclature_divergence and shared_symbol_reframed are reported as ONE class.
# Both mean the description names the right protein by the wrong name, and they
# differ only in whether the symbol is shared with another gene, which usually
# cannot be told without reading the paper. Manual verification swapped the two
# in six rows one way and seven the other, inside the strata carrying 91% of the
# design weight. Only the combined class is verified (91.0% weighted); the split
# between its two halves is not.
NAMING <- c("nomenclature_divergence", "shared_symbol_reframed")

fc <- joined %>%
  filter(LLM_and_groundTruth_agreement %in% AG) %>%
  mutate(agreement = factor(LLM_and_groundTruth_agreement, levels = rev(AG)),
         failure_type = if_else(failure_type %in% NAMING,
                                "naming divergence", failure_type),
         failure_type = str_replace_all(failure_type, "_", " ")) %>%
  count(failure_type, agreement, name = "n") %>%
  group_by(failure_type) %>% mutate(tot = sum(n)) %>% ungroup()

pC <- ggplot(fc, aes(fct_reorder(failure_type, tot), n, fill = agreement)) +
  geom_col(width = 0.72) +
  geom_text(data = distinct(fc, failure_type, tot),
            aes(fct_reorder(failure_type, tot), tot, label = comma(tot)),
            inherit.aes = FALSE, hjust = -0.15, size = LBL - 1) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = COL_AG, name = NULL,
                    guide = guide_legend(reverse = TRUE)) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.14))) +
  labs(title = "Why the description scored below the gate, and whether it agreed anyway",
       subtitle = "agreement is the reviewer's judgement that both describe the same gene accurately; the two naming classes are combined",
       x = NULL, y = "Descriptions") +
  theme_b() +
  theme(panel.grid.major.y = element_blank())

cat("\nFailure type by agreement:\n")
print(as.data.frame(fc %>% select(failure_type, agreement, n) %>% arrange(failure_type)))
write_csv(fc, file.path(OUT, "failure_type_by_agreement.csv"))

cat(sprintf("\nJudged to agree: %.1f%% of the %s reviewed descriptions\n",
            100 * sum(fc$n[fc$agreement == "Yes"]) / sum(fc$n), comma(sum(fc$n))))
cat(sprintf("Panel populations: specificity %s, failure type %s, both the whole review set\n",
            comma(n_cells), comma(sum(fc$n))))

# --------------------------------------------------------------------------- #
#  SAVE                                                                        #
# --------------------------------------------------------------------------- #
ggsave(file.path(OUT, "panel_specificity.png"), pB,
       width = 13, height = 9, dpi = 300, bg = "white")
ggsave(file.path(OUT, "panel_failure_type.png"), pC,
       width = 13, height = 8, dpi = 300, bg = "white")
ggsave(file.path(OUT, "bronze_panels.png"), pB / pC,
       width = 14, height = 17, dpi = 300, bg = "white")

cat(sprintf("\nDone. Panels and numbers in %s/\n", OUT))
cat(sprintf("Both panels describe all %s reviewed descriptions; no coverage caveat.\n",
            comma(nrow(joined))))
cat(sprintf("For reference only: %s of them (%.1f%%) are still Bronze under the\n",
            comma(nrow(bronze)), 100 * nrow(bronze) / nrow(joined)))
cat(sprintf("deployed scoring, covering %.1f%% of the %s now in Bronze. No panel uses this.\n",
            100 * nrow(bronze) / n_bronze_total, comma(n_bronze_total)))
