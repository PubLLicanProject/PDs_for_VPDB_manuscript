# =============================================================================
# USER-COMMENT APPLICATION - shared config
# -----------------------------------------------------------------------------
# Sourced by build_scope_inputs.R, scope_taxonomy.R and ../04_2_Results/*.R
#
# Nothing here hard-codes a count; every table is regenerated from the inputs, so
# swapping in a new pipeline output and re-running is sufficient.
# =============================================================================
library(tidyverse)
library(scales)
library(patchwork)

BASE <- 22   # base font size (>= 20)
LBL  <- 6    # on-plot label size (>= 6)

# --------------------------------------------------------------------------- #
#  THE FOUR-TIER ANNOTATION-OPPORTUNITY TAXONOMY                               #
#  Mutually exclusive, exhaustive, ordered by annotation value. Applied to every #
#  gene-PMID pair derived from a user comment that cites a PMID.                 #
#                                                                               #
#    1 NEEDS A DESCRIPTION          gene has no PD at all, OR only a placeholder  #
#    2 POTENTIAL FOR ALTERNATIVE PD informative PD, but this paper is not cited   #
#                                   by the PD record                              #
#    3 ALREADY COVERED              informative PD and this paper is already      #
#                                   cited by the PD record                        #
#                                                                                 #
#  TIER 2 IS DELIBERATELY NOT CALLED "NEW EVIDENCE". Linkage is judged only        #
#  against the Reference field of the PRODUCT DESCRIPTION record. A paper absent   #
#  from that field may still have been used to curate the gene in some other way,  #
#  for example a GO term, a phenotype or a publication link, and we have not        #
#  checked those. The claim the tier supports is therefore the weaker and          #
#  defensible one: this paper could support a different product description than    #
#  the one currently displayed.                                                    #
#                                                                               #
#  Tier 1 is a property of the gene; tiers 2 and 3 of the gene-PMID pair.        #
#                                                                               #
#  WHY 1 AND 2 WERE MERGED: genes with no product description at all are         #
#  vanishingly rare (10 of 27,541 commented genes). Essentially every VEuPathDB   #
#  gene carries at least a placeholder, so "no PD" cannot stand as its own tier.  #
#  Both cases mean the same thing operationally - the gene has no usable          #
#  description and the cited paper could supply one. The sub-state is kept in the #
#  `pd_state` column rather than as a separate tier.                              #
# --------------------------------------------------------------------------- #
tier_levels <- c("1 Needs a description",
                 "2 Potential for alternative PD",
                 "3 Already covered")

# Colour-blind-safe Okabe-Ito hues, maximally distinct rather than a sequential
# ramp. Vermillion and blue are far apart under deuteranopia, protanopia and
# tritanopia alike; the tier needing no curator action is deliberately muted.
tier_cols <- c("1 Needs a description"          = "#D55E00",  # vermillion, the target
               "2 Potential for alternative PD" = "#0072B2",  # blue
               "3 Already covered"              = "#BBBBBB")  # grey, no action
TIER_GUIDE <- guide_legend(reverse = TRUE)

# Opportunity versus delivered is a SEPARATE encoding and must not reuse any tier
# hue. Bluish green is absent from the tier palette and reads as "achieved".
contrast_cols <- c(Opportunity = "#D9D9D9", Delivered = "#009E73")
# before / after pairing for the information-gain panels, same logic
beforeafter_cols <- c("#D9D9D9", "#009E73")

# --------------------------------------------------------------------------- #
#  UNINFORMATIVE PRODUCT DESCRIPTIONS                                          #
#  Defined explicitly here rather than inherited as a pre-baked flag, so the     #
#  rule is auditable. Extends the regex used in                                 #
#  ../../03_Commercial_vs_Fine_tuned_large_scale/LARGE_SCALE_WITH_SUPP/         #
#  beta_4tier_config.R with the VEuPathDB idioms that appear in this corpus:     #
#  "Has domain(s) with predicted ...", "conserved <genus> protein",              #
#  "unspecified product", "predicted protein".                                  #
# --------------------------------------------------------------------------- #
UNINFORMATIVE_RE <- paste0(
  "\\bhypothetical\\b|\\buncharacteri[sz]ed\\b|\\bunknown function\\b|",
  "\\bunspecified\\b|\\bpredicted protein\\b|",
  "^has domain\\(s\\) with predicted\\b|",
  "^conserved\\b.*\\bprotein\\b|",
  "^\\s*conserved\\s*$|^\\s*protein\\s*$|^\\s*duf[0-9]+\\s*$"
)
is_uninformative <- function(x) {
  x2 <- str_squish(str_to_lower(replace_na(as.character(x), "")))
  x2 == "" | str_detect(x2, UNINFORMATIVE_RE)
}

# --------------------------------------------------------------------------- #
#  HELPERS                                                                     #
# --------------------------------------------------------------------------- #
# VEuPathDB organism strings are strain-level; genus / species derived by words.
# 407 rows in the results carry the literal string "nan" - treat as missing.
clean_organism <- function(x) {
  x <- as.character(x)
  x[str_squish(str_to_lower(replace_na(x, ""))) %in% c("", "nan", "na")] <- NA_character_
  x
}
get_genus   <- function(org) if_else(is.na(org), NA_character_, word(org, 1))
get_species <- function(org) if_else(is.na(org), NA_character_, word(org, 1, 2))

# stacked-bar helper used by both folders
stacked_tier <- function(df, xvar, title, subtitle = NULL, flip = TRUE) {
  s <- rlang::sym(xvar)
  t <- df %>% count(!!s, tier) %>% group_by(!!s) %>%
    mutate(pct = n / sum(n), n_grp = sum(n)) %>% ungroup()
  p <- ggplot(t, aes(!!s, pct, fill = tier)) +
    geom_col(width = 0.75) +
    geom_text(aes(label = ifelse(pct > 0.06, sprintf("%.0f%%", pct * 100), "")),
              position = position_stack(vjust = 0.5), size = LBL, fontface = "bold") +
    scale_fill_manual(values = tier_cols, name = NULL, guide = TIER_GUIDE, drop = FALSE) +
    scale_y_continuous(labels = percent_format(), expand = expansion(mult = c(0, 0.14))) +
    labs(x = NULL, y = "Share of gene-paper pairs", title = title, subtitle = subtitle) +
    theme_minimal(base_size = BASE) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
  if (flip) p <- p + geom_text(data = distinct(t, !!s, n_grp),
                               aes(!!s, 1.02, label = sprintf("n=%s", comma(n_grp))),
                               inherit.aes = FALSE, hjust = 0, size = LBL - 1) + coord_flip()
  p
}

cat("Scope config loaded.\n")
