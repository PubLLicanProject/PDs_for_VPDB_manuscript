# =============================================================================
# DESCRIPTIONS GENERATED FROM VEuPathDB USER COMMENTS - paper figure
# -----------------------------------------------------------------------------
# Inputs
#   ../PD_rows_user_comments.csv     every generated description
#   ../pipeline_status_by_pair.tsv   per-pair outcome, incl. guardrail blocks
#                                    (built by ../extract_pipeline_status.py)
#   ../../04_1_Scope/scope_tiers.tsv the annotation-opportunity tier per pair
#   judge_results_all.tsv            structured assessment, Tier 1 batch only
# Output
#   plots_v2/                        four panels, combined figure, tables
#
# TWO POPULATIONS, AND THEY MUST NOT BE CONFLATED IN THE CAPTION
#   Panels A and B  every candidate gene-paper pair the pipeline acted on
#                   (5,755: 5,320 described + 435 blocked by the guardrail).
#                   Output type is a rule over the description text, so no
#                   assessment is needed and the whole population is covered.
#   Panels C and D  the assessed subset only (1,628 descriptions). That batch was
#                   drawn entirely from Tier 1, so its tier split is a single bar.
#                   That is a property of how the batch was built, not a finding.
#
# Every number describes whole populations. The assessment was run on distinct
# input combinations and applied to the rows each represents, which is a
# token-saving device rather than a result, so the word "weighted" appears in no
# label. Unit counts are printed to the console for the Methods section, since the
# effective sample size for C and D is the unit count, not the row count.
#
# Run from this directory:  source("judge_dashboard_v2.R")
# =============================================================================
library(tidyverse)
library(scales)
library(patchwork)

BASE <- 22   # house style: base_size >= 20
LBL  <- 6    # house style: on-plot labels >= 6
OUT  <- "plots_v2"
dir.create(OUT, showWarnings = FALSE)

theme_j <- function() theme_minimal(base_size = BASE) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.position = "bottom",
        legend.title = element_blank(),
        plot.title.position = "plot",
        plot.title = element_text(face = "bold"))

# Okabe-Ito, consistent with the rest of Section 04
COL_TYPE <- c("substantive description"       = "#0072B2",
              "compartment-only string"       = "#56B4E9",
              "placeholder string"            = "#BBBBBB",
              "blocked by pipeline guardrail" = "#3B3B3B")
TYPE_LEVELS <- names(COL_TYPE)

# Tier labels are long; wrap them for the axis.
tier_short <- function(x) str_replace(x, "^(\\d) ", "Tier \\1\n")

# --------------------------------------------------------------------------- #
#  1. THE FULL POPULATION: every pair the pipeline acted on                    #
# --------------------------------------------------------------------------- #
# A deterministic rule over the description string. No model judgement is involved,
# which is the point: the categories must not rest on an LLM grading its own output.
# First match wins, so the order of the branches is part of the rule. Branches 2 and 3
# are anchored at both ends, so "hypothetical protein kinase" is substantive; branch 1
# is unanchored because a refusal can be phrased around the signature.
#
# THE COMPARTMENT BRANCH REQUIRES THE COMPARTMENT WORD TO BE FOLLOWED DIRECTLY BY
# "protein", optionally via "membrane". An earlier version allowed any run of word
# characters in between ([\\w\\- ]*), which swept in 16 descriptions that name real
# content and are not compartment-only: "mitochondrial AP2 domain-containing protein",
# "mitochondrial large subunit ribosomal protein", "mitochondrial carrier protein",
# "nuclear pore protein", "nuclear periphery granule protein" and similar. Those are
# substantive and are now classified as such.
classify <- function(pd) case_when(
  str_detect(pd, regex("no relevant gene info|cannot be recommended|not applicable|no supported pd", TRUE)) ~ "blocked by pipeline guardrail",
  str_detect(pd, regex("^\\s*(hypothetical protein|conserved protein|protein)\\s*(,\\s*(conserved|putative|unknown function))?\\s*$", TRUE)) ~ "placeholder string",
  str_detect(pd, regex("^\\s*(mitochondrial|nuclear|nuclear-encoded mitochondrial|cytoplasmic|membrane|exported|secreted)([ -](inner |outer )?membrane)?\\s+protein\\s*(,\\s*(conserved|putative))?\\s*$", TRUE)) ~ "compartment-only string",
  TRUE ~ "substantive description")

scope <- read_tsv("../../04_1_Scope/scope_tiers.tsv", col_types = cols(.default = "c")) %>%
  select(gene_id, pmid, tier) %>% distinct(gene_id, pmid, .keep_all = TRUE)

status <- read_tsv("../pipeline_status_by_pair.tsv", col_types = cols(.default = "c"))

described <- read_csv("../PD_rows_user_comments.csv", col_types = cols(.default = "c")) %>%
  filter(PD_type == "RPD", !is.na(description), str_squish(description) != "") %>%
  transmute(gene_id = str_trim(gene_ID), pmid = str_trim(pmid), description) %>%
  distinct(gene_id, pmid, .keep_all = TRUE)

# Technical failures are excluded: they are not decisions the pipeline made about
# the evidence, and reporting them beside the guardrail would misrepresent both.
population_all <- status %>%
  filter(outcome %in% c("recommended_pd", "guardrail_blocked")) %>%
  left_join(described, by = c("gene_id", "pmid")) %>%
  left_join(scope,     by = c("gene_id", "pmid")) %>%
  mutate(category = if_else(outcome == "guardrail_blocked",
                            "blocked by pipeline guardrail", classify(description)),
         category = factor(category, levels = rev(TYPE_LEVELS)))

# A handful of processed pairs do not join to the scope table. They are NOT out of
# scope: the gene is present, but the scope table stored the citation as a PMC
# identifier, a DOI or a stray fragment rather than a PubMed identifier, whereas the
# pipeline resolved the real one. They are dropped so the figure carries no category
# that needs explaining. See build_scope_inputs.R for the parsing defect itself,
# which also inflates the scope denominator by roughly 1.7%.
unjoined <- population_all %>% filter(is.na(tier))
if (nrow(unjoined) > 0) {
  write_tsv(unjoined %>% select(gene_id, pmid, outcome),
            file.path(OUT, "pairs_not_joining_scope.tsv"))
  cat(sprintf("Dropped %s processed pairs that do not join the scope table (citation key mismatch)\n",
              comma(nrow(unjoined))))
  cat(sprintf("  -> %s/pairs_not_joining_scope.tsv\n", OUT))
}
population <- population_all %>% filter(!is.na(tier))

NPOP <- nrow(population)
cat(sprintf("\nPopulation for panels A and B: %s candidate pairs.\n", comma(NPOP)))
print(status %>% count(outcome))
cat("  technical failures excluded from the figure; the guardrail is a decision, they are not.\n\n")

# --- A. what the pipeline generated ------------------------------------------
a_df <- population %>% count(category, name = "n") %>% mutate(pct = 100 * n / sum(n))

pA <- ggplot(a_df, aes(category, n, fill = category)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%s  (%.1f%%)", comma(n), pct)),
            hjust = -0.1, size = LBL, fontface = "bold") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = COL_TYPE, guide = "none") +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.32))) +
  labs(title = "A  What the pipeline generated",
       subtitle = sprintf("%s gene-paper pairs from VEuPathDB user comments", comma(NPOP)),
       x = NULL, y = "Gene-paper pairs") +
  theme_j()

cat("---- A. output category ----\n"); print(as.data.frame(a_df))

# --- B. how those categories fall across the annotation tiers ----------------
b_df <- population %>%
  count(tier, category, name = "n") %>%
  group_by(tier) %>% mutate(pct = 100 * n / sum(n), tot = sum(n)) %>% ungroup() %>%
  mutate(tier_lab = fct_rev(factor(tier_short(tier))))

pB <- ggplot(b_df, aes(tier_lab, pct, fill = category)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = ifelse(pct > 5, comma(n), "")),
            position = position_stack(vjust = 0.5), size = LBL - 1, fontface = "bold") +
  geom_text(data = distinct(b_df, tier_lab, tot),
            aes(tier_lab, 101, label = sprintf("n=%s", comma(tot))),
            inherit.aes = FALSE, hjust = 0, size = LBL - 1) +
  coord_flip(clip = "off") +
  # Two legend rows: the four labels do not fit on one line at this base size, and
  # "blocked by pipeline guardrail" was being clipped at the panel edge. The axis
  # expansion only has to clear the n= annotation at 101, so 0.12 is enough; 0.20
  # pushed the axis out to 120%.
  scale_fill_manual(values = COL_TYPE,
                    guide = guide_legend(reverse = TRUE, nrow = 2, byrow = TRUE)) +
  scale_y_continuous(labels = label_percent(scale = 1), breaks = seq(0, 100, 25),
                     expand = expansion(mult = c(0, 0.12))) +
  labs(title = "B  Output category by annotation opportunity",
       subtitle = "papers attached to already-described genes carry more to describe",
       x = NULL, y = NULL) +
  theme_j()

cat("\n---- B. category by tier ----\n"); print(as.data.frame(b_df %>% select(tier, category, n, pct)))
write_csv(b_df %>% select(tier, category, n, pct), file.path(OUT, "category_by_tier.csv"))

# --------------------------------------------------------------------------- #
#  2. THE ASSESSED SUBSET                                                      #
# --------------------------------------------------------------------------- #
j <- read_tsv("judge_results_all.tsv", show_col_types = FALSE) %>%
  mutate(n = as.integer(weight),
         pmid = as.character(pmid),
         category = factor(classify(generated_PD), levels = rev(TYPE_LEVELS))) %>%
  left_join(scope, by = c("gene_id", "pmid")) %>%
  filter(!is.na(tier))          # same citation-key mismatch as above

N     <- sum(j$n)
UNITS <- nrow(j)
cat(sprintf("\nAssessed subset: %s descriptions from %s distinct units.\n", comma(N), comma(UNITS)))
cat("Tier composition of the assessed subset (it is a Tier 1 batch by construction):\n")
print(j %>% count(tier, wt = n, name = "descriptions"))

# --- missing-evidence correction ---------------------------------------------
# The assessor saw the user comment but NOT the source publication, whereas the
# pipeline read the publication. A comment is often a one-line pointer, so a
# description can be correct and drawn from the paper yet look unsupported.
# Those were graded "worse" for a reason that is an artefact of what the assessor
# could see, so they are corrected here.
#
# Only `unsupported_claim` is promoted. The other non-wrong_entity reasons were
# read individually and are genuine regressions the paper cannot rescue:
# `meta_text` is pipeline text emitted into the product field; `placeholder_output`
# includes output identical to the existing description and one case dropping a
# pseudogene flag; `too_vague` and `other` lose existing domain or family
# annotation. Several of those genes carry a real family annotation rather than a
# bare placeholder. `wrong_entity` is never promoted: naming the wrong paralogue is
# wrong whatever the paper says.
PROMOTE_ISSUES <- c("unsupported_claim")
# "yes" merges them into Improves, as decided. "unverifiable" is the conservative
# alternative and is fully supported: it keeps them as their own category rather
# than asserting an improvement we cannot check. One word changes the figure.
PROMOTE_TO <- "yes"

j <- j %>%
  mutate(promoted = improves_on_existing == "no" &
                    category == "substantive description" &
                    issue %in% PROMOTE_ISSUES,
         improves_on_existing = if_else(promoted, PROMOTE_TO, improves_on_existing))

cat(sprintf("\nMissing-evidence correction: %s units (%s descriptions) moved from 'worse' to '%s'.\n",
            comma(sum(j$promoted)), comma(sum(j$n[j$promoted])), PROMOTE_TO))
j %>% filter(promoted) %>%
  transmute(gene_id, pmid, organism, generated_PD, note, n) %>% arrange(desc(n)) %>%
  write_tsv(file.path(OUT, "promoted_missing_evidence.tsv"))

# --- C. improvement on the existing description, by tier ---------------------
IMP_LAB <- c(yes = "Improves on it", equal = "Equivalent to it",
             unverifiable = "Not checkable from the comment", no = "Worse than it")
COL_IMP <- c("Improves on it"                 = "#009E73",
             "Equivalent to it"               = "#BBBBBB",
             "Not checkable from the comment" = "#E69F00",
             "Worse than it"                  = "#D55E00")

c_df <- j %>%
  filter(improves_on_existing %in% names(IMP_LAB)) %>%
  count(tier, improves_on_existing, wt = n, name = "n") %>%
  mutate(improves_on_existing = factor(recode(improves_on_existing, !!!IMP_LAB),
                                       levels = names(COL_IMP))) %>%
  group_by(tier) %>% mutate(pct = 100 * n / sum(n), tot = sum(n)) %>% ungroup() %>%
  mutate(tier_lab = fct_rev(factor(tier_short(tier))))

pC <- ggplot(c_df, aes(tier_lab, pct, fill = improves_on_existing)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = ifelse(pct > 4, comma(n), "")),
            position = position_stack(vjust = 0.5), size = LBL, fontface = "bold") +
  geom_text(data = distinct(c_df, tier_lab, tot),
            aes(tier_lab, 101, label = sprintf("n=%s", comma(tot))),
            inherit.aes = FALSE, hjust = 0, size = LBL - 1) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = COL_IMP) +
  scale_y_continuous(labels = label_percent(scale = 1), expand = expansion(mult = c(0, 0.20))) +
  labs(title = "C  Improvement on the existing description",
       subtitle = "assessed batch only, drawn entirely from Tier 1",
       x = NULL, y = NULL) +
  theme_j()

cat("\n---- C. improvement by tier ----\n"); print(as.data.frame(c_df %>% select(tier, improves_on_existing, n, pct)))
write_csv(c_df %>% select(tier, improves_on_existing, n, pct), file.path(OUT, "improvement_by_tier.csv"))

worse_issues <- j %>% filter(improves_on_existing == "no") %>%
  count(issue, wt = n, name = "n") %>% arrange(desc(n)) %>% mutate(pct = 100 * n / sum(n))
cat("\n---- what 'worse than it' consists of ----\n"); print(as.data.frame(worse_issues))
write_csv(worse_issues, file.path(OUT, "worse_than_existing_issues.csv"))

# --- D. does it look like a curated description? -----------------------------
# Guardrail blocks and refusals are excluded: there is no description to appraise.
STY_LAB <- c(yes = "Conformant", borderline = "Borderline", no = "Not conformant")
COL_STY <- c("Conformant" = "#009E73", "Borderline" = "#E69F00", "Not conformant" = "#D55E00")

d_df <- j %>%
  filter(style_conformant %in% names(STY_LAB),
         category != "blocked by pipeline guardrail") %>%
  mutate(category = fct_drop(category)) %>%
  count(category, style_conformant, wt = n, name = "n") %>%
  mutate(style_conformant = factor(recode(style_conformant, !!!STY_LAB),
                                   levels = names(COL_STY))) %>%
  group_by(category) %>% mutate(pct = 100 * n / sum(n), tot = sum(n)) %>% ungroup()

pD <- ggplot(d_df, aes(category, pct, fill = style_conformant)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = ifelse(pct > 4, comma(n), "")),
            position = position_stack(vjust = 0.5), size = LBL, fontface = "bold") +
  geom_text(data = distinct(d_df, category, tot),
            aes(category, 101, label = sprintf("n=%s", comma(tot))),
            inherit.aes = FALSE, hjust = 0, size = LBL - 1) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = COL_STY) +
  scale_y_continuous(labels = label_percent(scale = 1), expand = expansion(mult = c(0, 0.20))) +
  labs(title = "D  Does it look like a curated description?",
       subtitle = "form only: length, register, phrase structure",
       x = NULL, y = NULL) +
  theme_j()

cat("\n---- D. style conformance ----\n"); print(as.data.frame(d_df %>% select(category, style_conformant, n, pct)))

# --------------------------------------------------------------------------- #
#  SAVE                                                                        #
# --------------------------------------------------------------------------- #
panels <- list(A = pA, B = pB, C = pC, D = pD)
for (nm in names(panels))
  ggsave(file.path(OUT, sprintf("judge_panel_%s.png", nm)), panels[[nm]],
         width = 12, height = 7, dpi = 300, bg = "white")

combined <- (pA | pB) / (pC | pD) +
  plot_annotation(
    title = "Product descriptions generated from VEuPathDB user comments",
    subtitle = sprintf("A and B: all %s candidate gene-paper pairs. C and D: the %s descriptions assessed against curated exemplars by an LLM, not validated against curator grades.",
                       comma(NPOP), comma(N)),
    theme = theme(plot.title = element_text(size = BASE * 1.2, face = "bold"),
                  plot.subtitle = element_text(size = BASE * 0.62)))
ggsave(file.path(OUT, "judge_figure.png"), combined,
       width = 24, height = 15, dpi = 300, bg = "white")

# Panel B is main-text Figure 4A in the v4 layout, where it is the first panel and
# must be lettered A. Written as a separate file rather than renaming the panel,
# because the combined dashboard above still needs it lettered B. Keep the two in
# step: a change to pB propagates here automatically.
# No letter at all in this copy: build_paper_figures.R adds the panel tag, and a
# letter baked into the title as well gives the panel two.
ggsave(file.path(OUT, "paper_Figure4A_output_by_tier.png"),
       pB + labs(title = sub("^B  ", "", pB$labels$title)),
       width = 12, height = 7, dpi = 300, bg = "white")

# --------------------------------------------------------------------------- #
#  WORKED EXAMPLES - deterministic, for the paper table                        #
# --------------------------------------------------------------------------- #
pop_txt <- read_tsv("judge_population.tsv", show_col_types = FALSE) %>%
  transmute(gene_id, pmid = as.character(pmid), existing_product, comment_headline) %>%
  distinct(gene_id, pmid, .keep_all = TRUE)

N_PER_CLASS <- 4
examples <- j %>%
  filter(improves_on_existing %in% names(IMP_LAB)) %>%
  left_join(pop_txt, by = c("gene_id", "pmid")) %>%
  mutate(verdict_class = recode(improves_on_existing, !!!IMP_LAB)) %>%
  group_by(verdict_class) %>%
  arrange(desc(n), gene_id, .by_group = TRUE) %>% slice_head(n = N_PER_CLASS) %>% ungroup() %>%
  transmute(verdict_class, gene_id, pmid, organism,
            existing_description = existing_product, generated_description = generated_PD,
            comment_headline, informative, issue, judge_note = note,
            n_descriptions_represented = n)
write_tsv(examples, file.path(OUT, "improvement_examples.tsv"))

cat(sprintf("\nWrote %d worked examples -> %s/improvement_examples.tsv\n", nrow(examples), OUT))
cat("Check these by hand before any go into the paper; they are assessor output, not curator output.\n")
cat(sprintf("\nDone. 4 panels + judge_figure.png + tables in %s/\n", OUT))
