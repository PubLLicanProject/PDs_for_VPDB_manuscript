# =============================================================================
# RESULTS: what the pipeline delivered on user-comment gene-paper pairs
# -----------------------------------------------------------------------------
# Joins the pilot outputs to the four-tier scope taxonomy and produces the main
# paper figure plus one supplementary.
#
# The batch mixes withSUPP and noSUPP pairs, so `provenance` is carried throughout
# and every per-arm figure must be read as a mixture, not as a controlled comparison.
#
# IMPORTANT for the pipeline-development section: the number of pairs withSUPP
# UNLOCKS is NOT (future processed - current processed). This run used ONE PAPER
# PER COMMENT, so comments citing several papers were only partly covered; that
# absence has nothing to do with supplementary information. Ask Jordan how he
# wants the unlock count defined before computing it.
#
# THE LLM JUDGE IS DELIBERATELY NOT USED. It is saturated and effectively
# single-judge (see report.md). Presence of a row here means the pipeline
# produced a summary and a product description for that gene-paper pair.
# =============================================================================
source("../04_1_Scope/scope_config.R")

SCOPE_FILE <- "../04_1_Scope/scope_tiers.tsv"
PILOT_FILE <- "./PD_rows_user_comments.csv"   # long: one row per PD candidate (RPD / APD / raw_PD)
PLOT_DIR   <- "./plots/"; dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

# --------------------------------------------------------------------------- #
#  1. LOAD                                                                     #
# --------------------------------------------------------------------------- #
scope <- read_tsv(SCOPE_FILE, col_types = cols(.default = "c")) %>%
  mutate(tier = factor(tier, levels = tier_levels),
         actionable = as.logical(actionable))

pilot_raw <- read_csv(PILOT_FILE, col_types = cols(.default = "c"))

# The batch file is LONG: one row per PD candidate, typed by PD_type
# (RPD = recommended, APD = alternative, raw_PD = pre-verification candidate).
# The recommended PD is the deployed one and defines the pair.
#
# Provenance is inferred from the generating model: the earlier main-text-only run
# used Sonnet 4, the later supplementary-enabled batch used Sonnet 4.5. If a future
# batch mixes models within an arm this inference breaks and the flag should be
# carried through from the pipeline instead.
pilot <- pilot_raw %>%
  filter(PD_type == "RPD") %>%
  transmute(gene_id = str_trim(gene_ID), pmid = str_trim(pmid), model,
            pipeline_product_description = description,
            pd_evidence_code = evidence_code, code_reason,
            verification_status, audit_status, schema_followed,
            provenance = if_else(str_detect(model, "sonnet-4\\.5|sonnet-4-5"),
                                 "withSUPP", "noSUPP")) %>%
  filter(!is.na(pipeline_product_description), str_squish(pipeline_product_description) != "") %>%
  distinct(gene_id, pmid, .keep_all = TRUE)

# alternatives per pair, for the selection-headroom framing
apd_counts <- pilot_raw %>% filter(PD_type == "APD") %>%
  count(gene_ID, pmid, name = "n_alternatives") %>%
  transmute(gene_id = str_trim(gene_ID), pmid = str_trim(pmid), n_alternatives)
pilot <- pilot %>% left_join(apd_counts, by = c("gene_id", "pmid")) %>%
  mutate(n_alternatives = replace_na(n_alternatives, 0L))

cat(sprintf("Gene-paper pairs with a recommended PD: %s (%s genes, %s papers)\n",
            comma(nrow(pilot)), comma(n_distinct(pilot$gene_id)), comma(n_distinct(pilot$pmid))))
cat("Provenance:\n"); print(count(pilot, provenance))
cat(sprintf("Pairs carrying at least one alternative PD: %s (%.1f%%)\n",
            comma(sum(pilot$n_alternatives > 0)), 100 * mean(pilot$n_alternatives > 0)))
cat(sprintf("Schema conformant: %s of %s\n",
            comma(sum(pilot$schema_followed %in% c("True", "TRUE"))), comma(nrow(pilot))))

# --------------------------------------------------------------------------- #
#  2. JOIN TO THE TAXONOMY                                                     #
#     The taxonomy is exhaustive, so this must lose ZERO pilot rows. In the      #
#     archived version 1,396 of 2,308 pairs (60%) failed to match, because the   #
#     old tier export covered only 45% of real pairs. That is the regression     #
#     test for this rewrite.                                                    #
# --------------------------------------------------------------------------- #
# The batch file carries no comment text or organism, so database, organism and the
# comment itself all come from the scope table.
joined <- pilot %>%
  left_join(scope %>% select(gene_id, pmid, tier, actionable, database, organism,
                             genus, species, comment_headline = headline,
                             existing_product = product, existing_evidence = evidence_code),
            by = c("gene_id", "pmid"))

n_unmatched <- sum(is.na(joined$tier))
cat(sprintf("Processed pairs not found in the scope taxonomy: %d\n", n_unmatched))
if (n_unmatched > 0) {
  warning(n_unmatched, " processed pairs are outside the comment-derived scope. ",
          "The taxonomy is meant to be exhaustive - inspect unmatched_pilot_pairs.tsv before trusting the figure.")
  joined %>% filter(is.na(tier)) %>%
    select(gene_id, pmid, provenance, pipeline_product_description) %>%
    write_tsv("./unmatched_pilot_pairs.tsv")
} else {
  cat("  -> exhaustive join confirmed; the archived 60% miss is resolved.\n")
}

processed <- joined %>% filter(!is.na(tier))
write_tsv(processed, "./processed_with_tiers.tsv")

# --------------------------------------------------------------------------- #
#  3. WHAT WAS DELIVERED                                                       #
# --------------------------------------------------------------------------- #
delivered <- processed %>%
  group_by(tier) %>%
  summarise(n_pairs = n(), n_genes = n_distinct(gene_id), n_papers = n_distinct(pmid),
            n_databases = n_distinct(database), n_genera = n_distinct(na.omit(genus)),
            .groups = "drop")

coverage <- scope %>% count(tier, name = "n_scope") %>%
  left_join(processed %>% count(tier, name = "n_processed"), by = "tier") %>%
  mutate(n_processed = replace_na(n_processed, 0L),
         coverage_pct = round(100 * n_processed / n_scope, 2))

cat("\n================ DELIVERED ================\n"); print(as.data.frame(delivered))
cat("\n---- coverage of the opportunity ----\n"); print(as.data.frame(coverage))
write_csv(delivered, "./delivered_by_tier.csv")
write_csv(coverage,  "./coverage_by_tier.csv")
write_csv(processed %>% count(database, tier, name = "n_pairs"), "./processed_by_database.csv")
write_csv(processed %>% filter(!is.na(genus))   %>% count(genus, tier,   name = "n_pairs"), "./processed_by_genus.csv")
write_csv(processed %>% filter(!is.na(species)) %>% count(species, tier, name = "n_pairs"), "./processed_by_species.csv")

# curator-actionable exports
processed %>% filter(tier == tier_levels[1]) %>%
  select(gene_id, pmid, provenance, database, organism, existing_product,
         comment_headline, pipeline_product_description, pd_evidence_code, code_reason) %>%
  write_tsv("./tier1_needs_description_for_review.tsv")
processed %>% filter(tier == tier_levels[2]) %>%
  select(gene_id, pmid, provenance, database, organism, existing_product,
         comment_headline, pipeline_product_description, pd_evidence_code, code_reason) %>%
  write_tsv("./tier2_alternative_PD_for_review.tsv")

# --------------------------------------------------------------------------- #
#  OUTSTANDING BATCH - tier 1 pairs not yet processed                          #
#  This is the practical input for the withSUPP run: everything worth doing     #
#  that has not already been done.                                             #
# --------------------------------------------------------------------------- #
batch <- read_tsv("../04_1_Scope/batch_needs_description.tsv", col_types = cols(.default = "c"))
outstanding <- batch %>% anti_join(processed %>% select(gene_id, pmid), by = c("gene_id", "pmid"))
write_tsv(outstanding, "./batch_needs_description_outstanding.tsv")
cat(sprintf("\nOutstanding batch (tier 1, not yet processed): %s of %s pairs -> batch_needs_description_outstanding.tsv\n",
            comma(nrow(outstanding)), comma(nrow(batch))))

# --------------------------------------------------------------------------- #
#  4. MAIN FIGURE                                                              #
# --------------------------------------------------------------------------- #
# A: opportunity versus delivered, per tier
opp <- coverage %>%
  select(tier, Opportunity = n_scope, Delivered = n_processed) %>%
  pivot_longer(-tier, names_to = "what", values_to = "n") %>%
  mutate(what = factor(what, levels = c("Opportunity", "Delivered")))
pA <- ggplot(opp, aes(fct_rev(tier), n, fill = what)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = comma(n)), position = position_dodge(width = 0.75),
            hjust = -0.12, size = LBL - 1, fontface = "bold") +
  scale_fill_manual(values = contrast_cols, name = NULL) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.28))) +
  coord_flip() +
  labs(x = NULL, y = "Gene-paper pairs",
       title = "A  The opportunity and what the pilot delivered") +
  theme_minimal(base_size = BASE) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

# B: what the delivered PDs contribute
contrib_labels <- c("Supplies a missing or placeholder description",
                    "Offers an alternative to the displayed description",
                    "Confirms existing annotation")
contrib <- delivered %>%
  mutate(label = factor(recode(as.character(tier), !!!setNames(contrib_labels, tier_levels)),
                        levels = rev(contrib_labels)))
pB <- ggplot(contrib, aes(label, n_pairs, fill = tier)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%s pairs\n%s genes", comma(n_pairs), comma(n_genes))),
            hjust = -0.08, size = LBL - 1, fontface = "bold", lineheight = 0.9) +
  scale_fill_manual(values = tier_cols, guide = "none", drop = FALSE) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.34))) +
  coord_flip() +
  labs(x = NULL, y = "Gene-paper pairs delivered",
       title = "B  What each generated description contributes") +
  theme_minimal(base_size = BASE) +
  theme(plot.title = element_text(face = "bold"))

# C: delivered by database
db_ord <- processed %>% count(database) %>% arrange(n) %>% pull(database)
pC <- stacked_tier(processed %>% mutate(database = factor(database, levels = db_ord)),
                   "database", "C  Delivered by VEuPathDB component")

# D: delivered by genus
gen_ord <- processed %>% filter(!is.na(genus)) %>% count(genus) %>%
  slice_max(n, n = 12) %>% arrange(n) %>% pull(genus)
pD <- stacked_tier(processed %>% filter(genus %in% gen_ord) %>%
                     mutate(genus = factor(genus, levels = gen_ord)),
                   "genus", "D  Delivered by genus (top 12)")

main <- (pA | pB) / (pC | pD) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Automated product descriptions from VEuPathDB user comments",
    subtitle = sprintf("%s gene-paper pairs with a generated description, of %s in scope",
                       comma(nrow(processed)), comma(nrow(scope))),
    theme = theme(plot.title = element_text(face = "bold", size = BASE + 3))) &
  theme(legend.position = "bottom")
ggsave(file.path(PLOT_DIR, "Fig_user_comment_application.png"), main, width = 24, height = 17, dpi = 300)

# --------------------------------------------------------------------------- #
#  5. SUPPLEMENTARY S2 - objective information gain, judge-free                 #
#     A user comment is a terse pointer; the pipeline turns it into a structured #
#     summary that is reusable for other curation tasks (GO terms, phenotypes).  #
# --------------------------------------------------------------------------- #
# The batch file carries product descriptions only, not the generated summaries or
# the comment text, so this panel is assembled from two other sources:
#   comment text          <- the fetched comment table in 04_1_Scope
#   generated summary     <- comment_eval_flat.tsv, which covers the earlier subset
# It is therefore computed on the pairs where a stored summary exists, and the panel
# is skipped rather than faked if that file is absent.
wc <- function(x) str_count(replace_na(x, ""), "\\S+")
COMMENTS_FETCHED <- "../04_1_Scope/all_user_comments_with_pmid_fetched.tsv"
SUMMARY_SOURCE   <- "./comment_eval_flat.tsv"
have_gain <- file.exists(COMMENTS_FETCHED) && file.exists(SUMMARY_SOURCE)

if (!have_gain) {
  message("Skipping S2 panel A: need ", COMMENTS_FETCHED, " and ", SUMMARY_SOURCE, ".")
  pS2a <- NULL
} else {
  comment_text <- read_tsv(COMMENTS_FETCHED, col_types = cols(.default = "c"), quote = "") %>%
    transmute(gene_id = str_trim(`Gene ID`), content = Content) %>%
    filter(!is.na(content)) %>% distinct(gene_id, .keep_all = TRUE)
  summaries <- read_tsv(SUMMARY_SOURCE, col_types = cols(.default = "c"), quote = "") %>%
    transmute(gene_id = str_trim(gene_id), pmid = str_trim(pmid),
              summary = pipeline_extended_summary) %>%
    filter(!is.na(summary)) %>% distinct(gene_id, pmid, .keep_all = TRUE)

  gain_src <- processed %>%
    inner_join(summaries, by = c("gene_id", "pmid")) %>%
    left_join(comment_text, by = "gene_id")
  cat(sprintf("\nS2 panel A computed on %s of %s processed pairs with a stored summary.\n",
              comma(nrow(gain_src)), comma(nrow(processed))))

  gain <- gain_src %>%
    transmute(`User comment` = wc(content), `Generated summary` = wc(summary)) %>%
    pivot_longer(everything(), names_to = "text", values_to = "words") %>%
    filter(words > 0) %>%
    mutate(text = factor(text, levels = c("User comment", "Generated summary")))
  med <- gain %>% group_by(text) %>% summarise(m = median(words), .groups = "drop")

  pS2a <- ggplot(gain, aes(text, words, fill = text)) +
    geom_violin(alpha = 0.3, colour = NA) +
    geom_boxplot(width = 0.3, alpha = 0.85, outlier.alpha = 0.1) +
    geom_text(data = med, aes(text, m, label = sprintf("median %s words", comma(m))),
              inherit.aes = FALSE, vjust = -1.2, size = LBL, fontface = "bold") +
    scale_fill_manual(values = setNames(beforeafter_cols, c("User comment", "Generated summary")),
                      guide = "none") +
    scale_y_log10(labels = comma) +
    labs(x = NULL, y = "Words (log scale)",
         title = "A  From a terse pointer to a structured summary") +
    theme_minimal(base_size = BASE) + theme(plot.title = element_text(face = "bold"))
}

ev <- processed %>%
  filter(!is.na(pd_evidence_code), pd_evidence_code != "", pd_evidence_code != "N/A") %>%
  count(pd_evidence_code) %>% slice_max(n, n = 10) %>% arrange(n) %>%
  mutate(pd_evidence_code = factor(pd_evidence_code, levels = pd_evidence_code))
pS2b <- ggplot(ev, aes(pd_evidence_code, n)) +
  geom_col(fill = "#0072B2", width = 0.7) +
  geom_text(aes(label = comma(n)), hjust = -0.15, size = LBL - 1, fontface = "bold") +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.2))) +
  coord_flip() +
  labs(x = NULL, y = "Generated descriptions",
       title = "B  Evidence code assigned to the generated description",
       subtitle = "IDA and IMP indicate the description rests on experimental results in the cited paper") +
  theme_minimal(base_size = BASE) + theme(plot.title = element_text(face = "bold"))

S2 <- if (is.null(pS2a)) pS2b else (pS2a | pS2b)
S2 <- S2 +
  plot_annotation(
    title = "Information gain from a user comment",
    theme = theme(plot.title = element_text(face = "bold", size = BASE + 2)))
ggsave(file.path(PLOT_DIR, "SFig2_information_gain.png"), S2,
       width = if (is.null(pS2a)) 11 else 20, height = 9, dpi = 300)

cat("\nDone. Tables in ./ and figures in", PLOT_DIR, "\n")
