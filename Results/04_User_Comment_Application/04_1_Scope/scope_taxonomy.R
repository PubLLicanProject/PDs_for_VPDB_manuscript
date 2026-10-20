# =============================================================================
# SCOPE: the annotation opportunity in VEuPathDB user comments
# -----------------------------------------------------------------------------
# Assigns every gene-PMID pair derived from a PMID-bearing user comment to one of
# four mutually exclusive, exhaustive tiers (see scope_config.R).
#
# WHY THIS REPLACES THE ARCHIVED VERSION
#   * the archived tiering multiplied two orthogonal axes into 8 labels and
#     exported only 14,752 of 32,606 real pairs; 54.8% fell into an unexported
#     bucket labelled "Other: Well-Curated";
#   * a gene with NO product description was labelled "Well-Curated", because the
#     tier came from the PD table and absent genes were coalesced to "Other". The
#     NOVEL category could not be expressed at all;
#   * "uninformative" came from an undocumented pre-baked flag.
# Here every pair gets exactly one tier and the total must reconcile.
#
# Run build_scope_inputs.R first.
# =============================================================================
source("./scope_config.R")

PLOT_DIR <- "./plots/"; dir.create(PLOT_DIR, recursive = TRUE, showWarnings = FALSE)

pairs   <- read_tsv("./comment_gene_pmid_pairs.tsv", col_types = cols(.default = "c")) %>%
  mutate(n_comments = as.integer(n_comments))
gene_pd <- read_tsv("./gene_current_PD.tsv", col_types = cols(.default = "c")) %>%
  mutate(uninformative = as.logical(uninformative))
curated <- read_tsv("./curated_gene_pmid_pairs.tsv", col_types = cols(.default = "c")) %>%
  mutate(already_linked = TRUE)

# --------------------------------------------------------------------------- #
#  ASSIGN THE FOUR TIERS                                                       #
# --------------------------------------------------------------------------- #
scope <- pairs %>%
  left_join(gene_pd %>% select(gene_id, product, evidence_code, uninformative),
            by = "gene_id") %>%
  left_join(curated, by = c("gene_id", "pmid")) %>%
  mutate(
    has_pd         = !is.na(product),
    already_linked = replace_na(already_linked, FALSE),
    needs_description = !has_pd | uninformative,
    # sub-state within tier 1, kept as a column rather than a tier because genes
    # with no PD at all are a rarity
    pd_state = case_when(!has_pd      ~ "no PD record",
                         uninformative ~ "placeholder PD",
                         TRUE          ~ "informative PD"),
    tier = factor(case_when(
      needs_description ~ tier_levels[1],   # no PD at all, or only a placeholder
      !already_linked   ~ tier_levels[2],   # informative PD, paper not cited by the PD record
      TRUE              ~ tier_levels[3]),  # informative PD, paper already linked
      levels = tier_levels),
    actionable = tier %in% tier_levels[1:2])

# every pair gets exactly one tier - this is the defect being fixed
stopifnot(all(!is.na(scope$tier)), nrow(scope) == nrow(pairs))
cat(sprintf("\nAll %s gene-PMID pairs classified, no drops.\n", comma(nrow(scope))))

write_tsv(scope, "./scope_tiers.tsv")

# --------------------------------------------------------------------------- #
#  SUMMARIES                                                                   #
# --------------------------------------------------------------------------- #
tier_summary <- scope %>%
  group_by(tier) %>%
  summarise(n_pairs = n(), n_genes = n_distinct(gene_id), n_pmids = n_distinct(pmid),
            n_organisms = n_distinct(na.omit(organism)), n_databases = n_distinct(database),
            .groups = "drop") %>%
  mutate(pct_pairs = round(100 * n_pairs / sum(n_pairs), 1))
cat("\n================ SCOPE: the annotation opportunity ================\n")
print(as.data.frame(tier_summary))
cat(sprintf("\nActionable (tiers 1-3): %s of %s pairs (%.1f%%)\n",
            comma(sum(scope$actionable)), comma(nrow(scope)), 100 * mean(scope$actionable)))
write_csv(tier_summary, "./scope_summary.csv")

write_csv(scope %>% count(database, tier, name = "n_pairs"),           "./scope_by_database.csv")
write_csv(scope %>% filter(!is.na(genus))   %>% count(genus, tier,   name = "n_pairs"), "./scope_by_genus.csv")
write_csv(scope %>% filter(!is.na(species)) %>% count(species, tier, name = "n_pairs"), "./scope_by_species.csv")

# sub-state within the target tier: how many genes have nothing at all versus a placeholder
cat("\n---- tier 1 composition (why 'no PD' is not its own tier) ----\n")
print(scope %>% filter(tier == tier_levels[1]) %>% count(pd_state))

# --------------------------------------------------------------------------- #
#  BATCH EXPORT - the pairs worth processing                                   #
#  Tier 1 only. Tiers 2 and 3 already carry an informative curated description, #
#  so re-processing them is not worth the compute.                             #
# --------------------------------------------------------------------------- #
batch <- scope %>%
  filter(tier == tier_levels[1]) %>%
  transmute(gene_id, pmid, database, organism, genus, species,
            pd_state, existing_product = product, existing_evidence = evidence_code,
            comment_id, comment_headline = headline, n_comments) %>%
  arrange(database, organism, gene_id, pmid)
write_tsv(batch, "./batch_needs_description.tsv")
cat(sprintf("\nBATCH EXPORT: %s gene-paper pairs needing a description -> batch_needs_description.tsv\n",
            comma(nrow(batch))))
cat(sprintf("  %s genes, %s papers, %s organisms, %d databases\n",
            comma(n_distinct(batch$gene_id)), comma(n_distinct(batch$pmid)),
            n_distinct(na.omit(batch$organism)), n_distinct(batch$database)))
cat("  Feed this to the withSUPP pipeline. Tiers 2 and 3 are deliberately excluded:\n")
cat("  those genes already carry an informative curated description.\n")

cat("\n---- corpus ----\n")
cat(sprintf("  comments with a PMID : %s\n", comma(sum(scope$n_comments, na.rm = TRUE))))
cat(sprintf("  gene-paper pairs     : %s\n", comma(nrow(scope))))
cat(sprintf("  distinct genes       : %s\n", comma(n_distinct(scope$gene_id))))
cat(sprintf("  distinct papers      : %s\n", comma(n_distinct(scope$pmid))))
cat(sprintf("  databases            : %s\n", n_distinct(scope$database)))
cat(sprintf("  organisms            : %s\n", n_distinct(na.omit(scope$organism))))
cat(sprintf("  genes with no PD record at all : %s\n", comma(sum(!scope$has_pd))))

# --------------------------------------------------------------------------- #
#  SUPPLEMENTARY FIGURE S1 - the corpus and the opportunity in it              #
# --------------------------------------------------------------------------- #
db_order <- scope %>% count(database) %>% arrange(n) %>% pull(database)
gen_order <- scope %>% filter(!is.na(genus)) %>% count(genus) %>% slice_max(n, n = 15) %>%
  arrange(n) %>% pull(genus)
sp_order <- scope %>% filter(!is.na(species)) %>% count(species) %>% slice_max(n, n = 15) %>%
  arrange(n) %>% pull(species)

pA <- stacked_tier(scope %>% mutate(database = factor(database, levels = db_order)),
                   "database", "A  By VEuPathDB component",
                   "Every gene-paper pair from a user comment citing a PMID")
pB <- stacked_tier(scope %>% filter(genus %in% gen_order) %>%
                     mutate(genus = factor(genus, levels = gen_order)),
                   "genus", "B  By genus (top 15)")
pC <- stacked_tier(scope %>% filter(species %in% sp_order) %>%
                     mutate(species = factor(species, levels = sp_order)),
                   "species", "C  By species (top 15)")

S1 <- (pA / pB / pC) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Annotation opportunity in VEuPathDB user comments",
    subtitle = sprintf("%s gene-paper pairs from %s comments across %d components; %s distinct papers.",
                       comma(nrow(scope)), comma(sum(scope$n_comments, na.rm = TRUE)),
                       n_distinct(scope$database), comma(n_distinct(scope$pmid))),
    theme = theme(plot.title = element_text(face = "bold", size = BASE + 2))) &
  theme(legend.position = "bottom")
ggsave(file.path(PLOT_DIR, "SFig1_user_comment_scope.png"), S1, width = 15, height = 22, dpi = 300)

cat("\nDone. scope_tiers.tsv + summaries written; SFig1 in", PLOT_DIR, "\n")
