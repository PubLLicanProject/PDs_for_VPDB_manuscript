# =============================================================================
# BUILD SCOPE INPUTS - run this ONCE, then scope_taxonomy.R
# -----------------------------------------------------------------------------
# Reduces the 786 MB VEuPathDB product-description dump to a slim per-gene lookup
# covering only the genes that carry a PMID-bearing user comment, so the analysis
# scripts never re-read the big file.
#
# uninformative_PDs.tsv is kept in this folder deliberately: the finished results
# are zipped and archived elsewhere, so the directory must be self-contained.
# It is excluded from git by the repository-wide *.tsv rule.
#
# NOTE ON THE SOURCE FILE: it ships an `Is_Uninformative` column, but the rule
# behind it is not recorded anywhere. We do NOT use it. `uninformative` is
# recomputed from `Product` with the explicit regex in scope_config.R, and the
# two are cross-tabulated below so any disagreement is visible.
# =============================================================================
source("./scope_config.R")
library(data.table)

PD_DUMP      <- "./uninformative_PDs.tsv"
COMMENTS     <- "./all_user_comments_with_pmid.tsv"
CURATED_PDS  <- "../../03_Commercial_vs_Fine_tuned_large_scale/VPDB_PDs_withPMID.csv"   # gene-PMID pairs already used in curation

# --------------------------------------------------------------------------- #
#  1. COMMENT UNIVERSE: one row per gene-PMID pair                             #
#     `PubMed ID(s)` may list several papers, so it is split.                   #
# --------------------------------------------------------------------------- #
comments <- fread(COMMENTS, sep = "\t", colClasses = "character", quote = "")
cat(sprintf("Comment rows: %s | distinct comments: %s\n",
            comma(nrow(comments)), comma(n_distinct(comments$`Comment ID`))))

pairs <- comments %>%
  as_tibble() %>%
  transmute(gene_id = str_trim(`Gene ID`), comment_id = `Comment ID`,
            database = Database, organism = clean_organism(Organism),
            headline = Headline, pmid_raw = `PubMed ID(s)`, made_by = `Made by`, date = Date) %>%
  separate_rows(pmid_raw, sep = "[,;]") %>%
  mutate(pmid = str_trim(pmid_raw)) %>%
  filter(gene_id != "", pmid != "") %>%
  select(-pmid_raw)

pair_universe <- pairs %>%
  group_by(gene_id, pmid) %>%
  summarise(database = first(database), organism = first(na.omit(organism)),
            n_comments = n_distinct(comment_id),
            comment_id = first(comment_id), headline = first(headline),
            .groups = "drop") %>%
  mutate(genus = get_genus(organism), species = get_species(organism))

cat(sprintf("Gene-PMID pairs: %s | genes: %s | PMIDs: %s | organisms: %s | databases: %s\n",
            comma(nrow(pair_universe)), comma(n_distinct(pair_universe$gene_id)),
            comma(n_distinct(pair_universe$pmid)), n_distinct(na.omit(pair_universe$organism)),
            n_distinct(pair_universe$database)))
write_tsv(pair_universe, "./comment_gene_pmid_pairs.tsv")

# --------------------------------------------------------------------------- #
#  2. SLIM PER-GENE PRODUCT DESCRIPTION LOOKUP                                 #
#     A gene may carry several PD records. We keep the most informative one:    #
#     an informative product beats a placeholder, so a gene is only called      #
#     UNINFORMATIVE when it has nothing better. (The archived script used       #
#     any(Is_Uninformative), which flagged genes that also had a good PD.)      #
# --------------------------------------------------------------------------- #
genes_needed <- unique(pair_universe$gene_id)
cat(sprintf("\nReading the PD dump (786 MB) for %s genes ...\n", comma(length(genes_needed))))

# QUOTING MATTERS HERE. One row (TGME49_262450) has a correctly quoted
# `Support for Evidence Code Assignment` field containing embedded TABS:
#     "InterPro:<tab>TGME49_262450.R2405<tab>IPR019142"
# Reading with quote = "" makes that row present 13 fields against 11 columns and
# fread STOPS THERE, silently returning only the first 4.8M of 7.53M rows. That
# truncation put every organism sorted later in the file (T. brucei, T. cruzi,
# Aedes) into the "no product description" tier. Keep the default quoting, and
# assert the row count so a partial read can never pass unnoticed again.
EXPECTED_PD_ROWS <- 7534005L

pd <- fread(PD_DUMP, sep = "\t", colClasses = "character", fill = TRUE,
            select = c("Gene ID", "Product", "Evidence Code",
                       "Support for Evidence Code Assignment", "Assigned By",
                       "Organism", "Is_Uninformative"))
setnames(pd, c("gene_id", "product", "evidence_code", "support", "assigned_by",
               "pd_organism", "src_is_uninformative"))
cat(sprintf("PD dump rows read: %s (expected %s)\n", comma(nrow(pd)), comma(EXPECTED_PD_ROWS)))
if (nrow(pd) < EXPECTED_PD_ROWS)
  stop("PD dump was read only partially (", comma(nrow(pd)), " of ", comma(EXPECTED_PD_ROWS),
       " rows). Do not trust any tier counts. Check quoting / malformed lines before continuing.")

pd[, gene_id := str_trim(gene_id)]          # trim BEFORE matching, not after
pd <- pd[gene_id %chin% genes_needed]
cat(sprintf("PD records for commented genes: %s\n", comma(nrow(pd))))

# A blank Product is UNINFORMATIVE, not absent. Dropping such rows would push the
# gene into the "no product description" tier, which is a different claim.
gene_pd <- pd %>%
  as_tibble() %>%
  mutate(product = str_squish(product),
         uninformative = is_uninformative(product)) %>%
  arrange(gene_id, uninformative) %>%          # informative products first
  group_by(gene_id) %>%
  summarise(product          = first(product),
            evidence_code    = first(evidence_code),
            support          = first(support),
            assigned_by      = first(assigned_by),
            pd_organism      = first(pd_organism),
            n_pd_records     = n(),
            any_informative  = any(!uninformative),
            all_uninformative = all(uninformative),
            src_is_uninformative = any(str_to_upper(src_is_uninformative) %in% c("TRUE", "T", "1")),
            .groups = "drop") %>%
  mutate(uninformative = !any_informative)

write_tsv(gene_pd, "./gene_current_PD.tsv")
cat(sprintf("Slim lookup written: %s genes with at least one PD record\n", comma(nrow(gene_pd))))

# SANITY GATE. Essentially every VEuPathDB gene carries some product description,
# even if only a placeholder, so a commented gene with NO record at all should be
# a rarity (10 of 27,541 in the reference data). A large shortfall means the dump
# was read partially or the join key is wrong, and would masquerade as genes that
# genuinely lack an annotation. Fail here rather than downstream.
n_found <- sum(genes_needed %in% gene_pd$gene_id)
pct_found <- 100 * n_found / length(genes_needed)
cat(sprintf("Commented genes with a PD record: %s of %s (%.2f%%)\n",
            comma(n_found), comma(length(genes_needed)), pct_found))
if (pct_found < 95)
  stop(sprintf(paste0("Only %.1f%% of commented genes have a product description. ",
                      "Expected ~100%%. The 'needs a description' tier would be inflated by this, ",
                      "not by biology. Investigate before running scope_taxonomy.R."), pct_found))
cat("  -> sanity gate passed; the needs-a-description tier will reflect real annotation gaps.\n")

# our recomputed rule versus the flag shipped in the dump - disagreement is expected
cat("\nRecomputed `uninformative` versus the dump's `Is_Uninformative` flag:\n")
print(count(gene_pd, recomputed = uninformative, source_flag = src_is_uninformative))
cat("The recomputed rule is the one used downstream; see UNINFORMATIVE_RE in scope_config.R.\n")

# --------------------------------------------------------------------------- #
#  3. GENE-PMID PAIRS ALREADY USED IN CURATION                                 #
#     Used to separate tier 3 (paper not yet linked) from tier 4 (already linked)#
# --------------------------------------------------------------------------- #
curated <- read_csv(CURATED_PDS, col_types = cols(.default = "c")) %>%
  transmute(gene_id = str_trim(`Gene ID`), pmid = str_trim(PMID_clean)) %>%
  filter(gene_id != "", !is.na(pmid), pmid != "") %>%
  distinct() %>%
  mutate(already_linked = TRUE)
write_tsv(curated, "./curated_gene_pmid_pairs.tsv")
cat(sprintf("\nCurated gene-PMID pairs (paper already used for that gene): %s\n", comma(nrow(curated))))

cat("\nDone. Next: scope_taxonomy.R\n")
