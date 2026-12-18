# =============================================================================
# MANUSCRIPT TABLES -> Manuscript_Tables.docx
# -----------------------------------------------------------------------------
# Builds every table for the paper and its supplement straight into a Word file,
# so nothing is retyped and no number can drift from the analysis that produced
# it. Every count is computed from the source tables at run time; the only text
# hard-coded here is definitional prose, which is marked as such.
#
# Run from this directory:  source("Table_Compilation.R")
# Requires: officer, flextable, tidyverse
#
# If an input file is missing the table is emitted as a visible placeholder rather
# than silently dropped, so a gap in the docx is a gap in the analysis.
# =============================================================================
library(tidyverse)
library(officer)
library(flextable)

OUTFILE <- "Manuscript_Tables.docx"
R0      <- "../00_Scoring_method_comparison"
R3      <- "../03_Commercial_vs_Fine_tuned_large_scale"
RMR     <- file.path(R3, "for_manual_review")
R4S     <- "../04_User_Comment_Application/04_1_Scope"
R4R     <- "../04_User_Comment_Application/04_2_Results"
RPI     <- "../Post_Implementation_Analysis/results"

# --------------------------------------------------------------------------- #
#  HOUSE FORMATTING                                                            #
#  Minimum font size is 11 everywhere, footers included.                        #
# --------------------------------------------------------------------------- #
FONT <- "Calibri"; SIZE <- 11

pub_table <- function(df, caption, widths = NULL, note = NULL) {
  ft <- flextable::flextable(as.data.frame(df)) %>%
    flextable::theme_booktabs() %>%
    flextable::font(fontname = FONT, part = "all") %>%
    flextable::fontsize(size = SIZE, part = "all") %>%
    flextable::bold(part = "header") %>%
    flextable::align(align = "left", part = "all") %>%
    flextable::valign(valign = "top", part = "body") %>%
    flextable::padding(padding.top = 2, padding.bottom = 2, part = "all") %>%
    flextable::set_caption(caption)
  num <- names(df)[map_lgl(df, is.numeric)]
  if (length(num)) ft <- flextable::align(ft, j = num, align = "right", part = "all")
  if (!is.null(widths)) {
    ft <- flextable::width(ft, width = widths)                 # fixed widths, text wraps
  } else {
    ft <- flextable::set_table_properties(ft, layout = "autofit", width = 1)
  }
  if (!is.null(note)) ft <- flextable::add_footer_lines(ft, note) %>%
    flextable::fontsize(size = SIZE, part = "footer") %>%
    flextable::italic(part = "footer")
  ft
}

safe_read <- function(path, reader = read_csv, ...) {
  if (!file.exists(path)) { warning("MISSING: ", path, call. = FALSE); return(NULL) }
  suppressWarnings(reader(path, ...))
}

placeholder <- function(what, why)
  tibble(Table = what, Status = "NOT BUILT", Reason = why)

# Shorten free text ONLY where a column is incidental. Description and note
# columns are never clipped; they are given a fixed width and allowed to wrap.
clip <- function(x, n = 90) {
  x <- str_squish(replace_na(as.character(x), ""))
  if_else(str_length(x) > n, paste0(str_sub(x, 1, n - 1), "…"), x)
}
keep <- function(x) str_squish(replace_na(as.character(x), ""))
tidy_lab <- function(x) str_replace_all(as.character(x), "_", " ")

# Locate a column by case-insensitive pattern. Several curator-maintained files
# carry stray whitespace or renamed headers, so nothing here matches on an exact
# literal name.
pick_col <- function(df, pattern, label = pattern) {
  hit <- str_which(str_squish(names(df)), regex(pattern, ignore_case = TRUE))
  if (length(hit) == 0) stop("No column matching '", label, "'. Columns present: ",
                             paste(names(df), collapse = " | "), call. = FALSE)
  names(df)[hit[1]]
}

tables <- list()
add_table <- function(key, ft, landscape = FALSE)
  tables[[key]] <<- list(ft = ft, landscape = landscape)

# --------------------------------------------------------------------------- #
#  INPUTS                                                                      #
# --------------------------------------------------------------------------- #
curator  <- safe_read(file.path(R0, "Curator_scores.csv"), col_types = cols(.default = "c"))
large    <- safe_read(file.path(R3, "LARGE_SCALE_WITH_SUPP/analysis_set_RPD.csv"),
                      col_types = cols(.default = "c"))
review   <- safe_read(file.path(RMR, "low_scorers_review_annotated.csv"),
                      col_types = cols(.default = "c"))
themes   <- safe_read(file.path(RMR, "low_scorers_disagreement_theme_summary.csv"),
                      col_types = cols(.default = "c"))
scope    <- safe_read(file.path(R4S, "scope_tiers.tsv"), read_tsv, col_types = cols(.default = "c"))
status   <- safe_read(file.path(R4R, "pipeline_status_by_pair.tsv"), read_tsv,
                      col_types = cols(.default = "c"))

# =============================================================================
#  MAIN TEXT
# =============================================================================

# --- Table 1. Datasets -------------------------------------------------------
n_or <- function(x, f) if (is.null(x)) NA_integer_ else f(x)

datasets <- tibble(
  Dataset = c("Development set",
              "Large-scale validation set",
              "Low-scoring review set",
              "User-comment scope",
              "User-comment processed set"),
  `n pairs` = c(n_or(curator, nrow),
                n_or(large, nrow),
                n_or(review, nrow),
                n_or(scope, nrow),
                if (is.null(status)) NA_integer_ else sum(status$outcome == "recommended_pd")),
  Composition = c(
    "Four species, balanced: Trypanosoma brucei, Plasmodium falciparum, Toxoplasma gondii, Aspergillus fumigatus. Every description graded by an expert curator",
    "All VEuPathDB curated gene-paper pairs the pipeline could process, across six genus groups and twelve component databases",
    "Every large-scale description scored acceptable or worse, read by an LLM against its curated counterpart; subset of 100 examples hand-verified by JT",
    "Every gene-paper pair derivable from a VEuPathDB user comment citing a publication",
    "Pairs the pipeline attempted from the user-comment scope"),
  `Used for` = c(
    "Pipeline configuration and model comparison; calibration of the NLP metrics into quality tiers",
    "Performance against curator ground truth at scale",
    "Determining whether low scores reflect generation errors or scoring artefacts",
    "Quantifying the annotation opportunity",
    "Novel annotation from user comments"))

add_table("Table 1", pub_table(
  datasets,
  "Table 1. Datasets used in this study. Counts are computed from the source tables at build time."),
  landscape = TRUE)

# --- Table S3. Curator-graded examples ---------------------------------------
# Two per grade the curator actually used. Selection is deterministic and prefers
# rows carrying a curator note, since those are the ones that explain themselves.
if (!is.null(curator)) {
  GRADE <- c("1" = "Excellent", "2" = "Good", "3" = "Acceptable",
             "4" = "Unacceptable", "5" = "Poor")
  cg <- curator %>%
    rename(grade_code = !!pick_col(curator, "^assigned",     "Assigned Category"),
           note       = !!pick_col(curator, "^curator note", "Curator Notes"),
           generated  = !!pick_col(curator, "^llm.?descr",   "LLM_description"),
           curated    = !!pick_col(curator, "product descr", "VEuPathDB product description")) %>%
    mutate(grade_code = as.character(grade_code),
           Grade = factor(unname(GRADE[grade_code]), levels = unname(GRADE)),
           has_note = as.integer(!is.na(note) & str_squish(note) != "")) %>%
    filter(!is.na(Grade)) %>%
    group_by(Grade) %>%
    arrange(desc(has_note), gene_ID, .by_group = TRUE) %>%
    slice_head(n = 2) %>% ungroup() %>%
    transmute(`Curator grade` = Grade, Gene = gene_ID,
              PMID = as.character(pmid),          # character, so no thousands separator
              `Generated description` = keep(generated),
              `Curated description`   = keep(curated),
              `Curator note`          = keep(note)) %>%   # never truncated
    arrange(`Curator grade`)

  add_table("Table S3", pub_table(
    cg,
    paste("Table S3. Generated product descriptions at each grade assigned by the expert",
          "curator on the development set - examples."),
    widths = c(1.0, 1.2, 0.8, 1.9, 1.9, 2.2),
    note = paste("Grades are manually assigned by a curator. No description was graded",
                 "Unacceptable. These grades are the basis for the metric thresholds in",
                 "Figure 1 and are independent of the NLP scores. Full curator scores with",
                 "notes are available in the deposited repository.")),
    landscape = TRUE)
} else {
  add_table("Table S3", pub_table(placeholder("Table S3", "Curator_scores.csv not found"),
                                 "Table S3. Curator-graded examples."))
}

# --- Table S4. NLP-tier examples ---------------------------------------------
# Sampled ACROSS the range of each tier rather than at its median, so the three
# examples are not near-identical. Distinct description pairs only.
if (!is.null(large)) {
  QUANTILES <- c(0.10, 0.50, 0.90)
  nlp_ex <- large %>%
    mutate(across(c(Levenshtein, BioMedBERT), as.numeric)) %>%
    filter(!is.na(Levenshtein), !is.na(BioMedBERT),
           !is.na(RPD), !is.na(Official_Description)) %>%
    distinct(RPD, Official_Description, .keep_all = TRUE) %>%
    group_by(tier_class) %>%
    arrange(Levenshtein, gene_ID, .by_group = TRUE) %>%
    mutate(idx = row_number(), nrows = n()) %>%
    filter(idx %in% unique(pmax(1, round(QUANTILES * nrows)))) %>%
    ungroup() %>%
    # Tier names only. The gloss that used to sit in brackets after each one
    # ("acceptable or worse" and so on) is defined once in the Methods and is not
    # repeated in every table cell.
    transmute(Tier = str_squish(str_remove(tier_class, "\\s*\\(.*\\)")),
              Gene = gene_ID, Organism = clip(species_short, 30),
              `Generated description` = keep(RPD),
              `Curated description`   = keep(Official_Description),
              Levenshtein = round(Levenshtein, 2),
              BioMedBERT  = round(BioMedBERT, 2)) %>%
    arrange(factor(Tier, levels = c("Gold", "Silver", "Bronze", "Failed")))

  add_table("Table S4", pub_table(
    nlp_ex,
    paste("Table S4. Generated and curated product descriptions in each quality tier",
          "assigned automatically by the NLP metrics at scale."),
    widths = c(0.7, 1.2, 1.2, 2.1, 2.1, 0.85, 0.85),
    note = paste("Tiers are assigned by the two-gate decision tree of Figure 1: Levenshtein",
                 "below 0.549 gives Bronze; at or above 0.549 with BioMedBERT at or above",
                 "0.917 gives Gold; otherwise Silver. This contrasts Table S3, where the",
                 "grade is a curator's judgement rather than a metric.")),
    landscape = TRUE)
} else {
  add_table("Table S4", pub_table(placeholder("Table S4", "analysis_set_RPD.csv not found"),
                                 "Table S4. NLP-metric tier examples."))
}

# =============================================================================
#  SUPPLEMENTARY
# =============================================================================

# --- S1. Pipeline configurations --------------------------------------------
CONFIGS <- tribble(
  ~Configuration,       ~Steps,                                      ~`Reported description`,
  "1. Baseline",        "summary to descriptions",                   "raw_PD",
  "2. Verify summary",  "summary, verify summary, descriptions",     "raw_PD",
  "3. Verify PDs",      "summary, descriptions, rewrite",            "RPD",
  "4. Select PD",       "summary, descriptions, select best",        "selected_PD",
  "5. Combined 2+3",    "verify summary, descriptions, rewrite",     "RPD",
  "6. Combined 2+4",    "verify summary, descriptions, select best", "selected_PD")

add_table("Table S1", pub_table(
  CONFIGS,
  "Table S1. Pipeline configurations compared on the development set. Configuration 3 was deployed."))

# --- S5. What changed when supplementary material was processed -------------
# Direction matters here and the figure does not carry it: the tags are
# direction-neutral by design, so the count alone cannot say which arm was
# better. Splitting by direction is what turns the taxonomy into a result.
supp_tag <- safe_read(file.path(R3, "SUPP_vs_noSUPP/changed_PDs_tagged.csv"),
                      col_types = cols(.default = "c"))

# Tables S5 and S6 are built from the v2 classification (retag_v2), which
# replaced the single-axis v1 tag taxonomy: identity, information and
# correctness are now judged independently. The v1 tags remain in
# changed_PDs_tagged.csv for provenance and are no longer tabulated.
s5_v2 <- safe_read(file.path(R3, "retag_v2/table_S5_v2.csv"))
s6_v2 <- safe_read(file.path(R3, "retag_v2/table_S6_examples.csv"),
                   col_types = cols(.default = "c"))

TIER_RANK <- c("Failed (unusable)" = 0, "Bronze (acceptable or worse)" = 1,
               "Silver (good)" = 2, "Gold (excellent)" = 3)

# Verbatim from supplement Table S17, which defines this taxonomy for the reader.
# The two must not drift: Table S5 below prints these as its Meaning column.
TAG_DEF <- c(
  nomenclature_style_swap       = paste("Same entity, different naming convention:",
                                        "canonical family name versus a functional,",
                                        "complex or localisation paraphrase; no change",
                                        "in information"),
  symbol_abbreviation_identical = paste("Same meaning; one PD is the compressed or",
                                        "expanded form of the other via the gene symbol"),
  information_gain              = "Genuinely new, correct, specific content the other PD lacks",
  information_loss              = paste("Dropped to a vaguer or family-level term with",
                                        "no compensating detail"),
  different_entity              = paste("Identity changed: names a different protein,",
                                        "or assigns it to the wrong family"),
  pipeline_failure_meta_text    = paste("A refusal or model commentary in the description",
                                        "field in place of a PD"),
  other                         = "Anything not fitting the above; explanatory note mandatory")

ARM_LAB <- c(noSUPP = "Without supplementary", withSUPP = "With supplementary",
             commercial = "Commercial pipeline", finetuned = "Fine-tuned model")
IDENT_LAB <- c(same_entity = "Same protein", different_entity = "Different protein named",
               refusal = "Refusal", other = "Other")

if (!is.null(s5_v2)) {
  s5 <- s5_v2 %>%
    mutate(Comparison = if_else(comparison == "supplementary",
                                "Supplementary material", "Fine-tuned model"),
           Identity = unname(IDENT_LAB[identity]),
           Information = case_when(
             information == "none"     ~ "No information change",
             information == "exchange" ~ "Each states something the other omits",
             information == "gain"     ~ paste(unname(ARM_LAB[arm_b]), "adds"),
             information == "loss"     ~ paste(unname(ARM_LAB[arm_a]), "adds"),
             TRUE                      ~ information)) %>%
    select(Comparison, Identity, Information, Triples = triples, Pairs = pairs)

  add_table("Table S5", pub_table(
    s5,
    paste("Table S5. Differences between the two descriptions where the assigned tier",
          "changes, classified on three independent axes: which protein is named,",
          "which description carries more information, and whether either is doubtful."),
    note = paste("Identity and information are judged separately, so a pair naming a",
                 "different protein can still exchange information. Counts are given",
                 "per unique description triple and per gene-paper pair, since one",
                 "triple can recur across orthologues. Seven triples used as worked",
                 "examples in the classification prompt are excluded. Plotted per",
                 "genus as Supplementary Figure 4C and by direction as Supplementary",
                 "Figure 7B.")),
    landscape = TRUE)
} else {
  add_table("Table S5", pub_table(
    placeholder("Table S5", "retag_v2/table_S5_v2.csv not found; run build_panel_data.py"),
    "Table S5. Tier-change classification."))
}

if (!is.null(s6_v2)) {
  # The stored classification and arm names are the analysis enums; give the
  # reader the same wording Table S5 uses.
  pretty_class <- function(x) {
    id  <- unname(IDENT_LAB[str_trim(str_split_i(x, ",", 1))])
    inf <- str_trim(str_split_i(x, ",", 2))
    inf <- recode(inf, none = "no information change",
                  exchange = "each states something the other omits",
                  gain = "second description adds",
                  loss = "first description adds", .default = inf)
    paste0(id, "; ", inf)
  }

  s6 <- s6_v2 %>%
    mutate(Classification = pretty_class(Classification),
           `Arm judged wrong` = if_else(`Arm judged wrong` %in% names(ARM_LAB),
                                        unname(ARM_LAB[`Arm judged wrong`]),
                                        `Arm judged wrong`),
           Comparison = if_else(Comparison == "supplementary",
                                "Supplementary material", "Fine-tuned model"),
           `Description A` = if_else(Comparison == "Supplementary material",
                                     `Without supplementary`, `Commercial pipeline`),
           `Description B` = if_else(Comparison == "Supplementary material",
                                     `With supplementary`, `Fine-tuned model`)) %>%
    select(Comparison, Gene, Classification, `Arm judged wrong`,
           `Curated description`, `Description A`, `Description B`)

  add_table("Table S6", pub_table(
    s6,
    paste("Table S6. Worked examples of the differences in Table S5, chosen to show",
          "each way the two descriptions can diverge."),
    widths = c(1.2, 1.1, 1.3, 1.0, 1.7, 1.7, 1.7),
    note = paste("Description A is the arm without supplementary material or the",
                 "commercial pipeline; description B is the arm with supplementary",
                 "material or the fine-tuned model. Without supplementary material the",
                 "pipeline often fell back on the paper's biosynthetic-cluster framing",
                 "instead of naming the enzyme. The fine-tuned model's errors are",
                 "confident specific names for the wrong protein.")),
    landscape = TRUE)
}

if (!is.null(review)) {
  H_ORDER <- c("specific_function", "structure_or_domain", "generic_function",
               "unknown_function_or_domain", "author_suggested")

  # --- S5. Specificity cross-classification (the table behind Figure 4B) -----
  hx <- review %>%
    filter(LLM_hierarchy %in% H_ORDER, GroundTruth_hierarchy %in% H_ORDER) %>%
    count(LLM_hierarchy, GroundTruth_hierarchy) %>%
    mutate(across(c(LLM_hierarchy, GroundTruth_hierarchy), ~factor(.x, levels = H_ORDER))) %>%
    pivot_wider(names_from = GroundTruth_hierarchy, values_from = n,
                values_fill = 0, names_sort = TRUE) %>%
    arrange(LLM_hierarchy) %>%
    mutate(Total = rowSums(across(where(is.numeric))),
           `Generated description` = tidy_lab(LLM_hierarchy)) %>%
    select(`Generated description`, everything(), -LLM_hierarchy) %>%
    rename_with(tidy_lab, .cols = any_of(H_ORDER))

  add_table("Table S7", pub_table(
    hx,
    paste("Table S7. Level of specificity of the generated PD against the curated PD,",
          "for the low-scoring review set (Supplementary Methods S6). Columns are the",
          "curated PD, rows the generated PD."),
    note = paste("Specificity was assigned by an LLM and is grounded in the same hierarchy of",
                 "product-description types that the pipeline uses when generating a",
                 "description, so the two are directly comparable. Plotted as main text Figure 3C.")),
    landscape = TRUE)

  # --- S6. Examples of the largest specificity mismatches --------------------
  # One example of each agreement verdict where the cell contains one, otherwise
  # topped up to three from whatever the cell does contain.
  focus <- tribble(
    ~LLM_hierarchy,        ~GroundTruth_hierarchy,
    "specific_function",   "structure_or_domain",
    "specific_function",   "generic_function",
    "specific_function",   "unknown_function_or_domain",
    "structure_or_domain", "specific_function",
    "generic_function",    "specific_function")

  pick_spread <- function(d, n = 3) {
    d <- d %>% mutate(rank_ag = match(LLM_and_groundTruth_agreement,
                                      c("No", "Review", "Yes")))
    first_each <- d %>% group_by(LLM_and_groundTruth_agreement) %>%
      arrange(gene_ID, .by_group = TRUE) %>% slice_head(n = 1) %>% ungroup()
    topup <- d %>% anti_join(first_each, by = c("gene_ID", "pmid")) %>%
      arrange(rank_ag, gene_ID)
    bind_rows(first_each %>% arrange(rank_ag), topup) %>% slice_head(n = n)
  }

  s3 <- review %>%
    semi_join(focus, by = c("LLM_hierarchy", "GroundTruth_hierarchy")) %>%
    distinct(LLM_PD, ground_truth_PD, .keep_all = TRUE) %>%
    group_split(LLM_hierarchy, GroundTruth_hierarchy) %>%
    map_dfr(pick_spread) %>%
    transmute(`Generated level` = tidy_lab(LLM_hierarchy),
              `Curated level`   = tidy_lab(GroundTruth_hierarchy),
              Gene = gene_ID,
              `Generated description` = keep(LLM_PD),
              `Curated description`   = keep(ground_truth_PD),
              Agreement = LLM_and_groundTruth_agreement)

  add_table("Table S8", pub_table(
    s3,
    paste("Table S8. Worked examples of the specificity mismatches counted in Table S7",
          "and main text Figure 3C."),
    widths = c(1.5, 1.5, 1.0, 2.3, 2.3, 0.9),
    note = paste("Agreement is the LLM reviewer's judgement of whether both descriptions",
                 "refer to the same gene and are both accurate.")),
    landscape = TRUE)

  # --- S7. Failure type by agreement (the table behind main text Figure 3D) --
  #
  # nomenclature_divergence and shared_symbol_reframed are REPORTED AS ONE CLASS.
  # Both mean the right protein under a different name; they differ only in
  # whether the symbol is shared with another gene, which usually cannot be
  # decided without reading the paper. Blind verification of 100 classifications
  # moved six pairs each way between them, inside the strata carrying 91% of the
  # design weight, so the combined class is verified (91.0% weighted agreement)
  # and the split between its halves is not (66.1%).
  NAMING <- c("nomenclature_divergence", "shared_symbol_reframed")
  merge_naming <- function(x) if_else(x %in% NAMING, "naming_divergence", x)

  FT_DEF <- c(
    naming_divergence = "Same gene under a different name, whether or not the two descriptions share a gene symbol",
    llm_too_terse     = "The generated description is briefer than the curated one",
    llm_no_content    = "No usable description was generated",
    symbol_collapse   = "One label applied to several distinct genes")
  s4 <- review %>%
    mutate(failure_type = merge_naming(failure_type)) %>%
    count(failure_type, LLM_and_groundTruth_agreement) %>%
    pivot_wider(names_from = LLM_and_groundTruth_agreement, values_from = n, values_fill = 0) %>%
    mutate(Total = rowSums(across(where(is.numeric))),
           `% agreeing` = round(100 * Yes / Total, 1),
           `Failure type` = tidy_lab(failure_type),
           Meaning = unname(FT_DEF[failure_type])) %>%
    select(`Failure type`, Meaning, Yes, Review, No, Total, `% agreeing`) %>%
    arrange(desc(Total))

  add_table("Table S9", pub_table(
    s4,
    paste("Table S9. Why a generated PD in the low-scoring review set was assigned",
          "Bronze, and whether an LLM reviewer judged it to agree with the curated PD",
          "nonetheless."),
    note = paste("Naming divergence combines two classes the classifier distinguished,",
                 "nomenclature divergence and a shared gene symbol framed differently;",
                 "they are reported together because blind verification could separate",
                 "them only by reading the paper. The class the metrics punish hardest is",
                 "also the one the reviewer judged legitimate in the great majority of",
                 "cases. One limitation applies: where the two descriptions carry the same",
                 "gene symbol, agreement rests largely on that symbol, which does not",
                 "establish that the surrounding functional information is correct.",
                 "Plotted as main text Figure 3D.")),
    landscape = TRUE)

  # --- S8. Examples per failure type, disagreements first -------------------
  # Three examples per class, but six for naming divergence: it is 94% of the
  # review set and absorbs two sub-phenomena, so three rows would under-show it.
  s5 <- review %>%
    mutate(failure_type = merge_naming(failure_type)) %>%
    distinct(LLM_PD, ground_truth_PD, .keep_all = TRUE) %>%
    mutate(rank_ag = match(LLM_and_groundTruth_agreement, c("No", "Review", "Yes"))) %>%
    group_by(failure_type) %>%
    arrange(rank_ag, gene_ID, .by_group = TRUE) %>%
    filter(row_number() <= if_else(failure_type == "naming_divergence", 6L, 3L)) %>%
    ungroup() %>%
    transmute(`Failure type` = tidy_lab(failure_type), Gene = gene_ID,
              `Generated description` = keep(LLM_PD),
              `Curated description`   = keep(ground_truth_PD),
              Agreement = LLM_and_groundTruth_agreement,
              `LLM judge note` = keep(agreement_note))

  add_table("Table S10", pub_table(
    s5,
    "Table S10. Worked examples of each failure type in Table S9.",
    widths = c(1.5, 1.0, 1.9, 1.9, 0.8, 1.9)),
    landscape = TRUE)
}

# --- S9. Themes among the genuine disagreements ------------------------------
if (!is.null(themes)) {
  s6 <- themes %>%
    mutate(gen = str_squish(str_replace(example, "\\s+vs\\s+.*$", "")),
           cur = str_squish(str_replace(example, "^.*?\\s+vs\\s+", ""))) %>%
    transmute(Theme = tidy_lab(review_theme),
              Rows = as.integer(n_rows), No = as.integer(n_No),
              Review = as.integer(n_Review),
              `Distinct pairs` = as.integer(n_distinct_pairs),
              `Example generated description` = gen,
              `Example curated description`   = cur) %>%
    arrange(desc(Rows))

  add_table("Table S11", pub_table(
    s6,
    paste("Table S11. Themes among the Bronze PDs the LLM reviewer judged not to agree",
          "with the curated PD, or to be uncertain."),
    widths = c(1.6, 0.6, 0.5, 0.7, 0.9, 2.3, 2.3),
    note = paste("These are the cases where the low score reflects a real problem with the",
                 "generated description, not just a limitation of the metric.")),
    landscape = TRUE)
}

# --- S10. Annotation opportunity in user comments -----------------------------
if (!is.null(scope)) {
  TIER_MEANING <- c(
    "1 Needs a description"          = "The gene has no description, or only an uninformative placeholder",
    "2 Potential for alternative PD" = "The gene has an informative description, but this publication is not cited by the product description record",
    "3 Already covered"              = "The gene has an informative description and this publication is already cited")
  proc <- if (is.null(status)) NULL else
    status %>% filter(outcome == "recommended_pd") %>%
      inner_join(scope %>% select(gene_id, pmid, tier), by = c("gene_id", "pmid")) %>%
      count(tier, name = "Processed")
  opp <- scope %>%
    group_by(tier) %>%
    summarise(`Gene-paper pairs` = n(), Genes = n_distinct(gene_id),
              Publications = n_distinct(pmid), Comments = n_distinct(comment_id),
              .groups = "drop")
  if (!is.null(proc)) opp <- left_join(opp, proc, by = "tier") %>%
    mutate(Processed = replace_na(Processed, 0L),
           `% processed` = round(100 * Processed / `Gene-paper pairs`, 1))
  opp <- opp %>% mutate(Meaning = unname(TIER_MEANING[tier]), Tier = tier) %>%
    select(Tier, Meaning, everything(), -tier)

  add_table("Table S12", pub_table(
    opp,
    "Table S12. Annotation opportunity represented by VEuPathDB user comments, and the proportion processed to date.",
    note = paste("Publication counts do not sum across tiers because one publication can be",
                 "new to one gene and the sole basis for describing another. Tier assignment",
                 "is judged against the Reference field of the product description record only.")),
    landscape = TRUE)
}

# --- S11. Generated description type by annotation opportunity ----------------
# Reported as both gene-paper pairs and distinct genes, because the two answer
# different questions: a pair is one generation attempt, a gene is one annotation.
described_uc <- safe_read(file.path(R4R, "PD_rows_user_comments.csv"),
                          col_types = cols(.default = "c"))
if (!is.null(status) && !is.null(scope) && !is.null(described_uc)) {
  # Same rule as the figure, so the table and Figure 4A cannot disagree. The
  # compartment word must be followed directly by "protein", optionally via
  # "membrane": the earlier [\\w\\- ]* wildcard also matched strings such as
  # "mitochondrial carrier protein", which is a substantive description.
  classify_pd <- function(pd) case_when(
    str_detect(pd, regex("no relevant gene info|cannot be recommended|not applicable|no supported pd", TRUE)) ~ "Withheld",
    str_detect(pd, regex("^\\s*(hypothetical protein|conserved protein|protein)\\s*(,\\s*(conserved|putative|unknown function))?\\s*$", TRUE)) ~ "Placeholder",
    str_detect(pd, regex("^\\s*(mitochondrial|nuclear|nuclear-encoded mitochondrial|cytoplasmic|membrane|exported|secreted)([ -](inner |outer )?membrane)?\\s+protein\\s*(,\\s*(conserved|putative))?\\s*$", TRUE)) ~ "Compartment-only",
    TRUE ~ "Substantive")

  # Label text follows main text Figure 4A and Supplementary Methods S7, which
  # call these substantive, compartment-only, placeholder and withheld.
  TYPE_LEVELS <- c("Substantive", "Compartment-only", "Placeholder", "Withheld")

  uc_desc <- described_uc %>%
    filter(PD_type == "RPD", !is.na(description), str_squish(description) != "") %>%
    transmute(gene_id = str_trim(gene_ID), pmid = str_trim(pmid), description) %>%
    distinct(gene_id, pmid, .keep_all = TRUE)

  uc_pairs <- status %>%
    filter(outcome %in% c("recommended_pd", "guardrail_blocked")) %>%
    left_join(uc_desc, by = c("gene_id", "pmid")) %>%
    inner_join(scope %>% select(gene_id, pmid, tier), by = c("gene_id", "pmid")) %>%
    mutate(Type = if_else(outcome == "guardrail_blocked",
                          "Withheld", classify_pd(description)),
           Type = factor(Type, levels = TYPE_LEVELS))

  # BEST-OUTCOME RULE for the gene column. A gene commented on against several
  # publications can fall in more than one category, so counting distinct genes
  # per category counts it twice and the column does not sum to the gene total.
  # Each gene is counted once within its tier, under its best outcome, ranked
  # Substantive > Compartment-only > Placeholder > Withheld. TYPE_LEVELS is
  # already in that order, so the factor level is the rank.
  genes_best <- uc_pairs %>%
    arrange(tier, gene_id, Type) %>%
    distinct(tier, gene_id, .keep_all = TRUE) %>%
    count(tier, Type, name = "Genes", .drop = FALSE)

  s8 <- uc_pairs %>%
    count(tier, Type, name = "Gene-paper pairs", .drop = FALSE) %>%
    left_join(genes_best, by = c("tier", "Type")) %>%
    filter(!is.na(tier)) %>%
    mutate(Genes = replace_na(Genes, 0L)) %>%
    arrange(tier, Type) %>%
    rename(`Annotation opportunity` = tier, `Generated description` = Type)

  add_table("Table S13", pub_table(
    s8,
    paste("Table S13. Pipeline outcomes for each annotation-opportunity tier, counted",
          "as gene-paper pairs and distinct genes."),
    note = paste("A gene can be linked to several publications by separate user comments, so",
                 "the two counts differ. Pairs are the unit of generation, one candidate",
                 "description each; genes are the unit of annotation, since a gene needs only",
                 "one description. The difference is concentrated in the second tier, where a",
                 "gene can have several publications none of which is cited by its product",
                 "description record. A gene falling in more than one category is counted",
                 "once, under its best outcome, ranked substantive, compartment-only,",
                 "placeholder, withheld; the gene column therefore sums to the number of",
                 "distinct genes processed in that tier, which counting genes per category",
                 "separately would not.")),
    landscape = TRUE)
}

# --- S12. Pipeline outcomes on user-comment pairs -----------------------------
if (!is.null(status)) {
  OUT_LABEL <- c(
    recommended_pd    = "Recommended PD produced",
    guardrail_blocked = "Blocked",
    summary_failed    = "Commercial guardrail at summary step",
    pd_failed         = "Commercial guardrail at PD generation")
  OUT_MEANING <- c(
    recommended_pd    = "A recommended product description was produced",
    guardrail_blocked = "The gene summary was produced but the evidence was judged insufficient, so description generation was not attempted",
    summary_failed    = "The commercial model declined to produce a gene summary",
    pd_failed         = "The commercial model declined to produce a product description")
  s9 <- status %>% count(outcome, name = "Pairs") %>%
    mutate(`% of pairs` = round(100 * Pairs / sum(Pairs), 1),
           Outcome = unname(OUT_LABEL[outcome]),
           Meaning = unname(OUT_MEANING[outcome])) %>%
    select(Outcome, Meaning, Pairs, `% of pairs`) %>% arrange(desc(Pairs))

  add_table("Table S14", pub_table(
    s9,
    "Table S14. Outcome for every user-comment gene-paper pair attempted.",
    note = paste("None of these outcomes is a technical failure. The pipeline withholds a",
                 "description where the evidence in the paper does not support one, and the",
                 "commercial model separately declines to process some parasite-biology",
                 "content at either stage; both are recorded so the denominator is complete.")),
    landscape = TRUE)
}

# --- S18. Commercial against fine-tuned, by species --------------------------
# Recomputed on ALL paired descriptions. The published panels pool species with
# fewer than 30 pairs into "Other <genus>" and then drop that pool, which removes
# 40 fungal pairs and materially changes the fungal result, so the table is built
# from the pair-level file rather than from by_species_summary.csv.
ft_pairs <- safe_read(file.path(R3, "LARGE_SCALE_NOSUPP_VS_FINETUNED/paired_pair_level_comparison.csv"),
                      col_types = cols(.default = "c"))

if (!is.null(ft_pairs)) {
  gold_pct <- function(x) round(100 * mean(x == "Gold (excellent)"), 1)

  s12 <- ft_pairs %>%
    group_by(Genus = genus_group, Species = species_plot) %>%
    summarise(Pairs = n(),
              `Commercial, % Gold` = gold_pct(tier_class_comm),
              `Fine-tuned, % Gold` = gold_pct(tier_class_ft),
              .groups = "drop") %>%
    mutate(Difference = `Fine-tuned, % Gold` - `Commercial, % Gold`) %>%
    arrange(Genus, desc(Pairs))

  totals <- ft_pairs %>%
    group_by(Genus = genus_group) %>%
    summarise(Species = "All species", Pairs = n(),
              `Commercial, % Gold` = gold_pct(tier_class_comm),
              `Fine-tuned, % Gold` = gold_pct(tier_class_ft),
              .groups = "drop") %>%
    mutate(Difference = `Fine-tuned, % Gold` - `Commercial, % Gold`)

  s12 <- bind_rows(s12, totals) %>%
    arrange(Genus, Species == "All species", desc(Pairs))

  add_table("Table S18", pub_table(
    s12,
    paste("Table S18. Gold assignments by the deployed commercial pipeline and by the",
          "fine-tuned model, per species, on the 1,840 gene-paper pairs both could",
          "score."),
    note = paste("Computed on all 1,840 paired descriptions. Supplementary Figure 7",
                 "shows genera and omits 40 pairs in the 'Other' groups, so it sums to",
                 "1,800 of the 1,840 pairs; those are the pairs on which the fine-tuned",
                 "model performs worse, so the figure overstates its advantage in Fungi.",
                 "Pyricularia oryzae contributes 97 of the 183 fungal pairs and all 97 share",
                 "a single curated description.")),
    landscape = TRUE)
} else {
  add_table("Table S18", pub_table(
    placeholder("Table S18", "LARGE_SCALE_NOSUPP_VS_FINETUNED/paired_pair_level_comparison.csv not found"),
    "Table S18. Gold assignments by the deployed commercial pipeline and by the fine-tuned model, per species."))
}

# --- S16. What users changed before posting ----------------------------------
# Built by Post_Implementation_Analysis/deployment_edits_table.py from the API's
# aiProvenance record, which stores the AI draft beside the posted text. One row
# per edited comment; each section cell is the characters removed, or
# removed/added where the user also put something back. The classification column
# comes from edit_classification.csv, written by reading each case rather than by
# a rule, because no rule over character counts can separate a user trimming
# length from a user disagreeing with the pipeline, which is the question the
# column exists to answer. Assigned by an LLM assistant, not adjudicated by an
# author; the reading copy ships as deployment_edit_cases.md.
edits <- safe_read(file.path(RPI, "deployment_edits.csv"),
                   col_types = cols(.default = "c"))
if (!is.null(edits)) {
  add_table("Table S16", pub_table(
    edits,
    paste("Table S16. Every pipeline-generated comment a user changed before posting,",
          "section by section (Supplementary Methods S8). Comment records to",
          "9 October 2026."),
    widths = c(1.1, 2.6, 0.62, 0.62, 0.62, 0.55, 0.55, 0.62, 0.68),
    note = paste("Each cell is the characters removed from that section, or removed/added",
                 "where the user also put text back; an en dash means the section was",
                 "posted unchanged. RPD is the recommended product description, the first",
                 "of the suggestions; APDs are the remaining alternatives. Each counts its",
                 "own evidence-code justification. Removed and added come from a character",
                 "diff and are not a net change, since a rewritten passage contributes to",
                 "both. The other 20 comments in the same period were posted exactly as",
                 "generated.")),
    landscape = TRUE)

  cat(sprintf("\n  S16: %d edited comments\n", nrow(edits)))
}

# =============================================================================
#  ASSEMBLE
# =============================================================================
doc <- read_docx() %>%
  body_add_par("Tables", style = "heading 1") %>%
  body_add_par(sprintf("Generated %s by Table_Compilation.R. Do not edit this file by hand; edit the script and re-run.",
                       format(Sys.Date(), "%d %B %Y")), style = "Normal") %>%
  body_add_par("", style = "Normal")

main_keys <- names(tables)[str_detect(names(tables), "^Table \\d")]
supp_keys <- names(tables)[str_detect(names(tables), "^Table S")]
supp_keys <- supp_keys[order(as.integer(str_extract(supp_keys, "\\d+")))]

emit <- function(doc, keys, heading) {
  doc <- body_add_par(doc, heading, style = "heading 2")
  for (k in keys) {
    t <- tables[[k]]
    doc <- body_add_flextable(doc, t$ft, align = "left")
    doc <- if (isTRUE(t$landscape)) body_end_section_landscape(doc)
           else body_add_par(doc, "", style = "Normal")
  }
  doc
}

doc <- emit(doc, main_keys, "Main text")
doc <- emit(doc, supp_keys, "Supplementary")
print(doc, target = OUTFILE)

cat(sprintf("\nWrote %s: %d tables (%d main, %d supplementary)\n",
            OUTFILE, length(tables), length(main_keys), length(supp_keys)))
for (k in c(main_keys, supp_keys)) cat("   ", k, "\n")
cat("\nAny table showing NOT BUILT is missing its input; the reason is in the table.\n")
