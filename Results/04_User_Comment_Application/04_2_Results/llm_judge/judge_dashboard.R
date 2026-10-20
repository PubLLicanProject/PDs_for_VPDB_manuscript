# =============================================================================
# LLM-JUDGE DASHBOARD - structured assessment of the targeted user-comment batch
# -----------------------------------------------------------------------------
# Input : judge_results_all.tsv  (922 unit-level judgements, `weight` = batch rows)
# Output: plots/ - individual panels plus a combined supplementary figure
#
# Every panel is WEIGHTED by `weight`, so bars describe the 1,628-description
# batch rather than the 922 judged units. Unweighted counts are shown alongside
# where the two differ materially, because that difference is itself a finding.
#
# Run from this directory:  source("judge_dashboard.R")
# =============================================================================
library(tidyverse)
library(scales)
library(patchwork)

BASE <- 22   # house style: base_size >= 20
LBL  <- 6    # house style: on-plot labels >= 6
dir.create("plots", showWarnings = FALSE)

theme_j <- function() theme_minimal(base_size = BASE) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.position = "bottom",
        legend.title = element_blank(),
        plot.title.position = "plot",
        plot.title = element_text(face = "bold"))

# Okabe-Ito, consistent with the rest of Section 04
COL_TYPE <- c("substantive description" = "#0072B2",
              "compartment-only string"  = "#56B4E9",
              "placeholder string"       = "#BBBBBB",
              "explicit refusal"         = "#3B3B3B")
COL_YN   <- c("yes" = "#009E73", "borderline" = "#E69F00", "no" = "#D55E00",
              "equal" = "#BBBBBB", "partially" = "#E69F00", "fully" = "#009E73",
              "unclear" = "#BBBBBB", "should_hedge" = "#D55E00",
              "over_hedged" = "#0072B2")

j <- read_tsv("judge_results_all.tsv", show_col_types = FALSE) %>%
  mutate(weight = as.integer(weight),
         output_type = case_when(
           str_detect(generated_PD, regex("no relevant gene info|cannot be recommended|not applicable|no supported pd", TRUE)) ~ "explicit refusal",
           str_detect(generated_PD, regex("^\\s*(hypothetical protein|conserved protein|protein)\\s*(,\\s*(conserved|putative|unknown function))?\\s*$", TRUE)) ~ "placeholder string",
           str_detect(generated_PD, regex("^\\s*(mitochondrial|nuclear|nuclear-encoded mitochondrial|cytoplasmic|membrane|exported|secreted)[\\w\\- ]*protein\\s*(,\\s*(conserved|putative))?\\s*$", TRUE)) ~ "compartment-only string",
           TRUE ~ "substantive description"),
         output_type = factor(output_type, levels = names(COL_TYPE)))

W <- sum(j$weight)
cat(sprintf("units %d, weighted descriptions %d\n", nrow(j), W))

wshare <- function(df, col) df %>%
  group_by(.value = .data[[col]]) %>%
  summarise(n_rows = sum(weight), n_units = n(), .groups = "drop") %>%
  mutate(pct = 100 * n_rows / sum(n_rows),
         pct_unweighted = 100 * n_units / sum(n_units)) %>%
  filter(!is.na(.value), .value != "")

# --- A. output composition ---------------------------------------------------
a_df <- wshare(j, "output_type")
pA <- ggplot(a_df, aes(reorder(.value, pct), pct, fill = .value)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.1f%%", pct)), hjust = -0.12, size = LBL) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = COL_TYPE, guide = "none") +
  scale_y_continuous(limits = c(0, max(a_df$pct) * 1.25), labels = label_percent(scale = 1)) +
  labs(title = "A. What the pipeline emitted",
       subtitle = sprintf("%s descriptions, weighted", comma(W)), x = NULL, y = NULL) +
  theme_j()

# --- B. composition by publication -------------------------------------------
b_df <- j %>%
  group_by(pmid, output_type) %>% summarise(n = sum(weight), .groups = "drop") %>%
  group_by(pmid) %>% mutate(tot = sum(n), pct = 100 * n / tot) %>% ungroup() %>%
  filter(tot >= 25) %>%
  mutate(lab = paste0("PMID ", pmid, "\n(n=", comma(tot), ")"),
         lab = fct_reorder(lab, -tot))
pB <- ggplot(b_df, aes(lab, pct, fill = output_type)) +
  geom_col(width = 0.75) +
  scale_fill_manual(values = COL_TYPE) +
  scale_y_continuous(labels = label_percent(scale = 1)) +
  labs(title = "B. The batch is not one population",
       subtitle = "publications contributing 25 or more descriptions",
       x = NULL, y = NULL) +
  theme_j() + theme(axis.text.x = element_text(size = BASE * 0.5))

# --- C. improvement on the existing annotation -------------------------------
c_df <- j %>%
  filter(!is.na(improves_on_existing), improves_on_existing != "") %>%
  group_by(output_type, improves_on_existing) %>%
  summarise(n = sum(weight), .groups = "drop") %>%
  group_by(output_type) %>% mutate(pct = 100 * n / sum(n), tot = sum(n)) %>% ungroup()
pC <- ggplot(c_df, aes(output_type, pct, fill = improves_on_existing)) +
  geom_col(width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = COL_YN) +
  scale_y_continuous(labels = label_percent(scale = 1)) +
  labs(title = "C. Improvement on the existing annotation",
       subtitle = "every gene already carries an uninformative description",
       x = NULL, y = NULL) +
  theme_j()

# --- D. style conformance ----------------------------------------------------
d_df <- j %>%
  filter(!is.na(style_conformant), style_conformant != "") %>%
  group_by(output_type, style_conformant) %>%
  summarise(n = sum(weight), .groups = "drop") %>%
  group_by(output_type) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()
pD <- ggplot(d_df, aes(output_type, pct, fill = style_conformant)) +
  geom_col(width = 0.7) +
  coord_flip() +
  scale_fill_manual(values = COL_YN) +
  scale_y_continuous(labels = label_percent(scale = 1)) +
  labs(title = "D. Does it look like a curated description?",
       subtitle = "form only: length, register, phrase structure", x = NULL, y = NULL) +
  theme_j()

# --- E. use of the "putative" qualifier ---------------------------------------
# NOTE: the recorded column is `hedging_appropriate` (the prompt used that name).
# "putative" is an evidential claim, not a rhetorical softener, so all LABELS here
# report it as qualifier use. See JUDGE_PROTOCOL.md, Terminology note.
e_df <- wshare(filter(j, hedging_appropriate != ""), "hedging_appropriate") %>%
  mutate(.value = recode(.value,
                         "yes" = "appropriate",
                         "should_hedge" = "omits putative",
                         "over_hedged" = "applies it unnecessarily"))
pE <- ggplot(e_df, aes(reorder(.value, n_rows), n_rows, fill = .value)) +
  geom_col(width = 0.7, show.legend = FALSE) +
  geom_text(aes(label = comma(n_rows)), hjust = -0.15, size = LBL) +
  coord_flip(clip = "off") +
  scale_fill_manual(values = c("appropriate" = "#009E73",
                               "omits putative" = "#D55E00",
                               "applies it unnecessarily" = "#0072B2")) +
  scale_y_continuous(limits = c(0, max(e_df$n_rows) * 1.25), labels = comma) +
  labs(title = "E. The putative qualifier is omitted, never over-applied",
       subtitle = "putative marks an assignment not experimentally validated in that organism",
       x = NULL, y = "descriptions") +
  theme_j()

# --- F. weighted versus unweighted -------------------------------------------
# The single most important methodological point: bulk publications mean one judged
# unit can stand for hundreds of descriptions.
f_df <- a_df %>%
  select(.value, weighted = pct, unweighted = pct_unweighted) %>%
  pivot_longer(-.value, names_to = "basis", values_to = "pct")
pF <- ggplot(f_df, aes(.value, pct, fill = basis)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.7) +
  geom_text(aes(label = sprintf("%.0f%%", pct)),
            position = position_dodge(width = 0.75), vjust = -0.35, size = LBL * 0.8) +
  coord_cartesian(clip = "off") +
  scale_fill_manual(values = c(weighted = "#0072B2", unweighted = "#BBBBBB")) +
  scale_y_continuous(labels = label_percent(scale = 1), expand = expansion(c(0, 0.15))) +
  labs(title = "F. Why weighting matters",
       subtitle = "one judged unit can represent hundreds of descriptions",
       x = NULL, y = NULL) +
  theme_j() + theme(axis.text.x = element_text(size = BASE * 0.55))

# --- save --------------------------------------------------------------------
panels <- list(A = pA, B = pB, C = pC, D = pD, E = pE, F = pF)
for (nm in names(panels))
  ggsave(sprintf("plots/judge_panel_%s.png", nm), panels[[nm]],
         width = 11, height = 7, dpi = 300, bg = "white")

combined <- (pA | pB) / (pC | pD) / (pE | pF) +
  plot_annotation(
    title = "Structured assessment of the targeted user-comment batch",
    subtitle = sprintf(
      "%s descriptions from %s distinct judged units; assessed by an LLM against curated exemplars, NOT validated against curator grades",
      comma(W), comma(nrow(j))),
    theme = theme(plot.title = element_text(size = BASE * 1.2, face = "bold"),
                  plot.subtitle = element_text(size = BASE * 0.7)))
ggsave("plots/judge_dashboard.png", combined, width = 22, height = 20, dpi = 300, bg = "white")

# --- numbers behind the panels ------------------------------------------------
write_csv(a_df, "plots/summary_output_type.csv")
write_csv(b_df, "plots/summary_by_publication.csv")
cat("\noutput composition (weighted):\n"); print(as.data.frame(a_df))
cat("\nimproves on existing, all descriptions:\n")
print(j %>% summarise(
  improves_pct = 100 * sum(weight[improves_on_existing == "yes"], na.rm = TRUE) / W,
  informative_improves_pct = 100 * sum(weight[improves_on_existing == "yes" &
                                              output_type == "substantive description"], na.rm = TRUE) / W))
cat("\nwrote plots/ (6 panels + combined dashboard)\n")
