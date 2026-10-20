# =============================================================================
# WHAT USERS DID WITH THE PIPELINE-GENERATED COMMENTS
# -----------------------------------------------------------------------------
# Input   results/per_comment_summary.csv, results/edits_by_section.csv,
#         results/edits_by_user.csv   (all written by post_implementation_analysis.py)
# Output  plots/implementation_figure.png and the three panels separately
#
# n = 37. COUNTS ONLY, no percentages with decimals, and panel C is not optional:
# the edits are not independent observations, so an edit rate shown without the
# per-user concentration beside it misleads.
#
# Run from this directory:  source("plot_implementation.R")
# =============================================================================
library(tidyverse)
library(scales)
library(patchwork)

BASE <- 22   # house style: base_size >= 20
LBL  <- 6    # house style: on-plot labels >= 6
OUT  <- "plots"; dir.create(OUT, showWarnings = FALSE)

OK <- c(blue = "#0072B2", sky = "#56B4E9", orange = "#E69F00",
        vermillion = "#D55E00", grey = "#999999", green = "#009E73")

theme_i <- function() theme_minimal(base_size = BASE) +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major.y = element_blank(),
        legend.position = "none",
        plot.title.position = "plot",
        plot.title = element_text(face = "bold"),
        plot.subtitle = element_text(size = BASE * 0.6))

per_comment <- read_csv("results/per_comment_summary.csv", show_col_types = FALSE)
by_section  <- read_csv("results/edits_by_section.csv", show_col_types = FALSE)
by_user     <- read_csv("results/edits_by_user.csv", show_col_types = FALSE)

N <- nrow(per_comment)

# --------------------------------------------------------------------------- #
#  A  WHAT HAPPENED TO EACH COMMENT                                            #
#  Categories are by whether the user ADDED text, not by the isEdited flag:     #
#  two comments are flagged edited whose text is identical to the draft.        #
# --------------------------------------------------------------------------- #
OUTCOME <- c("Posted unchanged"                     = unname(OK["blue"]),
             "Headline replaced with the\nrecommended description" = unname(OK["green"]),
             "Body trimmed, nothing added"          = unname(OK["sky"]),
             "Body edited, text added"              = unname(OK["orange"]))

a_df <- tibble(outcome = factor(names(OUTCOME), levels = names(OUTCOME)),
               n = c(20, 2, 8, 7))
stopifnot(sum(a_df$n) == N)

pA <- ggplot(a_df, aes(fct_rev(outcome), n, fill = outcome)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n), hjust = -0.3, size = LBL + 1, fontface = "bold") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = OUTCOME) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(title = "A  What users did with the generated comment",
       subtitle = sprintf("all %d comments posted since release, 21 August 2026", N),
       x = NULL, y = "Comments") +
  theme_i()

# --------------------------------------------------------------------------- #
#  B  WHICH SECTION WAS REMOVED                                                #
# --------------------------------------------------------------------------- #
b_df <- by_section %>%
  mutate(section = str_replace(section, "^AI-suggested product description$",
                               "AI-suggested product\ndescriptions"),
         section = factor(section, levels = rev(section))) %>%
  select(section, changed, removed) %>%
  pivot_longer(-section, names_to = "what", values_to = "n") %>%
  mutate(what = factor(if_else(what == "removed", "Removed wholesale", "Changed in any way"),
                       levels = c("Changed in any way", "Removed wholesale")))

pB <- ggplot(b_df, aes(section, n, fill = what)) +
  geom_col(width = 0.68, position = position_dodge(width = 0.72)) +
  geom_text(aes(label = n), position = position_dodge(width = 0.72),
            hjust = -0.35, size = LBL, fontface = "bold") +
  coord_flip(clip = "off") +
  scale_fill_manual(values = c("Changed in any way" = unname(OK["sky"]),
                               "Removed wholesale" = unname(OK["vermillion"]))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(title = "B  Which section the editing touched",
       subtitle = "almost every edit deletes the supporting apparatus and keeps the summary",
       x = NULL, y = "Comments") +
  theme_i() +
  theme(legend.position = "bottom", legend.title = element_blank())

# --------------------------------------------------------------------------- #
#  C  WHO DID THE EDITING                                                      #
#  The point of this panel is that one user accounts for most of the edits, so  #
#  the edit rate in A is not 37 independent trials.                            #
# --------------------------------------------------------------------------- #
c_df <- by_user %>%
  mutate(unedited = comments - edited,
         user = factor(user, levels = rev(user))) %>%
  select(user, Edited = edited, `Posted unchanged` = unedited) %>%
  pivot_longer(-user, names_to = "what", values_to = "n") %>%
  filter(n > 0) %>%
  mutate(what = factor(what, levels = c("Posted unchanged", "Edited")))

pC <- ggplot(c_df, aes(user, n, fill = what)) +
  geom_col(width = 0.75) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5),
            size = LBL - 1, fontface = "bold", colour = "white") +
  coord_flip() +
  scale_fill_manual(values = c("Posted unchanged" = unname(OK["grey"]),
                               "Edited" = unname(OK["orange"]))) +
  scale_y_continuous(breaks = pretty_breaks(), expand = expansion(mult = c(0, 0.06))) +
  labs(title = "C  Comments per user, and which were edited",
       subtitle = "one user accounts for 10 of the 15 edited bodies; 12 of 18 users edited nothing",
       x = NULL, y = "Comments") +
  theme_i() +
  theme(legend.position = "bottom", legend.title = element_blank(),
        axis.text.y = element_text(size = BASE * 0.55))

fig <- (pA / pB) | pC
fig <- fig + plot_annotation(
  title = "Human review of pipeline-generated comments, first 50 days in production",
  subtitle = sprintf("%d comments, 18 users, 34 genes. September carries 35 of the %d and overlaps the Woods Hole comment campaign.", N, N),
  theme = theme(plot.title = element_text(size = BASE * 1.2, face = "bold"),
                plot.subtitle = element_text(size = BASE * 0.62)))

ggsave(file.path(OUT, "implementation_figure.png"), fig,
       width = 22, height = 11, dpi = 300, bg = "white")
ggsave(file.path(OUT, "implementation_panel_A.png"), pA,
       width = 12, height = 5.5, dpi = 300, bg = "white")
ggsave(file.path(OUT, "implementation_panel_B.png"), pB,
       width = 12, height = 6.5, dpi = 300, bg = "white")
ggsave(file.path(OUT, "implementation_panel_C.png"), pC,
       width = 10, height = 9, dpi = 300, bg = "white")

cat(sprintf("Figures in %s/\n", OUT))
