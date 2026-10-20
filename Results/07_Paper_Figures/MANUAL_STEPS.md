# Building the figures

Four main figures and seven supplementary ones. The submitted files are in
`figures_published/`. Run every step from this directory.

## Run order

| # | Run | Produces |
|---|---|---|
| 1 | `Rscript render_panels_v2.R` | plot panels for Figures 2A-D, 3, 4A and Supplementary Figure 5, into `panels_v2/` |
| 2 | `Rscript render_null_v2.R` | Supplementary Figure 2E-F panels, into `panels_v2/` |
| 3 | `py build_interface_figure.py` | `assets/user_interface.png` from the interface screenshots |
| 4 | `py build_figures_v2.py` | Figures 2, 3, 4 and Supplementary Figures 2E-F, 5, 6 |
| 5 | `py export_slide_figures.py` | Figure 1 and Supplementary Figures 1-4 and 7, from `slides/` |

Steps 4 and 5 write to `../../EDITS_ONLY/figures_v2/`; steps 1, 2 and 4 also write
per-panel component files to `../../EDITS_ONLY/figure_components/`. Neither folder
is committed. Rebuilt figures are byte-identical to `figures_published/`.

Figure 1 and Supplementary Figures 1-4 and 7 were assembled manually in PowerPoint.
The plot used for each of their panels, and the script that writes it, is listed in
`../../README.md` under *Figures assembled from slides*. `slides/` holds the exported
slides; `export_slide_figures.py` trims them and sizes them to 2126 px wide:

| Figure | Source in `slides/` |
|---|---|
| Figure 1 | `Figure_1_final.png` |
| Supplementary Figure 1 | `Slide2.PNG` |
| Supplementary Figure 2 | `Slide5.PNG` (panels E-F also rebuilt as `Supplementary_Figure_2EF.png`) |
| Supplementary Figure 3 | `Slide4.PNG` |
| Supplementary Figure 4 | `Slide6.PNG` |
| Supplementary Figure 7 | `Slide8.PNG` |

The tables behind Figure 3C and 3D (`bronze_panels/*.csv`) are written by
`../03_Commercial_vs_Fine_tuned_large_scale/for_manual_review/regenerate_bronze_panels.R`.

## Not reproducible from this repository

The interface screenshots in `assets/` are not distributed (they show a
contributor's name). Without them step 3 cannot run, and step 4 skips Figure 4 and
Supplementary Figure 6.

## Supporting analyses

| Script | Produces |
|---|---|
| `gene_level_counts.py` | the gene-level counts behind Figure 4A and Table S13 |
| `extract_costs.py`, `plot_costs.R` | Table S15, as `cost_table_for_editor.csv`. `extract_costs.py` reads pipeline run logs that are not in this repository; its outputs, `cost_*.csv`, are |
| `paper_age_vs_openaccess.py` | the open-access rate by publication period. Publication years are cached in `pubmed_years.csv`; three PMIDs have no year there, so the script queries NCBI for them and needs internet access |

## Conventions

Every figure is 180 mm wide at 300 dpi, which is 2126 px. Plot panels use
`base_size >= 20` with on-plot labels at `>= 6`.

Two panels are drawn in code: Figure 2E (`decision_tree()`) and Figure 4C
(`review_card()`), both in `build_figures_v2.py`.

`set.seed(2026)` in `render_panels_v2.R` makes the jittered panels reproducible.
`build_figures_v2.py` loads Arial from `C:/Windows/Fonts/`; on other systems it
falls back to PIL's default font, so the assembled figures will not match.
