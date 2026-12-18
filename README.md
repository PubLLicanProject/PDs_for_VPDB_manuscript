# LLM-generated gene product descriptions: analysis and figures

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25384965.svg)](https://doi.org/10.5281/zenodo.25384965)

Analysis code and figures for a study of large language model pipelines that draft
**gene product descriptions** from the primary literature, benchmarked against
curator-written descriptions from [VEuPathDB](https://veupathdb.org/).

This repository contains **analysis and figures only**. Descriptions are generated and
scored elsewhere; see *Related repositories* below.

## Repository layout

```
Results/          all analyses, numbered by their place in the paper
                  (see Results/README.txt for the map)
```

Each `Results/` subdirectory carries a `README.txt` covering contents, inputs and how
to run the scripts. Two document themselves differently: `07_Paper_Figures/` in
`MANUAL_STEPS.md`, and `04_User_Comment_Application/` in the per-stage
subdirectories. All paths are relative; run each script from its own directory.

## Which analysis produced which figure

| Figure | Panels from | Assembled by |
|---|---|---|
| Figure 1 | schematic | slide, `07_Paper_Figures/export_slide_figures.py` |
| Figure 2A-D | `01_PipelineComponents/`, `Bronze tier curator scores/` data | `07_Paper_Figures/render_panels_v2.R`, `build_figures_v2.py` |
| Figure 2E | decision tree, `00_Scoring_method_comparison/` thresholds | `07_Paper_Figures/build_figures_v2.py` |
| Figure 3A, 3C, 3D | `03_Commercial_vs_Fine_tuned_large_scale/` | `07_Paper_Figures/render_panels_v2.R`, `build_figures_v2.py` |
| Figure 3B | `Bronze tier curator scores/` | `07_Paper_Figures/render_panels_v2.R`, `build_figures_v2.py` |
| Figure 4A | `04_User_Comment_Application/` | `07_Paper_Figures/render_panels_v2.R`, `build_figures_v2.py` |
| Figure 4B-D | interface screenshots (not distributed) | `07_Paper_Figures/build_figures_v2.py` |
| Supplementary Figure 1 | schematic | slide |
| Supplementary Figure 2A-D | `00_Scoring_method_comparison/` | slide |
| Supplementary Figure 2E-F | `00_Scoring_method_comparison/` | `07_Paper_Figures/render_null_v2.R`, `build_figures_v2.py` |
| Supplementary Figure 3 | `00_archive_early_comparisons/` (A), `02_Optimal_Pipeline_Model_Comparison/` (B-C) | slide |
| Supplementary Figure 4 | `03_.../SUPP_vs_noSUPP/` | slide |
| Supplementary Figure 5 | `04_User_Comment_Application/` | `07_Paper_Figures/render_panels_v2.R`, `build_figures_v2.py` |
| Supplementary Figure 6 | interface screenshots (not distributed) | `07_Paper_Figures/build_figures_v2.py` |
| Supplementary Figure 7 | `03_.../LARGE_SCALE_NOSUPP_VS_FINETUNED/` | slide |

### Figures assembled from slides

Figure 1 and Supplementary Figures 1-4 and 7 were assembled manually in PowerPoint;
the exported slides are in `Results/07_Paper_Figures/slides/` and
`export_slide_figures.py` trims and sizes them. Figure 1 and Supplementary Figure 1
are schematics with no data panels. The other slides use the following plots, all
written by the scripts in this repository (paths under `Results/`; titles and
annotations may have been edited on the slide):

| Panel | Plot | Written by |
|---|---|---|
| Supp. Fig. 2A | `00_Scoring_method_comparison/decision_tree_approach_plots_final/step1_levenshtein_gate.png` | `decision_tree_PD_scoring.R` |
| Supp. Fig. 2B | `00_Scoring_method_comparison/decision_tree_approach_plots_final/step2_biomedbert_gate.png` | `decision_tree_PD_scoring.R` |
| Supp. Fig. 2C | `00_Scoring_method_comparison/decision_tree_approach_plots_final/decision_regions.png` | `decision_tree_PD_scoring.R` |
| Supp. Fig. 2D | `00_Scoring_method_comparison/decision_tree_approach_plots_final/confusion_matrix.png` | `decision_tree_PD_scoring.R` |
| Supp. Fig. 2E-F | `00_Scoring_method_comparison/plots_final_Jun2026/real_vs_B_null_treeA_twostep.png` (on the slide); rebuilt without annotations as `07_Paper_Figures/figures_published/Supplementary_Figure_2EF.png` | `Scoring_correlation_to_Curator_assignments.R`; `render_null_v2.R` |
| Supp. Fig. 3A | `00_archive_early_comparisons/00_2_representative_subset_selection_2025_10_07/out/all_scores_to_date_07_10_25/plots/challenging_papers_identification.png` | `POST_SCORING_REPRESENTATIVE_SET_SELECTION.R` |
| Supp. Fig. 3B | `02_Optimal_Pipeline_Model_Comparison/plots/full_comparison/model_comparison_RPD_sonnet_highlighted.png` | `ScorePlotter_Pipeline_assessment_openroiuter_2025_11_07.R` |
| Supp. Fig. 3C | `02_Optimal_Pipeline_Model_Comparison/plots/full_comparison/match_rates_RPD_by_model.png` | `ScorePlotter_Pipeline_assessment_openroiuter_2025_11_07.R` |
| Supp. Fig. 4A | `03_Commercial_vs_Fine_tuned_large_scale/SUPP_vs_noSUPP/plots/TIER_by_genus.png` | `supplementary_comparison_analysis.R` |
| Supp. Fig. 4B | `03_Commercial_vs_Fine_tuned_large_scale/SUPP_vs_noSUPP/plots/TIER_by_gene_bucket_noSUPP_vs_withSUPP.png` | `tier_by_gene_bucket_comparison.R` |
| Supp. Fig. 4C | `03_Commercial_vs_Fine_tuned_large_scale/SUPP_vs_noSUPP/plots/TAG_by_genus.png` | `SUPP_vs_noSUPP/tag_analysis.R` |
| Supp. Fig. 7A | `03_Commercial_vs_Fine_tuned_large_scale/LARGE_SCALE_NOSUPP_VS_FINETUNED/plots/TIER_by_genus.png` | `finetuned_comparison_analysis.R` |
| Supp. Fig. 7B | `03_Commercial_vs_Fine_tuned_large_scale/LARGE_SCALE_NOSUPP_VS_FINETUNED/plots/TAG_composition_by_direction.png` | `LARGE_SCALE_NOSUPP_VS_FINETUNED/tag_analysis.R` |

Tables are built by
`06_Manuscript_Tables/`; Table S16 comes from `Post_Implementation_Analysis/`.

The figures as submitted are in `Results/07_Paper_Figures/figures_published/`.

## Running the analyses

R 4.5.0 with `tidyverse`, `scales`, `patchwork`, `ggh4x`, `RColorBrewer`, `corrplot`,
`pROC`, `MASS`, `stringdist`, `jsonlite`, `data.table`, `officer`, `flextable`;
Python 3.12 with `pandas`, `numpy`, `openpyxl`, `Pillow`.

Not reproducible from this repository:

- Figure 4B-D and Supplementary Figure 6 need interface screenshots that show a
  contributor's name and are not distributed.
- Scripts that read raw pipeline output (per-call logs and per-pair status JSONs in
  the generation-pipeline repository): `07_Paper_Figures/extract_costs.py` and
  `04_User_Comment_Application/04_2_Results/extract_pipeline_status.py`. Their output
  tables are committed.

## Quality-tier thresholds

Descriptions are classified Gold / Silver / Bronze, plus a `Failed` tier. The gates are
read at runtime from two files in `Results/00_Scoring_method_comparison/`:

- `decision_tree_thresholds.csv`, which carries the confidence intervals and AUCs
  quoted in the paper.
- `decision_tree_thresholds_exact_excluded.csv`, the fit with exact matches removed,
  read by several scripts. The two thresholds (0.5493230174081238 and
  0.9166175127029418) and the Levenshtein interval are identical in both files; only
  the BioMedBERT interval differs.

## Related repositories

| Repository | Role |
|---|---|
| [`PubLLicanProject/VPDB_AI_gene_paper_summary`](https://github.com/PubLLicanProject/VPDB_AI_gene_paper_summary) | retrieval, summarisation, description generation, verification |
| [`PubLLicanProject/NLP_scoring`](https://github.com/PubLLicanProject/NLP_scoring) | normalisation and similarity metric implementations |
| **This repository** | analyses and figures for the paper |

## Data in this repository

The VEuPathDB product-description export used for the scope taxonomy is included
gzip-compressed, as
`Results/04_User_Comment_Application/04_1_Scope/uninformative_PDs.tsv.gz` (79 MB;
786 MB uncompressed). Decompress it in place before running `build_scope_inputs.R`.

Not distributed:

- **Contributor names.** The deployment comment records are pseudonymised, `user_01`
  to `user_18`. Author name, organisation and user-ID columns are blanked but kept.
  This covers `user_comments_full.tsv`, the fetched-comment subset, and the
  `Made by` column of `all_user_comments_with_pmid.tsv`. Names inside the comment text
  are left intact.
- **Interface screenshots** (`Results/07_Paper_Figures/assets/`).
- **Fine-tuning code.** The fine-tuned model in Supplementary Figure 7 was trained by
  a co-author and its code is held separately. Its scored output is included.

## Licence

Code (the `.R` and `.py` scripts) is released under the MIT License, and data (tables,
figures and text files) under CC BY 4.0; see `LICENCE`. The curated product descriptions
and user-comment records are derived from VEuPathDB and redistributed with the agreement
of the VEuPathDB team; please credit VEuPathDB as the source when reusing them.

## Citation

If you use this repository, please cite the paper (citation to follow on publication)
and the archived release on Zenodo: version 1.0.0, https://doi.org/10.5281/zenodo.25384966
(all versions: https://doi.org/10.5281/zenodo.25384965).
