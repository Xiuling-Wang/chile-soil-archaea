# Chilean soil archaea: paired iDNA/eDNA communities

Analysis code and processed data for **“Soil archaeal communities in intra- and extracellular DNA share broad regional patterns but diverge locally along the Chilean Coastal Cordillera.”** The study compares operational iDNA and eDNA pools across four sites and five soil depths.

## Journal figures · Applied Soil Ecology

The [figure guide](journal_figures/README.md) maps **Figures 1–4 and S1–S6** to their current plotting code. Run [render.py](journal_figures/render.py) from the repository root. It can draw the public layers from processed counts, the phylogeny and existing artwork. The complete proof layout uses additional author files kept outside the repository. The guide lists the inputs and checks for each mode.

[Fig. 2B and Figs. S4–S5](journal_figures/trees.R) use the same tree layout. Pale dashed lines link reference sequences to their sources and annotations. The labelled bubble columns and sample counts refer to the study ASVs.

```sh
python3 journal_figures/render.py --out ../archaea-plots
```

For **Fig. 4 and Table S3**, use the [soil analysis](soil_analysis/README.md) and the [Fig. 4 renderer](journal_figures/fig4.py). These use the revised Santa Gracia depth assignments and exclude soil phosphorus. The original environmental table supports the older analyses. The tree panels use its sample and group identifiers.

## Soil analyses · Chapter 3

- [Soil analysis code](soil_analysis/README.md) provides the [paired soil data](soil_analysis/inputs/soil.tsv), ten-property models for Figure 16 and Table B3, and archaeal sequence proportion correlations for Table B5. Depth is analysed separately. The tables use revised Santa Gracia depth assignments and exclude soil phosphorus measurements and ratios.
- [Zenodo 1.1.4](https://doi.org/10.5281/zenodo.25438294) provides **Tables B1–B6** and **Protocol B1**. See [site and depth contrasts](soil_analysis/archaeal_pool_contrasts.R) for B2A. Table B6 reports taxon abundances in 95 libraries and control-filter sensitivity. The combined means weight each retained library equally. The supplementary figures appear in the dissertation. See also [all data releases](https://doi.org/10.5281/zenodo.23192642).
- [ENA PRJEB73502](https://www.ebi.ac.uk/ena/browser/view/PRJEB73502) contains the amplicon reads.

## Journal analyses and earlier dissertation code

[The paired tests](dissertation_v21/README.md) include the profile-synchronized test in Table B2. The journal tables are numbered S1–S5. The dissertation uses B1–B5 for the corresponding topics and adds B6. The [October layout guide](release_2026-10-23/README.md) describes the figure snapshot. The original `data/env_2024.csv` and journal scripts remain available for reproduction of the earlier analyses. Use `soil_analysis/run.R` for the revised soil models.

Run commands from the repository root. The main analysis backbone is:

```bash
Rscript scripts/13_submission_statistics.R
Rscript scripts/97_round48_paired_concordance_and_control_sensitivity.R
```

The first script creates the core diversity and community summaries. The
second reconstructs the 39 complete iDNA/eDNA horizon pairs, paired-community
concordance, pair-restricted DNA-pool test, and conservative negative-control
sensitivity analyses. Other analysis scripts are independent audits or use
the same processed inputs.

## Historical figure map · October 2026

For the current article, use the [journal figure guide](journal_figures/README.md).

| Manuscript label | Scientific role | Script(s) |
| --- | --- | --- |
| Fig. 1 | Site context and sampling design | `100_Fig1_frame_aligned_v10.R` |
| Fig. 2 | Class composition and Crenarchaeota phylogeny | `87_Fig2_tree_readability_round45.R`, sourcing `24_...R` and `22_...R` |
| Fig. 3 | Procrustes concordance and archaeal read-share comparison | `101_Fig3_concordance_divergence_round50.R`, after `97_...R` |
| Fig. 4 | dbRDA and hierarchical partitioning | `30_Fig4_dbRDA_plus_HP.R` |
| Fig. S1 | Phylum/genus composition | `33_SI_taxonomic_composition_phylum_genus.R` |
| Fig. S2 | Rarefaction and 500-read sensitivity | `32_SI_QC_rarefaction_plus_500sensitivity.R` |
| Fig. S3 | Archaeal diversity and descriptive cross-domain trajectories | `95_Fig3_crossdomain_diversity_round47.R`, after `13_...R` |
| Figs. S4–S5 | Complete phylogenetic tracks | `22_legacy_tree_refmeta_phylum_panels.R` |
| Fig. S6 | 42-ASV halophile/methanogen context across sites and DNA pools | `release_2026-10-23/render_s6.py`; supplied site-by-pool values |

Several script filenames retain historical figure numbers. The submitted
manuscript has four main and six supplementary figures, not seven supplements.
The map above identifies scripts from the historical plotting workflow. Historical ASV-overlap and profile-offset audit scripts
remain in the repository but are not current supplementary figure labels.

To reproduce historical house-style plot variants (before final author layout):

```bash
ROUND48_HOUSESTYLE_OUTPUT=1 ROUND48_FIG2_HOUSESTYLE_V3=1 \
  Rscript scripts/87_Fig2_tree_readability_round45.R
ROUND48_HOUSESTYLE_OUTPUT=1 ROUND48_FIG4_HOUSESTYLE_V2=1 \
  Rscript scripts/30_Fig4_dbRDA_plus_HP.R
ROUND48_HOUSESTYLE_OUTPUT=1 Rscript scripts/33_SI_taxonomic_composition_phylum_genus.R
ROUND48_HOUSESTYLE_OUTPUT=1 Rscript scripts/32_SI_QC_rarefaction_plus_500sensitivity.R
ROUND48_HOUSESTYLE_OUTPUT=1 ROUND48_FIGS45_HOUSESTYLE_V4=1 \
  Rscript scripts/22_legacy_tree_refmeta_phylum_panels.R
ROUND48_HOUSESTYLE_OUTPUT=1 Rscript scripts/95_Fig3_crossdomain_diversity_round47.R
ROUND48_HOUSESTYLE_OUTPUT=1 ROUND48_FIGS3_HOUSESTYLE_V2=1 \
  Rscript scripts/68_FigS3_iDNA_eDNA_ASV_overlap.R
```

Fig. 1 retrieves Natural Earth terrain assets when they are not already
cached, so its first run requires network access. The statistical analyses and
the other figures use repository data only.

## Analysis and sensitivity scripts

| Script | Role |
| --- | --- |
| `13_submission_statistics.R` | Alpha diversity, composition, PERMANOVA, and dbRDA summaries |
| `36_reviewer2_transparency_tables.R` | Coverage and complete-case retention audit |
| `44_restricted_permutation_audit.R` | Pair-restricted permutation sensitivity |
| `61_profile_level_indval_audit.R` | Profile-level indicator-ASV analysis |
| `62_design_aware_site_depth_audit.R` | Site and within-profile depth sensitivities |
| `65_unrarefied_composition_and_aitchison_audit.R` | Unrarefied composition and robust-Aitchison sensitivity |
| `79_round40_reporting_audit.R` | Dispersion, rare-ASV, and descriptive reporting checks |
| `81_round41_negative_control_transparency.R` | Negative-control and raw-to-pre-rarefaction provenance audit |
| `97_round48_paired_concordance_and_control_sensitivity.R` | Current paired analysis and control-filter sensitivity backbone |
| `161_round92_LC_control_filter_class_sensitivity.R` | La Campana class-composition sensitivity |

## Repository layout

```text
journal_figures/                 current article plotting code and validation
scripts/                         earlier analyses and plotting dependencies
data/                            processed count, taxonomy, metadata, and tree inputs
analysis/reframed_figures/       fixed Fig. 1 source data
analysis/submission_statistics/  fixed alpha-diversity source for current Fig. S3
analysis/tree_audit/             ASV and reference-tip annotations
analysis/reproducibility/        recorded R session information
figures/                         generated outputs (created by scripts)
release_2026-10-23/              earlier vector-layout recipes and frozen inputs
```

The canonical rarefied table is
`data/arc_60cm_202rare/asv_202.txt`. The same file at repository root is a
historical compatibility duplicate. `scripts/00_config.R` and
`scripts/15_iDNA_eDNA_paired_composition_similarity.R`, if present in the
repository history, are not part of the Round03 analysis map above.

## Design and interpretation contract

- Independent soil profiles/pits are the biological replicates.
- Paired fraction comparisons use the explicit `site × pit × depth` key.
- The retained archaeal dataset contains 95 fraction libraries; 39 horizons
  have one iDNA and one eDNA library.
- The profile-aware sequence-proportion analysis uses 12 profile means for
  inference; horizon pairs remain descriptive display units.
- Environmental predictors in the dbRDA/hierarchical-partitioning analysis
  are correlated. Contributions are model-dependent, not isolated causal
  effects.
- The control filter is a deliberately conservative sensitivity analysis, not
  a contaminant classification and not a replacement primary pipeline.

## Software

The frozen release was parsed with R 4.5.1. Required packages across the
scripts include `ape`, `cowplot`, `dplyr`, `ggplot2`, `ggrepel`, `ggtree`,
`grid`, `gridGraphics`, `gtable`, `indicspecies`, `patchwork`, `permute`,
`purrr`, `rdacca.hp`, `readr`, `rnaturalearth`, `rnaturalearthdata`, `scales`,
`sf`, `stringr`, `terra`, `tibble`, `tidyr`, `tidyverse`, and `vegan`.
Recorded session information is in
`analysis/reproducibility/round48_R_session_info.txt`.

## Public-release notes

`data/file_A.txt` is a scope-reduced table constructed for this archaeal
manuscript. It preserves all 1,166 archaeal ASV rows and their counts exactly.
The 59,488 non-archaeal ASV rows are represented by one
`NON_ARCHAEAL_TOTAL` row, preserving the total number of reads in
each library. For the archaeal share of prokaryotic sequences, the soil analysis subtracts unassigned and eukaryotic reads from these totals. See `DATA_NOTES.md` for validation details.

Personal filesystem paths, workstation logs, and the original person-named
tree filename were removed from the public release. Scientific sample IDs,
site labels, and site coordinates remain because they are analysis variables,
not personal identifiers. The historical file inventory is in
`REPRODUCIBILITY_MANIFEST.tsv`. The [soil analysis manifest](soil_analysis/SHA256SUMS.txt) records the [earlier snapshot](https://github.com/Xiuling-Wang/chile-soil-archaea/tree/960320f16aed219564f8c5b762a2f9d0eef38c98). Verify the manifest at that revision. The documentation and supporting measurements script have since changed.

The separate Zenodo dataset carries its own licence. No repository-wide licence has been declared here.

## Supporting measurements

Archaeal proportions, taxonomic summaries and control sensitivity (Tables B1 and B6). See [reproduction instructions](soil_analysis/README.md#supporting-measurements).
