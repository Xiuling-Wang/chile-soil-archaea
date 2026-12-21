# Journal figures

Figures 1–4 and S1–S6 follow the *Applied Soil Ecology* proof. The corresponding dissertation figure numbers are 13–16 and B1–B6. Supplementary tables follow a separate numbering scheme.

## Run with the public data

From the repository root, choose an output folder outside the checkout.

```sh
python3 -m pip install PyMuPDF==1.28.2 numpy==2.4.6 Pillow fonttools
Rscript --vanilla -e 'install.packages(c("ggplot2","ape","tidyverse","vegan","patchwork","RColorBrewer"),repos="https://cloud.r-project.org")'
python3 journal_figures/render.py --out ../archaea-plots
```

This command generates **S1, S4, S5 and S6** and the **1B profiles, 2B tree and S2A rarefaction curves**. It also writes the tables for the plotted layers. The original map and authored vector assemblies for Figs. 1–3, S2 and S3 require local artwork. The full author layout also uses saved model outputs and exact device-specific symbols. These files and the image reference digests are kept outside this repository. The public render of S1 uses native R output. S6 uses the symbol shapes and ASV order from the earlier public vector input. Device rounding can change the edges of these symbols.

The reference environment used Python 3.12, PyMuPDF 1.28.2, NumPy 2.4.6, R 4.6.2, ggplot2 4.0.5, ape 5.8-1, tidyverse 2.0.0, vegan 2.7-8, patchwork 1.3.2 and RColorBrewer 1.1-3. R needs Cairo and Helvetica. The typesetting code uses locally installed Arial in four styles. Set `FIGURE_FONTS` to the directory of TTF files if necessary. The renderer also recognises Liberation Sans. Font substitutions can affect line breaks and positions.

## Figure 4

[fig4.py](fig4.py) reads previously saved results. To include Fig. 4, add `--models /path/to/model-tables` to the command above. To generate those tables independently, install the [soil analysis dependencies](../soil_analysis/README.md) and run the following optional analysis. This step fits the models and runs permutation tests.

```sh
Rscript --vanilla journal_figures/model_layers.R ../archaea-model-tables
python3 journal_figures/render.py --models ../archaea-model-tables --out ../archaea-plots
```

[model_layers.R](model_layers.R) calls the [soil model implementation](../soil_analysis/models.R) using the [paired soil data](../soil_analysis/inputs/soil.tsv). It uses the revised Santa Gracia depths and excludes soil phosphorus. The ten predictors determine the fitted model. Depth determines the point shading. Permutations are restricted within profiles.

- `models.csv` gives the overall statistics and constrained axis fractions for A and B. The site and biplot CSVs supply point and arrow positions.
- `partition.csv` gives the ranks and shares of partitioned adjusted R² for C and D. The partitioning and dbRDA denominators are described in the [analysis notes](../soil_analysis/README.md).
- `marginal.csv` supplies the raw and Bonferroni-adjusted marginal probabilities in Table S3B. An asterisk denotes adjusted *p* < 0.05 within a DNA pool. It refers to the test of that predictor conditional on the others.

## Figure sources

| Figure | Renderer and input | What to check |
| --- | --- | --- |
| 1 | [layers.R](layers.R) and [panels.py](panels.py) use the [read fractions](../analysis/reframed_figures/candidates/Fig1_V8_frame_aligned_source.csv) and the original map and profile artwork. | Panel B places 95 observations on a square-root axis. Eight mean profiles join the five depth intervals in order. The axis leaves room for the rightmost NA point. |
| 2 | [panels.py](panels.py) sets the taxonomic key for A. [trees.R](trees.R) draws B from the phylogeny, annotations and pre-rarefaction counts. | A uses “Taxonomic group” and “Thermoplasmatota (other members)”. The tree shows abundant Crenarchaeota, including grouped tips. |
| 3 | [fig3.py](fig3.py) lays out the original paired-community panels. | The AZ label clears the points. The two panels retain their scale, with the DNA pool key aligned to the left frame. |
| 4 | [fig4.py](fig4.py) and [canvas.py](canvas.py) plot saved scores, arrows, model summaries, partition shares and marginal tests. | A and B show the model statistics inside the frames. C and D show the ten properties in Table S3B with Bonferroni significance marks. Conductivity is written in full. |
| S1 | [composition.R](composition.R) draws the phylum and genus panels. [panels.py](panels.py) sets depth labels and the genus key. | Both vertical axes show soil depth. The displayed genus is *Nitrosocosmicus*. The original taxonomy identifiers are retained in the input. |
| S2 | [composition.R](composition.R) draws the 95 rarefaction curves and positions the 202-read label. [panels.py](panels.py) retains B and sets the two keys. | A uses line type for DNA pool. B uses colour for the 500-read sensitivity subset. |
| S3 | [panels.py](panels.py) crops the original diversity artwork. [Diversity script](../scripts/95_Fig3_crossdomain_diversity_round47.R). | The diversity panels retain their original data and labels. The caption is separate. |
| S4 | [trees.R](trees.R) uses the complete Crenarchaeota panel. | The full tree uses the same bubble and bootstrap scales as Fig. 2B. |
| S5 | [trees.R](trees.R) uses the Thermoplasmatota and Nanoarchaeota panel. | Repeated phylum placeholders are unclassified at class and order. |
| S6 | [layers.R](layers.R) and [figS6.py](figS6.py) use the count table, taxonomy and [site-by-pool means](../release_2026-10-23/inputs/S6_site_pool_values.csv). | Symbols in the size key and matrix share an outline width. Asterisks flag ASVs detected in control libraries. |

**Reading the trees.** In Fig. 2B, S4 and S5, pale dashed lines connect reference sequences to their source and, where available, their functional annotation. The lines stop before neighbouring bubbles. Only study ASV rows carry abundance bubbles and sample counts. The eight site and DNA pool labels align with the bubble centres. The “Samples detected” and “Functional annotation” headings are offset slightly to the right for clearance. Each reference-source key lists its categories in one column.

**Tree keys.** Fig. 2B, S4 and S5 share one abundance scale and a bootstrap key. Open circles represent zero. The renderer writes ASV memberships, symbol sizes and support values to `*_marks.csv` and `*_nodes.csv`. The source site code NB is displayed as NA for Nahuelbuta.

## Author layout and visual validation

With the external author bundle on disk, run the following command. This mode reads the saved fits and does not run a new model.

```sh
python3 journal_figures/render.py --assets /path/to/author-bundle --out ../author-plots --layers --check
```

The bundle has an `inputs/` folder containing the six pre-layout vector sources (1, 2A, 3, S1, S2 and S3), Fig. 4 model CSVs and S6 symbol geometry. The `--layers` option redraws S1 and S2A from counts and checks the path bounds, styles and text against the archived Cairo layers. The final assembly uses those fixed layers for consistent line endings and font rendering.

The `--check` option reads an external `reference.json` and compares decoded RGB pixels. Main figures are rendered at four pixels per PDF point. Supplementary figures are checked at their actual embedded dimensions, allowing for the blank header and slot heights of S4 and S5. Creation dates and PDF compression do not affect the comparison.
