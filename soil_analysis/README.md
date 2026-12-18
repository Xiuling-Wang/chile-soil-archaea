# Chapter 3 · Archaeal communities and soil properties

## Run from the repository root

Download `Tables_B1-B6_Archaea.xlsx` from [Zenodo 1.1.3](https://doi.org/10.5281/zenodo.25375336). `SUPP` must point to the folder containing the downloaded files. Set `OUT` to a separate results directory. The script checks the calculated tables against the release and records the R session.

Tested with R 4.5.1, vegan 2.7-2, permute 0.9-8, rdacca.hp 1.1-1 and readxl 1.4.5.

```sh
SUPP="/path/to/supplementary_materials"
OUT="results_archaea"
Rscript --vanilla soil_analysis/run.R "$SUPP" "$OUT"
```

Keep [the 202-read table](../data/arc_60cm_202rare/asv_202.txt) in its repository location. The script matches the 95 library IDs to the paired soil table, then analyses iDNA and eDNA separately.

## Calculations and checks

- **Table B1.** Check all 60 soil records, both molecular identifiers, pit and layer, depth midpoint and 18 soil properties. The five layers extend from 0 to 60 cm.
- **Table B3 and Figure 16.** Calculate Bray–Curtis dissimilarities from Hellinger-transformed counts. The dbRDA uses ten soil properties and 9,999 within-pit permutations. Depth is examined in the stratified analysis. The complete cases include 45 of 49 iDNA and 41 of 46 eDNA libraries, covering eleven pits per DNA pool. Bonferroni adjustment covers ten marginal tests per pool.
- **Table B3A** reports the adjusted R² of each dbRDA model (0.3835 and 0.3854). **Table B3B** partitions the corresponding `capscale` totals (0.3819 and 0.3846). The script saves both denominators along with the individual contributions, scores and vectors.
- **Table B5.** Spearman correlations use the archaeal share of prokaryotic sequences before rarefaction and matched observations of total C, total N or C:N. The 30 tests cover all sites together and each site separately in both DNA pools.

### Soil measurements

The released `inputs/soil.tsv` contains one row per soil with paired iDNA and eDNA keys. A blank measurement denotes a missing observation. The site code NA denotes Nahuelbuta. Its historical sample IDs retain NB. The depth midpoint and layer limits are in cm. Conductivity is reported in µS, moisture and elemental concentrations in percent, and ammonium and nitrate in mg N per kg. For extraction codes and units see Tables B1 and C1A.

At Santa Gracia (SG), pH and conductivity follow the depth register. Total C, total N and their ratio follow the reconstructed combustion series. In the archived metadata the corrected fields map to layer `13 − depth_order` within a pit and DNA pool. This mapping precedes depth selection. DNA identifiers, layer labels and other assays keep their original correspondence. The analytical table excludes soil phosphorus concentrations and ratios derived from them.

For an independent reconstruction, use the [pinned 2024 metadata](https://github.com/Xiuling-Wang/chile-soil-archaea/blob/c9d29a18e5276762728497a8f25d0c92988eab6e/data/env_2024.csv) and the optional command below. Only the original archived file is accepted. The distributed table already has the corrected layer order.

```sh
Rscript --vanilla soil_analysis/soil.R /path/to/env_2024.csv archaea reproduced_soil.tsv
```

## Additional summaries

`Site_depth_coverage.tsv` reports the number of contributing libraries, same-soil pairs and mean archaeal proportions for each site and depth. `Archaeal_shares.tsv` compares the two pools within each soil, both for all 60 soils and for the 39 pairs used in the community analyses. Positive differences indicate a higher proportion in eDNA. Differences are in percentage points.

The denominator for Table B1 is the sum of archaeal and bacterial reads before rarefaction. The archived `NON_ARCHAEAL_TOTAL` row combines bacterial, unassigned and eukaryotic reads. The two counts in `inputs/outside_domains.tsv` remove the latter two categories from each library total. The included table is sufficient to run the analysis. Given the original count matrix before aggregation, `Rscript --vanilla soil_analysis/prepare_totals.R /path/to/file_A.txt totals.tsv` reproduces these columns using only the 120 library IDs in `inputs/soil.tsv`.

## B6 · Archaeal classes

Table B6 reports the composition of archaeal reads within each retained library. The script reconstructs the four class percentages from the archived counts, compares Nitrososphaeria across 11 paired La Campana soils under the original and five filtered conditions, and counts Bathyarchaeia detections in each pool in the Nahuelbuta subsoil. Table B1 uses the proportion of archaeal reads among prokaryotic reads.

## Supporting measurements

The calculation uses data/file_A.txt, the site, profile and depth keys in inputs/soil.tsv and the read exclusions in inputs/outside_domains.tsv. The paired counts are 50/60 overall and 37/39 after the 202-read cutoff. Taxon_library and Taxon_means use unrarefied counts within the retained libraries. LC_genera ranks named genera before and after exclusion of ASVs detected in any of the 27 negative controls.

Run with Python 3.9 or later from the repository root. The script writes TSV files in the output directory.

```sh
python3 soil_analysis/support.py "$OUT"
```
