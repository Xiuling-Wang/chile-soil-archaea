# Chapter 3 · Archaeal communities and soil properties

## Run from the repository root

Download `Tables_B1-B5_Archaea.xlsx` from [Zenodo 1.1.0](https://doi.org/10.5281/zenodo.25267223). `SUPP` must point to the folder containing the unzipped files. Set `OUT` to a separate results directory. The script checks the calculated tables against the release and records the R session.

Tested with R 4.5.1, vegan 2.7-2, permute 0.9-8, rdacca.hp 1.1-1 and readxl 1.4.5.

```sh
SUPP="/path/to/V95_Supplementary_Materials"
OUT="results_v95_archaea"
Rscript --vanilla dissertation_v95/run.R "$SUPP" "$OUT"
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
Rscript --vanilla dissertation_v95/soil.R /path/to/env_2024.csv archaea reproduced_soil.tsv
```
