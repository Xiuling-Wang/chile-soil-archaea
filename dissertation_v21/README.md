# Chapter 3 code for dissertation V21

Run from the repository root using R. Table B2 uses vegan and reads the existing 202-read count matrix and sample metadata in `data/`. Table B5 uses readxl and reads the public Appendix B workbook from [Zenodo 1.0.8](https://doi.org/10.5281/zenodo.24613367).

```sh
Rscript dissertation_v21/profile_synchronized_permanova.R table_b2_profile.tsv
Rscript dissertation_v21/archaeal_proportion_spearman.R /path/to/Tables_B1-B5_Archaea.xlsx table_b5_spearman.tsv
```

- The profile-synchronized PERMANOVA holds each site × profile × depth pair fixed. Within each profile, all retained pairs in that profile swap DNA-pool labels together. The 12 profiles give 4,096 assignments including the observed assignment. The Table B2 result reproduced the reported R², pseudo-F and exact p = 0.02099609375.
- The Table B5 entry uses the 60 horizons in Table B1 and pairs available soil values with the retained archaeal sequence proportions by pool. Its 15 rows matched the released workbook, including the sample sizes, Spearman coefficients and p-values.

Both analyses ran under R 4.5.1. The pre-existing analysis and October figure code are available in the root repository and the [October snapshot](https://github.com/Xiuling-Wang/chile-soil-archaea/tree/thesis-sync-2026-10-23). Appendix B on Zenodo is the source for the current figure exports. The final R1 layout routines require frozen intermediate files external to this repository.
