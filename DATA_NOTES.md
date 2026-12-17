# Processed data notes

## Main archaeal inputs

- `data/arc_60cm_202rare/asv_202.txt`: 202-read rarefied archaeal ASV table
  used for the primary community analyses.
- `data/arc_unrarefild/ASV_Arc_200cm_delete_less200.txt`: pre-rarefaction
  archaeal count table.
- `data/arc_100_202rarefild/tax_202.txt`: SILVA v138 taxonomy used by the
  retained archaeal ASVs.
- `data/env_2024.csv`: fraction-library metadata and environmental variables.
- `data/tree arch/Tree archaea 1.tree`: Newick tree used by the phylogenetic
  panels. RAxML/ARB console logs and personal filesystem paths were removed.

## Scope-reduced total-library table

The archived source `file_A.txt` contained 60,654 ASV rows from all prokaryotic
libraries. The public `data/file_A.txt` contains:

- 1,166 unchanged archaeal ASV rows;
- one `NON_ARCHAEAL_TOTAL` row containing the per-library sum of 59,488
  non-archaeal ASV rows;
- the original 320 biological-library columns, 27 negative/no-template
  control columns, and six positive-control columns.

The aggregate preserves total reads and all archaeal sequences. For archaeal proportions among prokaryotes, use [the soil analysis](soil_analysis/README.md) to subtract unassigned and eukaryotic reads from the total in each of the 120 libraries. Earlier scripts that divide by the full library total use a slightly different denominator.

## Companion bacterial inputs

`data/companion_bacteria/processed/bac_200_9435rarefild/` contains only the two
tables used for the descriptive, sample-matched cross-domain trajectories in
Fig. S5. They are not used for the archaeal hypothesis tests.

## Provenance

Raw sequence data are archived at ENA under PRJEB73502. Hashes for the original release are listed in `REPRODUCIBILITY_MANIFEST.tsv`.

