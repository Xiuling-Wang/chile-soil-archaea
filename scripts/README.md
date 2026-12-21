# Historical script map

See the [journal figure guide](../journal_figures/README.md) for the current article. These scripts also provide data preparation and tree-grouping functions for that workflow.

Run scripts from the repository root. Historical numbers in filenames record
development chronology and do not define the current figure order.

Recommended dependency order:

1. `13_submission_statistics.R`
2. `97_round48_paired_concordance_and_control_sensitivity.R`
3. `101_Fig3_concordance_divergence_round50.R`
4. `104_round55_profile_read_share_offsets.R`

The diversity panel is **Fig. S3** in the article. Its stored alpha-diversity input is included. The tree in **Fig. S5** is drawn by [trees.R](../journal_figures/trees.R).
Other figure and audit scripts can be run independently from the processed
inputs documented in the top-level README.

The Round03 public set contains 12 figure scripts and nine additional analysis
or sensitivity scripts. Local manuscript-packaging utilities are not included
because they operate on author files rather than scientific data.
