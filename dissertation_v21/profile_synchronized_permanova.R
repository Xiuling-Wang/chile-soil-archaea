#!/usr/bin/env Rscript
# Dissertation Table B2, block A. All paired horizons in a soil profile swap together.
suppressPackageStartupMessages(library(vegan))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || file.exists(args[1])) {
  stop("Usage: Rscript dissertation_v21/profile_synchronized_permanova.R <new-output.tsv>", call. = FALSE)
}
output <- args[1]
counts <- as.matrix(read.delim("data/arc_60cm_202rare/asv_202.txt", row.names = 1, check.names = FALSE))
metadata <- read.csv("data/env_2024.csv", stringsAsFactors = FALSE, na.strings = "")
stopifnot(ncol(counts) == 95L, all(colSums(counts) == 202L),
          !anyDuplicated(metadata$sample_id), all(colnames(counts) %in% metadata$sample_id))
metadata <- metadata[match(colnames(counts), metadata$sample_id), ]
metadata <- metadata[metadata$depth < 60 & metadata$dna_type %in% c("iDNA", "eDNA"), ]
metadata$dna_type <- factor(metadata$dna_type, levels = c("iDNA", "eDNA"))
metadata$profile <- paste(metadata$site, metadata$pit, sep = "_")
metadata$pair_id <- paste(metadata$profile, metadata$depths_cm, sep = "_")
pair_counts <- table(metadata$pair_id, metadata$dna_type)
pair_ids <- rownames(pair_counts)[pair_counts[, "iDNA"] == 1 & pair_counts[, "eDNA"] == 1]
meta <- metadata[metadata$pair_id %in% pair_ids, ]
meta$pair_id <- factor(meta$pair_id)
meta <- meta[order(meta$pair_id, meta$dna_type), ]
profiles <- sort(unique(meta$profile))
stopifnot(length(pair_ids) == 39L, length(profiles) == 12L, nrow(meta) == 78L)

# Each row of the explicit permutation matrix selects one set of profiles
# whose paired labels are exchanged. vegan includes the identity as observed.
choices <- as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), length(profiles))))
choices <- choices[rowSums(choices) > 0, , drop = FALSE]
other_pool <- ifelse(meta$dna_type == "iDNA", "eDNA", "iDNA")
mate <- match(paste(meta$pair_id, other_pool, sep = "/"),
              paste(meta$pair_id, meta$dna_type, sep = "/"))
index <- seq_len(nrow(meta))
profile_index <- match(meta$profile, profiles)
permutations <- t(apply(choices, 1, function(swap) ifelse(swap[profile_index], mate, index)))
stopifnot(!anyNA(mate), all(meta$pair_id[mate] == meta$pair_id),
          all(meta$dna_type[mate] != meta$dna_type), nrow(permutations) == 4095L)

paired_counts <- counts[, meta$sample_id, drop = FALSE]
paired_counts <- paired_counts[rowSums(paired_counts) > 0, , drop = FALSE]
community <- decostand(t(paired_counts), method = "hellinger")
fit <- adonis2(community ~ pair_id + dna_type, data = meta, method = "bray",
               permutations = permutations, by = "margin")
term <- fit["dna_type", ]
result <- data.frame(
  pairs = length(pair_ids), profiles = length(profiles), assignments = nrow(permutations) + 1L,
  df = term$Df, sum_of_squares = term$SumOfSqs, R2 = term$R2, pseudo_F = term$F,
  p = term[["Pr(>F)"]]
)
write.table(result, output, row.names = FALSE, sep = "\t", quote = FALSE)
