#!/usr/bin/env Rscript
# Dissertation Table B5. Sequence proportions and soil covariates come from Table B1.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L || !file.exists(args[1]) || file.exists(args[2])) {
  stop("Usage: Rscript dissertation_v21/archaeal_proportion_spearman.R <Tables_B1-B5_Archaea.xlsx> <new-output.tsv>", call. = FALSE)
}
soil <- readxl::read_excel(args[1], sheet = "Table B1", range = "A3:AI63",
                          col_types = c("text", rep("guess", 34)))
variables <- c("Total C" = "Total C (%)", "Total N" = "Total N (%)", "C:N" = "C:N")
pools <- c("iDNA" = "iDNA archaeal sequence proportion (%)",
           "eDNA" = "eDNA archaeal sequence proportion (%)")
sites <- c("All sites", "AZ", "SG", "LC", "NA")
stopifnot(nrow(soil) == 60L, all(c("Site", variables, pools) %in% names(soil)),
          all(sites[-1] %in% soil$Site))

results <- lapply(sites, function(site) {
  subset <- if (site == "All sites") soil else soil[soil$Site == site, ]
  do.call(rbind, lapply(names(variables), function(variable) {
    x <- subset[[variables[[variable]]]]
    one_pool <- function(pool) {
      y <- subset[[pools[[pool]]]]
      keep <- complete.cases(x, y)
      test <- cor.test(x[keep], y[keep], method = "spearman")
      c(n = sum(keep), rho = unname(test$estimate), p = test$p.value)
    }
    i <- one_pool("iDNA")
    e <- one_pool("eDNA")
    data.frame(site, variable, i_n = i[["n"]], i_rho = i[["rho"]], i_p = i[["p"]],
               e_n = e[["n"]], e_rho = e[["rho"]], e_p = e[["p"]])
  }))
})
write.table(do.call(rbind, results), args[2], row.names = FALSE, sep = "\t", quote = FALSE)
