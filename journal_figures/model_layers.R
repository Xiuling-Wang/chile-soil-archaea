#!/usr/bin/env Rscript
# Optional analysis entry. The normal figure build reads existing results.
# Run from the repository root, supplying a separate results directory.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
dir.create(args[1], recursive=TRUE, showWarnings=FALSE)
out <- normalizePath(args[1])
if (startsWith(paste0(out, "/"), paste0(normalizePath("."), "/"))) {
  stop("Select a results folder outside the repository.")
}
source("soil_analysis/soil.R", encoding="UTF-8")
source("soil_analysis/models.R", encoding="UTF-8")
e <- load_working("soil_analysis/inputs/soil.tsv", "archaea")
x <- read.delim("data/arc_60cm_202rare/asv_202.txt", row.names=1, check.names=FALSE)
stopifnot(all(colSums(x)==202), all(colnames(x) %in% e$sample_id))

# Capture the fitted object from the existing analysis so scores and axis
# fractions refer to the same fit. The wrapper is local to this R process.
analyse <- function(pool) {
  ids <- colnames(x)[e[colnames(x),"dna_type"]==pool]
  d <- vegdist(decostand(t(x[,ids,drop=FALSE]),"hellinger"),"bray")
  model <- NULL
  dbrda <- function(...) {
    model <<- vegan::dbrda(...)
    model
  }
  fit_pool <- env_model
  environment(fit_pool) <- environment()
  result <- fit_pool(d,e,pool,"archaea")
  stopifnot(inherits(model,"dbrda"))
  fit <- result$fit
  details <- result$detail
  fractions <- model$CCA$eig[1:2]/model$CCA$tot.chi
  sites <- scores(model,display="sites",scaling=1,choices=1:2)
  bp <- scores(model,display="bp",scaling=1,choices=1:2)
  labels <- soil_names
  labels[c("moisture","Conductivity","NH4","NO3")] <- c("Soil moisture","Conductivity","NH₄⁺","NO₃⁻")
  terms <- names(labels)[match(details$predictor,labels)]
  stopifnot(setequal(terms,rownames(bp)), nrow(sites)==fit$n)
  sample_id <- rownames(sites)
  site <- display_site(e[sample_id,"site"])
  depth_order <- e[sample_id,"depth_order"]
  export(data.frame(sample_id,site,depth_order,sites), paste0("archaea_",pool,"_sites"))
  export(data.frame(variable=rownames(bp),bp), paste0("archaea_",pool,"_biplot"))
  list(models=data.frame(dom="archaea",pool,n=fit$n,nvar=nrow(bp),adj=fit$adjusted_R2,
                         p=fit$p,nperm=9999,axis1=unname(fractions[1]),axis2=unname(fractions[2])),
       marginal=data.frame(dom="archaea",pool,cmp="existing",n=fit$n,np=9999,r=fit$adjusted_R2,
                           variable=terms,p=details$marginal_p,bon=details$Bonferroni),
       partition=data.frame(dom="archaea",pool,variable=terms,share=details$share,rank=details$rank))
}
export <- function(x, name) {
  write.csv(x, file.path(out,paste0(name,".csv")),row.names=FALSE,fileEncoding="UTF-8")
}
res <- lapply(c("iDNA","eDNA"),analyse)
for (name in names(res[[1]])) export(do.call(rbind,lapply(res,"[[",name)),name)
