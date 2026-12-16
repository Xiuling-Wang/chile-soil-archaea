# Environmental analyses for one domain, with a separate test family per DNA pool.
suppressPackageStartupMessages({
  library(vegan)
  library(permute)
  library(rdacca.hp)
  library(readxl)
})
options(stringsAsFactors=FALSE, digits=15)
save_table <- function(x, filename) {
  write.table(x, file.path(out, filename), sep="\t", row.names=FALSE, quote=FALSE, na="")
}
agree <- function(x, y, tag, tol = 1e-8) {
  x <- as.numeric(as.matrix(x))
  y <- as.numeric(as.matrix(y))
  if (length(x)!=length(y) || !identical(is.na(x), is.na(y)) ||
      any(abs(x-y) > tol, na.rm=TRUE)) stop("Mismatch in ", tag)
}
env_model <- function(dis, e, pool, domain) {
  bac <- domain == "bacteria"
  terms <- c(if(bac) "depth", "pH","Conductivity","moisture","CN","Feo","Alo","Mno","Sio","NH4","NO3")
  nperm <- if (bac) 999L else 9999L
  expected <- if (bac) c(iDNA=121L,eDNA=114L) else c(iDNA=45L,eDNA=41L)
  ids <- attr(dis, "Labels")
  stopifnot(!is.null(ids), !anyDuplicated(ids), all(ids %in% e$sample_id),
            all(e[ids, "dna_type"] == pool), all(e[ids,"depth"] < if (bac) 200 else 60))
  subset_ids <- ids[complete.cases(e[ids, terms])]
  X <- e[subset_ids, terms, drop=FALSE]
  pits <- factor(e[subset_ids,"site_pit"])
  stopifnot(length(subset_ids) == expected[[pool]], nlevels(pits)==11L)
  d <- as.dist(as.matrix(dis)[subset_ids, subset_ids])
  set.seed(20260907)
  perms <- shuffleSet(nrow(X), nset=nperm, control=how(blocks=pits))
  stopifnot(all(apply(perms, 1, function(i) all(pits[i]==pits))))
  mod <- dbrda(d ~ ., X)
  whole <- anova(mod, permutations=perms)
  marginal <- anova(mod, by="margin", permutations=perms)[terms, "Pr(>F)"]
  adj <- RsquareAdj(mod)
  # Hierarchical partitioning uses capscale. Its total can differ from dbrda.
  hp <- rdacca.hp(d, X, method="dbRDA", type="adjR2")
  part <- hp$Hier.part[terms, , drop=FALSE]
  total <- RsquareAdj(capscale(d ~ ., X))$adj.r.squared
  stopifnot(abs(sum(part[,3])-total)<length(terms)*0.000051)
  fit <- data.frame(pool, available=length(ids), n=length(subset_ids), pits=nlevels(pits),
                    R2=adj$r.squared, adjusted_R2=adj$adj.r.squared,
                    pseudo_F=whole$F[1], p=whole[["Pr(>F)"]][1], partition_total=total)
  label <- soil_names
  label[c("moisture","Conductivity","NH4","NO3")] <- c("Soil moisture","Conductivity","NH₄⁺","NO₃⁻")
  detail <- data.frame(pool, predictor=unname(label[terms]), VIF=unname(vif.cca(mod)[terms]),
                       individual=part[,3], share=part[,4], marginal_p=marginal,
                       Bonferroni=p.adjust(marginal, method="bonferroni"))
  detail <- detail[order(-detail$individual), ]
  detail <- data.frame(pool=pool, rank=seq_along(terms), detail[-1])
  name <- paste0(pool, "_")
  save_table(data.frame(sample_id=subset_ids, pit=pits, X), paste0(name,"model_input.tsv"))
  save_table(data.frame(sample_id=subset_ids, scores(mod, display="sites", scaling=1, choices=1:2)),
             paste0(name,"site_scores.tsv"))
  save_table(data.frame(variable=terms, scores(mod, display="bp", scaling=1, choices=1:2)),
             paste0(name,"vectors.tsv"))
  print(fit)
  list(fit=fit, detail=detail)
}
