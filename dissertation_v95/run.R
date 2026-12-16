args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L) stop("Supply the supplement directory and an output directory")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(here, "soil.R"), encoding="UTF-8")
source(file.path(here, "models.R"), encoding="UTF-8")
e <- load_working(file.path(here,"inputs","soil.tsv"),"archaea")
out <- args[2]
dir.create(out, showWarnings=FALSE, recursive=TRUE)
pools <- c("iDNA","eDNA")

book <- file.path(args[1], "Tables_B1-B5_Archaea.xlsx")
panel <- function(sheet, range) as.data.frame(read_excel(book,sheet=paste("Table",sheet),range=range))
soil <- panel("B1","A3:AF63")
x <- read.delim(file.path(dirname(here),"data/arc_60cm_202rare/asv_202.txt"),
                row.names=1,check.names=FALSE)
stopifnot(nrow(soil)==60L,ncol(x)==95L,all(colSums(x)==202),!anyDuplicated(colnames(x)))
# Compare all 18 soil fields, both DNA identifiers, pit and depth before subsetting.
props <- c("pH","moisture","Conductivity","N","C","CN","Feo","Fed","FeoFed","Fep",
           "Alo","Alp","Sio","NH4","NO3","Mnd","Mno","Mnp")
for (k in 1:2) {
  ids <- soil[[27+k]]
  ref <- e[ids,]
  stopifnot(length(unique(ids))==60L, all(ref$dna_type==pools[k]),
            all(display_site(ref$site)==soil[[1]]),
            all(sub("^NB","NA",ref$site_pit)==paste0(soil[[1]],soil[[2]])),
            all(gsub("_","–",ref$depths_cm)==soil[[3]]))
  agree(soil[4:21],ref[props],"Table B1")
  agree(soil[[22]],ref$depth,"B1 depth")
}
save_table(soil[1:22],"B1_soil.tsv")
fits <- lapply(pools,function(pool) {
  ids <- colnames(x)[e[colnames(x),"dna_type"]==pool]
  d <- vegdist(decostand(t(x[,ids,drop=FALSE]),"hellinger"),"bray")
  env_model(d,e,pool,"archaea")
})
fit <- do.call(rbind,lapply(fits,"[[","fit"))
tr <- do.call(rbind,lapply(fits,"[[","detail"))
model <- panel("B3","A4:H6")
partition <- panel("B3","A10:H30")
stopifnot(identical(model[[1]],fit$pool),identical(partition[[1]],tr$pool),
          identical(partition[[3]],tr$predictor))
agree(fit[2:8],model[2:8],"Table B3A")
agree(tr[c(2,4:8)],partition[c(2,4:8)],"Table B3B")
save_table(fit,"B3_fit.tsv")
save_table(tr,"B3_terms.tsv")
# Spearman tests on the sequence proportion recorded before rarefaction.
pairs <- panel("B5","A3:H18")
rs <- list()
for(i in seq_len(nrow(pairs))) for(k in 1:2) {
  site <- pairs[[1]][i]
  trait <- pairs[[2]][i]
  j <- switch(trait, "Total C"=8L, "Total N"=7L, "C:N"=9L)
  ok <- (site=="All sites" | soil[[1]]==site) & complete.cases(soil[,c(j,30+k)])
  r <- cor.test(soil[[j]][ok], soil[[30+k]][ok], method="spearman", alternative="two.sided")
  agree(c(sum(ok),r$estimate,r$p.value),pairs[i,(3*k):(3*k+2)],"Table B5")
  rs[[length(rs)+1]] <- data.frame(site,pool=pools[k],trait,n=sum(ok),
                                   rho=unname(r$estimate),p=r$p.value)
}
save_table(do.call(rbind,rs),"B5_spearman.tsv")
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
message("Matched B1 (60 soils), B3 (two models and 20 terms) and B5 (30 tests).")
