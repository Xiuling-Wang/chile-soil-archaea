args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2L) stop("Supply the supplement directory and an output directory")
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1])))
source(file.path(here, "soil.R"), encoding="UTF-8")
source(file.path(here, "models.R"), encoding="UTF-8")
e <- load_working(file.path(here,"inputs","soil.tsv"),"archaea")
out <- args[2]
dir.create(out, showWarnings=FALSE, recursive=TRUE)
pools <- c("iDNA","eDNA")

book <- file.path(args[1], "Tables_B1-B6_Archaea.xlsx")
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
# Reconstruct the prokaryotic denominator for all 120 libraries before rarefaction.
ids <- c(soil[[28]],soil[[29]])
raw <- read.delim(file.path(dirname(here),"data","file_A.txt"),check.names=FALSE,
                  quote="",comment.char="",stringsAsFactors=FALSE)
excluded <- read.delim(file.path(here,"inputs","outside_domains.tsv"),
                       stringsAsFactors=FALSE,check.names=FALSE)
stopifnot(!anyDuplicated(ids),!anyDuplicated(excluded$library),
          setequal(ids,excluded$library),all(ids %in% names(raw)),
          sum(raw$asv_id=="NON_ARCHAEAL_TOTAL")==1L)
excluded <- excluded[match(ids,excluded$library),]
a <- colSums(raw[raw$Kingdom %in% "Archaea",ids,drop=FALSE])
prok <- colSums(raw[,ids,drop=FALSE])-excluded$unassigned-excluded$eukaryotic
stopifnot(all(prok>0L),all(prok>=a),setequal(ids[a>=202],colnames(x)))
share <- matrix(100*a/prok,ncol=2L,dimnames=list(NULL,pools))
retained <- matrix(ids %in% colnames(x),ncol=2L,dimnames=list(NULL,pools))
observed <- share
observed[!retained] <- NA_real_
agree(observed,soil[31:32],"B1 archaeal share among prokaryotic reads")
roles <- apply(retained,1,function(rr) if(any(rr)) paste(pools[rr],collapse=", ") else "Neither")
stopifnot(identical(unname(roles),soil[[30]]))
pairs <- rowSums(retained)==2L
diff_pp <- share[,2]-share[,1]
k <- paste(soil[[1]],soil[[3]])
coverage <- do.call(rbind,lapply(unique(k),function(g) {
  j <- which(k==g)
  data.frame(site=soil[[1]][j[1]],layer_cm=soil[[3]][j[1]],pits=length(j),
             iDNA=sum(retained[j,1]),eDNA=sum(retained[j,2]),same_soil_pairs=sum(pairs[j]),
             iDNA_pct=mean(observed[j,1],na.rm=TRUE),eDNA_pct=mean(observed[j,2],na.rm=TRUE))
}))
stopifnot(nrow(coverage)==20L,all(coverage$pits==3L),all(coverage$same_soil_pairs>=1L))
save_table(coverage,"Site_depth_coverage.tsv")
summary_sets <- list(all_soils=rep(TRUE,nrow(soil)),complete_pairs=pairs,
                     NA_subsoil=pairs & soil[[1]]=="NA" & soil[[22]]>=20)
summary_rows <- do.call(rbind,lapply(names(summary_sets), function(k) {
  v <- diff_pp[summary_sets[[k]]]
  data.frame(group=k,n=length(v),eDNA_higher=sum(v>0),min_pp=min(v),max_pp=max(v))
}))
save_table(summary_rows,"Archaeal_shares.tsv")
# B6 uses all archaeal reads within each retained library.
cls <- panel("B6","A3:O98")
ids6 <- cls[[5]]
stopifnot(!anyDuplicated(ids6),setequal(ids6,colnames(x)),nrow(cls)==95L)
arc <- raw[raw$Kingdom %in% "Archaea",,drop=FALSE]
nr <- colSums(arc[,ids6,drop=FALSE])
agree(nr,cls[[6]],"B6 archaeal reads")
class_pct <- vapply(c("Nitrososphaeria","Halobacteria","Thermoplasmata","Bathyarchaeia"),
  function(cl) 100*colSums(arc[arc$Class %in% cl,ids6,drop=FALSE])/nr,numeric(length(nr)))
agree(class_pct,cls[7:10],"B6 class percentages")
save_table(data.frame(library=ids6,archaeal_reads=nr,class_pct),"B6_archaeal_classes.tsv")
lc <- cls[cls[[1]]=="LC",]
pair_id <- paste(lc[[2]],lc[[3]])
i6 <- which(lc[[4]]=="iDNA")
e6 <- which(lc[[4]]=="eDNA")
j6 <- e6[match(pair_id[i6],pair_id[e6])]
i6 <- i6[!is.na(j6)]
j6 <- j6[!is.na(j6)]
cols <- c(7,11:15)
delta6 <- as.matrix(lc[i6,cols])-as.matrix(lc[j6,cols])
stopifnot(length(i6)==11L,all(delta6>0),!anyDuplicated(pair_id[i6]))
save_table(data.frame(iDNA=lc[[5]][i6],eDNA=lc[[5]][j6],delta6,check.names=FALSE),
           "B6_LC_Nitrososphaeria_differences.tsv")
subsoil <- cls[[1]]=="NA" & as.numeric(sub("[^0-9].*$","",cls[[3]]))>=20
det <- aggregate(cbind(detected=as.integer(cls[[10]][subsoil]>0),tested=rep(1L,sum(subsoil))),
                 list(pool=cls[[4]][subsoil]),sum)
stopifnot(nrow(det)==2L,all(det$detected==5L),all(det$tested==6L))
save_table(det,"B6_NA_Bathyarchaeia.tsv")
message("Matched four archaeal classes in 95 libraries and checked the six LC comparisons.")

writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
message("Matched B1 (60 soils), B3 (two models and 20 terms) and B5 (30 tests).")
