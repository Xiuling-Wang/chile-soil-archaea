# Build the analytical soil fields from the archived public sample table.
read_soil <- function(src) {
  if (!file.exists(src)) stop("Supply the archived env_2024.csv as documented in README.md")
  text <- readLines(src, warn = FALSE, encoding = "UTF-8")
  # Accept checkouts with either LF or CRLF and require the archived data.
  tmp <- tempfile()
  on.exit(unlink(tmp))
  writeBin(charToRaw(paste(text, collapse = "\r\n")), tmp)
  if (unname(tools::md5sum(tmp)) != "769705a2dee625fc2e7ce7f31c5a981d" &&
      unname(tools::md5sum(src)) != "769705a2dee625fc2e7ce7f31c5a981d") {
    stop("Unexpected input snapshot. Use the pinned file and the original depth order.")
  }
  keys <- c("sample_id", "site", "dna_type", "site_pit", "depth", "depth_order", "depths_cm")
  traits <- c("pH","Conductivity","moisture","N","C","CN","Feo","Fed","FeoFed","Fep",
              "Alo","Alp","Sio","NH4","NO3","Mnd","Mno","Mnp")
  header <- names(read.csv(src, nrows = 0, check.names = FALSE))
  chosen <- c(keys, traits)
  stopifnot(all(chosen %in% header), !anyDuplicated(header))
  classes <- ifelse(header %in% chosen, NA_character_, "NULL")
  e <- read.csv(src, colClasses = classes, check.names = FALSE,
                na.strings = c("", "NA", "NaN", "nan"), stringsAsFactors = FALSE)[chosen]
  e <- e[e$depth < 200, ]
  key <- function(d, layer) paste(d$site_pit, d$dna_type, layer)
  id <- key(e, e$depth_order)
  stopifnot(nrow(e) == 288, !anyDuplicated(id), !anyDuplicated(e$sample_id))
  # Match SG soil assays across all 12 layers before restricting the depth range.
  # The register identifies pH and EC depths. The C and N series follow a
  # reconstructed order. All other fields and molecular sample IDs stay in place.
  sg <- which(e$site == "SG")
  from <- match(key(e[sg, ], 13L - e$depth_order[sg]), id)
  stopifnot(length(sg) == 72, identical(sort(from), sg))
  mapped <- c("pH", "Conductivity", "C", "N", "CN")
  e[sg, mapped] <- e[from, mapped]
  stopifnot(max(abs(e$C[sg] / e$N[sg] - e$CN[sg])) < 1e-4)
  opposite <- match(paste(e$site_pit, ifelse(e$dna_type == "iDNA","eDNA","iDNA"),
                          e$depth_order), id)
  stopifnot(!anyNA(opposite), identical(unname(as.matrix(e[traits])),
                                       unname(as.matrix(e[opposite, traits]))))
  e$group <- paste0(e$site, "_", e$depths_cm, "cm")
  rownames(e) <- e$sample_id
  e
}

# Site labels use NA for Nahuelbuta. Sample keys keep the original NB prefix.
display_site <- function(x) ifelse(x == "NB", "NA", x)
soil_names <- c(depth="Depth",pH="pH",Conductivity="EC",moisture="Moisture",N="Total N",C="Total C",
                CN="C:N",Feo="Feₒₓ",Fed="Fe_d",FeoFed="Feₒₓ:Fe_d",Fep="Feₚ",Alo="Alₒₓ",Alp="Alₚ",
                Sio="Siₒₓ",NH4="NH₄⁺–N",NO3="NO₃⁻–N",Mnd="Mn_d",Mno="Mnₒₓ",Mnp="Mnₚ")

# The working table has a single row for each physical soil and two library keys.
working_table <- function(e,domain) {
  if(domain=="archaea") e <- e[e$depth<60,]
  ii <- e[e$dna_type=="iDNA",]
  ee <- e[e$dna_type=="eDNA",]
  key <- function(x) paste(x$site_pit,x$depth_order)
  ee <- ee[match(key(ii),key(ee)),]
  stopifnot(identical(key(ii),key(ee)))
  data.frame(iDNA=ii$sample_id,eDNA=ee$sample_id,site=display_site(ii$site),
             pit=sub("^NB","NA",ii$site_pit),depth_order=ii$depth_order,depths_cm=ii$depths_cm,
             ii[names(soil_names)],row.names=NULL,check.names=FALSE)
}
load_working <- function(path,domain) {
  w <- read.delim(path,na.strings="",check.names=FALSE,stringsAsFactors=FALSE)
  layers <- if(domain=="archaea") 5L else 12L
  stopifnot(identical(names(w),c("iDNA","eDNA","site","pit","depth_order","depths_cm",names(soil_names))),
            nrow(w)==12L*layers,all(table(w$pit,w$depth_order)==1L),length(unique(w$pit))==12L,
            !anyDuplicated(c(w$iDNA,w$eDNA)),all(substr(w$pit,1,2)==w$site))
  sel <- c("site","depth_order","depths_cm",names(soil_names))
  e <- do.call(rbind,lapply(c("iDNA","eDNA"),function(pool)
    data.frame(sample_id=w[[pool]],dna_type=pool,site_pit=sub("^NA","NB",w$pit),w[sel])))
  e$site <- sub("^NA$","NB",e$site)
  e$group <- paste0(e$site,"_",e$depths_cm,"cm")
  rownames(e) <- e$sample_id
  e
}
if(sys.nframe()==0L) {
  a <- commandArgs(trailingOnly=TRUE)
  if(length(a)!=3L || !a[2] %in% c("bacteria","archaea"))
    stop("Supply the original env_2024.csv, bacteria or archaea, and an output TSV path")
  w <- working_table(read_soil(a[1]),a[2])
  write.table(w,a[3],quote=FALSE,row.names=FALSE,sep="\t",na="")
}
