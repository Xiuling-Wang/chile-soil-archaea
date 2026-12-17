# Derive two per-library counts without exporting ASV identities.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L,!file.exists(args[2]))
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(),value=TRUE)[1])))
s <- read.delim(file.path(here,"inputs","soil.tsv"),check.names=FALSE)
ids <- c(s$iDNA,s$eDNA)
m <- read.delim(args[1],quote="",comment.char="",check.names=FALSE,
                colClasses="character",na.strings=character(),encoding="latin1")
stopifnot(!anyDuplicated(ids),all(ids %in% names(m)),!"NON_ARCHAEAL_TOTAL" %in% m$asv_id,
          setequal(unique(m$Kingdom),c("Bacteria","Archaea","Eukaryota","")))
count <- function(domain) vapply(m[m$Kingdom==domain,ids,drop=FALSE],
                                 function(z) sum(as.numeric(z)),numeric(1))
y <- data.frame(library=ids,unassigned=count(""),eukaryotic=count("Eukaryota"),row.names=NULL)
stopifnot(!anyNA(y))
write.table(y,args[2],sep="\t",row.names=FALSE,quote=FALSE)
