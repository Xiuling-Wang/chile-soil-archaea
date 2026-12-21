# Reconstruct the ordered plot layers from the read-only published data.
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
root <- args[1]
out <- args[2]
read_source <- function(path) read.csv(file.path(root,path),na.strings="",check.names=FALSE)
store_table <- function(x,name) write.csv(x,file.path(out,name),row.names=FALSE)
sites <- c("AZ","SG","LC","NA")
pools <- c("iDNA","eDNA")
depth_levels <- c("0-5","5-10","10-20","20-40","40-60")
df02 <- read_source("analysis/reframed_figures/candidates/Fig1_V8_frame_aligned_source.csv")
stopifnot(nrow(df02)==95, max(abs(100*df02$archaeal_reads/df02$total_reads-df02$arcpercent))<1e-9)
df02$site <- factor(df02$site,levels=sites)
df02$dna_type <- factor(df02$dna_type,levels=pools)
df02$depths_cm_re <- factor(df02$depths_cm_re,levels=rev(depth_levels))
df01 <- aggregate(arcpercent ~ site + dna_type + depths_cm_re,df02,mean)
names(df01)[4] <- "mean_value"
df01 <- df01[order(df01$site,df01$dna_type,match(as.character(df01$depths_cm_re),depth_levels)),]
stopifnot(nrow(df01)==40, all(as.character(df01$depths_cm_re)==rep(depth_levels,8)))
pb <- ggplot(df02,aes(x=arcpercent,y=depths_cm_re,colour=dna_type)) +
 geom_point(size=1.9,alpha=.78,position=position_jitter(width=0,height=.055,seed=1)) +
 geom_path(data=df01,aes(x=mean_value,linetype=dna_type,group=dna_type),linewidth=.75,lineend="round") +
 facet_wrap(~site,nrow=1,strip.position="bottom") +
 scale_x_sqrt(breaks=c(0,1,4,9,16),limits=c(0,16),expand=expansion(mult=c(.01,.078)),position="top") +
 scale_colour_manual(values=c(iDNA="#2474B5",eDNA="#E88919")) +
 scale_linetype_manual(values=c(iDNA="solid",eDNA="dashed")) +
 scale_y_discrete(labels=rev(depth_levels))
b <- ggplot_build(pb)
pp <- b$layout$panel_params[[1]]
stopifnot(all(b$data[[2]]$y == rep(5:1,8)),all.equal(b$data[[2]]$x,sqrt(df01$mean_value))==TRUE)
df01$nx <- pp$x$rescale(b$data[[2]]$x)
# ggplot2 versions can return a layer in facet order. Keep coordinates keyed to each input library.
df02$nx <- pp$x$rescale(sqrt(df02$arcpercent))
df02$ny <- (as.integer(df02$depths_cm_re)-pp$y.range[1])/diff(pp$y.range)
stopifnot(isTRUE(all.equal(sort(df02$nx),sort(pp$x$rescale(b$data[[1]]$x)))))
# This independent layer uses the original map only during final assembly.
ggsave(file.path(out,"Fig1B_profiles.pdf"), pb + labs(x="Archaeal sequence proportion (%)", y="Soil depth (cm)", colour="DNA pool", linetype="DNA pool") + theme_bw() + theme(legend.position="bottom"), width=6.5, height=3.9, device=cairo_pdf)
store_table(df01,"means.csv")
store_table(df02,"points.csv")
store_table(data.frame(tick=c(0,1,4,9,16),nx=pp$x$rescale(0:4)),"ticks.csv")
# Match the ASV order and 8 column keys of the existing site-only panel.
ids <- readLines(file.path(out,"S6_order.txt"))
counts <- read.delim(file.path(root,"data/arc_unrarefild/ASV_Arc_200cm_delete_less200.txt"),row.names=1,check.names=FALSE)
stopifnot(length(ids)==42,all(ids %in% rownames(counts)),all(df02$sample_id %in% colnames(counts)))
x <- as.matrix(counts[,df02$sample_id])
rel <- 100*sweep(x[ids,],2,colSums(x),"/")
vals <- do.call(rbind,lapply(sites,function(s) do.call(rbind,lapply(pools,function(p) {
 k <- df02$site==s & df02$dna_type==p
 data.frame(asv=ids,site=s,pool=p,mean_rel=rowMeans(rel[,k]))
}))))
v <- subset(vals,mean_rel>0)
stopifnot(nrow(v)>0, all(is.finite(v$mean_rel)))
ref <- c(.05,.2,.5,1)
sty <- list(shape=21,stroke=.18)
base <- ggplot(v,aes(x=site,y=asv,size=mean_rel)) +
 do.call(geom_point,sty) + scale_size_area(max_size=5.2,breaks=ref)
svg <- ggplot_build(base)
v$size <- svg$data[[1]]$size
size_key <- svg$plot$scales$get_scales("size")$map(ref)
legend <- ggplot()+do.call(annotate,c(list(geom="point",x=1:4,y=1,size=size_key,fill="grey45",colour="grey35"),sty))
k <- ggplot_build(legend)$data[[1]]
stopifnot(all(k$stroke==svg$data[[1]]$stroke[1]),all(k$shape==21),max(abs(k$size-5.2*sqrt(ref/max(v$mean_rel))))<1e-9)
store_table(v,"bubbles.csv")
store_table(data.frame(ref=ref,size=k$size,stroke=k$stroke,shape=k$shape),"keys.csv")
