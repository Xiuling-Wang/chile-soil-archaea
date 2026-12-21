#!/usr/bin/env Rscript
# Render tree panels from the original phylogeny, unrarefied counts and the
# accepted display-row memberships. The same bubble function draws data and keys.
if (!l10n_info()[["UTF-8"]]) Sys.setlocale("LC_CTYPE","en_US.UTF-8")
stopifnot(l10n_info()[["UTF-8"]])
args <- commandArgs(trailingOnly=TRUE)

stopifnot(length(args)==2L)
root <- normalizePath(args[1])
output <- normalizePath(args[2])
suppressPackageStartupMessages({library(ape); library(grid)})
read_source <- function(filename) readLines(file.path(root, filename), warn=FALSE)
newick <- read_source("data/tree arch/Tree archaea 1.tree")
first <- grep("^\\s*\\(", newick)[1]
last <- grep(";\\s*$", newick[first:length(newick)])[1] + first - 1
tree <- read.tree(text=paste(newick[first:last], collapse=""))
samples <- colnames(read.delim(file.path(root,"data/arc_60cm_202rare/asv_202.txt"),row.names=1,check.names=FALSE,nrows=1))
counts <- as.matrix(read.delim(file.path(root,"data/arc_unrarefild/ASV_Arc_200cm_delete_less200.txt"),row.names=1,check.names=FALSE)[,samples])
meta <- read.csv(file.path(root,"data/env_2024.csv"))
meta <- meta[match(samples,meta$sample_id),]
stopifnot(length(samples)==95L, all(meta$sample_id==samples), all(colSums(counts)>0))
fraction <- sweep(counts,2,colSums(counts),"/") * 100
groups <- as.vector(t(outer(c("AZ","SG","LC","NB"),c("iDNA","eDNA"),paste,sep="_")))
site_col <- c(AZ="#F8766D",SG="#7CAE00",LC="#00BFC4",NB="#C77CFF")
source_col <- c(soil="#8C510A","root/rhizo"="#1B9E77",thermal="#D73027","marine sed."="#2B8CBE",
                sediment="#6A51A3",freshwater="#1F78B4","peat/wetland"="#7B3294")
class_col <- c(Nitrososphaeria="#1F78B4",Thermoprotei="#E31A1C",Bathyarchaeia="#B15928",
               Thermoplasmata="#6A3D9A",Nanoarchaeia="#4D4D4D")
panels <- c("Fig2","FigS4","FigS5")
# Construct the display memberships from the published annotations and topology.
# Isolate the older annotation script, which also writes intermediate tables.
row_data <- function(root) {
  scratch <- tempfile("tree-rows-")
  dir.create(scratch)
  previous <- setwd(scratch)
  on.exit({setwd(previous); unlink(scratch,recursive=TRUE)},add=TRUE)
  dir.create("analysis")
  stopifnot(file.copy(file.path(root,"analysis/tree_audit"),"analysis",recursive=TRUE))
  stopifnot(file.copy(file.path(root,"data"),".",recursive=TRUE))
  Sys.setenv(FIG3_TREE_SOURCE_ONLY="1",ROUND48_HOUSESTYLE_OUTPUT="1")
  src <- readLines(file.path(root,"scripts/22_legacy_tree_refmeta_phylum_panels.R"),encoding="UTF-8")
  at <- which(trimws(src) == "plot_rows <- display_build$plot_rows")
  stopifnot(length(at)==1L)
  # Return the grouped rows before drawing the old graphics.
  src[at] <- "return(display_build$plot_rows)"
  eval(parse(text=src))
  crenarchaeota_asvs <- ann$ASV[ann$phylum_panel == "Crenarchaeota"]
  crenarchaeota_reads <- rowSums(
    asv_counts[intersect(rownames(asv_counts), crenarchaeota_asvs), , drop = FALSE],
    na.rm = TRUE
  )
  main_asvs <- names(sort(crenarchaeota_reads, decreasing = TRUE))[
    seq_len(min(24, length(crenarchaeota_reads)))
  ]
  main_share <- sum(crenarchaeota_reads[main_asvs]) / sum(crenarchaeota_reads)
  main_panel_defs <- list(
    Crenarchaeota = list(
      title = "Abundant Crenarchaeota lineages",
      asv_filter = bquote(ASV %in% .(main_asvs))
    )
  )

  Sys.setenv(FIG3_MAIN_TREE = "1")
  Sys.setenv(FIG2_MAIN_TREE_READABILITY_V2 = "1")

  pdf(NULL,width=20,height=20)
  on.exit(dev.off(),add=TRUE)
  a <- plot_panel("Crenarchaeota",NULL,main_panel_defs,phylum_panel_cols)
  Sys.unsetenv(c("FIG3_MAIN_TREE","FIG2_MAIN_TREE_READABILITY_V2"))
  b <- plot_panel("Crenarchaeota",NULL,phylum_panel_defs,phylum_panel_cols)
  c <- plot_panel(names(phylum_panel_defs)[2],NULL,phylum_panel_defs,phylum_panel_cols)
  normalize <- function(rows) {
    tax <- rows$display_taxonomy_label
    rows$potential_guild_code[which(tax=="Nitrososphaeria; unclassified")] <- "function unresolved"
    rows$potential_guild_code[which(tax=="Nitrososphaeria; Group_1.1c")] <- "1.1c; function unresolved"
    rows$potential_guild_code[which(rows$potential_guild_code=="Thermoplasmatota unresolved")] <- "unresolved"
    for (key in names(context)) rows$ref_context_tag[which(rows$ref_context_tag==key)] <- context[[key]]
    rows
  }
  context <- c("AOA ctx"="AOA","methano ctx"="methanogen","enrich."="enrichment")
  # A repeated phylum name does not identify either class or order.
  placeholder <- "Thermoplasmatota; Thermoplasmatota"
  idx <- which(c$tip_type=="ASV" & c$display_taxonomy_label==placeholder)
  stopifnot(length(idx)==4L,sum(c$display_n_asvs[idx])==6L)
  c$display_taxonomy_label[idx] <- "unclassified; unclassified"
  c$display_label[idx] <- sub(placeholder,"unclassified; unclassified",c$display_label[idx],fixed=TRUE)
  lapply(list(Fig2=a,FigS4=b,FigS5=c),normalize)
}
metadata <- row_data(root)
build_data <- function(name) {
  rows <- metadata[[name]]
  members <- strsplit(rows$display_members,";",fixed=TRUE)
  is_asv <- rows$tip_type=="ASV"
  values <- matrix(0,nrow(rows),8,dimnames=list(NULL,groups))
  for (i in which(is_asv)) {
    vals <- colSums(fraction[members[[i]],,drop=FALSE])
    values[i,] <- vapply(groups,function(g) mean(vals[paste(meta$site,meta$dna_type,sep="_")==g]),numeric(1))
    stopifnot(rows$overall_detected_samples[i]==sum(vals>0))
  }
  stopifnot(max(abs(values[is_asv,,drop=FALSE]-as.matrix(rows[is_asv,paste0("mean_ra_",groups)])))<1e-9)
  pruned <- keep.tip(tree,unlist(members))
  pdf(NULL);on.exit(dev.off())
  plot.phylo(pruned,type="phylogram",direction="rightwards",show.tip.label=FALSE,plot=FALSE)
  phy <- get("last_plot.phylo",envir=.PlotPhyloEnv)
  centres <- vapply(members,function(labels)mean(phy$yy[match(labels,pruned$tip.label)]),numeric(1))
  stopifnot(identical(order(centres),order(rows$y)))
  list(rows=rows, values=values, asv=is_asv, tree=pruned, centres=centres, phy=phy)
}
objects <- setNames(lapply(panels,build_data),panels)
upper <- 25
stopifnot(all(vapply(objects, function(s) max(s$values) <= upper, logical(1))))
# Reference of 25% covers the observed maximum including multi-ASV display rows.
# Rare positive values retain a small filled dot. Zero has an open symbol.
diameter <- function(v) ifelse(v==0,1.55,sqrt(2.15^2+(19^2-2.15^2)*v/upper))
key_values <- c(0,.1,1,5,10,upper)
node_color <- c("white","#BDBDBD","#666666","#111111")
node_size <- c(1.7,2.15,2.8,3.5)
palette_by_class <- function(x,name) {
  cls <- sub(";.*","",x)
  ans <- unname(class_col[cls])
  ans[is.na(ans)] <- if (name=="FigS5") "#FF7F00" else "#33A02C"
  ans
}
draw <- function(name) {
  s <- objects[[name]]; rr <- s$rows; val <- s$values
  W <- 538
  H <- switch(name,Fig2=719,FigS4=747,FigS5=674)
  first_y <- if(name=="Fig2") 306 else 118
  last_y <- H - 103
  col_x <- 281.5 + (0:7)*19.1
  labels_x <- 35; src_x <- 215; n_x <- 431; func_x <- 450
  ord <- order(s$centres,decreasing=TRUE)
  # Allocate extra row height only where the largest neighbouring circles need it.
  diam <- matrix(diameter(val),ncol=8);diam[!s$asv,] <- 0
  gaps <- vapply(seq_len(nrow(rr)-1),function(i)
    max(7.9,max((diam[ord[i],]+diam[ord[i+1],])/2)+1.3),numeric(1))
  spare <- last_y-first_y-sum(gaps)
  if(spare<0)stop(name,": insufficient vertical clearance by ",-spare," pt")
  yy <- numeric(nrow(rr)); yy[ord] <- first_y+c(0,cumsum(gaps+spare/length(gaps)))
  x <- function(z) unit(z,"native")
  y <- function(z) unit(H-z,"native")
  label <- function(x0,y0,string,size=8,face="plain",col="#222222",just="left",angle=0) {
    grid.text(string,x(x0),y(y0),just=just,rot=angle,
        gp=gpar(fontfamily="Helvetica",fontsize=size,fontface=face,col=col))
  }
  line <- function(a,b,c,d,col="#A1A1A1",width=.65) {
    grid.segments(x(a),y(b),x(c),y(d),gp=gpar(col=col,lwd=width,lineend="butt"))
  }
  dot <- function(cx,cy,d,fill,stroke="#737373",width=.35) {
    grid.circle(x(cx),y(cy),r=unit(d/2,"bigpts"),gp=gpar(fill=fill,col=stroke,lwd=width))
  }
  square <- function(cx,cy,fill) grid.rect(x(cx),y(cy),width=unit(4.6,"bigpts"),height=unit(4.6,"bigpts"),gp=gpar(col=NA,fill=fill))
  file <- file.path(output,if(name=="Fig2") "Fig2B_tree.pdf" else paste0(name,".pdf"))
  cairo_pdf(file,width=W/72,height=H/72,family="Helvetica",bg="transparent")
  grid.newpage();pushViewport(viewport(xscale=c(0,W),yscale=c(0,H)))
  edge <- s$tree$edge; phy <- s$phy
  fx <- function(v) 3.5 + 29.2*v/max(phy$xx)
  fy <- function(v) approx(s$centres,yy,xout=v,rule=2)$y
  if (name=="Fig2") label(4,245,"B",15,"bold")
  # The row order and branch lengths come from the accepted phylogeny.
  for (pa in unique(edge[,1])) {
    ch <- edge[edge[,1]==pa,2]
    line(fx(phy$xx[pa]),fy(min(phy$yy[ch])),fx(phy$xx[pa]),fy(max(phy$yy[ch])))
    line(fx(phy$xx[pa]),fy(phy$yy[ch]),fx(phy$xx[ch]),fy(phy$yy[ch]))
  }
  nd <- suppressWarnings(as.numeric(s$tree$node.label))
  bins <- findInterval(nd,c(65,75,85,95))
  take <- which(!is.na(bins)&bins>0); nodes <- length(s$tree$tip.label)+take
  dot(fx(phy$xx[nodes]),fy(phy$yy[nodes]),node_size[bins[take]],node_color[bins[take]],"#555555",.42)
  baseline <- first_y-9
  title_y <- first_y-66
  label(labels_x,baseline-13,"ASV ID   Class; Order",8.25,"bold")
  label(src_x-8,baseline-11,"Reference source",7.9,"bold")
  label(mean(col_x),title_y,"Site \u00d7 DNA pool",8.7,"bold",just="centre")
  for (j in seq_along(groups)) {
    head <- gsub("_","  ",sub("NB","NA",groups[j],fixed=TRUE),fixed=TRUE)
    label(col_x[j],baseline-3,head,8.1,just="left",angle=90)
  }
  label(n_x,title_y-2,"Samples",8.05,"bold",just="centre")
  label(n_x,title_y+8,"detected",8.05,"bold",just="centre")
  label(func_x,baseline-26,"Functional",8.1,"bold");label(func_x,baseline-16,"annotation",8.1,"bold")
  for(i in seq_len(nrow(rr))) {
    py <- yy[i]
    if(s$asv[i]) {
      color <- palette_by_class(rr$display_taxonomy_label[i],name)
      label(labels_x,py,rr$display_label[i],7.65,"bold",color)
      fill <- rep(unname(site_col),each=2);fill[val[i,]==0] <- "white"
      dot(col_x,rep(py,8),diam[i,],fill)
      label(n_x,py,paste0(rr$overall_detected_samples[i],"/",rr$overall_samples[i]),7.7,just="centre")
      label(func_x,py,rr$potential_guild_code[i],7.35,col=color)
    } else {
      label(labels_x,py,rr$display_label[i],7.65,"italic","#505050")
      ref <- rr$ref_source_tag[i]; tag <- rr$ref_context_tag[i]
      if (!is.na(ref) && nzchar(ref)) {
        stopifnot(ref %in% names(source_col));square(src_x+1.5,py,source_col[ref]);label(src_x+7,py,ref,7.35,col=source_col[ref])
      }
      if (!is.na(tag) && nzchar(tag)) label(func_x,py,paste0("ref: ",tag),7.35,col="#505050")
    }
  }
  # All three stand-alone panels carry the same abundance and node keys.
  ky <- last_y+18
  label(8,ky,"Bootstrap support (%)",8.2,"bold")
  xx <- c(11,55,99,143); key <- c("65\u201374","75\u201384","85\u201394","\u226595")
  dot(xx,rep(ky+16,4),node_size*1.35,node_color,"#555555",.55)
  for(i in 1:4) label(xx[i]+4,ky+16,key[i],7.75)
  sc <- fx(.1)-fx(0);line(9,ky+46,9+sc,ky+46,"#535353",.85)
  line(9,ky+44,9,ky+48,"#535353",.8);line(9+sc,ky+44,9+sc,ky+48,"#535353",.8)
  label(9,ky+59,"0.10 substitutions/site",7.65)
  label(185,ky,"Reference source",8.2,"bold")
  tags <- names(source_col)[names(source_col) %in% rr$ref_source_tag[!s$asv]]
  for(i in seq_along(tags)){
    col <- (i-1)%/%4; row <- (i-1)%%4
    gx <- 188+col*61; gy <- ky+14+row*11
    square(gx,gy,source_col[tags[i]]);label(gx+5,gy,tags[i],7.35,col=source_col[tags[i]])
  }
  label(320,ky,"Sites",8.2,"bold")
  for(i in 1:4){gy<-ky+14+(i-1)*11;dot(323,gy,5,unname(site_col[i]));label(329,gy,c("AZ","SG","LC","NA")[i],7.5)}
  label(368,ky,"Mean relative abundance (%)",8.2,"bold")
  # Place like-scaled symbols in two rows so that none touches a label.
  for (i in seq_along(key_values)) {
    v <- key_values[i]; kx <- c(375,430,486)[(i-1)%%3+1]; gy <- ky+18+floor((i-1)/3)*27
    dot(kx,gy,diameter(v),if (v==0) "white" else "#787878")
    label(kx+12,gy,format(v,trim=TRUE,scientific=FALSE),7.8)
  }
  popViewport();dev.off()
  ids <- which(s$asv)
  marks <- do.call(rbind,lapply(ids,function(i)data.frame(
    panel=name,label=rr$display_label[i],members=rr$display_members[i],group=groups,
    value=unname(val[i,]),x=col_x,y=yy[i],diameter=diam[i,])))
  write.csv(marks,file.path(output,paste0(name,"_marks.csv")),row.names=FALSE)
  support <- data.frame(node=nodes,support=nd[take],x=fx(phy$xx[nodes]),y=fy(phy$yy[nodes]),fill=node_color[bins[take]])
  write.csv(support,file.path(output,paste0(name,"_nodes.csv")),row.names=FALSE)
  message(name,": ",nrow(rr)," rows, ",nrow(marks)," marks, ",nrow(support)," nodes, range ",round(max(val),3),"%")
}
invisible(lapply(panels,draw))
