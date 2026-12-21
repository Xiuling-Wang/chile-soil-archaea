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
  labels_x <- 35; src_x <- 215; n_x <- 436; func_x <- 452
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
  # Align column headings just above the first occupied row. The top row of
  # the two Crenarchaeota panels is a reference, with no abundance symbols.
  baseline <- first_y - 11.5
  first_ink <- min(yy[row(diam)] - diam/2 + ifelse(diam>0,0,Inf))
  head_y <- min(first_y - 4, first_ink - 4.4)
  label(labels_x,baseline,"ASV ID   Class; Order",8.25,"bold")
  label(src_x-8,baseline,"Reference source",7.9,"bold")
  # Keep the rotated labels centred on their bubbles. Only the two
  # right-hand headings need extra horizontal clearance, not the data rows.
  pool_size <- 7.0
  title_size <- 8.3
  samples_head_x <- n_x + 3.5
  function_head_x <- func_x + 9
  label(mean(col_x),head_y-42,"Site \u00d7 DNA pool",title_size,"bold",just="centre")
  for (j in seq_along(groups)) {
    head <- gsub("_"," ",sub("NB","NA",groups[j],fixed=TRUE),fixed=TRUE)
    label(col_x[j],head_y,head,pool_size,just="left",angle=90)
  }
  label(samples_head_x,baseline-9,"Samples",7.35,"bold",just="centre")
  label(samples_head_x,baseline,"detected",7.35,"bold",just="centre")
  label(function_head_x,baseline-9,"Functional",8.1,"bold")
  label(function_head_x,baseline,"annotation",8.1,"bold")
  # Only bridge the unoccupied space between fields of a reference sequence.
  width_pt <- function(txt, size, face="plain") {
    grob <- textGrob(txt,gp=gpar(fontfamily="Helvetica",fontface=face,fontsize=size))
    convertWidth(grobWidth(grob),"bigpts",valueOnly=TRUE)
  }
  leader <- function(left,right,py) {
    if (right-left < 6) return(invisible(NULL))
    # Trim the dashed segments to leave clear air around all neighbouring disks.
    segment <- function(a,b) {
      if (b-a>=6) grid.segments(x(a),y(py),x(b),y(py),
          gp=gpar(col="#B7C4CA",lwd=.53,lty="36",lineend="round"))
    }
    for (j in seq_along(col_x)) {
      margin <- (diam[,j]/2 + 1.9)^2 - (yy-py)^2
      if (!any(margin>0 & diam[,j]>0)) next
      gap <- sqrt(max(margin[diam[,j]>0]))
      if (col_x[j]+gap<=left || col_x[j]-gap>=right) next
      segment(left,col_x[j]-gap)
      left <- col_x[j]+gap
    }
    segment(left,right)
  }
  for(i in seq_len(nrow(rr))) {
    py <- yy[i]
    if(s$asv[i]) {
      color <- palette_by_class(rr$display_taxonomy_label[i],name)
      label(labels_x,py,rr$display_label[i],7.65,"bold",color)
      fill <- rep(unname(site_col),each=2);fill[val[i,]==0] <- "white"
      dot(col_x,rep(py,8),diam[i,],fill)
      label(n_x,py,paste0(rr$overall_detected_samples[i],"/",rr$overall_samples[i]),7.25,just="centre")
      label(func_x,py,rr$potential_guild_code[i],7.35,col=color)
    } else {
      label(labels_x,py,rr$display_label[i],7.65,"italic","#505050")
      ref <- rr$ref_source_tag[i]; tag <- rr$ref_context_tag[i]
      if (!is.na(ref) && nzchar(ref)) {
        leader(labels_x+width_pt(rr$display_label[i],7.65,"italic")+3.3,src_x-4.2,py)
        if (!is.na(tag) && nzchar(tag)) leader(src_x+7+width_pt(ref,7.35)+3.3,func_x-4.5,py)
        stopifnot(ref %in% names(source_col));square(src_x+1.5,py,source_col[ref]);label(src_x+7,py,ref,7.35,col=source_col[ref])
      }
      if (!is.na(tag) && nzchar(tag)) label(func_x,py,paste0("ref: ",tag),7.35,col="#505050")
    }
  }
  # Keep the four groups compact. All symbols retain their original scales.
  ky <- last_y+18
  boot_x <- 51
  label(boot_x,ky,"Bootstrap support (%)",8.2,"bold")
  xx <- boot_x+2.5+32*(0:3)
  key <- c("65\u201374","75\u201384","85\u201394","\u226595")
  dot(xx,rep(ky+13.5,4),node_size*1.35,node_color,"#555555",.55)
  for(i in 1:4) label(xx[i]+4,ky+13.5,key[i],7.75)
  sc <- fx(.1)-fx(0)
  sy <- ky+32
  line(boot_x,sy,boot_x+sc,sy,"#535353",.85)
  for (sx in c(boot_x,boot_x+sc)) line(sx,sy-2,sx,sy+2,"#535353",.8)
  label(boot_x,sy+10,"0.10 substitutions/site",7.65)
  ref_x <- 181
  label(ref_x,ky,"Reference source",8.2,"bold")
  tags <- names(source_col)[names(source_col) %in% rr$ref_source_tag[!s$asv]]
  for(i in seq_along(tags)){
    gx <- ref_x+2.5; gy <- ky+12+(i-1)*10.1
    square(gx,gy,source_col[tags[i]]);label(gx+5,gy,tags[i],7.35,col=source_col[tags[i]])
  }
  site_x <- 272
  label(site_x,ky,if(name=="Fig2") "Site" else "Sites",8.2,"bold")
  for(i in 1:4) {
    gy<-ky+12+(i-1)*10.1
    dot(site_x+2.5,gy,5,unname(site_col[i]))
    label(site_x+8.5,gy,c("AZ","SG","LC","NA")[i],7.5)
  }
  mean_x <- 312
  label(mean_x,ky,"Mean relative abundance (%)",8.2,"bold")
  for (i in seq_along(key_values)) {
    v <- key_values[i]; kx <- mean_x+c(7,47,89)[(i-1)%%3+1]
    gy <- ky+14+floor((i-1)/3)*20.5
    dot(kx,gy,diameter(v),if (v==0) "white" else "#787878")
    label(kx+diameter(v)/2+2.65,gy,format(v,trim=TRUE,scientific=FALSE),7.8)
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
