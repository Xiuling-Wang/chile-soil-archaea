# Reproduce site and depth contrasts for the two DNA pools in Table B2A.
# From the archaea repository root supply a new output directory.
suppressPackageStartupMessages({library(vegan);library(permute)})
args=commandArgs(TRUE)
stopifnot(length(args)==1L,!file.exists(args[1]))
target=args[1]
dir.create(target)
A='.'
en=read.csv('data/env_2024.csv',check.names=FALSE)
mean_by_profile <- function(x, group) {
  n <- table(group)
  m <- rowsum(x, group, reorder = TRUE)
  sweep(m, 1, as.numeric(n[rownames(m)]), "/")
}
# Recreate B2 using 62_design_aware_site_depth_audit and 65_unrarefied_composition
arc=as.matrix(read.delim(file.path(A,"data/arc_60cm_202rare/asv_202.txt"),row.names=1,check.names=FALSE))
un=as.matrix(read.delim(file.path(A,'data/arc_unrarefild/ASV_Arc_200cm_delete_less200.txt'),row.names=1,check.names=FALSE))[,colnames(arc)]
stopifnot(ncol(arc)==95,all(colSums(arc)==202))
collect=function(x,pool,scenario,robust=FALSE){
 m=en[match(colnames(x),en$sample_id),];stopifnot(identical(colnames(x),m$sample_id))
 m$profile=factor(m$site_pit)
 m=m[m$dna_type==pool,];mat=t(x[,m$sample_id,drop=FALSE]);lev=unique(as.character(m$profile))
 if(robust)lev=sort(lev)
 pr=mean_by_profile(decostand(mat,"total"),m$profile)[lev,,drop=FALSE]
 pr=pr[,colSums(pr)>0,drop=FALSE]
 site=factor(m$site[match(lev,m$profile)])
 stopifnot(nrow(pr)==12,all(table(site)==3))
 set.seed(if(robust)20260713 else 20260711)
 dis=if(robust)vegdist(pr,"robust.aitchison")else vegdist(decostand(pr,"hellinger"),"bray")
 model=adonis2(dis~site,permutations=9999)
 set.seed(20260711);dp=permutest(betadisper(dis,site),permutations=9999)$tab[1,'Pr(>F)']
 output=function(a,j,test,disp=NA_real_) data.frame(scenario,pool,n=nrow(mat),test,df=a$Df[j],ss=a$SumOfSqs[j],R2=a$R2[j],F=a$F[j],p=a[['Pr(>F)']][j],disp)
 site_r=output(model,1,if(robust)'Aitchison' else 'Site',dp)
 if(robust)return(site_r)
 dd=vegdist(decostand(mat,'hellinger'),'bray')
 set.seed(20260711);da=adonis2(dd~profile+depth,data=m,permutations=how(blocks=m$profile,nperm=9999),by="margin")
 rbind(site_r,output(da,match("depth",rownames(da)),"Depth"))
}
both=function(x,label,robust=FALSE)do.call(rbind,lapply(c('iDNA','eDNA'),function(p)collect(x,p,label,robust)))
b2=rbind(both(arc,'R0'),both(un,'raw',TRUE))
print(b2,digits=8)
stopifnot(max(abs(b2$R2[1:4]-c(.5707043,.048926,.6052126,.0447598)))<1e-7)
write.csv(b2,file.path(target,"B2.csv"),row.names=FALSE)
