# Independent figure script. Source in RStudio or use Rscript scripts/fig3.R
# Full PLACO+ statistics are reduced ONLY for display. Cache validated by file size and mtime.
local({
suppressPackageStartupMessages({library(data.table);library(grid);library(R.utils)})
setDTthreads(4)
paths=unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
args=sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs=c(dirname(c(paths,args,character())),getwd(),file.path(getwd(),"scripts"))
home=dirname(normalizePath(dirs[file.exists(file.path(dirs,"fig3.R"))][1],winslash="/",mustWork=TRUE))
base=file.path(home,"analysis");out=file.path(base,Sys.getenv("FLT_PLOT_DIR","main_plot"))
cache=file.path(out,"cache")
dir.create(cache,recursive=TRUE,showWarnings=FALSE)
supp=file.path(out,"supplementary")
dir.create(supp,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,"source_data"),recursive=TRUE,showWarnings=FALSE)
read=function(f)fread(file.path(base,paste0(f,".tsv")),sep="\t",na.strings=c("NA",""))
export=function(x,name)fwrite(x,file.path(out,"source_data",paste0("Fig3_",name,".tsv")),sep="\t",na="NA")
pairs=paste(rep(c("EA","Cog","NonCog"),each=2),c("Coffee","Tea"),sep="_")

# B. PLACO+ tracks and phenotype categories from fig_manhattan_phewas.R.
# This integrated table supplies FUMA lead identifiers and positions only.
lead=read("09_integrate/lead_lava")[,pair:=sub("_PLACOplus.*","",job)]
qc=read("09_integrate/review_1e5/lead_match_qc")[,pair:=sub("_PLACOplus.*","",job)]
stopifnot(setequal(pairs,qc$pair),!anyDuplicated(lead,by=c("pair","SNP")))
# Same chromosome scale for every plot. GRCh38 length inferred from maximum observed positions below.
getpoints=function(k){
 id=sub("_FUMA.txt.gz$","",qc[pair==k,input])
 f=list.files(file.path(base,"07_placo"),pattern=paste0("^",id,"_all[.]tsv[.]gz$"),full.names=TRUE,recursive=TRUE)
 f=f[grepl("PLACOplus/full/",f,fixed=T)]
 dir=file.path(base,"09_integrate/fuma_result",basename(chartr("\\","/",qc[pair==k,folder])))
 ind=file.path(dir,"IndSigSNPs.txt")
 src=c(f,ind,file.path(base,"09_integrate/lead_lava.tsv"))
 stopifnot(length(f)==1,all(file.exists(src)))
 stamp=list(src,file.size(src),as.numeric(file.mtime(src)),1L)
 temp=file.path(cache,paste0(k,".rds"))
 if(file.exists(temp)){
  z=readRDS(temp)
  if(identical(z$stamp,stamp))return(z)
 }
 message("Preparing ",k)
 a=fread(f,select=c("SNP","CHR","POS","P_PLACO"),showProgress=FALSE)
 setnames(a,"P_PLACO","P")
 s=fread(sub("_all.tsv.gz$","_summary.tsv",f))
 stopifnot(nrow(a)==s$n_tested,all(a$CHR%in%1:22),all(a$POS>0),all(is.finite(a$P)&a$P>=0&a$P<=1))
 sizes=a[,.(length=max(POS)),by=CHR]
 hits=a[P<=1e-5]
 ii=fread(ind)$rsID
 l=lead[pair==k]
 h=hits[match(l$SNP,SNP)]
 stopifnot(all(ii%in%hits$SNP),all(h$POS==l$BP38),all(h$CHR==l$CHR),all(abs(h$P/l$P-1)<1e-4),sum(hits$P<5e-8)==s$n_gws)
 hits[,type:=fifelse(SNP%chin%l$SNP,"Lead",fifelse(SNP%chin%ii,"Independent","Other"))]
 # Keep one actual SNP per 500 kb by 0.10 log-P cell under the suggestive line.
 b=a[P>1e-5,.(CHR,POS,y=-log10(P))]
 b=b[!duplicated(CHR*1e6+floor(POS/5e5)*100+floor(y*10))]
 z=list(stamp=stamp,b=b,hits=hits,sizes=sizes,n=nrow(a))
 saveRDS(z,temp,compress=FALSE)
 z
}
data=list()
for(k in pairs){data[[k]]=getpoints(k);gc()}
ink="#19334A";muted="#526779";line="#D7E2E8";sea="#167F84";blue="#3467A3";gold="#C96532";purple="#77559D"
pal=c(sea,sea,blue,blue,purple,purple)
# Coordinates use 1/72 inch, measured from the top left.
ux=function(x)unit(x/72,"inches")
uy=function(y)unit(1,"npc")-ux(y)
txt=function(x,y,t,size=10,col=ink,b=FALSE,just="left",face=if(b)2 else 1)
 grid.text(t,ux(x),uy(y),just=c(just,"centre"),gp=gpar(fontfamily="sans",fontsize=size,fontface=face,col=col,lineheight=1))
boxx=function(x,y,w,h,c)grid.rect(ux(x),uy(y),ux(w),ux(h),just=c("left","top"),gp=gpar(fill=c,col=NA))
ln=function(x,y,X,Y,c=line,l=1)grid.segments(ux(x),uy(y),ux(X),uy(Y),gp=gpar(col=c,lwd=l))
dot=function(x,y,r,c,edge=NA,l=1)grid.circle(ux(x),uy(y),ux(r),gp=gpar(fill=c,col=edge,lwd=l))
mx=rbindlist(lapply(data,function(z)z$sizes))[,.(span=max(length)),by=CHR][order(CHR)]
gap=5e6
mx[,offset:=cumsum(span+gap)-span-gap]
gx=function(chr,bp) 62+860*(mx$offset[chr]+bp)/sum(mx$span+gap)
stopifnot(identical(as.integer(mx$CHR),1:22))
hi=rbindlist(lapply(data,function(z)z$hits),idcol="pair")
hi[,score:=-log10(pmax(P,.Machine$double.xmin))]
# Rank each rsID once across both displayed FUMA classes within each pair.
# Lead takes precedence when an SNV is also listed in IndSigSNPs.
nLabels=10L
top=hi[type %chin% c("Lead","Independent")][order(pair,P,CHR,POS,SNP)]
top=unique(top,by=c("pair","SNP"))[,head(.SD,nLabels),by=pair]
top[,rank:=seq_len(.N),by=pair]
top[,category:=fifelse(type=="Lead","Lead SNVs","IndSig SNVs")]
hi[top,on=.(pair,SNP),label_rank:=i.rank]
hi[,labelled:=!is.na(label_rank)]
stopifnot(all(hi[,sum(labelled),by=pair]$V1==nLabels))
export(top,"b_top10")
export(hi,"b_placo_hits")
audit=rbindlist(lapply(pairs,function(k){
 a=hi[pair==k];l=lead[pair==k]
 data.table(pair=k,tested=data[[k]]$n,background_displayed=nrow(data[[k]]$b),suggestive=nrow(a),
 genome_wide=sum(a$P<5e-8),leads=nrow(l),loci=uniqueN(l$locus),gws_loci=uniqueN(l[P<5e-8,locus]))
}))
export(audit,"b_manhattan_counts")
# Render the dense background as a raster. Keep leads, axes and text as PDF vectors.
# Panel B layout in points. Scale both word positions and type to retain spacing.
trackHeight=160
rowStep=trackHeight+96
cloudScale=0.84
track=function(i,y){
 k=pairs[i];b=data[[k]]$b;a=hi[pair==k]
 left=62; lengthx=860
 scoremax=max(14,ceiling(max(hi$score)))
 fy=function(v)y+14+trackHeight-v*trackHeight/scoremax
 
 txt(51,y-18,titles[i],16,pal[i],T)
 txt(923,y-18,sprintf("%s variants      /      %d leads      /      %d loci at P < 5e-8",format(audit$tested[i],big.mark=","),audit$leads[i],audit$gws_loci[i]),12,muted,FALSE,"right")
 ln(62,fy(0),922,fy(0))
 im=matrix(NA_character_,nrow=ceiling(5*trackHeight/scoremax*4),ncol=3440)
 ix=pmin(ncol(im)-1,pmax(2,round(4*(gx(b$CHR,b$POS)-62))))
 iy=pmin(nrow(im)-1,pmax(2,nrow(im)-round(4*b$y*trackHeight/scoremax)))
 for(u in -1:1)for(v in -1:1)im[cbind(iy+u,ix+v)]=c("#7196B2","#334F77")[1+b$CHR%%2]
 grid.raster(as.raster(im),ux(62),uy(fy(0)),width=ux(lengthx),height=ux(nrow(im)/4),just=c("left","bottom"),interpolate=FALSE)
 for(val in c(5,-log10(5e-8)))grid.segments(ux(62),uy(fy(val)),ux(922),uy(fy(val)),gp=gpar(col=if(val==5)sea else gold,lwd=1,lty=2))
 txt(51,fy(c(0,5,10,14)),c(0,5,10,14),11,muted,FALSE,"right")
 txt(gx(mx$CHR,mx$span/2),fy(0)+10,1:22,11,muted,FALSE,"centre")
 for(t in c("Other","Independent","Lead")){
  e=a[type==t]
  dot(gx(e$CHR,e$POS),fy(e$score),switch(t,Lead=2.5,Independent=1.75,Other=.78),
    switch(t,Lead="#B13248",Independent="#E7A23A",Other="#567696"),if(t=="Lead")"white" else NA,.65)
 }
 l=a[labelled==TRUE][order(CHR,POS)]
 xx=gx(l$CHR,l$POS)
 # Minimum separation with the least displacement along the chromosome axis.
 gapLabel=74
 shift=gapLabel*(seq_along(xx)-1)
 tx=pmax(96,pmin(886-max(shift),stats::isoreg(xx-shift)$yf))+shift
 stopifnot(all(diff(tx)>=gapLabel-1e-6))
 ln(xx,fy(l$score)-3,tx,y+9,"#8497A8",.75)
 txt(tx,y+2,l$SNP,11,ifelse(l$type=="Lead","#9F2940","#985F08"),T,"centre")
}
a=read("10_phewas/plot_phenotypes")
cv=read("10_phewas/source_coverage")
use=cv[,.(ok=all(status=="complete") && setequal(query_snp,lead$SNP)),by=source][ok==TRUE,source]
stopifnot(all(a$p<1e-5),all(a$source%in%use),all(a$analysis_scope=="phenotype"),!any(a$input_trait))
den=sapply(pairs,function(k)uniqueN(lead[pair==k,locus]))
num=sapply(pairs,function(k)uniqueN(a[pair==k,locus]))
src=paste(sub("GWASCatalog","GWAS Catalog",use),collapse=" + ")
summ=function(field,name){
 d=a[,.(pair,locus,term=get(field),is_fallback)]
 g=d[,.(records=.N,n=uniqueN(locus),direct=uniqueN(locus[!is_fallback])),by=.(pair,term)]
 grid= CJ(pair=pairs,term=unique(g$term))
 g=merge(grid,g,all.x=TRUE)
 for(v in c("records","n","direct"))set(g,which(is.na(g[[v]])),v,0L)
 g[,total:=den[pair]][,fraction:=n/total]
 stopifnot(all(g$n<=g$total))
 export(g,name)
 g
}
cl=summ("trait_class","b_catalog_classes")
cloud=function(d,k){
 z=d[pair==k & n>0,.(pair,word=term,freq=n,records)]

 setorder(z,-freq,word)
 if(!nrow(z))return(z)
 z[,word:=paste0(toupper(substr(word,1,1)),substring(word,2))]
 for(ab in c("Camsis","Siops","Isei","Bmi","Hdl","Ldl","Adhd","Dna","Rna","Bmd","Ukb"))
  z[,word:=sub(paste0("^",ab,"\\b"),toupper(ab),word)]
 q=quantile(z$freq,seq(0,1,.1),names=FALSE)
 z[,color:=fcase(freq>q[10],"#E64B35",freq>q[9],"#4DBBD5",freq>q[6],"#00A087",freq>q[3],"#3C5488",default="#F39B7F")]
 z
}
# Device-measured rectangles prevent overlap. Refit the whole panel if needed.
place=function(z,w,h){
 if(!nrow(z))return(NULL)
 widths=vapply(z$word,function(t)convertWidth(grobWidth(textGrob(t,gp=gpar(fontfamily="sans",fontface=2,fontsize=20))),"inches",valueOnly=T)*72/20,0)
 target=9+23*sqrt(z$freq/max(z$freq))
 target=target*min(1,(w-12)/max(target*widths))
 for(scale in min(1,sqrt(.68*w*h/sum((widths*target+10)*(target*1.12+3))))*.92^(0:40)){
  sizes=target*scale
  boxes=matrix(numeric(),0,4)
  for(i in seq_len(nrow(z))){
   ww=widths[i]*sizes[i]+max(6,nchar(z$word[i])*.65);hh=1.12*sizes[i]+3
   xs=seq(0,w/2,by=4);ys=seq(0,h/2,by=2)
   xs=c(0,xs[-1],-xs[-1]);ys=c(0,ys[-1],-ys[-1])
   xs=xs[abs(xs)<=(w-ww)/2];ys=ys[abs(ys)<=(h-hh)/2]
   if(!length(xs)||!length(ys))break
   x=rep(xs,times=length(ys));y=rep(ys,each=length(xs))
   for(j in rev(seq_len(nrow(boxes)))){
    ok=abs(x-boxes[j,1])>=(ww+boxes[j,3])/2 | abs(y-boxes[j,2])>=(hh+boxes[j,4])/2
    x=x[ok];y=y[ok]
   }
   if(!length(x))break
   idx=which.min((x/w)^2+(y/h)^2)
   boxes=rbind(boxes,c(x[idx],y[idx],ww,hh))
  }
  if(nrow(boxes)==nrow(z))return(data.table(x=boxes[,1],y=boxes[,2],fs=sizes))
 }
 stop("Cloud layout needs more space")
}

clouds=lapply(pairs,function(k)cloud(cl,k))
export(rbindlist(clouds),"b_cloud")
titles=paste(rep(c("EA","CogEA","NonCogEA"),each=2),"/",c("Unsweetened coffee","Unsweetened tea"))

panelB=function(index,y){
 txt(16,y,if(length(index)==4)"b" else "S",22,ink,T)
 txt(43,y,"PLACO+ associations",19,ink,T)
 dot(292,y,4,"#B13248");txt(303,y,"Lead SNVs",13)
 dot(411,y,3.5,"#E7A23A");txt(423,y,"IndSig SNVs",13)
 for(j in 1:2){
   x=c(609,750)[j]
   grid.segments(ux(x),uy(y),ux(x+31),uy(y),gp=gpar(col=c(sea,gold)[j],lty=2))
   txt(x+37,y,c("P = 1e-5","P = 5e-8")[j],13)
 }
 txt(961,y,"PheWAS",19,ink,T)
 txt(1522,y,src,13,muted,F,"right")
 for(r in seq_along(index)){
   k=index[r];yy=y+62+(r-1)*rowStep
   ln(20,yy-40,1521,yy-40)
   track(k,yy)
   grid.text(expression(-log[10](italic(P))),ux(18),uy(yy+14+trackHeight/2),rot=90,gp=gpar(col=ink,fontsize=13))
   z=clouds[[k]]
   txt(1241,yy-18,sprintf("%d / %d loci with phenotype associations",num[k],den[k]),12,muted,F,"centre")
   pos=place(z,555,165)
   for(i in seq_len(nrow(z)))txt(1241+cloudScale*pos$x[i],yy+14+trackHeight/2+cloudScale*pos$y[i],z$word[i],cloudScale*pos$fs[i],z$color[i],T,"centre")
 }
 txt(495,yy+trackHeight+47,"Chromosome (GRCh38)",13,ink,F,"centre")
 txt(1241,yy+trackHeight+55,"Word size reflects the number of distinct loci within each pair.",12,muted,F,"centre")
}


# A. LAVA, all six tests families shown on identical axes.
lava=fread(file.path(base,"03_lava/lava_six.csv"))
stopifnot(all(abs(lava$bonf_six-p.adjust(lava$p,"bonferroni"))<1e-7),
 all(abs(lava$BH_six-p.adjust(lava$p,"BH"))<1e-7),all(abs(lava$rho)<=1))
export(lava,"a_lava")
panelA=function(){
 txt(16,25,"a",22,ink,T)
 txt(43,25,"Local genetic correlations (LAVA)",19,ink,T)
 dot(795,25,5,sea);txt(808,25,"FDR only",14)
 dot(932,25,5,"#BB4954");txt(945,25,sprintf("Bonferroni (0.05 / %d tests)",nrow(lava)),14)
 dot(1215,25,5,"#93ABBF");txt(1228,25,"Other tested regions",14)
 for(j in 1:6){
   x=170+245*(j-1)
   z=lava[X==rep(c("G741","G858"),each=3)[j] & Y==rep(c("edu","noncog","cog"),2)[j]][order(-p)]
   stopifnot(nrow(z)>0)
   txt(x,71,paste(rep(c("EA","NonCogEA","CogEA"),2)[j],"/",if(j<=3)"Coffee" else "Tea"),16,ink,T,"centre")
   Y=function(t)286-25*t
   for(t in seq(0,6,2)){
     ln(x-104,Y(t),x+104,Y(t))
     if(j==1)txt(x-111,Y(t),t,13,muted,F,"right")
   }
   ln(x,286,x,92)
   cut=Y(-log10(.05/nrow(lava)))
   grid.segments(ux(x-104),uy(cut),ux(x+104),uy(cut),gp=gpar(col="#BB4954",lty=2))
   dot(x+103*z$rho,Y(-log10(z$p)),3.7,ifelse(z$bonf_six<.05,"#BB4954",ifelse(z$BH_six<.05,sea,"#93ABBFAD")))
   txt(x-99,101,paste("n =",nrow(z)),13,muted)
   txt(x+103*(-1:1),303,-1:1,13,muted,F,"centre")
 }
 grid.text(expression(-log[10](italic(P))),ux(20),uy(190),rot=90,gp=gpar(col=ink,fontsize=15))
 txt(770,328,expression("Local genetic correlation"~(rho)),15,ink,F,"centre")
 ln(16,347,1522,347)
}
# Output: main figure and supplements.
render=function(name,w,h,draw){
 for(ext in c("preview","pdf","png")){
   target=file.path(if(ext=="preview")cache else if(grepl("_Supp_",name))supp else out,paste0(name,if(ext=="pdf")".pdf" else ".png"))
   if(ext=="pdf")cairo_pdf(target,w/72,h/72,bg="white") else
     png(target,width=w/72,height=h/72,units="in",res=if(ext=="preview")54 else 300,type="cairo",bg="white")
   tryCatch({grid.newpage();draw()},finally=dev.off())
 }
}

render("Fig3",1540,416+4*rowStep,function(){
 panelA()
 panelB(c(5,6,3,4),373)
})
render("Fig3_Supp_EA",1540,68+2*rowStep,function()panelB(1:2,25))
writeLines(c("Figure 3. Local genetic correlations and shared loci for unsweetened coffee and tea.",
"a. LAVA for six pairs. Each point represents one tested region. Both BH and Bonferroni corrections span all six pairs. Dashed lines denote the Bonferroni threshold.",
"b. PLACO+ tracks and PheWAS categories for unsweetened drinks. FUMA lead selection used P < 1e-5. The orange line marks P = 5e-8. Background SNPs are thinned. Lead SNVs are shown in red. IndSig SNVs in gold exclude leads. Labels indicate the ten smallest PLACO+ P values across these two classes per pair, including suggestive associations where applicable.",
paste(src,"associations at P < 1e-5 include linked independent SNPs when necessary. Counts refer to distinct FUMA loci across all eligible leads, including suggestive loci. Word sizes and colour quantiles are relative to each pair. Input traits are excluded.")),file.path(out,"Fig3_legend.txt"))
})
