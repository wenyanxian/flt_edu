# Independent figure script. Source in RStudio or use Rscript scripts/fig3.R
# Full PLACO+ statistics are reduced ONLY for display.
local({
suppressPackageStartupMessages({library(data.table);library(grid);library(R.utils)})
setDTthreads(4)
paths=unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
args=sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs=c(dirname(c(paths,args,character())),getwd(),file.path(getwd(),"scripts"))
home=dirname(normalizePath(dirs[file.exists(file.path(dirs,"fig3.R"))][1],winslash="/",mustWork=TRUE))
source(file.path(home,"scripts/lib/figure_type.R"),local=TRUE,encoding="UTF-8")
base=file.path(home,"analysis");out=file.path(base,Sys.getenv("FLT_PLOT_DIR","main_plot"))
legends=file.path(out,"legends")
dir.create(legends,recursive=TRUE,showWarnings=FALSE)
supp=file.path(out,"supplementary")
dir.create(supp,recursive=TRUE,showWarnings=FALSE)
read=function(f)fread(file.path(base,paste0(f,".tsv")),sep="\t",na.strings=c("NA",""))
pairs=paste(rep(c("EA","Cog","NonCog"),each=2),c("Coffee","Tea"),sep="_")

# Match FUMA leads to PLACO+ by rsID. FUMA uses GRCh37, the plot uses GRCh38.
qc=read("09_integrate/review_1e5/lead_match_qc")[,pair:=sub("_PLACOplus.*","",job)]
stopifnot(setequal(pairs,qc$pair),!anyDuplicated(qc$pair))
# Same chromosome scale for every plot. GRCh38 length inferred from maximum observed positions below.
getpoints=function(k){
 id=sub("_FUMA.txt.gz$","",qc[pair==k,input])
 f=list.files(file.path(base,"07_placo"),pattern=paste0("^",id,"_all[.]tsv[.]gz$"),full.names=TRUE,recursive=TRUE)
 f=f[grepl("PLACOplus/full/",f,fixed=T)]
 dir=file.path(base,"09_integrate/fuma_result",basename(chartr("\\","/",qc[pair==k,folder])))
 ind=file.path(dir,"IndSigSNPs.txt")
 leadfile=file.path(dir,"leadSNPs.txt")
 src=c(f,ind,leadfile)
 stopifnot(length(f)==1,all(file.exists(src)))
 message("Preparing ",k)
 a=fread(f,select=c("SNP","CHR","POS","P_PLACO"),showProgress=FALSE)
 setnames(a,"P_PLACO","P")
 s=fread(sub("_all.tsv.gz$","_summary.tsv",f))
 stopifnot(nrow(a)==s$n_tested,all(a$CHR%in%1:22),all(a$POS>0),all(is.finite(a$P)&a$P>=0&a$P<=1))
 sizes=a[,.(length=max(POS)),by=CHR]
 hits=a[P<=1e-5]
 ii=fread(ind)$rsID
 l=fread(leadfile)[,.(locus=GenomicLocus,SNP=rsID,CHR=chr,P=p)]
 stopifnot(nrow(l)==qc[pair==k,matched],!anyDuplicated(l$SNP))
 h=hits[match(l$SNP,SNP)]
 stopifnot(!anyNA(h$POS),!anyDuplicated(hits$SNP))
 l[,BP38:=h$POS]
 stopifnot(all(ii%in%hits$SNP),all(h$CHR==l$CHR),all(abs(h$P/l$P-1)<1e-4),sum(hits$P<5e-8)==s$n_gws)
 hits[,type:=fifelse(SNP%chin%l$SNP,"Lead",fifelse(SNP%chin%ii,"Independent","Other"))]
 # Keep one actual SNP per 500 kb by 0.10 log-P cell under the suggestive line.
 b=a[P>1e-5,.(CHR,POS,y=-log10(P))]
 b=b[!duplicated(CHR*1e6+floor(POS/5e5)*100+floor(y*10))]
 l[,P:=h$P]
 z=list(b=b,hits=hits,sizes=sizes,n=nrow(a),leads=l)
 z
}
data=list()
for(k in pairs){data[[k]]=getpoints(k);gc()}
lead=rbindlist(lapply(data,function(z)z$leads),idcol="pair")
ink="#19334A";muted="#526779";line="#D7E2E8";sea="#167F84";blue="#3467A3";gold="#C96532";purple="#77559D"
pal=c(sea,sea,blue,blue,purple,purple)
# Coordinates use 1/72 inch, measured from the top left.
ux=function(x)fig_unit(x)
uy=function(y)unit(1,"npc")-ux(y)
txt=function(x,y,t,size=10,col=ink,b=FALSE,just="left",face=if(b)2 else 1)
 grid.text(t,ux(x),uy(y),just=c(just,"centre"),gp=fig_gp(fontsize=size,fontface=face,col=col,lineheight=1))
boxx=function(x,y,w,h,c)grid.rect(ux(x),uy(y),ux(w),ux(h),just=c("left","top"),gp=fig_gp(fill=c,col=NA))
ln=function(x,y,X,Y,c=line,l=1)grid.segments(ux(x),uy(y),ux(X),uy(Y),gp=fig_gp(col=c,lwd=l))
dot=function(x,y,r,c,edge=NA,l=1)grid.circle(ux(x),uy(y),ux(r),gp=fig_gp(fill=c,col=edge,lwd=l))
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
audit=rbindlist(lapply(pairs,function(k){
 a=hi[pair==k];l=lead[pair==k]
 data.table(pair=k,tested=data[[k]]$n,background_displayed=nrow(data[[k]]$b),suggestive=nrow(a),
 genome_wide=sum(a$P<5e-8),leads=nrow(l),loci=uniqueN(l$locus),gws_loci=uniqueN(l[P<5e-8,locus]))
}))
# Render the dense background as a raster. Keep leads, axes and text as PDF vectors.
# Panel B layout in points. Scale both word positions and type to retain spacing.
trackHeight=160
rowStep=trackHeight+96
cloudScale=0.93
track=function(i,y){
 k=pairs[i];b=data[[k]]$b;a=hi[pair==k]
 left=62; lengthx=860
 scoremax=5*ceiling(max(15,max(hi$score))/5)
 fy=function(v)y+14+trackHeight-v*trackHeight/scoremax
 


 im=matrix(NA_character_,nrow=ceiling(5*trackHeight/scoremax*4),ncol=3440)
 ix=pmin(ncol(im)-1,pmax(2,round(4*(gx(b$CHR,b$POS)-62))))
 iy=pmin(nrow(im)-1,pmax(2,nrow(im)-round(4*b$y*trackHeight/scoremax)))
 for(u in -1:1)for(v in -1:1)im[cbind(iy+u,ix+v)]=c("#7196B2","#334F77")[1+b$CHR%%2]
 grid.raster(as.raster(im),ux(62),uy(fy(0)),width=ux(lengthx),height=ux(nrow(im)/4),just=c("left","bottom"),interpolate=FALSE)
 for(val in c(5,-log10(5e-8)))grid.segments(ux(62),uy(fy(val)),ux(922),uy(fy(val)),gp=fig_gp(col=if(val==5)sea else gold,lwd=1,lty=2))
 # Draw axes above the raster on a common scale for every trait pair.
 xt=gx(mx$CHR,mx$span/2)
 yt=seq(0,scoremax,by=5)
 ln(left,fy(0),left+lengthx,fy(0),"black",1.15)
 ln(left,fy(0),left,fy(scoremax),"black",1.15)
 ln(xt,fy(0),xt,fy(0)+4,"black",1)
 ln(left-4,fy(yt),left,fy(yt),"black",1)
 txt(left-9,fy(yt),yt,11,"black",FALSE,"right")
 txt(xt,fy(0)+13,mx$CHR,11,"black",FALSE,"centre")
 txt(left+lengthx/2,fy(0)+32,"Chromosome (GRCh38)",13,"black",FALSE,"centre")
 for(t in c("Other","Independent","Lead")){
  e=a[type==t]
  dot(gx(e$CHR,e$POS),fy(e$score),switch(t,Lead=2.5,Independent=1.75,Other=.78),
    switch(t,Lead="#B13248",Independent="#E7A23A",Other="#567696"),if(t=="Lead")"white" else NA,.65)
 }
 l=a[labelled==TRUE][order(CHR,POS)]
 xx=gx(l$CHR,l$POS)
 # Minimum separation with the least displacement along the chromosome axis.
 gapLabel=79
 shift=gapLabel*(seq_along(xx)-1)
 tx=pmax(96,pmin(886-max(shift),stats::isoreg(xx-shift)$yf))+shift
 stopifnot(all(diff(tx)>=gapLabel-1e-6))
 ln(xx,fy(l$score)-3,tx,y+9,"#8497A8",.75)
 txt(tx,y+2,l$SNP,-13.5,ifelse(l$type=="Lead","#9F2940","#985F08"),T,"centre")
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
 widths=vapply(z$word,function(t)convertWidth(grobWidth(textGrob(t,gp=gpar(fontfamily=fig_font,fontface=2,fontsize=20))),"inches",valueOnly=T)*72/20,0)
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
titles=paste0(rep(c("EA","CogEA","NonCogEA"),each=2),"\u2013Unsweetened ",c("coffee","tea"))

tracksAndClouds=function(index,y){
 txt(16,y,"a",0,"black",T);txt(1110,y,"b",0,"black",T)

 by=y+length(index)*rowStep+55
 dot(292,by,4,"#B13248");txt(303,by,"Lead SNVs",13)
 dot(411,by,3.5,"#E7A23A");txt(423,by,"IndSig SNVs",13)
 for(j in 1:2){
   x=c(609,750)[j]
   grid.segments(ux(x),uy(by),ux(x+31),uy(by),gp=fig_gp(col=c(sea,gold)[j],lty=2))
   txt(x+37,by,c("P = 1e-5","P = 5e-8")[j],13)
 }

 for(r in seq_along(index)){
   k=index[r];yy=y+62+(r-1)*rowStep
   track(k,yy)
   grid.text(expression(-log[10](italic(P))),ux(18),uy(yy+14+trackHeight/2),rot=90,gp=fig_gp(col=ink,fontsize=13))
   z=clouds[[k]]

   # Link each association track to its matched PheWAS categories.
   centre=yy+14+trackHeight/2
   edge="#ABB4BC"
   grid.rect(ux(1315),uy(centre),ux(414),ux(214),
             gp=fig_gp(col=edge,fill=NA,lwd=1.8,lty="54"))
   grid.segments(ux(928),uy(centre+7),ux(1104),uy(centre+7),
                 gp=fig_gp(col=edge,lwd=2,lty="54",lineend="butt"))
   grid.polygon(ux(c(1090,1106,1090,1095)),uy(centre+c(-2,7,16,7)),
                gp=fig_gp(col=NA,fill=edge))
   txt(1014,centre-19,sub("\u2013"," \u00d7\n",titles[k]),16,"black",T,"centre")
   pos=place(z,420,211)
   for(i in seq_len(nrow(z)))txt(1315+cloudScale*pos$x[i],centre+cloudScale*pos$y[i],z$word[i],-cloudScale*pos$fs[i],z$color[i],T,"centre")
 }

}

# Main figure and EA supplement.
render=function(name,w,h,draw){
 for(ext in c("pdf","png")){
   target=file.path(if(grepl("_Supp_",name))supp else out,paste0(name,if(ext=="pdf")".pdf" else ".png"))
   fig_device(target,ext,w,h)
  tryCatch({grid.newpage();draw()},finally=dev.off())
 }
}

render("Fig3",1540,101+4*rowStep,function()tracksAndClouds(c(5,6,3,4),22))
render("Fig3_Supp_EA",1540,101+2*rowStep,function()tracksAndClouds(1:2,22))
writeLines(c("Figure 3. Shared genetic loci and phenotypic associations of NonCogEA and CogEA with unsweetened coffee and tea. Results for EA appear in Fig3_Supp_EA.",
"a. PLACO+ tracks for unsweetened drinks. FUMA lead selection used P < 1e-5. The orange line marks P = 5e-8. Background SNPs are thinned. Lead SNVs are shown in red. IndSig SNVs in gold exclude leads. Labels indicate the ten smallest PLACO+ P values across these two classes per pair, including suggestive associations where applicable.",
paste("b. PheWAS categories.",src,"associations at P < 1e-5 include linked independent SNPs when necessary. Counts refer to distinct FUMA loci across all eligible leads, including suggestive loci. Word sizes and colour quantiles are relative to each pair. Input traits are excluded.")),file.path(legends,"Fig3_legend.txt"))
})
