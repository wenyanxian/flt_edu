# Independent figure script. Source in RStudio or use Rscript scripts/fig_manhattan_phewas.R
# Full PLACO+ statistics are reduced ONLY for display. Cache validated by file size and mtime.
local({
suppressPackageStartupMessages({library(data.table);library(grid);library(R.utils)})
setDTthreads(4)
paths=unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
args=sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs=c(dirname(c(paths,args,character())),getwd(),file.path(getwd(),"scripts"))
home=dirname(normalizePath(dirs[file.exists(file.path(dirs,"fig_manhattan_phewas.R"))][1],winslash="/",mustWork=TRUE))
base=file.path(home,"analysis");out=file.path(base,"main_plot")
cache=file.path(out,"cache")
dir.create(cache,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,"source_data"),recursive=TRUE,showWarnings=FALSE)
read=function(f)fread(file.path(base,paste0(f,".tsv")),sep="\t",na.strings=c("NA",""))
export=function(x,name)fwrite(x,file.path(out,"source_data",paste0(name,".tsv")),sep="\t",na="NA")
pairs=paste(rep(c("EA","Cog","NonCog"),each=2),c("Coffee","Tea"),sep="_")
titles=gsub("_","  /  ",pairs)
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
if(Sys.getenv("PHEWAS_ONLY")!="1")for(k in pairs){data[[k]]=getpoints(k);gc()}
ink="#19334A";muted="#526779";line="#D7E2E8";sea="#167F84";blue="#3467A3";gold="#C96532";purple="#77559D"
pal=c(sea,sea,blue,blue,purple,purple)
W=960
# Coordinates use 1/72 inch, measured from the top left.
ux=function(x)unit(x/72,"inches")
uy=function(y)unit(1,"npc")-ux(y)
txt=function(x,y,t,size=10,col=ink,b=FALSE,just="left",face=if(b)2 else 1)
 grid.text(t,ux(x),uy(y),just=c(just,"centre"),gp=gpar(fontfamily="sans",fontsize=size,fontface=face,col=col,lineheight=1))
boxx=function(x,y,w,h,c)grid.rect(ux(x),uy(y),ux(w),ux(h),just=c("left","top"),gp=gpar(fill=c,col=NA))
ln=function(x,y,X,Y,c=line,l=1)grid.segments(ux(x),uy(y),ux(X),uy(Y),gp=gpar(col=c,lwd=l))
dot=function(x,y,r,c,edge=NA,l=1)grid.circle(ux(x),uy(y),ux(r),gp=gpar(fill=c,col=edge,lwd=l))
wrap=function(t,n)paste(strwrap(t,width=n),collapse="\n")
header=function(num,title,sub){
 boxx(28,23,5,48,sea)
 txt(45,30,paste0("FLT   /   EDUCATION      +      ",num),10,sea,TRUE)
 txt(45,55,title,21,ink,TRUE)
 txt(30,88,sub,11,muted)
}
footer=function(y,a,b){
 ln(30,y,930,y);txt(30,y+16,a,9.6,muted);txt(30,y+32,b,9.6,muted)
}
render=function(name,h,draw){
 for(ext in c("pdf","png")){
  f=file.path(out,paste0(name,".",ext))
  if(ext=="pdf")cairo_pdf(f,width=W/72,height=h/72,bg="white") else png(f,width=W/72,height=h/72,units="in",res=300,type="cairo",bg="white")
  tryCatch({grid.newpage();draw()},finally=dev.off())
 }
}

if(Sys.getenv("PHEWAS_ONLY")!="1"){
# Figure 4: Manhattan tracks spanning chromosomes 1-22.
mx=rbindlist(lapply(data,function(z)z$sizes))[,.(span=max(length)),by=CHR][order(CHR)]
gap=5e6
mx[,offset:=cumsum(span+gap)-span-gap]
gx=function(chr,bp) 62+860*(mx$offset[chr]+bp)/sum(mx$span+gap)
stopifnot(identical(as.integer(mx$CHR),1:22))
hi=rbindlist(lapply(data,function(z)z$hits),idcol="pair")
hi[,score:=-log10(pmax(P,.Machine$double.xmin))]
top=lead[order(P),.SD[1],by=.(pair,locus)][order(P),head(.SD,4),by=pair]
hi[,labelled:=paste(pair,SNP)%chin%paste(top$pair,top$SNP)]
export(hi,"04_placo_hits")
audit=rbindlist(lapply(pairs,function(k){
 a=hi[pair==k];l=lead[pair==k]
 data.table(pair=k,tested=data[[k]]$n,background_displayed=nrow(data[[k]]$b),suggestive=nrow(a),
 genome_wide=sum(a$P<5e-8),leads=nrow(l),loci=uniqueN(l$locus),gws_loci=uniqueN(l[P<5e-8,locus]))
}))
export(audit,"04_manhattan_counts")
# Render the dense background as a raster. Keep leads, axes and text as PDF vectors.
track=function(i,y){
 k=pairs[i];b=data[[k]]$b;a=hi[pair==k]
 left=62; lengthx=860
 scoremax=max(14,ceiling(max(hi$score)))
 fy=function(v)y+124-v*110/scoremax
 txt(30,y-18,LETTERS[i],13,pal[i],T)
 txt(51,y-18,titles[i],12,ink,T)
 txt(923,y-18,sprintf("%s variants      /      %d leads      /      %d loci at P < 5e-8",format(audit$tested[i],big.mark=","),audit$leads[i],audit$gws_loci[i]),9.5,muted,FALSE,"right")
 ln(62,fy(0),922,fy(0))
 im=matrix(NA_character_,nrow=ceiling(5*110/scoremax*4),ncol=3440)
 ix=pmin(ncol(im)-1,pmax(2,round(4*(gx(b$CHR,b$POS)-62))))
 iy=pmin(nrow(im)-1,pmax(2,nrow(im)-round(4*b$y*110/scoremax)))
 for(u in -1:1)for(v in -1:1)im[cbind(iy+u,ix+v)]=c("#7196B2","#334F77")[1+b$CHR%%2]
 grid.raster(as.raster(im),ux(62),uy(fy(0)),width=ux(lengthx),height=ux(nrow(im)/4),just=c("left","bottom"),interpolate=FALSE)
 for(val in c(5,-log10(5e-8)))grid.segments(ux(62),uy(fy(val)),ux(922),uy(fy(val)),gp=gpar(col=if(val==5)sea else gold,lwd=1,lty=2))
 txt(51,fy(c(0,5,10,14)),c(0,5,10,14),8.5,muted,FALSE,"right")
 txt(gx(mx$CHR,mx$span/2),fy(0)+10,1:22,8.5,muted,FALSE,"centre")
 for(t in c("Other","Independent","Lead")){
  e=a[type==t]
  dot(gx(e$CHR,e$POS),fy(e$score),switch(t,Lead=2.5,Independent=1.75,Other=.78),
    switch(t,Lead="#B13248",Independent="#E7A23A",Other="#567696"),if(t=="Lead")"white" else NA,.65)
 }
 l=a[labelled==TRUE][order(CHR,POS)]
 xx=gx(l$CHR,l$POS)
 tx=pmax(96,pmin(886,xx))
 for(j in 2:length(tx))tx[j]=max(tx[j],tx[j-1]+70)
 tx[length(tx)]=min(886,tail(tx,1))
 for(j in (length(tx)-1):1)tx[j]=min(tx[j],tx[j+1]-70)
 ln(xx,fy(l$score)-3,tx,y+9,"#768C9C",.75)
 txt(tx,y+2,l$SNP,9.2,ink,T,"centre")
}
render("Fig_4_Manhattan",1234,function(){
 header("04","Genome-wide PLACO+ associations","Unsweetened coffee and tea preferences paired with educational attainment (EA), Cog and NonCog. Vertical axis: -log10 P.")
 dot(35,111,3,"#B13248");txt(45,111,"FUMA lead",10)
 dot(165,111,2.7,"#E7A23A");txt(176,111,"Other independent SNP",10)
 for(i in 1:2){
  x=c(370,550)[i]
  grid.segments(ux(x),uy(111),ux(x+30),uy(111),gp=gpar(col=c(sea,gold)[i],lty=2))
  txt(x+37,111,c("P = 1e-5","P = 5e-8")[i])
 }
 txt(923,111,"Chromosomes 1-22   /   GRCh38",10,muted,FALSE,"right")
 for(i in 1:6)track(i,154+(i-1)*174)
 footer(1182,"Each panel labels the lead SNPs of the four strongest FUMA loci. Background points are thinned for display only.",
 "Lead selection used P < 1e-5. The orange line marks the conventional genome-wide threshold. Loci can recur across panels.")
})

}
if(Sys.getenv("LOCAL_SCAN_FIG")=="1"){
# Supplement: local PheWAS. Unique SNPs for the scan; count loci within each pair.
p=read("10_phewas/lead_associations")
p[,dataset:=paste(group,trait,sep="/")]
stopifnot(setequal(p$SNP,lead$SNP),!anyDuplicated(p,by=c("SNP","dataset")))
ok=p[status=="ok"]
cut=.05/nrow(ok)
stopifnot(all(is.finite(ok$p)),all((ok$bonf<.05)==(ok$p<cut)))
excluded=c("ses/edu","ses/cog","ses/noncog","flt/G741","flt/G858")
q=ok[!dataset%chin%excluded]
groups=c("flt","ses","ocean","brain","covs")
gn=c("Food liking","Socioeconomic","Personality","Brain & mental health","Covariates")
cols=c(sea,blue,purple,"#B14C67",gold)
dict=file.path(dirname(dirname(home)),"files/flt.xlsx")
food=as.data.table(readxl::read_excel(dict,sheet="Sheet5"))
food[,name15:=sub(" liking( [(].*)?$","",phenotype_catalog)]
labels=c(ea="EA (alternate GWAS)",edu_degree="Degree attainment",edu_age="Age at leaving education",cp="Cognitive performance",
 mdd_2025="Major depression (2025)",scz="Schizophrenia",tdi="Townsend deprivation",bd="Bipolar disorder",
 anxiety_2026="Anxiety (2026)",income="Income",education="Education",physical_activity="Physical activity")
q[,name:=ifelse(group=="flt",food$name15[match(trait,food$id)],ifelse(trait%chin%names(labels),labels[trait],gsub("_"," ",trait)))]
q[,name:=paste0(toupper(substr(name,1,1)),substring(name,2))]
stopifnot(!anyNA(q$name))
q[,score:=-log10(pmax(p,1e-300))]
q[,g:=match(group,groups)]
traits=q[,.(tested=.N,hits=sum(p<1e-5),corrected=sum(p<cut),best=min(p),lead_SNP=SNP[which.min(p)]),by=.(dataset,group,trait,name,g)][order(g,trait)]
traits[,id:=seq_len(.N),by=g]
traits[,n:=.N,by=g]
edges=c(62,467,582,685,836,932)
traits[,x:=edges[g]+5+(edges[g+1]-edges[g]-10)*(id-.5)/n]
q[,x:=traits$x[match(dataset,traits$dataset)]]
export(traits,"05_scan_by_dataset")
h=merge(q[p<1e-5],lead[,.(SNP,pair,locus)],by="SNP",allow.cartesian=TRUE)
export(h[,.(pair,locus,SNP,group,trait,name,p,bonf,BH)],"05_PheWAS_hits")
counts=h[,.(loci=uniqueN(locus),strict=uniqueN(locus[p<cut])),by=.(pair,dataset)]
classes=h[,.(loci=uniqueN(locus),strict=uniqueN(locus[p<cut])),by=.(pair,group)]
tot=lead[,.(total=uniqueN(locus)),by=pair]
counts=merge(counts,tot,by="pair")
classes=merge(classes,tot,by="pair")
export(counts,"05_trait_loci");export(classes,"05_group_loci")
toprows=traits[hits>=20][order(g,-hits,name)]
stopifnot(nrow(toprows)>0)
drawrow=function(j,yy,d,lab,gi){
 if(j%%2==1)boxx(30,yy-10,900,21,"#F2F6F8")
 boxx(30,yy-9,3,18,cols[gi])
 txt(42,yy,lab,10,ink)
 for(i in 1:6){
  x=327+(i-1)*101
  total=tot[pair==pairs[i],total]
  z=d[pair==pairs[i]]
  n=if(nrow(z))z$loci else 0L
  b=if(nrow(z))z$strict else 0L
  if(n>0)boxx(x,yy-5,48*n/total,10,adjustcolor(cols[gi],alpha.f=.28))
  if(b>0)boxx(x,yy-5,48*b/total,10,cols[gi])
  txt(x+91,yy,sprintf("%d / %d",b,n),9,if(n>0)ink else "#93A3AF",FALSE,"right")
 }
}
H5=659+22*nrow(toprows)
render("Supplement_local_PheWAS",H5,function(){
 header("05","Phenome-wide associations of FUMA lead SNPs",
 sprintf("Local GWAS screen of %d unique leads. The five discovery traits are excluded from display. Related traits are retained.",uniqueN(p$SNP)))
 txt(30,119,"A    Association strength by GWAS dataset",13,ink,T)
 txt(926,119,sprintf("%s valid tests before exclusions",format(nrow(ok),big.mark=",")),10,muted,FALSE,"right")
 ymax=ceiling(max(q$score)/10)*10
 fy=function(v)340-190*v/ymax
 for(i in 1:5){
  x=edges[i];w=edges[i+1]-x
  boxx(x,143,w-2,197,"#F3F7F9")
  boxx(x,340,w-2,3,cols[i])
  txt(x+w/2,356,gn[i],9.4,cols[i],T,"centre")
  txt(x+w/2,370,paste(sum(traits$g==i),"datasets"),9,muted,FALSE,"centre")
 }
 for(v in seq(0,ymax,10)){
  ln(62,fy(v),932,fy(v),line,.6);txt(53,fy(v),v,9,muted,FALSE,"right")
 }
 grid.text("-log10 P",ux(20),uy(241),rot=90,gp=gpar(fontsize=10,col=ink))
 a=unique(q[,.(x,g,score=round(score,1))])
 dot(a$x,fy(a$score),.92,cols[a$g])
 grid.segments(ux(62),uy(fy(-log10(cut))),ux(932),uy(fy(-log10(cut))),gp=gpar(col=ink,lty=2))
 for(i in 1:5){
  z=traits[g==i][which.min(best)]
  txt(z$x,fy(-log10(z$best))-10,z$name,9,ink,T,if(z$x>847)"right" else if(z$x<108)"left" else "centre")
 }
 txt(30,400,"B    Distinct loci associated with each phenotype",13,ink,T)
 txt(930,400,sprintf("Dark / total    Bonferroni-adjusted P < 0.05 / raw P < 1e-5"),10,muted,FALSE,"right")
 for(i in 1:6){
  x=322+(i-1)*101
  boxx(x,418,99,32,pal[i])
  txt(x+49,428,titles[i],9.5,"white",T,"centre")
  txt(x+49,441,paste(tot[pair==pairs[i],total],"loci"),9,"white",FALSE,"centre")
 }
 txt(30,436,"GWAS groups",11,ink,T)
 for(j in 1:5)drawrow(j,467+22*(j-1),classes[group==groups[j]],gn[j],j)
 txt(30,581,"Individual GWAS datasets",11,ink,T)
 for(j in seq_len(nrow(toprows))){
  r=toprows[j];lab=if(r$trait=="income")paste0(r$name," (",r$group,")") else r$name
  drawrow(j,603+22*(j-1),counts[dataset==r$dataset],lab,r$g)
 }
 footer(H5-54,sprintf("Dashed line: P = %.2g (0.05 / %s). Panel A labels each group's strongest dataset. Vertical display precision is 0.1 log unit.",cut,format(nrow(ok),big.mark=",")),
 "Rows show datasets with at least 20 lead SNPs at P < 1e-5. Bar lengths are fractions of all loci in each pair. Counts are not additive.")
})
}
# Figure 5. Harmonised source coverage, distinct FUMA loci within each pair.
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
cl=summ("trait_class","05_catalog_classes")
tr=summ("canonical_trait","05_catalog_traits")
ranked=function(x)x[,.(count=sum(n),records=sum(records)),by=term][order(-count,term)]
labs=ranked(cl)$term
terms=head(ranked(tr)[records>=20,term],25)
H=322+23*(length(labs)+length(terms))
render("Supplement_PheWAS_counts",H,function(){
 header("05","Phenotypes linked to shared loci",paste0(src,"   /   P < 1e-5     |     Bars show the proportion of all loci in each pair. Numbers count distinct loci."))
 xx=263+112*(0:5)
 for(j in 1:6){
  x=xx[j]
  txt(x+50,120,sub("_.*","",pairs[j]),11,pal[j],TRUE,"centre")
  txt(x+50,136,sub(".*_","",pairs[j]),10,ink,FALSE,"centre")
  txt(x+50,154,sprintf("%d / %d",num[j],den[j]),11,ink,TRUE,"centre")
 }
 txt(30,154,"Loci with eligible associations",11,ink,TRUE)
 panel=function(y,title,d,items){
  boxx(30,y,900,23,"#E7EFF2");txt(37,y+11,title,11,ink,TRUE)
  for(i in seq_along(items)){
   z=y+13+23*i
   if(i%%2==0)boxx(30,z-11,900,22,"#F5F8FA")
   lab=items[i]
   lab=paste0(toupper(substr(lab,1,1)),substring(lab,2))
   for(ab in c("Camsis","Siops","Isei"))lab=sub(ab,toupper(ab),lab)
   fit=10*min(1,220/convertWidth(grobWidth(textGrob(lab,gp=gpar(fontsize=10))),"points",valueOnly=T))
   txt(37,z,lab,fit)
   for(j in 1:6){
    v=d[pair==pairs[j]&term==items[i]]
    x=xx[j]+5
    boxx(x,z-4,70,8,"#E3EAEF")
    if(v$n>0)boxx(x,z-4,70*v$fraction,8,pal[j])
    txt(x+94,z,v$n,10,if(v$n)ink else "#8B9BA6",v$n>0,"right")
   }
  }
 }
 panel(174,"A    Phenotype categories",cl,labs)
 panel(214+23*length(labs),"B    Top 25 phenotypes by summed locus count across pairs (at least 20 records)",tr,terms)
 footer(H-49,"Each bar spans 0 to 100%. Loci can contribute to multiple rows. Input traits and unclassified, composite, molecular and administrative records are excluded.",
 "FUMA lead SNPs (PLACO+ P < 1e-5). Catalog searches also include a linked independent significant SNP when the lead lacks a phenotype association.")
})

# MDD word clouds: within-pair quantiles, horizontal words, pentagonal HTML canvas.
cloud_dir=file.path(out,"PheWAS_wordcloud")
dir.create(cloud_dir,showWarnings=FALSE)
cloud=function(d,k,level){
 z=d[pair==k & n>0,.(pair,word=term,freq=n,records)]
 if(level=="trait") z=z[records>=20L]
 setorder(z,-freq,word)
 if(!nrow(z))return(z)
 z[,word:=paste0(toupper(substr(word,1,1)),substring(word,2))]
 for(ab in c("Camsis","Siops","Isei","Bmi","Hdl","Ldl","Adhd","Dna","Rna","Bmd","Ukb"))
  z[,word:=sub(paste0("^",ab,"\\b"),toupper(ab),word)]
 q=quantile(z$freq,seq(0,1,.1),names=FALSE)
 z[,color:=fcase(freq>q[10],"#E64B35",freq>q[9],"#4DBBD5",freq>q[6],"#00A087",freq>q[3],"#3C5488",default="#F39B7F")]
 if(requireNamespace("wordcloud2",quietly=T)&&requireNamespace("htmlwidgets",quietly=T)){
  w=wordcloud2::wordcloud2(as.data.frame(z[,.(word,freq)]),size=.65,minSize=2,color=z$color,
    backgroundColor="white",shape="pentagon",rotateRatio=0,shuffle=FALSE,widgetsize=c(1800,1200))
  htmlwidgets::saveWidget(w,file.path(cloud_dir,paste0(k,"_",level,"_n_loci_wordcloud.html")),
   selfcontained=FALSE,libdir="lib",title=paste(k,level,src,"P < 1e-5"))
 }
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
for(level in c("class","trait")){
 isclass=level=="class"
 clouds=lapply(pairs,function(k)cloud(if(isclass)cl else tr,k,level))
 export(rbindlist(clouds,fill=T),paste0("05_wordcloud_",level))
 render(if(isclass)"Fig_5_PheWAS" else "Fig_5_PheWAS_traits",1010,function(){
  header("05",if(isclass)"Shared loci by phenotype category" else "Shared loci by phenotype",
   paste0(src,"   /   P < 1e-5     |     ",if(isclass)"All eligible categories" else "At least 20 association records per phenotype within each pair"))
  for(j in seq_along(pairs)){
   cx=252+456*((j-1)%%2);y=115+278*((j-1)%/%2)
   ln(cx-216,y,cx+216,y)
   txt(cx-212,y+18,paste(LETTERS[j],"  ",titles[j]),13,ink,T)
   txt(cx+211,y+18,sprintf("%d / %d loci",num[j],den[j]),10,muted,F,"right")
   z=clouds[[j]]
   if(!nrow(z)){txt(cx,y+145,"No phenotypes meet the record threshold",11,muted,F,"centre");next}
   pos=place(z,428,232)
   for(i in seq_len(nrow(z)))txt(cx+pos$x[i],y+151+pos$y[i],z$word[i],pos$fs[i],z$color[i],T,"centre")
  }
  footer(951,"Larger words indicate more distinct FUMA loci. Colors reflect within-panel frequency quantiles. Compare word sizes within each panel only.",
   "Panel totals show loci with eligible associations / all loci before display filtering. Catalog results include linked independent SNPs where needed.")
 })
}
message("Saved figures to ",out)
})
