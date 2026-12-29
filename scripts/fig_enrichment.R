# FLT x education | FUMA, SMR, MAGMA and Metascape
# RStudio: Source this file. Command line: Rscript scripts/fig_enrichment.R
# Inputs are existing 09, 11 and 15 tables. No modelling or internet access.
local({
suppressPackageStartupMessages({library(data.table);library(grid)})
paths=unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
args=sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs=c(dirname(c(paths,args,character())),getwd(),file.path(getwd(),"scripts"))
home=dirname(normalizePath(dirs[file.exists(file.path(dirs,"fig_enrichment.R"))][1],winslash="/",mustWork=TRUE))
base=file.path(home,"analysis")
out=file.path(base,"main_plot")
dir.create(file.path(out,"source_data"),recursive=TRUE,showWarnings=FALSE)
read=function(f)fread(file.path(base,paste0(f,".tsv")),sep="\t",na.strings=c("NA",""))
export=function(x,name)fwrite(x,file.path(out,"source_data",paste0(name,".tsv")),sep="\t",na="NA")
pairs=paste(rep(c("EA","Cog","NonCog"),each=2),c("Coffee","Tea"),sep="_")
titles=gsub("_","  /  ",pairs)
pairlabels=gsub("_","\n",pairs)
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
# Circular trees, adapted from FLT/MDD s5_2_fuma_gene_plot.R.
# Include every locus assignment, with pair-specific FUMA IDs.
circular_mapping=function(){
 qc=read("09_integrate/review_1e5/lead_match_qc")
 qc[,pair:=sub("_PLACOplus.*","",job)]
 expected=read("15_enrichment/summary")
 check=read("15_enrichment/candidate_evidence")[mapped==TRUE]
 links=rbindlist(lapply(pairs,function(k){
  d=file.path(base,"09_integrate/fuma_result",basename(chartr("\\","/",qc[pair==k,folder])))
  g=fread(file.path(d,"genes.txt"))[posMapSNPs>0|eqtlMapSNPs>0]
  l=fread(file.path(d,"GenomicRiskLoci.txt"))
  g[,ensg:=sub("\\.[0-9]+$","",ensg)]
  g[is.na(symbol)|symbol=="",symbol:=ensg]
  stopifnot(setequal(g$ensg,check[pair==k,ensg]),uniqueN(g$ensg)==expected[pair==k,genes],
    !anyDuplicated(l$GenomicLocus),all(l$p<1e-5),sum(l$p<5e-8)==expected[pair==k,gws_loci])
  z=g[,.(locus=trimws(unlist(strsplit(as.character(GenomicLocus),":",fixed=T)))),by=.(ensg,symbol)]
  z=merge(unique(z),l[,.(locus=as.character(GenomicLocus),chr,start,end,lead=rsID,P_PLACO=p)],by="locus",all.x=T)
  stopifnot(!anyNA(z$lead),!anyDuplicated(z,by=c("ensg","locus")))
  z[,.(pair=k,component=sub("_.*","",k),drink=sub(".*_","",k),locus,chr,start,end,lead,P_PLACO,ensg,symbol)]
 }))
 # UCSC hg19 cytoBand BED is 0-based half-open. FUMA GRCh37 intervals are 1-based inclusive.
 # https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/cytoBand.txt.gz
 con=gzfile(file.path(home,"scripts/lib/hg19_cytoBand.txt.gz"),"rt")
 bands=tryCatch(fread(text=readLines(con),header=FALSE,col.names=c("chrom","lo","hi","band","stain")),finally=close(con))
 bands=bands[chrom%in%paste0("chr",1:22)]
 regions=unique(links[,.(pair,locus,chr,start,end,lead,P_PLACO)])
 leads=read("09_integrate/lead_lava")[,.(pair=sub("_PLACOplus.*","",job),lead=SNP,chr=CHR,lead_bp37=BP37)]
 regions=merge(regions,leads,by=c("pair","lead","chr"),all.x=TRUE)
 stopifnot(!anyDuplicated(regions,by=c("pair","locus")),all(regions$lead_bp37>=regions$start & regions$lead_bp37<=regions$end))
 regions[,cytoband:=vapply(seq_len(.N),function(i){
  b=bands[chrom==paste0("chr",regions$chr[i]) & lo<regions$end[i] & hi>=regions$start[i]][order(lo)]
  stopifnot(nrow(b)>0,b$lo[1]<regions$start[i],tail(b$hi,1)>=regions$end[i])
  paste0(regions$chr[i],paste(unique(c(b$band[1],tail(b$band,1))),collapse="-"))
 },"")]
 # Repeated cytobands remain separate FUMA loci.
 links=merge(links,regions[,.(pair,locus,cytoband,lead_bp37)],by=c("pair","locus"),all.x=TRUE)
 export(regions[order(pair,chr,start)],"01_circular_cytobands")
 setorder(links,pair,chr,start,locus,symbol,ensg)
 links[,overview:=P_PLACO<5e-8]
 links[,both_full:=uniqueN(drink)==2L,by=.(component,ensg)]
 links[,both_overview:=FALSE]
 links[overview==TRUE,both_overview:=uniqueN(drink)==2L,by=.(component,ensg)]
 export(links,"01_circular_locus_genes")
 counts=rbindlist(lapply(c("full","overview"),function(v){
  a=if(v=="full")links else links[overview==TRUE]
  a[,.(view=v,mapped_loci=uniqueN(locus),genes=uniqueN(ensg),links=.N,
     shared=uniqueN(ensg[if(v=="full")both_full else both_overview])),by=pair]
 }))
 export(counts,"01_circular_counts")
 export(links[both_full==TRUE][order(component,ensg,drink,P_PLACO)],"01_circular_shared_genes")
 print(counts)
 colors=c(Coffee="#A34C37",Tea="#007D78")
 target=file.path(out,"gene_mapping")
 dir.create(target,showWarnings=F)
 draw=function(x,small){
  comp=x$component[1]; n=nrow(x)
  x=copy(x);x[,shared:=if(small)both_overview else both_full]
  x[,id:=paste(pair,locus)]
  # Reserve angular space between branches and between drinks.
  gap=c(0,ifelse(diff(as.integer(factor(x$drink)))!=0,7,ifelse(x$id[-1]!=x$id[-n],1.15,0)))
  slots=seq_len(n)+cumsum(gap)
  x[,a:=pi/2-2*pi*(slots+3)/(max(slots)+7)]
  par(mar=rep(0,4),xaxs="i",yaxs="i",family="sans",lend="round")
  plot.new();plot.window(c(-1.33,1.33),c(-1.33,1.33),asp=1)
  label=function(r,a,s,sz,col=ink,b=F){
   left=cos(a)<0
   text(r*cos(a),r*sin(a),s,srt=a*180/pi+180*left,adj=c(as.numeric(left),.5),font=if(b)2 else 1,cex=sz,col=col)
  }
  arc=function(r,ang,col,width){
   a=seq(min(ang),max(ang),length.out=350)
   lines(r*cos(a),r*sin(a),col=col,lwd=width)
  }
  edge=function(r,a,R,A,col,lw){
   t=seq(0,1,length.out=80);u=a+(A-a)*t*t*(3-2*t);v=r+t*(R-r)
   lines(v*cos(u),v*sin(u),col=col,lwd=lw)
  }
  node=function(r,a,col,sz)points(r*cos(a),r*sin(a),pch=21,bg="white",col=col,cex=sz,lwd=1)
  # Font sizes in units of device pointsize, capped by angular pitch.
  pitch=par("pin")[1]*72/2.66*2*pi/(max(slots)+7)
  fs=min(if(small)1.12 else 1.35,pitch/14, .275/max(strwidth(x$symbol,font=2)))
  ls=min(1.07,pitch*.57*2.1/15,.195/max(strwidth(x$cytoband,font=2)))
  for(k in unique(x$drink)){
   z=x[drink==k];col=colors[[k]]
   center=mean(range(z$a))
   arc(.965,z$a,col,2)
   # Use a short inner arc so even a single drink can span a full circle.
   arc(.247,z$a,adjustcolor(col,.55),1.7)
   segments(0,0,.247*cos(center),.247*sin(center),col=col,lwd=1.7)
   rect(.192*cos(center)-.04,.192*sin(center)-.02,.192*cos(center)+.04,.192*sin(center)+.02,col="white",border=NA)
   for(loc in unique(z$id)){
    v=z[id==loc];a=mean(range(v$a))
    edge(.247,center+.72*(a-center),.492,a,adjustcolor(col,.49),1.15)
    node(.492,a,col,.72)
    label(.506,a,v$cytoband[1],ls,ink,T)
    r0=.516+strwidth(v$cytoband[1],font=2,cex=ls)
    if(r0<.716)segments(r0*cos(a),r0*sin(a),.716*cos(a),.716*sin(a),col=adjustcolor(col,.48),lwd=1)
    for(j in seq_len(nrow(v))){
     b=v$a[j]
     edge(.716,a,.943,b,adjustcolor(col,.45),.85)
     node(.943,b,col,min(.58,fs*.55))
     label(.98,b,v$symbol[j],fs,if(v$shared[j])col else ink,v$shared[j])
    }
    node(.716,a,col,.52)
   }
   node(.247,center,col,1)
   text(.192*cos(center),.192*sin(center),k,col=col,cex=1.18,font=2)
  }
  symbols(0,0,circles=.107,inches=F,add=T,bg="white",fg=ink,lwd=1.6)
  text(0,0,comp,font=2,col=ink,cex=1.67)
  text(-1.27,1.257,paste0(comp,"   /   ",if(small)"Unsweetened coffee and tea" else paste("Unsweetened",tolower(x$drink[1]))),adj=0,font=2,cex=1.75,col=ink)
  text(1.27,1.257,if(small)"Top SNP P < 5e-8" else "Top SNP P < 1e-5",adj=1,cex=1.2,col=muted)
  for(k in unique(x$drink)){
   z=x[drink==k];right=small&&k=="Tea"
   text(if(right)1.27 else -1.27,1.186,sprintf("%s    %d mapped loci   /   %d genes",k,uniqueN(z$id),uniqueN(z$ensg)),adj=as.numeric(right),col=colors[[k]],cex=1.12,font=2)
  }
  text(0,-1.206,sprintf("Colored gene labels mark %d genes mapped for both drinks within %s at this threshold.",uniqueN(x[shared==TRUE,ensg]),comp),col=ink,cex=1.1)
  text(0,-1.266,"FUMA positional or eQTL mapping   /   Inner labels show GRCh37 cytobands spanned by each FUMA locus. Separate loci may share a band.",col=muted,cex=1.02)
 }
 for(small in c(TRUE,FALSE)){
  nm=if(small)"Fig_1_circular_mapping" else "Supplement_circular_mapping_all"
  keys=if(small)c("EA","Cog","NonCog") else pairs
  side=if(small)18 else 26
  getx=function(k)if(small)links[component==k & overview==TRUE] else links[pair==k]
  cairo_pdf(file.path(out,paste0(nm,".pdf")),width=side,height=side,pointsize=12,onefile=T)
  tryCatch(for(k in keys)draw(getx(k),small),finally=dev.off())
  for(k in keys){
   png(file.path(target,paste0(nm,"_",k,".png")),width=side,height=side,units="in",res=if(small)300 else 225,pointsize=12,type="cairo")
   tryCatch(draw(getx(k),small),finally=dev.off())
  }
 }
}
circular_mapping()
if(!("--circular-only"%in%commandArgs(TRUE)) && Sys.getenv("CIRCULAR_ONLY")!="1"){
# 1. Mapped genes and SMR support. A blank is absence of displayed evidence.
s=read("15_enrichment/summary")[match(pairs,pair)]
u=read("15_enrichment/candidate_evidence")
r=read("09_integrate/review_1e5/SMR_pairs")[both_heidi==TRUE & p1<.05 & p2<.05]
stopifnot(identical(s$pair,pairs),!anyDuplicated(u,by=c("pair","ensg")),all(r$source%in%c("eQTL_BrainMeta","eQTL_eQTLGen")))
r[,tissue:=ifelse(source=="eQTL_BrainMeta","Brain","Blood")]
sr=r[,.(q=min(q_pair)),by=.(pair,ensg,tissue)]
cand=merge(u,sr[,.(minq=min(q)),by=.(pair,ensg)],by=c("pair","ensg"),all.x=T)
# Show all recurrent nominal SMR candidates, pairwise SMR discoveries,
# and MAGMA genes significant for both drinks of the same education component.
ranked=cand[,.(symbol=symbol[1],n_smr=sum(!is.na(minq)),n_mag=sum(sig),
  joint=any(minq<.05,na.rm=T),recurrent=any(table(component[sig])>=2),
  n_map=sum(mapped)),by=ensg][joint|recurrent|n_smr>=2][order(-joint,-n_mag,-n_smr,-n_map,symbol)]
stopifnot(nrow(ranked)>0,!anyDuplicated(ranked$symbol))
ev=merge(CJ(pair=pairs,ensg=ranked$ensg),u[,.(pair,ensg,pos=posMapSNPs>0,eqtl=eqtlMapSNPs>0,mag=sig)],all.x=TRUE,by=c("pair","ensg"))
ev=merge(ev,dcast(sr,ensg+pair~tissue,value.var="q"),by=c("pair","ensg"),all.x=T)
ev[,symbol:=ranked$symbol[match(ensg,ranked$ensg)]]
export(ev,"01_gene_evidence"); export(s,"01_pair_counts")
cols=c("#4377AC","#14978E","#885CA5",gold,"#B34F67")
H1=402+17*nrow(ranked)
render("Fig_1_gene_evidence",H1,function(){
 header("01","Gene mapping and expression evidence","Six PLACO+ analyses of educational traits and unsweetened drink preferences. Counts refer to each pair separately.")
 txt(30,119,"A    Genomic loci and candidate genes",13,ink,T)
 xx=seq(228,889,length.out=8)
 txt(xx,149,c("Loci\nP < 1e-5","Loci\nP < 5e-8","FUMA\ngenes","Position","eQTL","MAGMA\ngenes","FUMA and\nMAGMA","Union"),10,muted,T,"centre")
 keys=c("loci","gws_loci","genes","pos","eqtl","MAGMA_gene","overlap","union_genes")
 for(i in 1:6){
  y=177+(i-1)*17
  if(i%%2)boxx(30,y-8,900,17,"#F1F6F8")
  txt(37,y,titles[i],10,pal[i],T)
  txt(xx,y,as.character(unlist(s[i,..keys])),10,ink,FALSE,"centre")
 }
 txt(30,290,"B    Evidence by gene",13,ink,T)
 for(j in 1:5){
  x=c(220,350,471,602,760)[j]
  dot(x,290,4,cols[j]);txt(x+9,290,c("Positional","eQTL","MAGMA","SMR blood","SMR brain")[j],10)
 }
 for(i in 1:6){
  x=181+(i-1)*126
  boxx(x,308,123,20,pal[i]);txt(x+61.5,318,titles[i],10,"white",T,"centre")
 }
 for(j in seq_len(nrow(ranked))){
  y=340+(j-1)*17
  if(j%%2)boxx(30,y-8,905,17,"#F1F6F8")
  txt(38,y,ranked$symbol[j],10.3,ink,face=if(ranked$joint[j])4 else 3)
  a=ev[ensg==ranked$ensg[j]][match(pairs,pair)]
  for(i in 1:6){
   x=181+(i-1)*126+seq(14,109,length.out=5)
   ok=c(a$pos[i],a$eqtl[i],a$mag[i],!is.na(a$Blood[i]),!is.na(a$Brain[i]))
   dot(x,y,1.1,"#CCD9DF")
   for(k in which(ok))dot(x[k],y,4.7,cols[k])
   for(k in which(c(a$Blood[i],a$Brain[i])<.05))dot(x[k+3],y,6.5,NA,ink,1.5)
  }
 }
 footer(H1-50,"Rows include MAGMA hits in both drinks, nominal SMR in multiple candidate lists, or pairwise SMR discoveries.",
 "MAGMA: Bonferroni P < 0.05. SMR: both P < 0.05 and both HEIDI P >= 0.05 at the same probe. Rings mark within-pair joint BH q < 0.05.")
})

# 2. All sets and specific tissues significant in at least one pair.
prepare=function(category){
 a=read(paste0("11_magma/MAGMA_",category))[,pair:=sub("_PLACOplus.*","",job)]
 terms=a[Bonf_pair<.05,.(best=min(P)),by=label][order(best),label]
 a=a[label%in%terms]
 stopifnot(nrow(a)==6*length(terms),!anyDuplicated(a,by=c("label","pair")))
 a[,row:=match(label,terms)]
 a[,display:=gsub("_"," ",label)]
 if(category=="set"){
  a[,display:=tolower(sub("^[A-Z]+ ","",display))]
  a[,display:=paste0(toupper(substr(display,1,1)),substring(display,2))]
  a[,display:=sub("cenpa","CENP-A",sub("central nervous system","CNS",display,ignore.case=TRUE))]
 } else a[,display:=sub("^Brain ","",display)]
 export(a,paste0("02_",category))
 a
}
sets=prepare("set");tissues=prepare("specific")
render("Fig_2_MAGMA",898,function(){
 header("02","MAGMA gene sets and tissue expression","Each row passes Bonferroni correction in at least one pair. Larger circles indicate stronger evidence within a pair.")
 for(j in 1:2){
  d=if(j==1)sets else tissues
  x0=if(j==1)28 else 504
  left=x0+218
  cc=if(j==1)sea else blue
  txt(x0,125,if(j==1)"A    Gene sets" else "B    GTEx v8 tissues",14,ink,T)
  txt(x0,145,sprintf("%d significant %s",max(d$row),if(j==1)"gene sets" else "tissues"),10,muted)
  for(k in 1:3){
   x=left+72*(k-1)
   boxx(x,161,70,20,pal[k*2]);txt(x+35,171,c("EA","Cog","NonCog")[k],10,"white",T,"centre")
   txt(x+c(17,53),193,c("Coffee","Tea"),8.5,muted,FALSE,"centre")
  }
  for(i in seq_len(max(d$row))){
   a=d[row==i][match(pairs,pair)]
   yy=223+38*(i-1)
   if(i%%2)boxx(x0,yy-18,433,37,"#F2F6F8")
   txt(x0+4,yy,wrap(a$display[1],37),9.7)
   for(k in 1:6){
    x=left+17+(k-1)*36
    dot(x,yy,1.4,"#C7D4DC")
    if(a$Bonf_pair[k]<.05){
     radius=3+8*sqrt(min(15,-log10(a$Bonf_pair[k]))/15)
     dot(x,yy,radius,cc)
     if(a$Bonf_six_pairs[k]<.05)dot(x,yy,2,"white")
    }
   }
  }
 }
 ln(481,116,481,786)
 txt(30,811,"-log10 adjusted P",10,ink,T)
 for(i in 1:4){
  v=c(1.3,3,8,15)[i];x=171+64*i
  dot(x,811,3+8*sqrt(v/15),muted);txt(x+15,811,if(i==4)"15+" else v,10)
 }
 dot(531,811,7,blue);dot(531,811,2,"white")
 txt(546,811,"Also significant after correction across all six pairs",10)
 footer(846,"Grey dots indicate non-significant results after within-pair correction. Each panel uses a separate family of tests.",
 "Tissue names omit the Brain prefix. PLACO+ jobs used drink sample sizes as proxies. EA = educational attainment.")
})
# 3. Representative native Metascape clusters, no pooling of independent jobs.
z=read("15_enrichment/Metascape/representatives")
stopifnot(setequal(z$pair,pairs),all(z$native_q<.05),!anyDuplicated(z,by=c("pair","GroupID")))
z=z[order(native_q,LogP,GroupID),head(.SD,6),by=pair]
z[,n_hits:=get("#GeneInGOAndHitList")]
export(z,"03_Metascape")
grad=colorRampPalette(c("#91C2DA","#407CAF","#704E93","#CA4558"))(101)
colq=function(q)grad[1+round(100*pmin(1,pmax(0,(-log10(q)-1.3)/9)))]
rad=function(n)2+7*sqrt(n/32)
render("Fig_3_Metascape",988,function(){
 header("03","Metascape pathway enrichment","One term per significant cluster, ranked by native q value within each pair. Up to six clusters are shown per analysis.")
 for(i in 1:6){
  x=28+461*((i-1)%%2); y=115+245*((i-1)%/%2)
  a=z[pair==pairs[i]]
  boxx(x,y,444,23,"#EDF3F6");boxx(x,y,4,23,pal[i])
  txt(x+12,y+11,titles[i],11,pal[i],T)
  txt(x+433,y+11,paste(s$union_genes[i],"input genes"),9,muted,FALSE,"right")
  left=x+249
  for(t in 0:6){
   ln(left+t*29,y+30,left+t*29,y+210,"#DFE8EC")
   txt(left+t*29,y+222,2^t*2,9,muted,FALSE,"centre")
  }
  for(k in seq_len(nrow(a))){
   yy=y+43+(k-1)*31
   name=gsub("([0-9]+[pq][0-9]+) ([0-9]+) ","\\1.\\2 ",a$Description[k])
   txt(x+4,yy,wrap(name,46),9.5)
   xp=left+29*log2(a$Enrichment[k]/2)
   ln(left,yy,xp,yy,"#B4C9D2",1.4);dot(xp,yy,rad(a$n_hits[k]),colq(a$native_q[k]))
  }
 }
 txt(480,847,"Fold enrichment (log2 scale)",10,ink,T,"centre")
 txt(30,885,"Hit genes",10,ink,T)
 for(i in 1:3){n=c(3,12,30)[i];dot(78+65*i,885,rad(n),muted);txt(93+65*i,885,n)}
 txt(492,885,"-log10 q",10,ink,T)
 for(i in 1:101)boxx(565+(i-1)*3.4,878,3.6,13,grad[i])
 txt(c(565,667,780,905),904,c("1.3","4","7","10.3"),9,muted,FALSE,"centre")
 footer(935,"Input genes are the union of FUMA-mapped genes and MAGMA genes passing within-pair Bonferroni correction.",
 "Native q < 0.05. Terms can share genes across clusters. The size of a circle counts genes, not independent loci.")
})
}
message("Saved to ",out)
})

