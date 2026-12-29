# Figure 4. Source in RStudio or run Rscript scripts/fig4.R
local({
suppressPackageStartupMessages({library(data.table);library(grid)})
paths=unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
args=sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs=c(dirname(c(paths,args,character())),getwd(),file.path(getwd(),"scripts"))
home=dirname(normalizePath(dirs[file.exists(file.path(dirs,"fig4.R"))][1],winslash="/",mustWork=TRUE))
base=file.path(home,"analysis")
out=file.path(base,Sys.getenv("FLT_PLOT_DIR","main_plot"))
supp=file.path(out,"supplementary")
dir.create(supp,recursive=TRUE,showWarnings=FALSE)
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
render=function(name,h,draw){
 for(ext in c("pdf","png")){
  f=file.path(if(grepl("_Supp_",name))supp else out,paste0(name,".",ext))
  if(ext=="pdf")cairo_pdf(f,width=W/72,height=h/72,bg="white") else png(f,width=W/72,height=h/72,units="in",res=450,type="cairo",bg="white")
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
 export(regions[order(pair,chr,start)],"Fig4_locus_cytobands")
 setorder(links,pair,chr,start,locus,symbol,ensg)
 links[,overview:=P_PLACO<5e-8]
 links[,both_full:=uniqueN(drink)==2L,by=.(component,ensg)]
 links[,both_overview:=FALSE]
 links[overview==TRUE,both_overview:=uniqueN(drink)==2L,by=.(component,ensg)]
 export(links,"Fig4_locus_locus_genes")
 counts=rbindlist(lapply(c("full","overview"),function(v){
  a=if(v=="full")links else links[overview==TRUE]
  a[,.(view=v,mapped_loci=uniqueN(locus),genes=uniqueN(ensg),links=.N,
     shared=uniqueN(ensg[if(v=="full")both_full else both_overview])),by=pair]
 }))
 export(counts,"Fig4_locus_counts")
 export(links[both_full==TRUE][order(component,ensg,drink,P_PLACO)],"Fig4_locus_shared_genes")
 print(counts)
 colors=c(Coffee="#A34C37",Tea="#007D78")

 links
}
links=circular_mapping()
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
export(ev,"Fig4_c_gene_evidence"); export(s,"Fig4_pair_counts")

# Each eligible locus is represented. Limit labels at dense loci.
tree=merge(links[overview==TRUE],u[,.(pair,ensg,P,sig)],by=c("pair","ensg"),all.x=T)
tree[,total:=.N,by=.(pair,locus)]
setorderv(tree,c("pair","chr","start","locus","both_overview","sig","P","symbol"),c(1,1,1,1,-1,-1,1,1),na.last=TRUE)
tree[,shown:=seq_len(.N)<=5,by=.(pair,locus)]
export(tree[component!="EA"],"Fig4_a_tree")
export(tree[component=="EA"],"Fig4_Supp_EA_tree")
colors=c(Coffee="#AC5138",Tea="#07837E")
circle=function(cx,cc,letter){
 d=tree[component==cc]
 x=d[shown==TRUE, {
    v=symbol
    if(total[1]>.N)v=c(v,paste0("+",total[1]-.N))
    .(lab=v,shared=c(both_overview,rep(FALSE,length(v)-.N)))
 },by=.(drink,locus,cytoband)]
 txt(cx-219,21,letter,18,ink,T)
 txt(cx-193,21,if(cc=="EA")"EA" else paste0(cc,"EA"),15,ink,T)
 txt(cx+218,21,paste("Genes in both drinks",uniqueN(d[both_overview==TRUE,ensg])),11,muted,F,"right")
 for(k in 1:2){
   g=c("Coffee","Tea")[k]; z=d[drink==g]
   txt(cx+if(k==1)-217 else 217,45,sprintf("%s    %d mapped loci, %d genes",g,uniqueN(z$locus),uniqueN(z$ensg)),10.6,colors[g],T,if(k==1)"left" else "right")
 }
 cy=278
 pos=seq_len(nrow(x))+cumsum(c(0,ifelse(diff(as.integer(factor(x$drink)))!=0,3,ifelse(diff(as.integer(x$locus))!=0,1.45,0))))
 x[,ang:=2*pi*(pos+1)/(max(pos)+3)-pi/2]
 xx=function(a,r)cx+cos(a)*r
 yy=function(a,r)cy+sin(a)*r
 path=function(a,r,col,l)grid.lines(ux(xx(a,r)),uy(yy(a,r)),gp=gpar(col=col,lwd=l))
 label=function(a,r,s,col,b,sz){
   left=cos(a)<0
   grid.text(s,ux(xx(a,r)),uy(yy(a,r)),rot=-a*180/pi+180*left,just=if(left)"right" else "left",
     gp=gpar(fontsize=min(sz,91/nchar(s)),fontface=if(b)2 else 1,col=col))
 }
 for(g in unique(x$drink)){
   z=x[drink==g];co=colors[g]; a=range(z$ang)
   path(seq(a[1]-.022,a[2]+.022,length.out=250),165,co,2.7)
   path(seq(a[1],a[2],length.out=250),42,co,2)
   for(l in unique(z$locus)){
     v=z[locus==l]; m=mean(range(v$ang))
     ln(xx(m,42),yy(m,42),xx(m,63),yy(m,63),co,1.25)
     dot(xx(m,63),yy(m,63),2.3,co)
     label(m,68,v$cytoband[1],ink,T,9.2)
     for(i in seq_len(nrow(v))){
       b=v$ang[i]; t=seq(0,1,length.out=60)
       path(m+(b-m)*t*t*(3-2*t),124+36*t,adjustcolor(co,.56),1)
       dot(xx(b,160),yy(b,160),1.8,co)
       label(b,170,v$lab[i],if(v$shared[i])co else ink,v$shared[i],9.8)
     }
     dot(xx(m,124),yy(m,124),2.1,co)
   }
 }
 txt(cx,cy-7,if(cc=="EA")"EA" else paste0(cc,"EA"),12,ink,T,"centre")
 txt(cx,cy+9,"PLACO+",9,muted,F,"centre")
}
# Prioritize the four component pairs in the matrix, with EA as reference.
ord=c(5,6,3,4,1,2)
pairs=pairs[ord];pal=pal[ord];titles=titles[ord]
cols=c("#447DAF","#14978E","#825AA4","#DE853C","#BF4663")

# Keep the original six-pair candidate definition. Omit blank columns on each page.
drawPage=function(supp=FALSE){
 ids=if(supp)5:6 else 1:4
 nm=if(supp)"Fig4_Supp_EA" else "Fig4"
 data=ev[pair%in%pairs[ids]]
 genes=ranked[ensg%in%data[pos==TRUE|eqtl==TRUE|mag==TRUE|!is.na(Blood)|!is.na(Brain),ensg],ensg]
 data=data[ensg%in%genes]
 data[,column:=match(ensg,genes)]
 export(data[order(column,match(pair,pairs))],paste0(nm,"_b_gene_evidence"))
 h=670+length(ids)*99
 render(nm,h,function(){
  if(supp)circle(480,"EA","a") else {
   circle(244,"NonCog","a");circle(716,"Cog","")
  }
  txt(480,508,"PLACO+ P < 5e-8    /    Coloured gene names indicate mapping in both drinks. +n counts additional genes at that locus.",10.5,muted,F,"centre")
  ln(25,524,935,524)
  txt(25,546,"b",18,ink,T);txt(51,546,"Gene evidence",14,ink,T)
  txt(935,546,"FUMA lead P < 1e-5",11,muted,F,"right")
  x=225+(seq_along(genes)-.5)*710/length(genes)
  grid.text(ranked$symbol[match(genes,ranked$ensg)],ux(x),uy(616),rot=60,just="left",gp=gpar(col=ink,fontface=3,fontsize=11.6))
  for(j in seq_along(ids)){
   i=ids[j];y=625+(j-1)*99
   a=data[pair==pairs[i]][match(genes,ensg)]
   boxx(26,y,91,94,pal[i])
   txt(71.5,y+47,sub("_","\n",pairs[i]),11.4,"white",T,"centre")
   for(k in 1:5){
    yy=y+9+(k-1)*19
    boxx(118,yy-9,817,18,if(k%%2)"#EFF4F7" else "#FAFBFC")
    txt(129,yy,c("Positional","eQTL","MAGMA","SMR blood","SMR brain")[k],10.8,cols[k],T)
    ok=which(list(a$pos,a$eqtl,a$mag,!is.na(a$Blood),!is.na(a$Brain))[[k]])
    dot(x,yy,1.2,"#CDD8DF")
    if(length(ok))dot(x[ok],yy,5.4,cols[k])
    if(k>=4){
     ring=which(if(k==4)a$Blood<.05 else a$Brain<.05)
     if(length(ring))dot(x[ring],yy,7.3,NA,ink,1.35)
    }
   }
  }
  txt(28,h-21,"MAGMA Bonferroni P < 0.05    /    SMR dots show nominal evidence after HEIDI filtering. Rings indicate within-pair FDR < 0.05.",10.6,muted)
 })
}
drawPage()
drawPage(TRUE)
legend=c("Figure 4. Mapping of PLACO+ loci and evidence for candidate genes in unsweetened coffee and tea preference.",
"a. FUMA loci with lead P < 5e-8 and positional or eQTL mapping. Labels show GRCh37 cytobands. Separate loci may share a band. Up to five genes per locus are shown, prioritizing cross-drink mapping, then MAGMA significance and smaller MAGMA P. Counts include all mapped genes. Multiple genes can map to a single locus.",
"b. The broader screen used FUMA lead P < 1e-5. Genes include recurrent nominal SMR candidates, within-pair SMR discoveries or MAGMA hits in both drinks for one education component. Each column is one gene. Selection uses all six pairs. Columns without evidence in the displayed pairs are omitted. EA is shown separately in Fig4_Supp_EA. Grey dots indicate no displayed evidence, including unavailable results.",
"MAGMA uses within-pair Bonferroni correction. SMR requires both nominal P < 0.05 and both HEIDI P >= 0.05 at the same probe. Rings mark joint BH q < 0.05 within a pair. Nominal results are exploratory.")

writeLines(legend,file.path(out,"Fig4_legend.txt"))
message("Saved Fig4 in ",out)
})
