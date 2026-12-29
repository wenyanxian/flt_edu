# Figure 4. Source in RStudio or run Rscript scripts/fig4.R
local({
suppressPackageStartupMessages({library(data.table);library(grid)})
paths=unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
args=sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs=c(dirname(c(paths,args,character())),getwd(),file.path(getwd(),"scripts"))
home=dirname(normalizePath(dirs[file.exists(file.path(dirs,"fig4.R"))][1],winslash="/",mustWork=TRUE))
source(file.path(home,"scripts/lib/figure_type.R"),local=TRUE,encoding="UTF-8")
base=file.path(home,"analysis")
out=file.path(base,Sys.getenv("FLT_PLOT_DIR","main_plot"))
legends=file.path(out,"legends")
dir.create(legends,recursive=TRUE,showWarnings=FALSE)
supp=file.path(out,"supplementary")
dir.create(supp,recursive=TRUE,showWarnings=FALSE)
read=function(f)fread(file.path(base,paste0(f,".tsv")),sep="\t",na.strings=c("NA",""))
pairs=paste(rep(c("EA","Cog","NonCog"),each=2),c("Coffee","Tea"),sep="_")
titles=gsub("_","  /  ",pairs)
pairlabels=gsub("_","\n",pairs)
ink="#19334A";muted="#526779";line="#D7E2E8";sea="#167F84";blue="#3467A3";gold="#C96532";purple="#77559D"
pal=c(sea,sea,blue,blue,purple,purple)
W=960
# Coordinates use 1/72 inch, measured from the top left.
ux=function(x)fig_unit(x)
uy=function(y)unit(1,"npc")-ux(y)
txt=function(x,y,t,size=10,col=ink,b=FALSE,just="left",face=if(b)2 else 1)
 grid.text(t,ux(x),uy(y),just=c(just,"centre"),gp=fig_gp(fontsize=size,fontface=face,col=col,lineheight=1))
boxx=function(x,y,w,h,c)grid.rect(ux(x),uy(y),ux(w),ux(h),just=c("left","top"),gp=fig_gp(fill=c,col=NA))
ln=function(x,y,X,Y,c=line,l=1)grid.segments(ux(x),uy(y),ux(X),uy(Y),gp=fig_gp(col=c,lwd=l))
dot=function(x,y,r,c,edge=NA,l=1)grid.circle(ux(x),uy(y),ux(r),gp=fig_gp(fill=c,col=edge,lwd=l))
wrap=function(t,n)paste(strwrap(t,width=n),collapse="\n")
render=function(name,h,draw){
 for(ext in c("pdf","png")){
  f=file.path(if(grepl("_Supp_",name))supp else out,paste0(name,".",ext))
  fig_device(f,ext,W,h)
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
 setorder(links,pair,chr,start,locus,symbol,ensg)
 links[,overview:=P_PLACO<5e-8]
 links[,both_full:=uniqueN(drink)==2L,by=.(component,ensg)]
 links[,both_overview:=FALSE]
 links[overview==TRUE,both_overview:=uniqueN(drink)==2L,by=.(component,ensg)]
 counts=rbindlist(lapply(c("full","overview"),function(v){
  a=if(v=="full")links else links[overview==TRUE]
  a[,.(view=v,mapped_loci=uniqueN(locus),genes=uniqueN(ensg),links=.N,
     shared=uniqueN(ensg[if(v=="full")both_full else both_overview])),by=pair]
 }))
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

# Each eligible locus is represented. Limit labels at dense loci.
tree=merge(links[overview==TRUE],u[,.(pair,ensg,P,sig)],by=c("pair","ensg"),all.x=T)
tree[,total:=.N,by=.(pair,locus)]
setorderv(tree,c("pair","chr","start","locus","both_overview","sig","P","symbol"),c(1,1,1,1,-1,-1,1,1),na.last=TRUE)
tree[,shown:=seq_len(.N)<=5,by=.(pair,locus)]
# Compact the radial branches while keeping gene label sizes and inner text legible.
tree_scale=.80
lift=round(354*(1-tree_scale))
circle=function(cx,cc,letter){
 compact=cc!="EA"
 cy=if(compact)243-lift/2 else 243
 co=switch(cc,NonCog="#913B44",Cog="#5495D1",EA="#287E7D")
 txt(cx-219,21,letter,0,"black",T)
 node=function(x,y,r)grid.circle(ux(x),uy(y),ux(r),gp=fig_gp(fill="white",col=co,lwd=1.5))
 xy=function(a,r){
   if(compact)r=54+(r-54)*(177*tree_scale-54)/(177-54)
   c(cx+r*cos(a),cy+r*sin(a))
 }
 branch=function(p,q,u,v){
   t=seq(0,1,length.out=40)
   f=function(i)(1-t)^3*p[i]+3*t*(1-t)^2*u[i]+3*t^2*(1-t)*v[i]+t^3*q[i]
   grid.lines(ux(f(1)),uy(f(2)),gp=fig_gp(col="#BEB9B9",lwd=1.3))
 }
 label=function(a,r,s,size){
   p=xy(a,r);flip=cos(a)<0
   grid.text(s,ux(p[1]),uy(p[2]),rot=-180*a/pi+180*flip,just=if(flip)"right" else "left",
     gp=fig_gp(fontface=2,col="black",fontsize=-min(size,81/nchar(s))))
 }
 for(k in 1:2){
   z=copy(tree[component==cc & drink==c("Coffee","Tea")[k] & shown==TRUE])
   # Keep a separate sector for each beverage and extra space between loci.
   gaps=c(0,as.numeric(z$locus[-1]!=head(z$locus,-1)))
   pos=seq_len(nrow(z))-.5+cumsum(gaps)*1.4
   z[,ang:=(k-1)*pi+pi*(pos/(.5+max(pos))-.5)*.965]
   root=xy((k-1)*pi,54)
   ln(cx,cy,root[1],root[2],"#BEB9B9",1.4)
   for(l in unique(z$locus)){
     v=z[locus==l];m=mean(range(v$ang))
     mid=xy(m,122)
     branch(root,xy(m,87),root,xy(m,69))
     ln(xy(m,87)[1],xy(m,87)[2],mid[1],mid[2],"#D9D6D6",1)
     for(i in seq_len(nrow(v))){
       b=v$ang[i]; tip=xy(b,177)
       branch(mid,tip,xy(m,148),xy(b,150))
       node(tip[1],tip[2],2.1)
       label(b,182,v$symbol[i],8.4)
     }
     node(mid[1],mid[2],2.4)
     band=v$cytoband[1]
     width=min(39,nchar(band)*4.55)
     labpos=mid-(5+width/2)*c(cos(m),sin(m))
     pushViewport(viewport(x=ux(labpos[1]),y=uy(labpos[2]),width=ux(width+1),height=ux(8.5),
                         angle=-180*m/pi+180*(cos(m)<0)))
     grid.rect(gp=fig_gp(fill="white",col=NA))
     grid.text(band,gp=fig_gp(fontface=2,fontsize=-min(7.8,65/nchar(band)),col="black"))
     popViewport()
   }
   node(root[1],root[2],2.7)
   tx=cx+if(k==1)39 else -39
   boxx(tx-32,cy+7,64,23,"white")
   txt(tx,cy+18,c("Unsweetened\ncoffee","Unsweetened\ntea")[k],9.6,"black",T,"centre")
 }
 node(cx,cy,2.7)
 grid.text(if(cc=="EA")cc else paste0(cc,"EA"),ux(cx),uy(cy-16),
           gp=fig_gp(fontsize=-19,fontface=2,col=co))
}

# Prioritize the four component pairs in the matrix, with EA as reference.
ord=c(5,6,3,4,1,2)
pairs=pairs[ord];pal=pal[ord];titles=titles[ord]
cols=c("#447DAF","#14978E","#825AA4","#DE853C","#BF4663")

# Existing tables from the 5q14.3 follow-up analysis. No GWAS refitting or allele recoding.
region_dir=file.path(base,"16_region5q14")
reg=fread(file.path(region_dir,"region.csv"))
alleles=fread(file.path(region_dir,"allele_effects.csv"))
tracks=c("NonCogEA","Coffee","Tea","PLACO_coffee","PLACO_tea")
markers=c("rs6452792","rs10061788","rs72771860")
variants="rs6452792"
alleles=alleles[snp==variants]
traits=c("noncog","cog","G741","G740","G858","G857","G738","G855")
stopifnot(!anyDuplicated(reg$SNP),all(markers%in%reg$SNP),all(reg$ld>=0 & reg$ld<=1),
 all(reg$BP37>=87300000 & reg$BP37<=88300000),
 all(unlist(reg[,..tracks])>0 & unlist(reg[,..tracks])<=1),
 setequal(alleles$id,traits),setequal(alleles$snp,variants),all(table(alleles$id,alleles$snp)==1),
 all(alleles$EA=="G"),
 all(alleles$lo<alleles$beta & alleles$hi>alleles$beta),min(alleles$lo)>-.08,max(alleles$hi)<.11)
regional=function(top){
 txt(25,top+12,"c",0,"black",T)
 X=function(mb)153+325*(mb-87.3)
 x=X(reg$BP37/1e6)
 idx=match(markers,reg$SNP)
 colmap=c("#AFBDCC","#6CB7C6","#188471","#E89D32","#CA4336")
 bin=findInterval(reg$ld,c(0,.2,.4,.6,.8))
 ord=order(reg$ld)
 txt(490,top+179,expression(LD~~(r^2)),10.5,"black")
 txt(490,top+195,"rs6452792",10,"black",T)
 for(k in 1:5){
   xx=494; yy=top+217+(k-1)*19
   dot(xx,yy,3.4,colmap[k])
   txt(xx+9,yy,c("< 0.2","0.2\u20130.4","0.4\u20130.6","0.6\u20130.8","\u2265 0.8")[k],9.4,"black")
 }
 txt(49,top+13,"5q14.3",12,"black",T)
 labelx=c(251,332,413)
 ln(x[idx],top+55,labelx,top+41,"#738493",.9)
 txt(labelx,top+34,markers,10.6,"black",T,"centre")
 labs=c("NonCogEA","Unsweetened coffee","Unsweetened tea","NonCogEA \u00d7\nUnsweetened coffee","NonCogEA \u00d7\nUnsweetened tea")
 grid.text(expression(-log[10](italic(P))),ux(20),uy(top+254),rot=90,gp=fig_gp(fontsize=12))
 for(j in seq_along(tracks)){
   y=top+125+(j-1)*80
   Y=function(z)y-8.5*z
   txt(39,y-40,labs[j],9.6,"black",T)
   txt(39,y-19,if(j<=3)"GWAS" else "PLACO+",9.7,"#445967")
   ln(153,Y(c(0,4,8)),478,Y(c(0,4,8)),"#D6DFE5",.7)
   txt(146,Y(c(0,4,8)),c(0,4,8),9.4,"black",F,"right")
   grid.segments(ux(153),uy(Y(-log10(5e-8))),ux(478),uy(Y(-log10(5e-8))),gp=fig_gp(col="#B87550",lty=2))
   grid.segments(ux(x[idx]),uy(y),ux(x[idx]),uy(y-70),gp=fig_gp(col="#8293A3",lty=3))
   v=Y(-log10(reg[[tracks[j]]]))
   stopifnot(min(v)>y-71)
   dot(x[ord],v[ord],1.23,colmap[bin[ord]])
   grid.points(ux(x[idx]),uy(v[idx]),pch=c(23,23,23),size=ux(6.5),
     gp=fig_gp(col="#132A3E",fill=colmap[bin[idx]],lwd=1.25))
 }
 txt(39,top+468,"Selected genes",9.6,"black",T)
 ln(X(c(87.48545,88.013975)),top+469,X(c(87.565293,88.199922)),top+469,ink,4)
 txt(X(c(87.525,88.107)),top+459,c("TMEM161B","MEF2C"),10.5,"black",F,"centre",3)
 ticks=seq(87.3,88.3,.1)
 ln(153,top+480,478,top+480,ink)
 ln(X(ticks),top+480,X(ticks),top+484,ink)
 txt(X(ticks),top+492,sprintf("%.1f",ticks),10,"black",F,"centre")
 txt(315,top+510,"Chromosome 5 (Mb, GRCh37)",11,"black",T,"centre")
}
allele_panel=function(top){
 a=alleles[match(traits,id)]
 txt(415,top+12,"d",0,"black",T)
 txt(677,top+13,"rs6452792 (effect allele G)",12,"black",T,"centre")
 ln(415,top+31,939,top+31,ink)
 txt(421,top+48,"Trait",10.8,"black",T)
 txt(619,top+48,"GWAS effect",10.5,"black",T,"centre")
 txt(774,top+48,"Beta (95% CI)",10.5,"black",T,"centre")
 txt(902,top+48,expression(italic(P)),11.5,"black",F,"centre")
 ln(415,top+64,939,top+64,ink)
 y=top+76+24*(0:7)
 boxx(415,y[c(1,3,5,7)]-11.5,524,23,"#F0F4F7")
 txt(421,y,a$trait,10.7,"black")
 X=function(z)608+737*z
 co=blue  # Match Fig. 2c
 grid.segments(ux(X(0)),uy(top+65),ux(X(0)),uy(top+262),gp=fig_gp(col="#758998",lty=2))
 ln(X(a$lo),y,X(a$hi),y,ink,1.6)
 for(v in list(a$lo,a$hi))ln(X(v),y-3,X(v),y+3,ink,1)
 boxx(X(a$beta)-3,y-3,6,6,co)
 txt(774,y,sprintf("%.3f (%.3f, %.3f)",a$beta,a$lo,a$hi),10.6,"black",F,"centre")
 for(i in seq_along(y)){
   pval=a$p[i]
   lab=if(pval>=.001)sprintf("%.3g",pval) else {
     power=floor(log10(pval));mant=sprintf("%.2f",pval/10^power)
     bquote(.(mant) %*% 10^.(power))
   }
   txt(902,y[i],lab,10,"black",F,"centre")
 }
 ticks=c(-.05,0,.05,.10)
 ln(X(-.08),top+262,X(.11),top+262,ink)
 ln(X(ticks),top+262,X(ticks),top+266,ink)
 txt(X(ticks),top+276,c("-0.05","0","0.05","0.10"),9,"black",F,"centre")
 txt(619,top+294,"Beta per G allele",10,"black",T,"centre")
}
vertical_evidence=function(data,genes){
 methods=c("loci position","eQTL mapping","MAGMA gene","SMR-eQTLGen","SMR-BrainMeta")
 start=621; end=1297
 dy=(end-start)/length(genes)
 yy=start+(seq_along(genes)-.5)*dy
 sym=ranked$symbol[match(genes,ranked$ensg)]
 txt(24,609,"Gene",11,"black",T)
 boxx(20,yy[seq(1,length(genes),2)]-dy/2,373,dy,"#F1F5F8")
 txt(24,yy,sym,10.8,"black",F,"left",3)
 for(i in 1:2){
   left=c(90,246)[i]
   boxx(left,487,147,21,if(i==1)"#F4E8EA" else "#E4EFF8")
   txt(left+73.5,497,c("NonCogEA","CogEA")[i],11.5,"black",T,"centre")
 }
 for(j in 1:4){
   left=c(90,165,246,321)[j]
   xx=left+(1:5-.5)*14.4
   txt(left+36,524,paste0("Unsweetened\n",c("coffee","tea")[(j-1)%%2+1]),9.6,"black",T,"centre")
   ln(left,539,left+72,539,"#9AAFB9")
   grid.text(methods,ux(xx),uy(612),rot=90,just="left",gp=fig_gp(fontsize=9.5,col="black"))
   z=data[pair==pairs[j]][match(genes,ensg)]
   stopifnot(identical(z$ensg,genes))
   for(k in 1:5){
     ok=which(list(z$pos,z$eqtl,z$mag,!is.na(z$Blood),!is.na(z$Brain))[[k]])
     dot(xx[k],yy,1.15,"#C9D5DE")
     if(length(ok))dot(xx[k],yy[ok],4.1,cols[k])
     if(k>=4){
       ring=which(if(k==4)z$Blood<.05 else z$Brain<.05)
       if(length(ring))dot(xx[k],yy[ring],5.85,NA,ink,1.25)
     }
   }
 }
 ln(c(163.5,241.5,319.5),541,c(163.5,241.5,319.5),end,"#D3DEE4",.8)
 ln(20,c(start,end),393,c(start,end),ink,.9)
}
# Keep the original six-pair candidate definition. Omit blank columns on each page.
drawPage=function(supp=FALSE){
 ids=if(supp)5:6 else 1:4
 nm=if(supp)"Fig4_Supp_EA" else "Fig4"
 data=ev[pair%in%pairs[ids]]
 genes=ranked[ensg%in%data[pos==TRUE|eqtl==TRUE|mag==TRUE|!is.na(Blood)|!is.na(Brain),ensg],ensg]
 data=data[ensg%in%genes]
 step=if(supp)19 else 14
 stride=5*step+4
 h=if(supp)579+length(ids)*stride else 1318-lift
 render(nm,h,function(){
  if(supp)circle(480,"EA","a") else {
   txt(25,21,"a",0,"black",T)
   circle(263,"NonCog","");circle(697,"Cog","")
   pushViewport(viewport(y=unit(1,"npc")+ux(lift),just="top",height=unit(1,"npc")))
  }

  txt(25,496,"b",0,"black",T)

  if(!supp){
    vertical_evidence(data,genes)
    pushViewport(viewport(x=ux(390),just="left",width=ux(560)))
    regional(484)
    popViewport()
    allele_panel(1014)
    popViewport()
    return(invisible(NULL))
  }
  x=254+(seq_along(genes)-.5)*681/length(genes)
  grid.text(ranked$symbol[match(genes,ranked$ensg)],ux(x),uy(565),rot=60,just="left",gp=fig_gp(col="black",fontface=3,fontsize=11.6))
  for(j in seq_along(ids)){
   i=ids[j];y=574+(j-1)*stride
   a=data[pair==pairs[i]][match(genes,ensg)]
   boxx(20,y,135,5*step-1,"#EFF2F4")
   txt(87,y+2.5*step,paste0(rep(c("NonCogEA","CogEA","EA"),each=2)[i],"\u2013\nUnsweetened ",c("coffee","tea")[(i-1)%%2+1]),11,"black",T,"centre")
   for(k in 1:5){
    yy=y+(k-.5)*step
    boxx(156,yy-step/2,779,step-1,if(k%%2)"#EFF4F7" else "#FAFBFC")
    txt(162,yy,c("loci position","eQTL mapping","MAGMA gene","SMR-eQTLGen","SMR-BrainMeta")[k],10.2,"black",T)
    ok=which(list(a$pos,a$eqtl,a$mag,!is.na(a$Blood),!is.na(a$Brain))[[k]])
    dot(x,yy,1.2,"#CDD8DF")
    if(length(ok))dot(x[ok],yy,step*.29,cols[k])
    if(k>=4){
     ring=which(if(k==4)a$Blood<.05 else a$Brain<.05)
     if(length(ring))dot(x[ring],yy,step*.41,NA,ink,1.35)
    }
   }
  }


 })
}
drawPage()
drawPage(TRUE)
legend=c("Figure 4. Mapping of PLACO+ loci and evidence for candidate genes in unsweetened coffee and tea preference.",
"a. FUMA loci with lead P < 5e-8 and positional or eQTL mapping. Labels show GRCh37 cytobands. Separate loci may share a band. Up to five genes per locus are shown, prioritizing cross-drink mapping, then MAGMA significance and smaller MAGMA P.  Coffee and tea denote the unsweetened drinks. Multiple genes can map to a single locus.",
"b. The broader screen used FUMA lead P < 1e-5. Genes include recurrent nominal SMR candidates, within-pair SMR discoveries or MAGMA hits in both drinks for one education component. Each row is one gene. Columns group the five methods by education component and beverage. Selection uses all six pairs. Genes without evidence in the displayed pairs are omitted. EA is shown separately in Fig4_Supp_EA. Grey dots indicate no displayed evidence, including unavailable results.",
"Loci position and eQTL mapping refer to FUMA positional and eQTL mapping. SMR-eQTLGen and SMR-BrainMeta use blood and brain eQTLs, respectively. MAGMA uses within-pair Bonferroni correction. SMR requires both nominal P < 0.05 and both HEIDI P >= 0.05 at the same probe. Rings mark joint BH q < 0.05 within a pair. Nominal results are exploratory.",
"c. Regional associations at 5q14.3 across matched variants. Colour indicates LD with rs6452792 (1000 Genomes EUR). Diamonds mark rs6452792, rs10061788 and rs72771860, the three FUMA leads for the NonCogEA pairs. These markers were selected from the broader FUMA screen (P < 1e-5). Dashed horizontal lines indicate P = 5 x 10^-8. Gene bars show selected GRCh37 intervals.",
"d. GWAS effects per copy of the G allele of rs6452792, with pointwise 95% confidence intervals and nominal two-sided P values. Difference is sweetened minus unsweetened liking from the original difference GWAS. Estimates retain each trait's original scale. The allele_effects.csv table retains Holm adjustment across the original 16 tests for two variants. Only rs6452792 is displayed. Variants were selected from the PLACO+ analysis, so these panels describe the locus and do not provide independent replication.")

writeLines(legend,file.path(legends,"Fig4_legend.txt"))
message("Saved Fig4 in ",out)
})
