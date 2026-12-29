# Figure 5. Source in RStudio or run Rscript scripts/fig5.R
local({
suppressPackageStartupMessages({library(data.table);library(grid)})
paths=unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
args=sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs=c(dirname(c(paths,args,character())),getwd(),file.path(getwd(),"scripts"))
home=dirname(normalizePath(dirs[file.exists(file.path(dirs,"fig5.R"))][1],winslash="/",mustWork=TRUE))
source(file.path(home,"scripts/lib/figure_type.R"),local=TRUE,encoding="UTF-8")
base=file.path(home,"analysis")
out=file.path(base,"main_plot")
legends=file.path(out,"legends")
dir.create(legends,recursive=TRUE,showWarnings=FALSE)
supp=file.path(out,"supplementary")
dir.create(supp,recursive=TRUE,showWarnings=FALSE)
read=function(f)fread(file.path(base,paste0(f,".tsv")),sep="\t",na.strings=c("NA",""))
pairs=paste(rep(c("EA","Cog","NonCog"),each=2),c("Coffee","Tea"),sep="_")

# Each job retains its own corrections.
ink="black";muted="#65717E"

get_table=function(category){
 a=read(paste0("11_magma/MAGMA_",category))
 a[,pair:=sub("_PLACOplus.*","",job)]
 stopifnot(setequal(a$pair,pairs),all(is.finite(a$P)))
 a[,name:=label]
 a[,q:=Bonf_pair]
 a[,cross:=Bonf_six_pairs<.05]
 a[order(P)]
}
sets=get_table("set")
specific=get_table("specific")
general=get_table("general")
meta=read("15_enrichment/Metascape/representatives")[native_q<.05]
allmeta=read("15_enrichment/Metascape/all")
stopifnot(!anyDuplicated(allmeta,by=c("pair","GO")),setequal(meta$pair,pairs))
main=pairs[c(5,6,3,4)]
U=function(x)fig_unit(x)
Y=function(y)unit(1,"npc")-U(y)
txt=function(x,y,t,size=11,col=ink,b=FALSE,j="left")
 grid.text(t,U(x),Y(y),just=c(j,"centre"),gp=fig_gp(fontface=if(b)2 else 1,fontsize=size,col=col,lineheight=1))
box=function(x,y,w,h,c)grid.rect(U(x),Y(y),U(w),U(h),just=c("left","top"),gp=fig_gp(fill=c,col=NA))
ln=function(x,y,X,Z,c="#DCE3E8",l=1,d=1)grid.segments(U(x),Y(y),U(X),Y(Z),gp=fig_gp(col=c,lwd=l,lty=d))
dot=function(x,y,r,c,edge=NA)grid.circle(U(x),Y(y),U(r),gp=fig_gp(fill=c,col=edge,lwd=.6))
render=function(n,h,draw){
 for(e in c("pdf","png")){
  f=file.path(if(grepl("_Supp_",n))supp else out,paste0(n,".",e))
  fig_device(f,e,W,h)
  tryCatch({grid.newpage();draw()},finally=dev.off())
 }
}
score=function(p)-log10(pmax(p,1e-300))
W=780
drinks=c("Unsweetened coffee","Unsweetened tea")
lab=setNames(paste(rep(c("EA","CogEA","NonCogEA"),each=2),drinks,sep="\u2013"),pairs)
co=setNames(c("#805CA0","#B8A1CA","#355F91","#80A7C7","#147E79","#78BCB3"),pairs)
ramp=colorRampPalette(c("#FAFCFD","#B8D8E3","#538EBA","#234C7B"))(256)
bubble=colorRampPalette(c("#ACDAD4","#329991","#135460"))(256)
axis=function(x,y,X,Z)ln(x,y,X,Z,"#343E44",.8)
capcase=function(s)paste0(toupper(substr(s,1,1)),substring(s,2))
wrap=function(s,k)vapply(s,function(t)paste(strwrap(t,k),collapse="\n"),"")
key=function(x,y,pal,lim,title){
 txt(x-4,y-12,title,8)
 for(k in 0:127)box(x,y+k/2,8,.6,pal[256-2*k])
 txt(x+12,y+c(0,32,64),c(lim,lim/2,0),8)
}
# Select by rank without removing non-significant cells.
geneRows=function(ids){
 x=sets[pair%in%ids]
 top=x[grepl("^(GOBP|GOCC|GOMF|REACTOME)_",name)][order(P,name),head(name,4),by=pair]$V1
 keep=unique(c(x[q<.05,name],top))
 d=x[name%in%keep]
 d[,row:=match(name,keep)]
 d[,display:=capcase(tolower(gsub("_"," ",sub("^[^_]+_","",name))))]
 d[,display:=gsub("Gaba ergic","GABAergic",gsub("Calcium dependent cell cell","Calcium-dependent cell-cell",display))]
 d[order(row,match(pair,ids))]
}
pathRows=function(ids){
 cats=c("GO Biological Processes","Reactome Gene Sets","KEGG Pathway")
 r=meta[pair%in%ids & Category%in%cats]
 full=allmeta[pair%in%ids & Category%in%cats]
 top=r[order(native_q,LogP,GO),head(GO,3),by=pair]$V1
 common=r[,.(n=uniqueN(pair)),by=GO][n>=2,GO]
 # Include two highest-ranked reported q >= 0.05 terms per pair as context.
 extra=full[native_q>=.05][order(native_q,LogP,GO),head(GO,2),by=pair]$V1
 keep=unique(c(top,common,extra))
 d=merge(CJ(pair=ids,GO=keep),allmeta,by=c("pair","GO"),all.x=T)
 d[,row:=match(GO,keep)]
 d[,display:=capcase(full$Description[match(GO,full$GO)])]
 d[,n_hits:=get("#GeneInGOAndHitList")]
 d[,representative:=paste(pair,GO)%in%paste(r$pair,r$GO)]
 d[,context:=GO%in%extra & !GO%in%c(top,common)]
 d[order(row,match(pair,ids))]
}
# Keep original MAGMA P values and both Bonferroni columns. Subset for display only.
brain_order=c("Brain_Cerebellum","Brain_Cerebellar_Hemisphere","Brain_Cortex",
 "Brain_Frontal_Cortex_BA9","Brain_Anterior_cingulate_cortex_BA24",
 "Brain_Caudate_basal_ganglia","Brain_Putamen_basal_ganglia",
 "Brain_Nucleus_accumbens_basal_ganglia","Brain_Hippocampus","Brain_Amygdala",
 "Brain_Hypothalamus","Brain_Substantia_nigra","Brain_Spinal_cord_cervical_c-1")
general_order=c("Brain",sort(setdiff(unique(general$name),"Brain")))
stopifnot(length(general_order)==30L,uniqueN(specific$name)==54L,
 setequal(brain_order,unique(specific[startsWith(name,"Brain_"),name])))
tissueRows=function(ids,include_brain=TRUE){
 g=copy(general[pair%in%ids])
 g[,block:="General tissues"]
 lev=general_order
 if(include_brain){
   b=copy(specific[pair%in%ids & name%in%brain_order])
   b[,block:="Specific brain tissues"]
   g=rbindlist(list(g,b),use.names=TRUE)
   lev=c(lev,brain_order)
 }
 g[,row:=match(name,lev)]
 g[,display:=gsub("_"," ",sub("_basal_ganglia$","",sub("^Brain_","",name)))]
 g[name=="Brain_Cerebellar_Hemisphere",display:="Cerebellar hemisphere"]
 g[name=="Brain_Anterior_cingulate_cortex_BA24",display:="Anterior cingulate (BA24)"]
 g[name=="Brain_Frontal_Cortex_BA9",display:="Frontal cortex (BA9)"]
 g[name=="Brain_Spinal_cord_cervical_c-1",display:="Spinal cord (C1)"]
 g[,shared:=all(cross),by=row]
 stopifnot(nrow(g)==length(ids)*length(lev),!anyNA(g$row),all(table(g$row,g$pair)==1))
 g[order(row,match(pair,ids))]
}
drawA=function(a,ids,h){
 txt(8,13,"a",0,b=T)
 left=180;right=365;top=43;bottom=top+h
 lim=ceiling(max(score(a$P))+.25)
 X=function(v)left+(right-left)*v/lim
 x=if(length(ids)==4)c(48,48,211,211) else c(90,240)
 ykey=if(length(ids)==4)c(12,28,12,28) else c(20,20)
 box(x,ykey-3,9,6,co[ids]);txt(x+12,ykey,lab[ids],8.5)
 dy=h/max(a$row)
 for(k in seq_len(max(a$row))){
  z=a[row==k];y=top+(k-.5)*dy
  txt(left-6,y,wrap(z$display[1],36),8.2,j="right")
  yy=y+(seq_len(nrow(z))-(nrow(z)+1)/2)*5.6
  end=X(score(z$P))
  box(left,yy-2.35,end-left,4.7,co[z$pair])
  if(any(z$cross))txt(end[z$cross]+2,yy[z$cross]+1.5,"*",10,b=T)
 }
 cut=X(score(.05/sets[pair==ids[1],.N]))
 ln(cut,top,cut,bottom,"#454545",.85,2)
 axis(left,top,left,bottom);axis(left,bottom,right,bottom)
 tick=seq(0,lim,2);axis(X(tick),bottom,X(tick),bottom+3)
 txt(X(tick),bottom+11,tick,8,j="centre")
 txt((left+right)/2,bottom+25,expression(-log[10]~italic(P)),9,j="centre")
}
drawB=function(b,ids,h){
 txt(387,13,"b",0,b=T)
 left=527;w=188;top=43;dy=h/max(b$row)
 xx=left+(seq_along(ids)-.5)*w/length(ids)
 yy=top+(seq_len(max(b$row))-.5)*dy
 for(k in seq(1,length(ids),2)){
   mid=mean(xx[k:(k+1)])
   txt(mid,top-34,sub("\u2013.*","",lab[ids[k]]),9,b=T,j="centre")
   ln(mid-w/length(ids)+3,top-27,mid+w/length(ids)-3,top-27,co[ids[k]],1.4)
 }
 txt(xx,top-13,rep(sub(" ","\n",drinks),length(ids)/2),7.1,j="centre")
 txt(left-6,yy,wrap(unique(b$display),29),8,j="right")
 ln(xx,top,xx,top+h);ln(left,yy,left+w,yy)
 axis(left,top,left+w,top);axis(left,top+h,left+w,top+h)
 mx=max(b$n_hits,na.rm=T);lim=ceiling(max(score(b$native_q),na.rm=T))
 rad=function(n)8.2*sqrt(n/mx)
 for(i in seq_len(nrow(b))){
  q=b$native_q[i];x=xx[match(b$pair[i],ids)];y=yy[b$row[i]]
  if(is.na(q)){txt(x,y,"\u2013",9,"#878F97",j="centre");next}
  dot(x,y,rad(b$n_hits[i]),if(q<.05)bubble[1+round(255*score(q)/lim)] else "white",if(q<.05)"#155854" else "#8697A2")
 }
 key(732,top+h*.25,bubble,lim,expression(-log[10]~italic(q)))
 txt(728,top+h*.55,"Hit genes",8)
 for(i in 1:3){
  n=round(mx*c(.15,.5,1)[i]);y=top+h*.55+22*i
  dot(737,y,rad(n),"#B6CAD6");txt(751,y,n,8)
 }
 y=top+h*.55+90
 dot(737,y,3,"white","#8697A2");txt(744,y,expression(italic(q)>=0.05),7.6)
 txt(737,y+20,"\u2013",9,j="centre");txt(744,y+20,"N/A",7.6)
}
drawC=function(d,ids,top,tag=T){
 if(tag)txt(8,top-14,"c",0,b=T)
 groups=unique(d$block)
 gap=13
 dx=(555-gap*(length(groups)-1))/max(d$row)
 dy=if(length(ids)==2)28 else 20
 ht=dy*length(ids)
 yy=top+(seq_along(ids)-.5)*dy
 lim=ceiling(max(score(d$P)))
 txt(153,yy,lab[ids],8.3,j="right")
 for(j in seq_along(groups)){
   ix=unique(d[block==groups[j],row])
   x0=160+(min(ix)-1)*dx+(j-1)*gap
   width=length(ix)*dx
   box(x0,top-23,width,17,"#E8EFF3")
   txt(x0+width/2,top-14.5,sprintf("%s (%d)",groups[j],length(ix)),9.6,b=T,j="centre")
   for(k in ix){
     z=d[row==k]
     stopifnot(identical(z$pair,ids))
     x=x0+(k-min(ix))*dx
     v=score(z$P)/lim
     box(x,yy-dy/2,dx,dy,"#DCE5EA")
     box(x+.4,yy-dy/2+.4,dx-.8,dy-.8,ramp[1+round(255*v)])
     for(i in which(z$q<.05))txt(x+dx/2,yy[i]+1.6,if(z$cross[i])"**" else "*",9,if(v[i]>.54)"white" else "black",T,"centre")
     grid.text(z$display[1],U(x+dx/2),Y(top+ht+6),rot=64,just="right",
       gp=fig_gp(fontsize=8.2,fontface=if(z$shared[1])2 else 1,col="black"))
   }
 }
 key(733,top+10,ramp,lim,expression(-log[10]~italic(P)))
}
page=function(n,ids){
 a=geneRows(ids);b=pathRows(ids);d=tissueRows(ids)
 for(z in list(a,b,d))stopifnot(all(table(z$row,z$pair)==1),!anyNA(z$display))
 stopifnot(max(d$row)==43)
 h=max(330,30*max(a$row),26*max(b$row))
 ct=122+h
 render(n,ct+max(56,20*length(ids))+105,function(){
  drawA(a,ids,h);drawB(b,ids,h);drawC(d,ids,ct)
 })
}
page("Fig5",main)
page("Fig5_Supp_EA",pairs[1:2])
g=tissueRows(c(main,pairs[1:2]),FALSE)
render("Fig5_Supp_general",242,function()drawC(g,c(main,pairs[1:2]),31,FALSE))
writeLines(c("Figure 5. Functional and tissue-specific enrichment for unsweetened coffee and tea preferences.",
"a. MAGMA gene sets include the four lowest nominal P values per pair among GO and Reactome terms plus all within-pair Bonferroni discoveries. All displayed pairs are shown. Bar lengths use nominal P. The dashed line marks the within-pair Bonferroni threshold across all tested gene sets. Asterisks mark Bonferroni significance across six pairs.",
"b. Metascape rows include the top three significant cluster representatives per pair (or all if fewer), those significant as representatives in multiple pairs, and the two lowest reported BH q values at or above 0.05 per pair for context. Terms come from GO biological processes, Reactome and KEGG. Cells are matched by accession. Bubble area represents hit count. Filled circles indicate BH q < 0.05, open circles q >= 0.05. A dash indicates an unreported result.",
"c. The left block shows all 30 general GTEx v8 tissues. The right block shows the 13 Brain-labelled tissues from the 54 specific tissue and cell types, including cervical spinal cord. Both blocks share the same colour scale. Bold tissue labels indicate significance across all displayed rows after six-pair correction. Colour shows nominal MAGMA P on a negative log10 scale. One star denotes within-pair Bonferroni significance only, two denote Bonferroni significance across six pairs. Bonferroni corrections use all 30 general or all 54 specific tissues per pair, respectively. The general-tissue supplement includes all six pairs.",
"Correction families are unchanged. Metascape inputs combined FUMA candidates (lead P < 1e-5) with MAGMA Bonferroni hits. Beverage sample sizes served as proxies for PLACO+ jobs."),file.path(legends,"Fig5_legend.txt"))
})
