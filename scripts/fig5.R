# Figure 5. Source in RStudio or run Rscript scripts/fig5.R
local({
suppressPackageStartupMessages({library(data.table);library(grid)})
paths=unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
args=sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs=c(dirname(c(paths,args,character())),getwd(),file.path(getwd(),"scripts"))
home=dirname(normalizePath(dirs[file.exists(file.path(dirs,"fig5.R"))][1],winslash="/",mustWork=TRUE))
base=file.path(home,"analysis")
out=file.path(base,Sys.getenv("FLT_PLOT_DIR","main_plot"))
supp=file.path(out,"supplementary")
dir.create(supp,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,"source_data"),recursive=TRUE,showWarnings=FALSE)
read=function(f)fread(file.path(base,paste0(f,".tsv")),sep="\t",na.strings=c("NA",""))
export=function(x,name)fwrite(x,file.path(out,"source_data",paste0(name,".tsv")),sep="\t",na="NA")
pairs=paste(rep(c("EA","Cog","NonCog"),each=2),c("Coffee","Tea"),sep="_")

# Based on FLT x MDD s9_fig5.R panels E-G. Each job retains its own corrections.
ink="#243342";muted="#65717E"
cols=colorRampPalette(c("#77ACCB","#CF5B67"))(256)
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
export(meta,"Fig5_all_cluster_representatives")
main=pairs[c(5,6,3,4)]
W=1060
U=function(x)unit(x,"pt")*72.27/72
Y=function(y)unit(1,"npc")-U(y)
txt=function(x,y,t,size=11,col=ink,b=FALSE,j="left")
 grid.text(t,U(x),Y(y),just=c(j,"centre"),gp=gpar(fontfamily="sans",fontface=if(b)2 else 1,fontsize=size,col=col,lineheight=1))
box=function(x,y,w,h,c)grid.rect(U(x),Y(y),U(w),U(h),just=c("left","top"),gp=gpar(fill=c,col=NA))
ln=function(x,y,X,Z,c="#DCE3E8",l=1,d=1)grid.segments(U(x),Y(y),U(X),Y(Z),gp=gpar(col=c,lwd=l,lty=d))
dot=function(x,y,r,c,edge=NA)grid.circle(U(x),Y(y),U(r),gp=gpar(fill=c,col=edge,lwd=.6))
title=function(x,y,k,t){txt(x,y,k,18,ink,TRUE);txt(x+26,y,t,15,ink,TRUE)}
render=function(n,h,draw){
 for(e in c("pdf","png")){
  f=file.path(if(grepl("_Supp_",n))supp else out,paste0(n,".",e))
  if(e=="pdf")cairo_pdf(f,width=W/72,height=h/72,bg="white") else png(f,width=W/72,height=h/72,units="in",res=400,bg="white",type="cairo")
  tryCatch({grid.newpage();draw()},finally=dev.off())
 }
}
header=function(x,y,w,ids){
 step=w/length(ids)
 for(i in seq(1,length(ids),by=2)){
  k=sub("_.*","",ids[i]);co=c(NonCog="#77559D",Cog="#3467A3",EA="#167F84")[k]
  xx=x+(i-1)*step
  txt(xx+step,y,if(k=="EA")k else paste0(k,"EA"),12,co,T,"centre")
  ln(xx+3,y+10,xx+2*step-3,y+10,co,1.8)
  txt(xx+step*c(.5,1.5),y+22,c("Coffee","Tea"),10.6,ink,T,"centre")
 }
}
score=function(p)-log10(pmax(p,1e-300))
selectRows=function(d,ids){
 a=d[pair%in%ids]
 rows=a[q<.05,.(n=.N,best=min(q)),by=name][order(-n,best,name),name]
 a=a[name%in%rows];a[,row:=match(name,rows)]
 stopifnot(nrow(a)==length(ids)*length(rows),!anyDuplicated(a,by=c("name","pair")))
 a[order(row,match(pair,ids))]
}
bars=function(a,ids,heading){
 title(22,23,"A",heading)
 txt(1036,23,"Dashed line   Bonferroni P = 0.05",11,muted,F,"right")
 left=248;step=796/length(ids);w=step-21;top=101;bottom=top+23*max(a$row)
 header(left,51,796,ids)
 lim=ceiling(max(score(a$q))/4)*4
 ticks=seq(0,lim,length.out=5)
 for(i in seq_along(ids)){
  z=a[pair==ids[i]][order(row)]
  x=left+(i-1)*step+10;yy=top+23*(z$row-.5)
  if(i==1)txt(left-9,yy,gsub("_"," ",sub("^Brain_","",z$name)),11.6,ink,F,"right")
  tx=x+w*ticks/lim
  ln(tx,top,tx,bottom,"#E7ECF0")
  txt(tx,bottom+12,ticks,10,muted,F,"centre")
  end=x+w*score(z$q)/lim
  box(x,yy-7.3,end-x,14.6,ifelse(z$q<.05,"#75A5C0","#D5DFE6"))
  mark=x+w*score(.05)/lim
  ln(mark,top,mark,bottom,"#586A79",1,2)
  ln(x,top,x,bottom,"#90979E");ln(x,bottom,x+w,bottom,"#90979E")
  if(any(z$cross))txt(end[z$cross]+5,yy[z$cross]+2,"*",13,ink,T)
 }
 txt(646,bottom+32,"-log10(Bonferroni P)",12,ink,F,"centre")
}
# Representatives nominate rows. Resolve all cells by the exact database accession.
terms=function(ids){
 r=meta[pair%in%ids & Category%in%c("GO Biological Processes","Reactome Gene Sets","KEGG Pathway")]
 top=r[order(native_q,LogP,GO),head(GO,3),by=pair]$V1
 keep=r[,.(reps=uniqueN(pair),best=min(native_q)),by=GO][reps>=2 | GO%in%top][order(-reps,best,GO)]
 a=merge(CJ(pair=ids,GO=keep$GO),allmeta,by=c("pair","GO"),all.x=T)
 a[,row:=match(GO,keep$GO)]
 a[,display:=r$Description[match(GO,r$GO)]]
 a[,n_hits:=get("#GeneInGOAndHitList")]
 a[,representative:=paste(pair,GO)%in%paste(r$pair,r$GO)]
 a[order(row,match(pair,ids))]
}
matrixPlot=function(x,y,h,d,ids,magma){
 title(x,y,if(magma)"B" else "C",if(magma)"MAGMA gene-set enrichment" else "Metascape functional enrichment")
 left=x+254;step=243/length(ids)
 header(left,y+34,243,ids)
 txt(x,y+50,if(magma)"Within-pair Bonferroni P < 0.05" else "Native BH q < 0.05",10.8,muted)
 p=if(magma)d$q else d$native_q
 count=if(magma)d$NGENES else d$n_hits
 ok=!is.na(p)&p<.05
 peak=max(count[ok]);cap=ceiling(max(score(p[ok])))
 radius=function(n)14*sqrt(n/peak)
 top=y+74;dy=h/max(d$row)
 xx=left+(match(d$pair,ids)-.5)*step;yy=top+(d$row-.5)*dy
 for(i in seq_len(max(d$row))){
  v=d[row==i][1]
  lab=if(magma)gsub("_"," ",sub("^(GOCC_|GOBP_|GOMF_|GO_)","",v$name)) else v$display
  if(magma)lab=sub("cenpa","CENP-A",tolower(lab))
  lab=paste0(toupper(substr(lab,1,1)),substring(lab,2))
  if(i%%2)box(x,top+(i-1)*dy,497,dy,"#F4F7F9")
  txt(x+4,top+(i-.5)*dy,paste(strwrap(lab,37),collapse="\n"),11.1)
 }
 ln(left+step*length(ids)/2,top,left+step*length(ids)/2,top+h,"#DFE5EB")
 for(j in seq_len(nrow(d))){
  if(is.na(p[j])){txt(xx[j],yy[j],"-",13,muted,F,"centre");next}
  if(!ok[j]){dot(xx[j],yy[j],2,"#BCC8D0");next}
  dot(xx[j],yy[j],radius(count[j]),cols[1+floor(255*score(p[j])/cap)],if(radius(count[j])<4)ink else NA)
  if(magma && d$cross[j])txt(xx[j]+radius(count[j])+4,yy[j]-4,"*",12,ink,T)
 }
 y0=top+h+26
 txt(x,y0,if(magma)"-log10(adj. P)" else "-log10(BH q)",10,ink,T)
 for(i in 1:256)box(x+83+(i-1)*.45,y0-6,.55,12,cols[i])
 txt(x+c(83,140,198),y0+15,c(0,cap/2,cap),9.8,muted,F,"centre")
 txt(x+220,y0,if(magma)"Genes in set" else "Hit genes",10,ink,T)
 keys=unique(round(quantile(count[ok],c(0,.5,1))))
 for(i in seq_along(keys)){
  a=x+309+(i-1)*67
  dot(a,y0,radius(keys[i]),"#AAB8C2",if(radius(keys[i])<4)ink else NA);txt(a+17,y0,keys[i],10,muted)
 }
}
page=function(n,ids){
 a=selectRows(specific,ids);b=selectRows(sets,ids);cdata=terms(ids)
 export(a,paste0(n,"_A_tissues"));export(b,paste0(n,"_B_sets"));export(cdata,paste0(n,"_C_terms"))
 y=170+23*max(a$row);h=max(295,43*max(b$row),43*max(cdata$row))
 render(n,y+h+182,function(){
  bars(a,ids,"MAGMA tissue expression across GTEx v8 specific tissues")
  ln(22,y-21,1038,y-21)
  matrixPlot(22,y,h,b,ids,TRUE);matrixPlot(541,y,h,cdata,ids,FALSE)
  ln(529,y,529,y+h+123)
  ln(22,y+h+137,1038,y+h+137)
  txt(24,y+h+158,"*   Bonferroni P < 0.05 across six pairs in A and B",11,ink)
  dot(452,y+h+158,2,"#BCC8D0");txt(462,y+h+158,"Not significant",11)
  txt(615,y+h+158,"-   Not reported by Metascape",11)
  txt(1036,y+h+158,"Unsweetened coffee and tea",11,muted,F,"right")
 })
}
page("Fig5",main)
page("Fig5_Supp_EA",pairs[1:2])
g=selectRows(general,c(main,pairs[1:2]))
export(g,"Fig5_Supp_general")
render("Fig5_Supp_general",160+max(g$row)*23,function()bars(g,c(main,pairs[1:2]),"MAGMA general tissues   /   * significant across six pairs"))
writeLines(c("Figure 5. Functional enrichment of PLACO+ associations with unsweetened coffee and tea preferences.",
"A. GTEx v8 specific tissues passing within-pair Bonferroni correction in at least one displayed pair. The Brain prefix is omitted. Grey bars fall below the significance threshold. Adjusted P = 1 gives a zero-length bar.",
"B. MAGMA gene sets meeting the same selection rule. Bubble area denotes gene-set size. Colour shows -log10 of within-pair Bonferroni P. Asterisks in A and B indicate significance across all six pairs within the corresponding family.",
"C. GO biological processes, Reactome and KEGG cluster representatives with native BH q < 0.05. Displayed terms are the union of the three highest ranked eligible representatives per pair and representatives repeated in two or more displayed pairs. Every cell uses the original Metascape table matched by accession, including non-representative terms. Grey dots indicate non-significance. Dashes denote missing results. Bubble area shows hit count and colour shows -log10(native BH q).",
"Bubble scales are shared across pairs within each panel. Metascape used the union of FUMA candidates (lead P < 1e-5) and MAGMA Bonferroni hits. Drink sample sizes were proxies for PLACO+ jobs. EA and general tissues appear in separate supplements. All representative terms including WikiPathways are supplied in Fig5_all_cluster_representatives.tsv."),file.path(out,"Fig5_legend.txt"))
message("Saved figures in ",out)
})

