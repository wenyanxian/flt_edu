# Figure 1 candidate: overview of the study design. No models are fitted here.
# Source in RStudio or run Rscript scripts/fig_flowchart.R
local({
suppressPackageStartupMessages({library(grid);library(data.table)})
paths=unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
args=sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs=c(dirname(c(paths,args,character())),getwd(),file.path(getwd(),"scripts"))
home=dirname(normalizePath(dirs[file.exists(file.path(dirs,"fig_flowchart.R"))][1],winslash="/",mustWork=TRUE))
source(file.path(home,"scripts/lib/figure_type.R"),local=TRUE,encoding="UTF-8")
base=file.path(home,"analysis")
out=file.path(base,Sys.getenv("FLT_PLOT_DIR","main_plot"))
dir.create(file.path(out,"legends"),recursive=TRUE,showWarnings=FALSE)
# Source tables only. The MR arrows are schematic.
rd=function(f)fread(file.path(base,f),na.strings=c("NA",""))
ids=c("G741","G740","G738","G858","G857","G855")
u=ids[c(1,4)]
key=rd("main_plot/legends/FLT_phenotype_key.tsv")
N=key[match(ids,get("GWAS ID")),get("Initial N")]
edu=rd("01_rg/flt_ses_edu/study_total_N_config.csv")[match(paste0("ses/",c("edu","cog","noncog")),trait_key),N]
fmt=function(v)format(v,big.mark=",",trim=TRUE,scientific=FALSE)
rg=rd("01_rg/global18.csv")[method=="ldsc"]
# Fig. 5a: four highest-ranked GO/Reactome terms for the NonCogEA-tea pair.
pathway=rd("11_magma/MAGMA_set.tsv")[Y=="noncog" & X=="G858" &
 grepl("^(GOBP|GOCC|GOMF|REACTOME)_",label)][order(P,label)][1:4]
stopifnot(all(is.finite(pathway$P)),all(pathway$P>0 & pathway$P<1))
term_names=tolower(gsub("_"," ",sub("^[^_]+_","",pathway$label)))
tissue=rbindlist(lapply(c("general","specific"),function(z)
 rd(paste0("11_magma/MAGMA_",z,".tsv"))[Y=="noncog" & X%in%u]))
hits=lapply(u,function(id)rd(paste0("07_placo/noncog/PLACOplus/full/noncog__",id,"_hits.tsv"))[P_PLACO<1e-5])
# Supplementary Table 1: unique participants in any of the six degree models.
# Keep this aggregate here so drawing does not require individual UKB records.
cohort_n=179234L
# Same selection and ranking as Fig. 4b. Only a small unlabelled excerpt is drawn.
dots=local({
 pairs=paste(rep(c("NonCog","Cog"),each=2),c("Coffee","Tea"),sep="_")
 u=rd("15_enrichment/candidate_evidence.tsv")
 r=rd("09_integrate/review_1e5/SMR_pairs.tsv")[both_heidi==TRUE & p1<.05 & p2<.05]
 sr=r[,.(minq=min(q_pair),blood=any(source=="eQTL_eQTLGen"),
         brain=any(source=="eQTL_BrainMeta")),by=.(pair,ensg)]
 cand=merge(u,sr,by=c("pair","ensg"),all.x=TRUE)
 ranked=cand[,.(symbol=symbol[1],n_smr=sum(!is.na(minq)),n_mag=sum(sig),
  joint=any(minq<.05,na.rm=TRUE),recurrent=any(table(component[sig])>=2),
  n_map=sum(mapped)),by=ensg][joint|recurrent|n_smr>=2][order(-joint,-n_mag,-n_smr,-n_map,symbol)]
 show=cand[pair%in%pairs & (posMapSNPs>0 | eqtlMapSNPs>0 | sig | blood | brain),ensg]
 genes=head(ranked[ensg%in%show,ensg],10L)
 stopifnot(length(genes)>0,!anyDuplicated(u,by=c("pair","ensg")))
 do.call(cbind,lapply(pairs,function(k){
  z=cand[pair==k][match(genes,ensg)]
  m=with(z,cbind(posMapSNPs>0,eqtlMapSNPs>0,sig,blood,brain))
  m[is.na(m)]=FALSE
  m
 }))
})
stopifnot(all(is.finite(c(N,edu))),nrow(rg)==18,!anyDuplicated(rg,by=c("id","Y")),
 all(sapply(hits,nrow)>0))
W=900;H=892
ink="#1C3042";blue="#397AA8";sea="#278C87";red="#CF7163";gold="#DAA64B"
purple="#8567A3";edge="#8194A6"
X=fig_unit;Y=function(y)unit(1,"npc")-X(y)
txt=function(x,y,s,n=18,face=1,j="centre")
 grid.text(s,X(x),Y(y),just=c(j,"centre"),gp=fig_gp(fontsize=-n,fontface=face,col="black",lineheight=1.12))
ln=function(x,y,r,t,col=edge,w=1,arr=FALSE)
 grid.segments(X(x),Y(y),X(r),Y(t),gp=fig_gp(col=col,fill=col,lwd=w,lineend="round"),
 arrow=if(arr)arrow(length=X(8),type="closed") else NULL)
path=function(x,y,c,w=2)grid.lines(X(x),Y(y),gp=fig_gp(col=c,lwd=w,lineend="round"))
box=function(x,y,w,h,col,border=NA)
 grid.rect(X(x),Y(y),X(w),X(h),gp=fig_gp(fill=col,col=border,lwd=1))
dot=function(x,y,r,c)grid.circle(X(x),Y(y),X(r),gp=gpar(fill=c,col=NA))
label=function(x,y,a,b){
 box(x,y,258,64,"#F0F4FA","#95A7BF")
 txt(x,y-12,a,18,2);txt(x,y+13,paste0("(",b,")"),17)
}
heading=function(y,title)txt(25,y,title,23,4,"left")
# Original vector artwork for the six UK Biobank phenotype groups.
uk_panel=function(){
 poly=function(x,y,col,b=NA)grid.polygon(X(x),Y(y),gp=fig_gp(fill=col,col=b,lwd=1.1,linejoin="round"))
 roundbox=function(x,y,w,h,r,fill,b=NA)
  grid.roundrect(X(x),Y(y),X(w),X(h),r=X(r),gp=fig_gp(fill=fill,col=b,lwd=1.25))
 oval=function(x,y,w,h,col,b=NA){
  t=seq(0,2*pi,length.out=65)
  poly(x+w*cos(t),y+h*sin(t),col,b)
 }
 heading(38,"UK Biobank")
 txt(175,62,paste("N =",fmt(cohort_n)),18,2)
 # A front-facing participant with bilateral contour and a soft ground shadow.
 oval(175,298,27,3,"#E2EBF1")
 dx=c(0,9,14,15,14,11,7,7,12,23,28,30,31,33,36,39,40,39,36,33,31,30,28,25,22,20,18,17,18,21,21,19,18,17,17,16,15,14,16,20,19,9,7,6,5,4,3,2,0)
 yy=c(85,87,93,101,110,116,120,125,128,131,136,145,157,166,181,194,201,207,210,206,200,192,185,174,162,151,159,170,181,192,205,219,232,240,251,265,278,288,291,295,297,297,292,278,265,249,233,216,207)
 grid.xspline(X(175+c(dx,-rev(dx))),Y(c(yy,rev(yy))),shape=.55,open=FALSE,
  gp=fig_gp(col="#325976",fill="#486F8D",lwd=.9))
 # Short leaders denote grouping rather than anatomical locations.
 for(side in c(-1,1)){
  a=175+side*c(26,48,33);b=175+side*78
  ln(a,c(104,185,265),b,c(104,185,265),"#A3B9C6",1.15)
  dot(a,c(104,185,265),2.1,"#799CB0")
 }
 l=72;r=278
 for(x in c(l,r))dot(x,c(104,185,265),22,c("#ECF3F8","#EFF7F5","#F5F2FA"))
 # Coffee cup and leaf
 oval(l+10,106,6,5,"white",blue)
 roundbox(l-2,107,23,15,6,blue)
 oval(l-2,101,11.5,3.5,"white",blue);oval(l-2,101,9,2,"#985935")
 ln(l-15,117,l+12,117,blue,2)
 for(i in c(-6,0))path(l+i+c(0,-1,1,0),c(96,94,91,89),edge,1.25)
 poly(l+c(3,4,8,14,12,9,3),c(97,92,90,89,94,97,97),sea)
 # Mortarboard
 roundbox(r,108,24,12,3,blue)
 poly(r+c(-19,0,19,0),c(100,91,100,109),ink)
 path(r+c(0,15,15),c(100,103,113),gold,1.7);dot(r+15,114,2.2,gold)
 # Sugar cubes in perspective
 cube=function(x,y){
  poly(x+c(-8,0,8,0),y+c(0,-4,0,4),"white","#548F9A")
  poly(x+c(-8,0,0,-8),y+c(0,4,13,9),"#D4EEEA","#548F9A")
  poly(x+c(0,8,8,0),y+c(4,0,9,13),"#8AC7C2","#548F9A")
 }
 cube(l,174);cube(l-8,183);cube(l+8,183)
 # Bathroom scale
 roundbox(r,185,30,30,5,sea)
 poly(r+c(-10,-6,0,6,10,6,-6),c(178,175,174,175,178,185,185),"white")
 ln(r,184,r+4,177,red,2);dot(r,184,1.6,red)
 oval(r-8,192,2.5,4,"#A6DCD4");oval(r+8,192,2.5,4,"#A6DCD4")
 # Plate and cutlery
 dot(l,265,12,"white");oval(l,265,12,12,NA,purple)
 dot(l,265,8,"#DCD4ED");dot(l-3,263,4,sea);dot(l+3,268,3.5,gold)
 ln(l-15,262,l-15,277,purple,1.8)
 ln(l+c(-17,-15,-13),253,l+c(-17,-15,-13),261,purple,1.2)
 ln(l-17,261,l-13,261,purple,1.4)
 ln(l+15,261,l+15,277,purple,1.7);oval(l+15,258,2.6,5,purple)
 # Self-report questionnaire
 roundbox(r,265,23,30,3,"white",purple)
 roundbox(r,250,12,5,2,purple)
 for(y in c(258,265,272)){
  path(r+c(-8,-6,-3),y+c(0,2,-2),sea,1.6)
  ln(r,y,r+7,y,purple,1.5)
 }
 txt(l,142,"Coffee and tea\npreferences",15,2)
 txt(r,142,"University\ndegree",15,2)
 txt(l,221,"Sugar addition",15,2)
 txt(r,221,"Anthropometry",14,2)
 txt(l,298,"Dietary intake",15,2)
 txt(r,298,"Lifestyle and\nbehaviour",13.5,2)
}

draw=function(){
 box(450,446,880,872,"white",ink)
 ln(10,320,890,320,ink);ln(10,601,890,601,ink);ln(340,10,340,320,ink)
 uk_panel()
 txt(358,38,"GWAS summary statistics",23,4,"left")
 # Trait-specific GWAS input sizes. The triangle is conceptual, not a sample split.
 ln(615,62,615,154,"#C8D4DC")
 for(i in 1:2){
  cx=c(480,750)[i]; xs=cx+c(-87,0,82); col=c(blue,sea)[i]
  txt(cx,70,c("Coffee preference","Tea preference")[i],18,2)
  ln(cx+c(-9,0,9),86,xs,107,col,1.8)
  txt(xs,123,c("Unsweetened","Sweetened","Difference"),14,2)
  txt(xs,145,paste("N =",fmt(N[(i-1)*3+1:3])),13.5)
 }
 ln(358,165,870,165,"#C8D4DC")
 txt(615,188,"Educational attainment (EA)",18,2)
 txt(615,210,paste("N =",fmt(edu[1])),16)
 ln(596,225,495,249,blue,2)
 ln(634,225,735,249,sea,2)
 txt(483,268,"Cognitive (CogEA)",17,2)
 txt(747,268,"Noncognitive (NonCogEA)",17,2)
 txt(483,291,paste("N =",fmt(edu[2])),16)
 txt(747,291,paste("N =",fmt(edu[3])),16)
 pushViewport(viewport(y=unit(1,"npc")-X(96),height=unit(1,"npc"),just=c("centre","top")))
 on.exit(popViewport())
 heading(252,"Genetic correlations and pleiotropic loci")
 cl=colorRampPalette(c("#AD4D41","#FAFAFA","#21619B"))(101)
 xx=c(147,202,261)
 txt(xx,287,c("EA","CogEA","NonCogEA"),12.5,2)
 for(i in 1:6){
  y=306+18*(i-1)+ifelse(i>3,5,0)
  if(i%in%c(2,5))txt(26,y,if(i==2)"Coffee" else "Tea",14,2,"left")
  txt(111,y,rep(c("Unswt.","Swt.","Diff."),2)[i],13,1,"right")
  for(j in 1:3){
   v=rg[id==ids[i] & Y==c("edu","cog","noncog")[j],rg]
   stopifnot(length(v)==1,is.finite(v))
   box(xx[j],y,if(j==3)60 else 53,17,cl[51+round(50*max(-1,min(1,v/.4)))])
  }
 }
 # Directional models
 txt(450,302,"Coffee and tea preferences",18,2)
 ln(431,324,431,366,blue,3,TRUE);ln(469,366,469,324,sea,3,TRUE)
 txt(450,390,"EA, CogEA and NonCogEA",18,2)
 txt(741,280,"NonCogEA and unsweetened drinks",15,3)
 ymax=ceiling(max(sapply(hits,function(z)-log10(min(z$P_PLACO)))))
 for(i in 1:2){
  z=hits[[i]];y=295+58*(i-1)
  txt(609,y+21,c("Coffee","Tea")[i],14,2,"left")
  xx=665+206*(z$CHR-1+z$POS/250000000)/22
  fy=function(t)y+42-40*(t-5)/(ymax-5)
  ln(665,y+42,871,y+42)
  dot(xx,fy(-log10(z$P_PLACO)),1.25,c(blue,gold,purple,sea,red)[1+(z$CHR-1)%%5])
  grid.segments(X(665),Y(fy(-log10(5e-8))),X(871),Y(fy(-log10(5e-8))),gp=fig_gp(lty=2,col=red,lwd=1))
 }
 txt(768,410,"Chromosome",13)
 label(159,456,"Genetic correlations","LDSC and HDL")
 label(450,456,"Bidirectional MR","UVMR and MRlap")
 label(741,456,"Pleiotropic SNPs","PLACO+ and PheWAS")
 heading(535,"Shared genes and biological pathways")
 txt(870,535,"Unsweetened coffee and tea",18,3,"right")
 # Candidate evidence: four pair blocks, five methods per block.
 cols=c("#447DAF","#14978E","#825AA4","#DE853C","#BF4663")
 txt(c(97,221),572,c("NonCogEA","CogEA"),15,3)
 for(k in 0:3){
  x=67+61*k
  txt(x,592,c("Coffee","Tea")[k%%2+1],13,2)
  for(j in 1:5){
   ok=dots[,5*k+j]
   dot(x+10*(j-3),608+8.6*(seq_along(ok)-1),ifelse(ok,3.45,2.6),
       ifelse(ok,cols[j],"#DCE4EB"))
  }
 }
 # Bar lengths use nominal MAGMA P values. Term names are in the legend.
 txt(450,570,"NonCogEA and unsweetened tea",15,3)
 ln(379,671,379,585,ink,1.3,TRUE)
 ln(379,671,550,671,ink,1.3,TRUE)
 grid.text("Gene sets",X(357),Y(629),rot=90,gp=fig_gp(fontsize=-14,col="black"))
 txt(466,686,expression(-log[10](italic(P))),14)
 score=-log10(pathway$P)
 width=153*score/max(score)
 box(382+width/2,600+19*(0:3),width,13,c("#62458D","#855B9C","#A03760","#CF3067"))
 # MAGMA tissue enrichment, colour only.
 txt(741,570,"NonCogEA",15,3)
 txt(c(771,839),596,c("Coffee","Tea"),15,2)
 for(i in 1:3){
  y=619+28*(i-1)
  txt(729,y,c("Brain","Cerebellum","Cerebellar\nhemisphere")[i],13.5,1,"right")
  for(j in 1:2){
   v=tissue[item==c("Brain","Brain_Cerebellum","Brain_Cerebellar_Hemisphere")[i] & X==u[j]]
   stopifnot(nrow(v)==1,is.finite(v$Bonf_six_pairs))
   x=c(771,839)[j]
   box(x,y,65,26,colorRampPalette(c("#EDF6F5","#146B71"))(101)[1+min(100,round(-10*log10(v$P)))])
  }
 }
 label(159,732,"Candidate genes","FUMA, MAGMA and SMR")
 label(450,732,"Enriched pathways","MAGMA and Metascape")
 label(741,732,"Tissue-specific enrichment","MAGMA, GTEx v8")
}
for(ext in c("pdf","png")){
 fig_device(file.path(out,paste0("Fig_flowchart.",ext)),ext,W,H)
 tryCatch({grid.newpage();draw()},finally=dev.off())
}
writeLines(c("Fig. 1. Overview of the study design.",
"UK Biobank N counts unique participants included in at least one of the six degree models. Sample sizes vary by measure. Dietary analyses included reported sugar addition and food intake. Other measures included smoking, alcohol use, body mass index (BMI), body fat percentage, waist-to-hip ratio and self-reported task completion and sustained mental effort. Beverage GWAS sample sizes are shown separately for each preference trait (May-Wilson et al., 2022). Difference scores represent sweetened minus unsweetened liking.",
"The diagram distinguishes overall educational attainment (EA, Okbay et al., 2022) from its cognitive and noncognitive genetic components (CogEA and NonCogEA, Demange et al., 2021). Input sample sizes are study-specific and do not add up to the EA total. Component sample sizes are approximate. See Supplementary Table 28.",
"The genetic correlation heatmap shows LDSC estimates for unsweetened, sweetened and difference scores. Blue indicates positive and red negative correlations. PLACO+ tracks and tissue enrichment show NonCogEA paired with each unsweetened drink. Darker tissue shading indicates smaller nominal MAGMA P values.",
"The dot matrix illustrates a subset of candidate genes. Columns within each pair show positional mapping, eQTL mapping, MAGMA, blood SMR and brain SMR. Grey dots indicate no displayed evidence. The MR arrows are schematic.",
paste0("The pathway panel shows the four highest-ranked GO or Reactome gene sets for NonCogEA and unsweetened tea. From top to bottom, these are ",paste(term_names[1:3],collapse=", "),", and ",term_names[4],". Bar length represents -log10 of the nominal MAGMA P value. Ranking does not imply significance after multiple testing.")),file.path(out,"legends","Fig_flowchart_legend.txt"))
})
