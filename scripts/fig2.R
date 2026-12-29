# Independent figure script. Source in RStudio or use Rscript scripts/fig2.R
local({
suppressPackageStartupMessages({library(data.table);library(grid);library(R.utils)})
setDTthreads(4)
paths=unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
args=sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs=c(dirname(c(paths,args,character())),getwd(),file.path(getwd(),"scripts"))
home=dirname(normalizePath(dirs[file.exists(file.path(dirs,"fig2.R"))][1],winslash="/",mustWork=TRUE))
base=file.path(home,"analysis");out=file.path(base,Sys.getenv("FLT_PLOT_DIR","main_plot"))
cache=file.path(out,"cache")
dir.create(cache,recursive=TRUE,showWarnings=FALSE)
supp=file.path(out,"supplementary")
dir.create(supp,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(out,"source_data"),recursive=TRUE,showWarnings=FALSE)
read=function(f)fread(file.path(base,paste0(f,".tsv")),sep="\t",na.strings=c("NA",""))
export=function(x,name)fwrite(x,file.path(out,"source_data",paste0("Fig2_",name,".tsv")),sep="\t",na="NA")
pairs=paste(rep(c("EA","Cog","NonCog"),each=2),c("Coffee","Tea"),sep="_")

# A. Adapted from fig_rg.R. Keep plotting helpers in a separate scope.
panelA <- local({
f <- file.path(base,"01_rg","global18.csv")
if(!file.exists(f))stop("Run 01_rg for all three traits first. Missing ",f)
d <- read.csv(f,fileEncoding="UTF-8-BOM",stringsAsFactors=FALSE)
ids <- c("G741","G740","G738","G858","G857","G855")
ys <- c(edu="EA",noncog="NonCogEA",cog="CogEA")
colors <- c(HDL="#2F79A5",LDSC="#F59A28")
d$method <- toupper(d$method)
stopifnot(nrow(d)==36,all(d$id %in% ids),all(d$Y %in% names(ys)),
          all(d$method %in% names(colors)),!anyDuplicated(d[c("id","Y","method")]),
          all(is.finite(d$rg)),all(is.finite(d$p)),all(d$p>=0 & d$p<=1))
signs <- ifelse(d$id %in% c("G738","G855"),-1,1)
stopifnot(all(abs(d$raw_rg*signs-d$rg)<1e-9))
d$label <- ifelse(d$p==0,"<1e-300",sprintf("%.2e",d$p))
d$label <- sub("e-0","e-",d$label)
d <- d[order(match(d$Y,names(ys)),match(d$id,ids),match(d$method,names(colors))),]
write.table(d,file.path(out,"source_data","Fig2_a.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

# All drawing coordinates are in points, measured from the upper left.
W <- 900
ink <- "#19334A"; muted <- "#506373"
fills <- c("#E7F4F1","#F0EEF8","#FBE9E6","#E9F2FA","#FBEFDF","#F6F4E4")
u <- function(x)unit(x/72,"in")
v <- function(y)unit(1,"npc")-u(y)
txt <- function(x,y,t,size=11,bold=FALSE,just="centre",col=ink)
 grid.text(t,u(x),v(y),just=c(just,"centre"),gp=gpar(fontfamily="sans",fontsize=size,fontface=if(bold)2 else 1,col=col))
seg <- function(x,y,X,Y,col=ink,lwd=1)
 grid.segments(u(x),v(y),u(X),v(Y),gp=gpar(col=col,lwd=lwd,lineend="butt"))
dot <- function(x,y,col)grid.circle(u(x),v(y),u(5.1),gp=gpar(fill=col,col=NA))
left <- 76; right <- W-20; span <- (right-left)/6
mid <- left+span*((1:6)-.5)
draw <- function(){
 txt(16,23,"a",22,TRUE,"left")
 txt(43,23,"Coffee and tea preferences",19,TRUE,"left")
 for(m in 1:2){
   x <- W-164+(m-1)*77
   dot(x,23,colors[m]);txt(x+11,23,names(colors)[m],12,TRUE,"left")
 }
 for(j in 1:2){
   a <- left+(j-1)*3*span
   txt(a+1.5*span,54,c("Coffee","Tea")[j],14,TRUE)
   seg(a+2,66,a+3*span-2,66,c("#34837D","#537AA3")[j],2)
 }
 labs <- rep(c("Unsweetened","Sweetened","Difference"),2)
 txt(mid,80,labs,11.5,TRUE)
 rows <- 3
 h <- 146
 half <- 0.088
 lo <- -max(.32,ceiling((-min(d$rg)+half)*20)/20)
 hi <- max(.51,ceiling((max(d$rg)+half)*20)/20)
 ticks <- seq(ceiling(lo*10)/10,floor(hi*10)/10,.1)
 for(i in seq_len(rows)){
   top <- 94+(i-1)*(h+39)
   Y <- function(r)top+h*(hi-r)/(hi-lo)
   txt(10,top-14,unname(ys[i]),13,TRUE,"left")
   for(j in 1:6)grid.rect(u(mid[j]),v(top+h/2),u(span),u(h),gp=gpar(fill=fills[j],col=NA))
   seg(mid[3]+span/2,top,mid[3]+span/2,top+h,"white",4)
   seg(left,top,left,top+h,lwd=.9)
   for(t in ticks){
     seg(left-3,Y(t),left,Y(t),lwd=.8)
     txt(left-7,Y(t),sprintf("%.1f",if(abs(t)<1e-8)0 else t),10,FALSE,"right",muted)
   }
   txt(23,top+h/2,expression(italic(r)[g]),15)
   for(j in 1:6){
     id <- ids[j]
     y <- names(ys)[i]
     z <- d[d$id==id & d$Y==y,]
     x <- mid[j]+c(-1,1)*span*.226
     seg(x,Y(0),x,Y(z$rg),"#BDBFC3",2.6)
     dot(x,Y(z$rg),colors)
     txt(x,Y(z$rg)-sign(z$rg)*12,z$label,11,TRUE)
   }
   seg(left,Y(0),right,Y(0),ink,1.2)
 }
 end <- top+h
 txt(20,end+20,"Dots show genetic correlations. Labels show unadjusted P values.",10.5,FALSE,"left",muted)
 txt(20,end+36,"Difference = unsweetened minus sweetened preference.",10.5,FALSE,"left",muted)
}
draw
})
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
# B. Preserve the two original Holm families for ratings and difference scores.
joint=read.csv(file.path(base,"02_joint/joint_contrasts.csv"))
keys=c("G741","G740","coffee_NonCog_minus_Cog","G858","G857","tea_NonCog_minus_Cog","common_NonCog_minus_Cog")
b=joint[match(keys,joint$contrast),]
stopifnot(!anyNA(b$estimate),all(b$lo<b$hi))
export(b,"b")
# Panel B. Equal square areas (no meta-analysis weights). The diamond spans
# the joint-model CI for the combined phenotype, not a pooled meta-analysis.
panelB=function(standalone=FALSE){
 left=920;right=1524
 ticks=(-2:4)/10
 X=function(r)1054+(r+.2)*380
 mid=function(x,y,label,sz=13,cc=ink,bold=FALSE)txt(x,y,label,sz,cc,bold,"centre")
 fmt=function(x)sub("^-","\u2212",sprintf("%.3f",x))
 Y=c(139,194,249,337,392,447,535)
 labels=c(rep(c("Unsweetened","Sweetened","Difference"),2),"Difference")
 stopifnot(nrow(b)==length(Y),all(b$lo>=min(ticks)),all(b$hi<=max(ticks)),
           all(b$lo<=b$estimate & b$estimate<=b$hi),all(b$Holm>=0 & b$Holm<=1))
 if(!standalone)txt(left,23,"b",22,ink,TRUE)
 txt(if(standalone)left else 949,23,"Genetic correlation difference (NonCogEA \u2212 CogEA)",18,ink,TRUE)
 ln(left,46,right,46,ink,1.4)
 txt(left+6,65,"Preference",13,ink,TRUE)
 mid(X(.1),65,expression(Delta*italic(r)[g]),16)
 mid(1372,65,expression(Delta*italic(r)[g]~"(95% CI)"),14)
 mid(1491,65,expression("Holm"~italic(P)),14)
 ln(left,83,right,83,ink,1)
 # Group labels sit outside the intervals. The zero line has a common scale.
 for(j in 1:3){
   y=c(101,299,497)[j]
   boxx(left,y-15,right-left,30,if(j==3)"#E1F1EE" else "#EDF2F6")
   txt(left+6,y,c("Coffee","Tea","Combined preference")[j],14,ink,TRUE)
 }
 for(j in 1:3){
   grid.segments(ux(X(0)),uy(c(116,314,512)[j]),ux(X(0)),uy(c(284,482,562)[j]),
                 gp=gpar(col="#657989",lwd=1.2,lty="dashed"))
 }
 for(i in seq_along(Y)){
   z=b[i,]; y=Y[i]; combined=i==7
   txt(left+14,y,labels[i],13,ink,combined)
   if(combined){
     grid.polygon(ux(X(c(z$lo,z$estimate,z$hi,z$estimate))),uy(y+c(0,-9,0,9)),
                  gp=gpar(fill=sea,col=sea))
   }else{
     ends=X(c(z$lo,z$hi))
     ln(ends[1],y,ends[2],y,ink,1.7)
     ln(ends,y-4,ends,y+4,ink,1.4)
     boxx(X(z$estimate)-5.5,y-5.5,11,11,blue)
   }
   # Align signed estimates and limits by the decimal point.
   txt(1337,y,fmt(z$estimate),12.5,ink,combined,"right")
   txt(1346,y,"(",12.5,ink,combined)
   txt(1395,y,paste0(fmt(z$lo),","),12.5,ink,combined,"right")
   txt(1446,y,paste0(fmt(z$hi),")"),12.5,ink,combined,"right")
   p=z$Holm
   if(p<.001){
     exponent=if(p>0)floor(log10(p)) else 0
     value=if(p==0)"<0.001" else bquote(.(round(p/10^exponent,2)) %*% 10^.(exponent))
   }else value=sprintf("%.4f",p)
   mid(1491,y,value,12.5)
 }
 ln(X(-.2),562,X(.4),562,ink,1.1)
 ln(X(ticks),562,X(ticks),568,ink,1)
 mid(X(ticks),581,ifelse(ticks==0,"0",sub("^-","\u2212",sprintf("%.1f",ticks))),12)
 txt(X(-.2),603,"Higher for CogEA",11.5,muted)
 txt(X(.4),603,"Higher for NonCogEA",11.5,muted,FALSE,"right")
 ln(left,617,right,617,ink,1)
 txt(left+4,637,"The diamond shows the contrast for combined relative preference and its 95% CI.",12,muted)
}

# Supplement: compare coffee and tea within each definition of preference.
crossKeys=c("cross_drink_sweetened_rg","cross_drink_unsweetened_rg",
 "cross_drink_item_preference_rg","cross_drink_item_general_rg",
 "sweetened_minus_unsweetened_across_drinks","preference_minus_general_across_drinks")
cross=joint[match(crossKeys,joint$contrast),]
stopifnot(!anyDuplicated(joint$contrast),all(is.finite(cross$estimate)),
 all(abs(cross$estimate[c(1,3)]-cross$estimate[c(2,4)]-cross$estimate[5:6])<1e-8),
 all(abs(ave(joint$p,joint$family,FUN=function(x)p.adjust(x,"holm"))-joint$Holm)<1e-7))
export(cross,"Supp_cross_beverage")
drawCross=function(){
 X=function(r)220+340*r
 txt(20,24,"Genetic correlations between coffee and tea preferences",18,ink,T)
 txt(20,60,"Preference",13,ink,T)
 txt(390,60,expression(italic(r)[g]),15,ink,T,"centre")
 txt(665,60,"Estimate (95% CI)",13,ink,T,"centre")
 for(t in seq(0,1,.2)){
   for(y in c(78,207)) ln(X(t),y,X(t),y+76,line)
   txt(X(t),303,sprintf("%.1f",t),12,muted,F,"centre")
 }
 for(i in 1:4){
   z=cross[i,];y=c(94,138,223,267)[i];cc=c("#8A6178",sea,blue,muted)[i]
   txt(20,y,c("Sweetened","Unsweetened","Relative unsweetened","General liking")[i],13,ink)
   ln(X(z$lo),y,X(z$hi),y,cc,2.5)
   ends=X(c(z$lo,z$hi));ln(ends,y-5,ends,y+5,cc,1.5)
   dot(X(z$estimate),y,5.6,cc)
   txt(665,y,sprintf("%.3f (%.3f, %.3f)",z$estimate,z$lo,z$hi),13,ink,F,"centre")
 }
 for(i in 1:2){
   z=cross[i+4,];y=c(178,338)[i]
   boxx(18,y-15,736,30,"#EEF5F7")
   txt(26,y,c("Sweetened minus unsweetened","Relative preference minus general liking")[i],12,ink,T)
   txt(743,y,sprintf("Difference = %.3f    |    Holm P = %.2e",z$estimate,z$Holm),12,ink,T,"right")
 }
}

# C. Use the main EA panel, align the two difference GWAS to A and B.
ids=c("G741","G740","G738","G858","G857","G855")
models=c("raw","adjust_cog","adjust_noncog")
dc=read("02_joint/decomposition/main/decomposition")[panel=="edu" & trait%in%ids & family%in%models]
dc[,sign_multiplier:=ifelse(trait%in%c("G738","G855"),-1,1)]
dc[,c("estimate","lo","hi"):=list(estimate*sign_multiplier,pmin(lo*sign_multiplier,hi*sign_multiplier),pmax(lo*sign_multiplier,hi*sign_multiplier))]
ref=fread(file.path(out,"source_data","Fig2_a.tsv"))[Y=="edu" & method=="LDSC"]
stopifnot(nrow(dc)==18,!anyDuplicated(dc,by=c("trait","family")),all(dc$status=="ok"),
 all(dc$lo>=-.5 & dc$hi<=.5),all(abs(dc[family=="raw",estimate]-ref$rg[match(dc[family=="raw",trait],ref$id)])<1e-6))
export(dc,"c")
panelC=function(){
 txt(16,700,"c",22,ink,T)
 txt(46,700,"EA genetic correlations before and after adjustment",19,ink,T)
 colors=c(sea,blue,purple)
 for(i in 1:3){
   x=c(844,1006,1262)[i]
   dot(x,700,5,colors[i])
   txt(x+14,700,c("Unadjusted","Adjusted for CogEA","Adjusted for NonCogEA")[i],15)
 }
 for(j in 1:2){
   x=22+(j-1)*766
   txt(x,748,c("Coffee","Tea")[j],18,ink,T)
   for(k in 1:3){
     X=function(v)x+140+196*(k-1)+96+v*180
     txt(X(0),748,c("Unsweetened","Sweetened","Difference")[k],15,ink,T,"centre")
     ln(X(0),773,X(0),932,"#93A4B0")
     for(i in 1:3){
       z=dc[trait==ids[(j-1)*3+k] & family==models[i]]
       y=801+51*(i-1)
       if(k==1)txt(x,y,c("Unadjusted","Adj. CogEA","Adj. NonCogEA")[i],14,colors[i],T)
       ln(X(z$lo),y,X(z$hi),y,colors[i],2.6)
       dot(X(z$estimate),y,5,colors[i])
       txt(X(z$estimate),y-15,sprintf("%.3f",z$estimate),13,colors[i],T,"centre")
     }
     ln(X(-.5),932,X(.5),932)
     txt(X(c(-.4,0,.4)),949,c("-0.4","0","0.4"),12,muted,F,"centre")
   }
 }
 ln(770,730,770,959)
 txt(22,979,"Points show genetic correlations with 95% confidence intervals. Each adjusted model conditions on one education component.",14,muted)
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

render("Fig2",1540,1004,function(){
 panelA(); panelB()
 ln(904,15,904,656)
 ln(16,667,1522,667)
 panelC()
})
render("Fig2_Supp_Cross_beverage",774,372,drawCross)
writeLines(c("Cross-beverage genetic correlations with pointwise 95% confidence intervals.",
"Relative preference is the contrast between unsweetened and sweetened ratings. General liking combines both ratings. Both are derived from the item-level genetic covariance matrix.",
"Shaded rows compare the two correlations above them. P values use the original cross5 Holm correction."),file.path(supp,"Fig2_Supp_Cross_beverage_legend.txt"))
writeLines(c("Figure 2. Genetic correlations and partial correlations for beverage preferences.",
"a. HDL and LDSC estimates with nominal P values. Difference denotes unsweetened minus sweetened liking.",
"b. Joint LDSC contrasts with pointwise 95% confidence intervals. Squares show estimates and horizontal lines show 95% confidence intervals. Diamond tips mark the 95% confidence limits for the contrast based on the combined relative preference phenotype. Holm adjustment follows the original ratings10 and direct24 families separately.",

"c. Genetic correlations of EA with each rating and contrast, unadjusted or adjusted separately for CogEA or NonCogEA. Intervals are pointwise 95% CIs. Changes in partial correlations do not estimate mediation proportions."),file.path(out,"Fig2_legend.txt"))
})

