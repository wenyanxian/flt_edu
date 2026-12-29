# Independent figure script. Source in RStudio or use Rscript scripts/fig2.R
local({
suppressPackageStartupMessages({library(data.table);library(grid)})
setDTthreads(4)
paths=unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
args=sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs=c(dirname(c(paths,args,character())),getwd(),file.path(getwd(),"scripts"))
home=dirname(normalizePath(dirs[file.exists(file.path(dirs,"fig2.R"))][1],winslash="/",mustWork=TRUE))
source(file.path(home,"scripts/lib/figure_type.R"),local=TRUE,encoding="UTF-8")
base=file.path(home,"analysis");out=file.path(base,Sys.getenv("FLT_PLOT_DIR","main_plot"))
legends=file.path(out,"legends")
dir.create(legends,recursive=TRUE,showWarnings=FALSE)
supp=file.path(out,"supplementary")
dir.create(supp,recursive=TRUE,showWarnings=FALSE)
read=function(f)fread(file.path(base,paste0(f,".tsv")),sep="\t",na.strings=c("NA",""))
pairs=paste(rep(c("EA","Cog","NonCog"),each=2),c("Coffee","Tea"),sep="_")

# A. Adapted from fig_rg.R. Keep plotting helpers in a separate scope.
f <- file.path(base,"01_rg","global18.csv")
if(!file.exists(f))stop("Run 01_rg for all three traits first. Missing ",f)
global_rg <- read.csv(f,fileEncoding="UTF-8-BOM",stringsAsFactors=FALSE)
global_rg$method <- toupper(global_rg$method)
panelA <- local({
d <- global_rg
ids <- c("G741","G740","G738","G858","G857","G855")
ys <- c(edu="EA",noncog="NonCogEA",cog="CogEA")
colors <- c(HDL="#2F79A5",LDSC="#F59A28")
stopifnot(nrow(d)==36,all(d$id %in% ids),all(d$Y %in% names(ys)),
          all(d$method %in% names(colors)),!anyDuplicated(d[c("id","Y","method")]),
          all(is.finite(d$rg)),all(is.finite(d$p)),all(d$p>=0 & d$p<=1))
signs <- 1 # Preserve raw GWAS orientation.
stopifnot(all(abs(d$raw_rg*signs-d$rg)<1e-9))
d$label <- ifelse(d$p==0,"<1e-300",sprintf("%.2e",d$p))
d$label <- sub("e-0","e-",d$label)
d <- d[order(match(d$Y,names(ys)),match(d$id,ids),match(d$method,names(colors))),]

# All drawing coordinates are in points, measured from the upper left.
W <- 900
ink <- "#19334A"; muted <- "#506373"
fills <- c("#E7F4F1","#F0EEF8","#FBE9E6","#E9F2FA","#FBEFDF","#F6F4E4")
u <- function(x)fig_unit(x)
v <- function(y)unit(1,"npc")-u(y)
txt <- function(x,y,t,size=11,bold=FALSE,just="centre",col=ink)
 grid.text(t,u(x),v(y),just=c(just,"centre"),gp=fig_gp(fontsize=size,fontface=if(bold)2 else 1,col="black"))
seg <- function(x,y,X,Y,col=ink,lwd=1)
 grid.segments(u(x),v(y),u(X),v(Y),gp=fig_gp(col=col,lwd=lwd,lineend="butt"))
dot <- function(x,y,col)grid.circle(u(x),v(y),u(5.1),gp=fig_gp(fill=col,col=NA))
left <- 76; right <- W-20; span <- (right-left)/6
mid <- left+span*((1:6)-.5)
draw <- function(){
 txt(16,23,"a",0,TRUE,"left")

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
 h <- 194
 half <- 0.088
 lo <- -max(.32,ceiling((-min(d$rg)+half)*20)/20)
 hi <- max(.51,ceiling((max(d$rg)+half)*20)/20)
 ticks <- seq(ceiling(lo*10)/10,floor(hi*10)/10,.1)
 for(i in seq_len(rows)){
   top <- 94+(i-1)*(h+39)
   Y <- function(r)top+h*(hi-r)/(hi-lo)
   txt(10,top-14,unname(ys[i]),13,TRUE,"left")
   for(j in 1:6)grid.rect(u(mid[j]),v(top+h/2),u(span),u(h),gp=fig_gp(fill=fills[j],col=NA))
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
     txt(x,Y(z$rg)-sign(z$rg)*15,z$label,11,TRUE)
   }
   seg(left,Y(0),right,Y(0),ink,1.2)
 }
 end <- top+h

}
draw
})
ink="#19334A";muted="#526779";line="#D7E2E8";sea="#167F84";blue="#3467A3";gold="#C96532";purple="#77559D"
pal=c(sea,sea,blue,blue,purple,purple)
# Coordinates use 1/72 inch, measured from the top left.
ux=function(x)fig_unit(x)
uy=function(y)unit(1,"npc")-ux(y)
txt=function(x,y,t,size=10,col=ink,b=FALSE,just="left",face=if(b)2 else 1)
 grid.text(t,ux(x),uy(y),just=c(just,"centre"),gp=fig_gp(fontsize=size,fontface=face,col="black",lineheight=1))
boxx=function(x,y,w,h,c)grid.rect(ux(x),uy(y),ux(w),ux(h),just=c("left","top"),gp=fig_gp(fill=c,col=NA))
ln=function(x,y,X,Y,c=line,l=1)grid.segments(ux(x),uy(y),ux(X),uy(Y),gp=fig_gp(col=c,lwd=l))
dot=function(x,y,r,c,edge=NA,l=1)grid.circle(ux(x),uy(y),ux(r),gp=fig_gp(fill=c,col=edge,lwd=l))
# B. Signed difference-in-differences, from the joint LDSC model.
did=fread(file.path(base,"02_joint/revision/unsweetened_posthoc.csv"))
# Verify the original four-test family before selecting the two plotted tests.
post=did[!is.na(Holm_posthoc4)]
stopifnot(nrow(post)==4L,!anyDuplicated(did$test),
          all(abs(post$Holm_posthoc4-p.adjust(post$p,"holm"))<1e-7))
did=did[match(c("coffee_S_minus_U","tea_S_minus_U"),test)]
points=as.data.table(global_rg)[method=="LDSC" & Y!="edu" & id%in%c("G740","G741","G857","G858")]
points[,drink:=ifelse(id%in%c("G740","G741"),"Coffee","Tea")]
points[,rating:=ifelse(id%in%c("G740","G857"),"Sweetened","Unsweetened")]
did[,drink:=c("Coffee","Tea")]
for(k in did$drink){
 z=points[drink==k]
 change=function(component)z[Y==component & rating=="Sweetened",rg]-z[Y==component & rating=="Unsweetened",rg]
 stopifnot(nrow(z)==4,abs(change("noncog")-change("cog")-did[drink==k,estimate])<1e-6)
}
panelB=function(){
 txt(920,23,"b",0,ink,T)
 cols=c(cog=blue,noncog="#B94936")
 for(i in 1:2){
   x=c(1324,1415)[i]
   ln(x,23,x+22,23,cols[i],2.4)
   dot(x+11,23,4.2,cols[i])
   txt(x+29,23,c("CogEA","NonCogEA")[i],12,ink,T)
 }
 for(j in 1:2){
   x=920+(j-1)*308
   mid=function(y,t,size=12,bold=FALSE)txt(x+148,y,t,size,ink,bold,"centre")
   mid(51,did$drink[j],14,TRUE)
   ln(x+3,64,x+292,64,c("#34837D","#537AA3")[j],2)
   X=x+c(86,246)
   Y=function(r)201-210*r
   left=x+48;right=x+292;bottom=Y(-.30)
   grid.segments(ux(left),uy(Y(0)),ux(right),uy(Y(0)),gp=fig_gp(col="#AAB4BE",lwd=.9,lty=2))
   ln(left,Y(.46),left,bottom,"black",1.1)
   ln(left,bottom,right,bottom,"black",1.1)
   ticks=c(-.2,0,.2,.4)
   ln(left-5,Y(ticks),left,Y(ticks),"black",1)
   txt(left-9,Y(ticks),sprintf("%.1f",ticks),12,ink,F,"right")
   ln(X,bottom,X,bottom+5,"black",1)
   txt(x+6,169,expression(italic(r)[g]),16,ink,F,"centre")
   for(i in 1:2){
     z=points[drink==did$drink[j] & Y==names(cols)[i]]
     vals=z$rg[match(c("Sweetened","Unsweetened"),z$rating)]
     ln(X[1],Y(vals[1]),X[2],Y(vals[2]),cols[i],2.8)
     dot(X,Y(vals),4.7,cols[i],"white",.9)
   }
   txt(X,bottom+17,c("Sweetened","Unsweetened"),12,ink,F,"centre")
   a=did[j]
   effect=sprintf("%.3f (%.3f to %.3f)",a$estimate,a$lo,a$hi)
   txt(left+8,84,bquote(Delta*Delta*italic(r)[g] == .(effect)),11.8)
   txt(left+8,105,bquote(italic(P) == .(sprintf("%.5f",a$p))),12)
   txt(left+8,125,bquote("Holm"~italic(P) == .(sprintf("%.5f",a$Holm_posthoc4))),12)
 }
}
# C. Preserve the two original Holm families for ratings and difference scores.
joint=read.csv(file.path(base,"02_joint/joint_contrasts.csv"))
keys=c("G741","G740","coffee_NonCog_minus_Cog","G858","G857","tea_NonCog_minus_Cog","common_NonCog_minus_Cog")
b=joint[match(keys,joint$contrast),]
stopifnot(!anyNA(b$estimate),all(b$lo<b$hi))
# The interaction in b contrasts the two signed rating effects in c.
stopifnot(all(abs(did$estimate-(b$estimate[c(2,5)]-b$estimate[c(1,4)]))<1e-6))
# Panel C. Equal square areas (no meta-analysis weights). The diamond spans
# the joint-model CI for the combined phenotype, not a pooled meta-analysis.
panelC=function(){
 left=920;right=1524
 ticks=(-3:4)/10
 X=function(r)1054+(r+.3)*325
 mid=function(x,y,label,sz=13,cc=ink,bold=FALSE)txt(x,y,label,sz,cc,bold,"centre")
 fmt=function(x)sub("^-","\u2212",sprintf("%.3f",x))
 Y=c(404,438,472,538,572,606,672)
 labels=c(rep(c("Unsweetened","Sweetened","Difference"),2),"Difference")
 stopifnot(nrow(b)==length(Y),all(b$lo>=min(ticks)),all(b$hi<=max(ticks)),
           all(b$lo<=b$estimate & b$estimate<=b$hi),all(b$Holm>=0 & b$Holm<=1))
 txt(left,314,"c",0,ink,TRUE)

 ln(left,332,right,332,ink,1.4)
 txt(left+6,345,"Preference",13,ink,TRUE)
 mid(X(.05),345,"NonCogEA minus CogEA",12.5,ink,TRUE)
 mid(1372,345,expression(Delta*italic(r)[g]~"(95% CI)"),14)
 mid(1491,345,expression("Holm"~italic(P)),14)
 ln(left,355,right,355,ink,1)
 # Group labels sit outside the intervals. The zero line has a common scale.
 for(j in 1:3){
   y=c(372,506,640)[j]
   boxx(left,y-15,right-left,30,if(j==3)"#E1F1EE" else "#EDF2F6")
   txt(left+6,y,c("Coffee","Tea","Combined preference")[j],14,ink,TRUE)
 }
 for(j in 1:3){
   grid.segments(ux(X(0)),uy(c(387,521,655)[j]),ux(X(0)),uy(c(489,623,694)[j]),
                 gp=fig_gp(col="#657989",lwd=1.2,lty="dashed"))
 }
 for(i in seq_along(Y)){
   z=b[i,]; y=Y[i]; combined=i==7
   txt(left+14,y,labels[i],13,ink,combined)
   if(combined){
     grid.polygon(ux(X(c(z$lo,z$estimate,z$hi,z$estimate))),uy(y+c(0,-9,0,9)),
                  gp=fig_gp(fill=sea,col=sea))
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
 ln(X(-.3),694,X(.4),694,ink,1.1)
 ln(X(ticks),694,X(ticks),700,ink,1)
 mid(X(ticks),713,ifelse(ticks==0,"0",sub("^-","\u2212",sprintf("%.1f",ticks))),12)
 txt(X(-.3)-42,734,"Higher for CogEA",11.5,muted)
 txt(X(.4)+48,734,"Higher for NonCogEA",11.5,muted,FALSE,"right")
 ln(left,748,right,748,ink,1)

}

# Supplement: compare coffee and tea within each definition of preference.
crossKeys=c("cross_drink_sweetened_rg","cross_drink_unsweetened_rg",
 "cross_drink_item_preference_rg","cross_drink_item_general_rg",
 "sweetened_minus_unsweetened_across_drinks","preference_minus_general_across_drinks")
cross=joint[match(crossKeys,joint$contrast),]
stopifnot(!anyDuplicated(joint$contrast),all(is.finite(cross$estimate)),
 all(abs(cross$estimate[c(1,3)]-cross$estimate[c(2,4)]-cross$estimate[5:6])<1e-8),
 all(abs(ave(joint$p,joint$family,FUN=function(x)p.adjust(x,"holm"))-joint$Holm)<1e-7))
drawCross=function(){
 X=function(r)220+340*r

 txt(20,60,"Preference",13,ink,T)
 txt(390,60,expression(italic(r)[g]),15,ink,T,"centre")
 txt(665,60,"Estimate (95% CI)",13,ink,T,"centre")
 for(t in seq(0,1,.2)){
   for(y in c(78,207)) ln(X(t),y,X(t),y+76,line)
   txt(X(t),303,sprintf("%.1f",t),12,muted,F,"centre")
 }
 for(i in 1:4){
   z=cross[i,];y=c(94,138,223,267)[i];cc=c("#8A6178",sea,blue,muted)[i]
   txt(20,y,c("Sweetened","Unsweetened","Relative sweetened","General liking")[i],13,ink)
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

# D. Use the main EA panel, align the two difference GWAS to A and B.
ids=c("G741","G740","G738","G858","G857","G855")
models=c("raw","adjust_cog","adjust_noncog")
dc=read("02_joint/decomposition/main/decomposition")[panel=="edu" & trait%in%ids & family%in%models]
dc[,sign_multiplier:=1L]

ref=as.data.table(global_rg)[Y=="edu" & method=="LDSC"]
stopifnot(nrow(dc)==18,!anyDuplicated(dc,by=c("trait","family")),all(dc$status=="ok"),
 all(dc$lo>=-.5 & dc$hi<=.5),all(abs(dc[family=="raw",estimate]-ref$rg[match(dc[family=="raw",trait],ref$id)])<1e-6))
dc[,adjustment:=c("None","CogEA","NonCogEA")[match(family,models)]]
panelD=function(){
 txt(16,699,"d",0,ink,T)
 ln(24,714,1516,714,ink,1.3)
 txt(31,752,"Exposure",16,ink,T)
 txt(171,752,"Model",16,ink,T)
 boxx(24,782,1492,28,"#E3EAF0")
 txt(31,796,"EA (Educational attainment)",15,ink,T)
 ln(24,782,1516,782,ink)
 for(k in 1:3){
   top=811+(k-1)*106
   if(k==2) boxx(24,top,1492,106,"#F1F5F7")
   txt(31,top+53,c("Unsweetened","Sweetened","Difference")[k],15,ink,T)
   txt(171,top+c(18,53,88),c("Unadjusted","Adjusted for CogEA","Adjusted for NonCogEA"),14)
 }
 for(j in 1:2){
   x=357+(j-1)*584
   X=function(v)x+142+264*v
   txt(x+286,731,c("Coffee","Tea")[j],18,ink,T,"centre")
   ln(x,747,x+572,747,ink)
   txt(X(0),764,expression(italic(r)[g]),17,ink,F,"centre")
   txt(x+380,764,"Estimate (95% CI)",15,ink,T,"centre")
   txt(x+520,764,expression(italic(P)),16,ink,F,"centre")
   grid.segments(ux(X(0)),uy(811),ux(X(0)),uy(1141),gp=fig_gp(lty=2,col="grey50"))
   for(k in 1:3){
     top=811+(k-1)*106
     for(i in 1:3){
       z=dc[trait==ids[(j-1)*3+k] & family==models[i]]
       y=top+18+35*(i-1)
       co=c("#31363B","#33689A","#137C72")[i]
       ln(X(z$lo),y,X(z$hi),y,co,1.6)
       for(v in c(z$lo,z$hi))ln(X(v),y-3,X(v),y+3,co,1.2)
       boxx(X(z$estimate)-4,y-4,8,8,co)
       txt(x+380,y,sprintf("%.3f (%.3f, %.3f)",z$estimate,z$lo,z$hi),14,ink,F,"centre")
       ptxt=if(z$p==0)"<1e-300" else if(z$p>=.001)sprintf("%.4f",z$p) else {
         e=floor(log10(z$p));m=sprintf("%.2f",z$p/10^e)
         bquote(.(m) %*% 10^.(e))
       }
       txt(x+520,y,ptxt,13,ink,F,"centre")
     }
   }
   ticks=seq(-.4,.4,.2)
   ln(X(-.5),1141,X(.5),1141,"black")
   ln(X(ticks),1141,X(ticks),1147,"black")
   txt(X(ticks),1161,format(ticks,trim=T),13,ink,F,"centre")
 }

}
# E. Primary bidirectional UVMR estimates; keep the original correction families.
mr=fread(file.path(base,"05_uvmr","uvmr36_only.csv"),na.strings=c("","NA"))[FLT%in%c("G741","G858")]
directions=c("FLT_to_EA","EA_to_FLT")
stopifnot(nrow(mr)==12,all(table(mr$FLT,mr$Y,mr$direction)==1),
  setequal(mr$direction,directions),setequal(mr$Y,c("edu","cog","noncog")),
  all(mr[status=="ok",method=="Inverse variance weighted" & lo<=beta & beta<=hi &
      is.finite(BH18_IVW) & nIV>0]),
  all(mr[status!="ok",grepl("No SNPs remain",reason,fixed=TRUE)]))
panelE=function(){
 txt(16,1306,"e",0,ink,T)
 for(j in 1:2){
   left=24+(j-1)*760
   txt(left+365,1307,c("Forward MR: preference to education","Reverse MR: education to preference")[j],18,ink,T,"centre")
   ln(left,1327,left+732,1327,ink,1.2)
   txt(left+5,1346,"Exposure to outcome",15,ink,T)
   txt(left+261,1346,"SNPs",14,ink,T,"centre")
   txt(left+380,1346,"IVW estimate",15,ink,T,"centre")
   txt(left+548,1346,"Beta (95% CI)",15,ink,T,"centre")
   txt(left+681,1346,"BH-adjusted P",14,ink,T,"centre")
   ln(left,1364,left+732,1364,ink)
   lim=if(j==1)c(-.16,.26) else c(-.10,.82)
   ticks=if(j==1)c(-.1,0,.1,.2) else seq(0,.8,.2)
   X=function(b)left+295+170*(b-lim[1])/diff(lim)
   for(k in 1:2){
     flt=c("G741","G858")[k]
     drink=c("Unsweetened coffee","Unsweetened tea")[k]
     y0=1366+(k-1)*111
     if(k==2)boxx(left,y0,732,111,"#F1F5F7")
     rows=mr[direction==directions[j] & FLT==flt][match(c("edu","noncog","cog"),Y)]
     if(any(rows$status=="ok"))grid.segments(ux(X(0)),uy(y0),ux(X(0)),uy(y0+111),
       gp=fig_gp(col="#758898",lty=2,lwd=1.25))
     for(i in 1:3){
       z=rows[i]; y=y0+18.5+(i-1)*37
       edu=c("EA","NonCogEA","CogEA")[i]
       stopifnot(z$exposure==if(j==1)flt else z$Y,z$outcome==if(j==1)z$Y else flt)
       txt(left+5,y,if(j==1)paste(drink,"\u2192",edu) else paste(edu,"\u2192",drink),14)
       if(z$status!="ok"){
         txt(left+261,y,"0",14,ink,F,"centre")
         txt(left+469,y,"Not estimable (no eligible SNPs)",14,ink,F,"centre")
         next
       }
       stopifnot(z$lo>=lim[1],z$hi<=lim[2])
       txt(left+261,y,z$nIV,14,ink,F,"centre")
       sig=z$BH18_IVW<.05
       co=if(sig)blue else "#737D86"
       boxx(min(X(0),X(z$beta)),y-8,abs(X(z$beta)-X(0)),16,if(sig)"#AECBE6" else "#D4DBE0")
       ln(X(z$lo),y,X(z$hi),y,co,1.9)
       for(v in c(z$lo,z$hi))ln(X(v),y-4,X(v),y+4,co,1.3)
       dot(X(z$beta),y,4.4,co)
       txt(left+548,y,sprintf("%.3f (%.3f, %.3f)",z$beta,z$lo,z$hi),14,ink,F,"centre")
       q=z$BH18_IVW
       lab=if(q>=.001)sprintf("%.3g",q) else {
         pow=floor(log10(q)); mant=sprintf("%.2f",q/10^pow)
         bquote(.(mant) %*% 10^.(pow))
       }
       txt(left+681,y,lab,14,ink,F,"centre")
     }
   }
   ln(X(lim[1]),1594,X(lim[2]),1594,ink)
   ln(X(ticks),1594,X(ticks),1600,ink)
   txt(X(ticks),1614,format(ticks,trim=T),13,ink,F,"centre")
 }
}
# Output: main figure and supplements.
render=function(name,w,h,draw){
 for(ext in c("pdf","png")){
   target=file.path(if(grepl("_Supp_",name))supp else out,paste0(name,if(ext=="pdf")".pdf" else ".png"))
   fig_device(target,ext,w,h)
  tryCatch({grid.newpage();draw()},finally=dev.off())
 }
}

render("Fig2",1540,1634,function(){
 panelA(); panelB(); panelC()
 pushViewport(viewport(y=unit(1,"npc")-ux(100),just="top",height=unit(1,"npc")))
 panelD()
 popViewport()
 panelE()
})
render("Fig2_Supp_Cross_beverage",774,372,drawCross)
writeLines(c("Cross-beverage genetic correlations with pointwise 95% confidence intervals.",
"Relative preference is the sweetened rating minus the unsweetened rating. General liking combines both ratings. Both are derived from the item-level genetic covariance matrix.",
"Shaded rows compare the two correlations above them. P values use the original cross5 Holm correction."),file.path(legends,"Fig2_Supp_Cross_beverage_legend.txt"))
writeLines(c("Figure 2. Genetic correlations and bidirectional Mendelian randomization for beverage preferences.",
"a. EA denotes educational attainment. CogEA and NonCogEA are its cognitive and non-cognitive genetic components. HDL and LDSC estimates with nominal P values. Difference denotes sweetened minus unsweetened liking (positive values indicate a relative preference for added sugar).",
"b. The lines connect LDSC genetic correlations for sweetened and unsweetened ratings. For each beverage, the difference-in-differences is the NonCogEA minus CogEA genetic correlation for sweetened liking minus the corresponding contrast for unsweetened liking. Pointwise 95% CIs use the joint sampling covariance. Two-sided P values are shown with Holm-adjusted values for four post hoc tests (two within-beverage interactions and two between-beverage contrasts).",
"c. Each contrast is the LDSC genetic correlation with NonCogEA minus that with CogEA. Estimates are shown with pointwise 95% confidence intervals. Squares show estimates and horizontal lines show 95% confidence intervals. Diamond tips mark the 95% confidence limits for the contrast based on the combined relative preference phenotype. Holm adjustment follows the original ratings10 and direct24 families separately.",

"d. Exposure labels the beverage preference paired with educational attainment (EA). Genetic correlations are symmetric and do not imply a causal direction. The first row in each group shows the genetic correlation of EA with the beverage phenotype. The next two rows show partial genetic correlations after removing the genetic association of both traits with CogEA or NonCogEA, one component at a time. Intervals are pointwise 95% CIs. Two-sided nominal P values test each correlation against zero. Changes in partial correlations do not estimate mediation proportions.",
"e. Bidirectional univariable Mendelian randomization (MR) for unsweetened coffee and tea. Points show inverse-variance weighted (IVW) estimates with 95% confidence intervals. Bars extend from zero to each estimate. Blue denotes BH-adjusted P < 0.05 and grey denotes other estimates. Adjustment retains the 18 planned tests per direction. SNPs are instruments used after harmonisation. No eligible variants remained for unsweetened tea as exposure. Estimates use the original GWAS units of the outcome per exposure unit and the two directions have different axes. Direction labels describe the models and do not establish causality."),file.path(legends,"Fig2_legend.txt"))
})



