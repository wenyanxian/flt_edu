# Optional local genetic correlations. Run separately after 03_lava.
local({
suppressPackageStartupMessages({library(data.table);library(grid)})
setDTthreads(4)
paths=unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
args=sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs=c(dirname(c(paths,args,character())),getwd(),file.path(getwd(),"scripts"))
home=dirname(normalizePath(dirs[file.exists(file.path(dirs,"fig_lava.R"))][1],winslash="/",mustWork=TRUE))
source(file.path(home,"scripts/lib/figure_type.R"),local=TRUE,encoding="UTF-8")
base=file.path(home,"analysis")
out=file.path(base,"03_lava","plots")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
ink="#19334A";line="#D7E2E8";sea="#167F84"
ux=function(x)fig_unit(x)
uy=function(y)unit(1,"npc")-ux(y)
txt=function(x,y,t,size=10,col=ink,b=FALSE,just="left",face=if(b)2 else 1)
 grid.text(t,ux(x),uy(y),just=c(just,"centre"),gp=fig_gp(fontsize=size,fontface=face,col=col,lineheight=1))
ln=function(x,y,X,Y,c=line,l=1)grid.segments(ux(x),uy(y),ux(X),uy(Y),gp=fig_gp(col=c,lwd=l))
dot=function(x,y,r,c,edge=NA,l=1)grid.circle(ux(x),uy(y),ux(r),gp=fig_gp(fill=c,col=edge,lwd=l))
titles=paste0(rep(c("EA","CogEA","NonCogEA"),each=2),"\u2013Unsweetened ",c("coffee","tea"))
# Supplement: LAVA, six pairs on identical axes.
lava=fread(file.path(base,"03_lava/lava_six.csv"))
stopifnot(all(abs(lava$bonf_six-p.adjust(lava$p,"bonferroni"))<1e-7),
 all(abs(lava$BH_six-p.adjust(lava$p,"BH"))<1e-7),all(abs(lava$rho)<=1))
lavaRow=function(index,letter,offset){
 pushViewport(viewport(y=uy(offset),height=ux(310),just=c("centre","top")))
 on.exit(popViewport())
 txt(12,29,letter,0,"black",T)
 for(j in seq_along(index)){
   i=index[j];x=188+(j-1)*304
   z=lava[X==rep(c("G741","G858"),3)[i] & Y==rep(c("edu","cog","noncog"),each=2)[i]][order(-p)]
   stopifnot(nrow(z)>0)
   txt(x,30,titles[i],15,"black",T,"centre")
   Y=function(t)276-26*t
   for(t in seq(0,6,2)){
     ln(x-126,Y(t),x-120,Y(t),"black")
     txt(x-132,Y(t),t,13,"black",F,"right")
   }
   ln(x-120,76,x-120,276,"black");ln(x-120,276,x+120,276,"black")
   ticks=seq(-1,1,.5)
   ln(x+120*ticks,276,x+120*ticks,282,"black")
   txt(x+120*ticks,295,ticks,13,"black",F,"centre")
   grid.segments(ux(x),uy(276),ux(x),uy(76),gp=fig_gp(lty=3,col="grey60"))
   cut=Y(-log10(.05/nrow(lava)))
   grid.segments(ux(x-120),uy(cut),ux(x+120),uy(cut),gp=fig_gp(col="#BB4954",lty=2))
   dot(x+120*z$rho,Y(-log10(z$p)),3.9,ifelse(z$bonf_six<.05,"#BB4954",ifelse(z$BH_six<.05,sea,"#93ABBFAD")))
 }
 grid.text(expression(-log[10](italic(P))),ux(19),uy(180),rot=90,gp=fig_gp(col="black",fontsize=16))
 }
drawLava=function(){
 lavaRow(c(1,5,3),"a",0)
 lavaRow(c(2,6,4),"b",310)
 txt(492,639,expression("Local genetic correlation"~(rho)),16,"black",F,"centre")
 x=968
 for(i in 1:3){
   h=279+36*(i-1)
   dot(x,h,5,c("#BB4954",sea,"#93ABBF")[i])
   txt(x+14,h,c("Bonferroni","FDR only","Other tested regions")[i],15,"black")
 }

}

render=function(name,w,h,draw){
 for(ext in c("pdf","png")){
   target=file.path(out,paste0(name,if(ext=="pdf")".pdf" else ".png"))
   fig_device(target,ext,w,h)
  tryCatch({grid.newpage();draw()},finally=dev.off())
 }
}

render("Fig_LAVA",1150,663,drawLava)
writeLines(c("Optional figure. Local genetic correlations estimated with LAVA.",
"a. Unsweetened coffee. b. Unsweetened tea. Columns show EA, NonCogEA and CogEA. Each point represents a tested region.",
sprintf("Bonferroni and BH corrections span all %d tests across six pairs. Dashed lines show the Bonferroni threshold. Red indicates Bonferroni significance, green indicates additional BH FDR discoveries and grey denotes other tested regions.",nrow(lava))),file.path(out,"Fig_LAVA_legend.txt"))
})
