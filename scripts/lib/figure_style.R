# Shared publication style. All coordinates in points, from the upper left.
library(grid)
blue <- "#39699E"; green <- "#328450"; orange <- "#B96B35"; red <- "#C83E35"
bar <- "#E3EAF0"; ink <- "#192329"
pal <- colorRampPalette(c("#29365F","#80ACD3","#FFFFFF","#EA8582","#852121"))(201)
px <- function(x) unit(x,"bigpts")
py <- function(y) unit(1,"npc")-px(y)
style_family <- "sans"
style_size <- identity
txt <- function(x,y,s,size=9,align="centre",bold=FALSE,color=ink,rot=0)
 grid.text(s,px(x),py(y),just=c(align,"centre"),rot=rot,gp=gpar(fontfamily=style_family,fontsize=style_size(size),fontface=if(bold)2 else 1,col=color,lineheight=.98))
boxx <- function(x,y,w,h,fill=NA,border=NA,lw=.55)
 grid.rect(px(x),py(y),px(w),px(h),just=c("left","top"),gp=gpar(fill=fill,col=border,lwd=lw))
ln <- function(x,y,u,v,col=ink,lw=.7,lty=1)
 grid.segments(px(x),py(y),px(u),py(v),gp=gpar(col=col,lwd=lw,lty=lty))
dot <- function(x,y,col,r=2)grid.circle(px(x),py(y),px(r),gp=gpar(fill=col,col=NA))
headrow <- function(letter,title){txt(6,12,letter,12,"left",TRUE);boxx(26,3,686,18,bar);txt(369,12,title,10,bold=TRUE)}
key <- function(x,y,L,lab){
 txt(x-63,y+3,lab,8.4,"right")
 grid.raster(as.raster(matrix(pal,nrow=1)),x=px(x),y=py(y+3),width=px(104),height=px(6))
 txt(x+c(-52,0,52),y+14,sprintf("%.2f",c(-L,0,L)),7.6)
}
glyph <- function(x,y,r,q,L,w=22,h=w){
 boxx(x-w/2,y-h/2,w,h,NA,"#B3BBC1",.45)
 z <- pmin(1,pmax(-1,r/L));sz <- .92*min(w,h)*sqrt(abs(z))
 ok <- is.finite(z)
 boxx(x[ok]-sz[ok]/2,y[ok]-sz[ok]/2,sz[ok],sz[ok],pal[101+round(z[ok]*100)])
 no <- ok & !is.na(q) & q>=.05
 if(any(no)){
   ln(x[no]-2,y[no]-2,x[no]+2,y[no]+2,"#43484D",.65)
   ln(x[no]-2,y[no]+2,x[no]+2,y[no]-2,"#43484D",.65)
 }
 if(any(!ok))txt(x[!ok],y[!ok],"NA",7)
}
fig <- function(name,h,fun){
 for(ext in c("pdf","png")){
  file <- file.path(dest,paste0(name,".",ext))
  if(ext=="pdf")pdf(file,10,h/72,useDingbats=FALSE) else png(file,width=10,height=h/72,units="in",res=300)
  tryCatch({grid.newpage();fun()},finally=dev.off())
 }
}
block <- function(fun,top,h){
 pushViewport(viewport(x=px(0),y=py(top),width=px(720),height=px(h),just=c("left","top")))
 fun();popViewport()
}
pref <- c("Unsweetened coffee","Sweetened coffee","Unsweetened tea","Sweetened tea","Coffee difference","Tea difference")
pcols <- c(blue,green,blue,green,orange,orange)
