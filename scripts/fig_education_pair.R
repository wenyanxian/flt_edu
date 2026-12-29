# Source from RStudio or use Rscript scripts/fig_education_pair.R
# PI inputs: jielab/analysis 03dd2921, flt/nhb投稿/Source_Data.zip,
# input/behaviour.csv (rating_points, degree), input/rating_rg.csv (four items, edu).
local({
library(grid)
src <- unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
cli <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs <- c(dirname(c(src,cli,character())),getwd(),file.path(getwd(),"scripts"))
base <- file.path(dirname(normalizePath(dirs[file.exists(file.path(dirs,"fig_education_pair.R"))][1])),"analysis")
out <- file.path(base,"main_plot")
sd <- file.path(out,"source_data")
ids <- c("G740","G741","G857","G858")
drink <- rep(c("coffee","tea"),each=2)
sugar <- rep(c("sweet","unsweet"),2)
key <- paste(drink,sugar)
match4 <- function(x,k,expected){
 stopifnot(length(k)==4,setequal(k,expected))
 x[match(expected,k),]
}
b <- subset(read.delim(file.path(base,"13_individual/asymmetry/estimates.tsv")),
 exposure=="edu_degree" & sample_set==drink & unit=="points" & model=="marginal" & term %in% sugar)
b <- match4(b,paste(b$drink,b$term),key)
g <- subset(read.csv(file.path(base,"01_rg/global18.csv")),Y=="edu" & method=="ldsc" & id %in% ids)
g <- match4(g,g$id,ids)
z <- qnorm(.975)
local4 <- data.frame(ids,drink,sugar,N=b$n,beta=b$estimate,blo=b$lo,bhi=b$hi,rg=g$rg,rlo=g$rg-z*g$se,rhi=g$rg+z*g$se)
p <- read.csv(file.path(sd,"PI_degree4.csv"))
p <- match4(p,p$outcome,paste0(drink,c("_with","_without")))
r <- read.csv(file.path(sd,"PI_rg4.csv"))
r <- match4(r,r$trait1,ids)
pi4 <- data.frame(ids,drink,sugar,N=p$n,beta=p$beta,blo=p$lower,bhi=p$upper,rg=r$rg,rlo=r$lower,rhi=r$upper)
j <- read.csv(file.path(base,"02_joint/joint_contrasts.csv"))
delta <- j[match(paste0(rep(c("coffee","tea","common"),2),rep(c("_preference_minus_general_EA","_NonCog_minus_Cog"),each=3)),j$contrast),]
stopifnot(all(delta$family=="direct24"),all(delta$lo>0))
ink <- "#19334A"; muted <- "#495F70"; cols <- c("#BC4B2E","#007B76")
W <- 510
u <- function(x) unit(x/72,"in")
v <- function(y) unit(1,"npc")-u(y)
txt <- function(x,y,s,fs=8,bold=FALSE,just="centre",col=ink)
 grid.text(s,u(x),v(y),just=c(just,"centre"),gp=gpar(fontfamily="Arial",fontsize=fs,fontface=if(bold)2 else 1,col=col))
ln <- function(x,y,X,Y,c=ink,w=1)grid.segments(u(x),v(y),u(X),v(Y),gp=gpar(col=c,lwd=w,lineend="butt"))
mark <- function(x,y,i) grid.points(u(x),v(y),pch=c(15,16)[i],size=u(6),gp=gpar(col=cols[i]))
ci <- function(x,l,h,y,c){
 ln(x(l),y,x(h),y,c,1.5)
 for(i in c(l,h)) ln(x(i),y-3,x(i),y+3,c,1.15)
}
fmt <- identity
draw <- function(d,full){
 grid.newpage()
 for(i in 1:2){
  a <- c(163,258)[i];mark(a,10,i);txt(a+7,10,c("With sugar","Without sugar")[i],8.5,FALSE,"left")
 }
 txt(495,10,"Bars show 95% CIs",7.5,FALSE,"right",muted)
 for(k in 1:2){
  mid <- c(155,397)[k]
  if(full || k==1)txt(c(5,267)[k],33,letters[k],12,TRUE,"left")
  txt(mid,33,c("Liking by degree status","Genetic correlation with education")[k],9.5,TRUE)
  lim <- c(.8,.5)[k]
  x <- function(t)mid+98*t/lim
  ticks <- if(k==1)seq(-.8,.8,.4) else seq(-.4,.4,.2)
  for(t in ticks){
   ln(x(t),48,x(t),121,if(abs(t)<1e-6)"#78909C" else "#E2E9EC",if(abs(t)<1e-6)1.15 else .7)
   txt(x(t),131,if(abs(t)<1e-6)"0" else fmt(sprintf("%.1f",t)),7.5,FALSE,"centre",muted)
  }
  for(i in 1:2){
   y <- c(69,106)[i]; ix <- 2*i+c(-1,0)
   if(k==1)txt(5,y,c("Coffee","Tea")[i],8.5,TRUE,"left")
   est <- if(k==1)d$beta else d$rg
   ln(x(est[ix[1]]),y,x(est[ix[2]]),y,"#AEBFC7",1.25)
   for(m in 1:2){
    h <- ix[m]
    ci(x,if(k==1)d$blo[h] else d$rlo[h],if(k==1)d$bhi[h] else d$rhi[h],y,cols[m])
    mark(x(est[h]),y,m)
    txt(x(est[h]),y-10,fmt(sprintf("%+.3f",est[h])),8,TRUE,"centre",cols[m])
   }
  }
  ln(x(-lim),121,x(lim),121,"#AABBC3")
  txt(mid,146,if(k==1) expression("Degree minus no degree, "*beta*" (rating points)") else expression("LDSC genetic correlation, "*italic(r)[g]),8)
 }
 if(!full)return(invisible())
 ln(5,162,505,162,"#CBD7DD")
 for(k in 1:2){
  a <- (k-1)*255
  txt(a+5,181,letters[2+k],12,TRUE,"left")
  txt(a+22,181,c("Relative preference vs overall liking","NonCog vs Cog for relative preference")[k],9.1,TRUE,"left")
  txt(a+22,196,c("Difference in correlations with education","Difference in correlations with preference")[k],7.6,FALSE,"left",muted)
  x <- function(t)a+56+t*300
  for(t in 0:3/10){
   ln(x(t),213,x(t),278,if(t==0)"#78909C" else "#E2E9EC")
   txt(x(t),287,as.character(t),7.5)
  }
  txt(a+183,210,"Difference",7.2,TRUE);txt(a+229,210,"Holm P",7.2,TRUE)
  for(i in 1:3){
   y <- 205+20*i; f <- delta[(k-1)*3+i,];color <- if(i==3)"#634589" else ink
   txt(a+5,y,c("Coffee","Tea","Combined")[i],8,i==3,"left",color)
   ci(x,f$lo,f$hi,y,color)
   grid.points(u(x(f$estimate)),v(y),pch=if(i==3)18 else 16,size=u(6),gp=gpar(col=color))
   txt(a+183,y,sprintf("%.3f",f$estimate),8,i==3,"centre",color)
   txt(a+229,y,if(f$Holm<.001)"<0.001" else sprintf("%.3f",f$Holm),8,i==3,"centre",color)
  }
  ln(x(0),278,x(.35),278,"#AABBC3")
 }
}
render <- function(d,name,full=FALSE){
 stopifnot(all(d$blo<d$beta & d$beta<d$bhi & d$rlo<d$rg & d$rg<d$rhi))
 write.csv(d,file.path(sd,paste0(name,".csv")),row.names=FALSE)
 H <- if(full)299 else 157
 for(ext in c("pdf","png","preview.png")){
  dest <- file.path(out,if(ext=="preview.png")"cache" else "",paste0(name,".",ext))
  if(ext=="pdf")cairo_pdf(dest,width=W/72,height=H/72,bg="white") else
   png(dest,width=W/72,height=H/72,units="in",res=if(ext=="png")600 else 160,type="cairo",bg="white")
  tryCatch(draw(d,full),finally=dev.off())
 }
}
write.csv(delta,file.path(sd,"Fig1_education_contrasts.csv"),row.names=FALSE)
render(local4,"Fig1_education",TRUE)
render(local4,"Fig1a_education")
render(pi4,"Fig1a_PI")
})


