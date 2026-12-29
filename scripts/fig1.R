# Figure 1 | Source this file in RStudio or run Rscript scripts/fig1.R
# 先运行 13_individual.R。仅重画时可将 refresh_e 设为 FALSE，复用 E 的汇总表。
local({
library(data.table)
library(grid)
refresh_e <- TRUE
src <- unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
cli <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs <- c(dirname(c(src,cli,character())),getwd(),file.path(getwd(),"scripts"))
here <- dirs[file.exists(file.path(dirs,"fig1.R"))][1]
project <- dirname(normalizePath(here,winslash="/",mustWork=TRUE))
dir0 <- dirname(dirname(project))
input <- file.path(project,"analysis/13_individual")
out <- file.path(project,"analysis",Sys.getenv("FLT_PLOT_DIR","main_plot"))
dest <- file.path(out,"source_data")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
csv <- function(k) file.path(dest,paste0("Fig1_",k,".csv"))
ids <- c("p20644","p20643","p20735","p20734")
drinks <- c("Coffee","Tea")
A <- fread(file.path(input,"asymmetry/estimates.tsv"))[
  sample_set==drink & unit=="points" & model=="marginal" & term %in% c("unsweet","sweet")]
A[, score:=ids[match(paste(drink,term),c("coffee unsweet","coffee sweet","tea unsweet","tea sweet"))]]
# 双侧 Wald P，使用对数概率避免极小的 P 值下溢成 0。
A[,log10_p:=(log(2)+pnorm(-abs(estimate/se),log.p=TRUE))/log(10)]
A[,exponent:=floor(log10_p)]
A[,mantissa:=round(10^(log10_p-exponent),2)]
A[mantissa>=10,c("mantissa","exponent"):=list(1,exponent+1)]
A[,p_display:=sprintf("%.2fe%d",mantissa,as.integer(exponent))]
A[p==0,p:=NA_real_]
profile <- function(n) fread(file.path(input,"profiles",paste0(n,".csv")))[score %in% ids]
B <- profile("intake")
C <- profile("radar")
D <- profile("behavior")
stopifnot(nrow(A)==8,!anyNA(A$score),nrow(B)==80,nrow(C)==64,nrow(D)==72,
          all(c("Task completion","Sustained mental effort") %in% D$trait))
# WebQ: 每人每种饮品最多计一次。无加糖记录并不等于明确回答从不加糖。
sugar_data <- function(){
  data <- as.data.table(readRDS(file.path(input,"data/dat.base.rds")))[,c("eid","edu_degree",ids),with=FALSE]
  fields <- function(x) paste0("p",x,"_i",0:4)
  w <- fread(file.path(dir0,"data/phe/ukb/phe/rap/diet.tab.gz"),nThread=4,
             select=c("eid",unlist(lapply(c(100240,100370,100390,100490),fields))))
  stopifnot(!anyDuplicated(w$eid),!anyDuplicated(data$eid),!anyNA(w$eid),!anyNA(data$eid))
  index <- match(as.character(data$eid),as.character(w$eid))
  mat <- function(x) as.matrix(w[,fields(x),with=FALSE])[index,,drop=FALSE]
  tabs <- lapply(1:2,function(i){
    drink <- mat(c(100240,100390)[i])
    sugar <- mat(c(100370,100490)[i])
    stopifnot(all(na.omit(c(drink)) %in% 0:1),all(na.omit(c(sugar)) %in% c(1,2,111,300,555)))
    # 111 = variable amount, 300 = 3+ tsp, 555 = half tsp
    use <- rowSums(drink==1,na.rm=TRUE)>0
    added <- rowSums(drink==1 & !is.na(sugar),na.rm=TRUE)>0
    diff <- data[[ids[2*i-1]]]-data[[ids[2*i]]]
    g <- data.table(drink=drinks[i],preference=c("Sweetened","Equal","Unsweetened")[sign(diff)+2],
                    degree=data$edu_degree,added=added)
    g <- g[use & !is.na(preference) & degree %in% 0:1]
    rbind(g[,.(n=.N,events=sum(added)),by=.(drink,preference,degree)],
          g[,.(n=.N,events=sum(added),degree=2),by=.(drink,preference)],use.names=TRUE)
  })
  t <- rbindlist(tabs)
  t[,group:=c("No degree","Degree","Overall")[degree+1]]
  z <- qnorm(.975)
  t[,prop:=events/n]
  t[,mid:=(prop+z^2/(2*n))/(1+z^2/n)]
  t[,margin:=z*sqrt(prop*(1-prop)/n+z^2/(4*n^2))/(1+z^2/n)]
  t[,c("lo","hi"):=list(mid-margin,mid+margin)]
  t[,c("mid","margin"):=NULL]
  t
}
E <- if(refresh_e || !file.exists(csv("B_sugar"))) sugar_data() else fread(csv("B_sugar"))
stopifnot(nrow(E)==18,all(E$n>0),all(E$lo<=E$prop & E$prop<=E$hi))
print(E[degree==2,.(drink,preference,n,events,percent=round(100*prop,2))])
# 风格参考 FLT-MDD 的 s9_fig2.R 和 s9_fig3.R。保留本研究 BH 校正与雷达图的 SD 单位。
source(file.path(project,"scripts/lib/figure_style.R"),local=TRUE,encoding="UTF-8")
ink <- "#222222"
rule <- "#CCD2D7"
pos <- "#B64332"; neg <- "#176E9B"
series <- c("#3366A5","#C66A27","#16854B","#835FA5")
degree_col <- c(neg,pos)  # 无大学学历、大学学历
tag <- function(x,y,s)txt(x,y,s,13,"left",TRUE,"black")
# 竖向色标：上端正相关，下端负相关；两个面板各自按实际范围标定。
scale_bar <- function(x,y,L,title,h){
  txt(x-11,y,title,8.4,rot=90)
  grid.raster(as.raster(matrix(rev(pal),ncol=1)),x=px(x),y=py(y),
              width=px(7),height=px(h),interpolate=TRUE)
  ticks <- c(1,.5,0,-.5,-1)
  yy <- y-h*ticks/2
  ln(x+3.5,yy,x+6,yy,ink,.55)
  txt(x+8,yy,sprintf("%.2f",ticks*L),7.8,"left")
}
# 每个色块的面积与 |r| 成正比。与原文一致，非显著格叠加叉号。
squares <- function(a,x,y,L,size){
  stopifnot(!anyNA(c(x,y,a$r,a$q)),max(abs(a$r))<=L,all(table(a$trait,a$score)==1))
  boxx(x-size/2,y-size/2,size,size,NA,"grey75",.45)
  edge <- .92*size*sqrt(abs(a$r)/L)
  boxx(x-edge/2,y-edge/2,edge,edge,pal[101+round(100*a$r/L)])
  ns <- a$q>=.05
  if(any(ns)){
    dx <- min(2.6,size*.17)
    for(sign in c(-1,1))ln(x[ns]-dx,y[ns]-sign*dx,x[ns]+dx,y[ns]+sign*dx,"black",.85)
  }
}
degree_forest <- function(){
  tag(6,12,"A")
  t <- A[exposure=="edu_degree"][match(ids,score)]
  yy <- c(74,98,143,167)
  at <- function(z)135+71*z
  txt(25,13,"University degree and beverage liking",10,"left",TRUE)
  txt(17,36,"Preference",9,"left",TRUE)
  txt(135,36,"Difference",9,bold=TRUE)
  txt(245,36,"Beta (95% CI)",9,bold=TRUE)
  txt(331,36,"P value",9,bold=TRUE)
  ln(13,45,355,45,"#333333",.8)
  for(i in 1:2){
    y <- c(54,123)[i]
    boxx(13,y-8,342,16,"#EDF2F5")
    txt(18,y,drinks[i],9.6,"left",TRUE)
    ln(at(0),y+9,at(0),y+54,"#708898",.8,2)
  }
  boxx(17,yy-6,3,12,series)
  txt(25,yy,rep(c("Unsweetened","Sweetened"),2),9,"left")
  co <- ifelse(t$estimate>0,pos,neg)
  ln(at(t$lo),yy,at(t$hi),yy,co,1.8)
  for(ext in list(t$lo,t$hi))ln(at(ext),yy-3,at(ext),yy+3,co,1)
  dot(at(t$estimate),yy,co,2.15)
  txt(245,yy,sprintf("%.3f (%.3f, %.3f)",t$estimate,t$lo,t$hi),8.5)
  for(j in 1:4){
    m <- sprintf("%.2f",t$mantissa[j]); e <- t$exponent[j]
    grid.text(bquote(.(m) %*% 10^.(e)),px(331),py(yy[j]),gp=gpar(fontsize=8.25,col=ink))
  }
  ticks <- c(-.6,-.3,0,.3,.6)
  ln(82,181,188,181,ink,.65);ln(at(ticks),181,at(ticks),184,ink,.65)
  txt(at(ticks),192,as.character(ticks),8)
  txt(181,211,"Adjusted difference in liking points (degree minus no degree)",8.5)
}
sugar_side <- function(){
  tag(367,12,"B")
  txt(386,13,"Sugar addition by preference and education",10,"left",TRUE)
  for(j in 1:2){
    x <- 422+136*(j-1)
    boxx(x,30,10,9,degree_col[j])
    txt(x+15,35,c("No university degree","University degree")[j],8.8,"left")
  }
  groups <- c("Sweetened","Equal","Unsweetened")
  at <- function(p)181-135*p
  ticks <- seq(0,.8,.2)
  txt(392,at(ticks),paste0(ticks*100,"%"),8.3,"right")
  for(k in 1:2){
    left <- 397+162*(k-1)
    mid <- left+c(23,72,124)
    boxx(left,46,153,16,"#E3EAF0")
    txt(left+76.5,54,drinks[k],9.6,bold=TRUE)
    ln(left,at(ticks),left+153,at(ticks),rule,.55)
    for(j in 1:2){
      a <- E[drink==drinks[k] & degree==j-1][match(groups,preference)]
      x <- mid+(j-1.5)*21
      boxx(x-9,at(a$prop),18,135*a$prop,degree_col[j])
      ln(x,at(a$lo),x,at(a$hi),ink,.8)
      for(bound in list(a$lo,a$hi))ln(x-2,at(bound),x+2,at(bound),ink,.8)
      txt(x,at(a$hi)-7,sprintf("%.1f",100*a$prop),8)
    }
    txt(mid,193,groups,7.8)
  }
  txt(541,211,"At least one WebQ record of added sugar among drinkers (95% CI)",8.3)
}
foods <- c("Coffee intake","Tea intake","Sugar per cup of coffee","Sugar per cup of tea","Alcoholic beverages","Non-alcoholic beverages","Dairy","Eggs","Fats and oils","Fruits","Vegetables","Soybean products","Nuts and seeds","Grains","Red and processed meat","Poultry","Seafood and fish","Meat substitutes","Sweets and desserts","Savoury foods and condiments")
intake <- function(){
  tag(6,236,"C")
  txt(25,236,"Dietary intake and added sugar",10,"left",TRUE)
  labs <- unique(B$trait)
  L <- max(abs(B$r))
  # C：饮食指标逐行排布，咖啡和茶各占两列。色块保持正方形。
  cell <- 16
  xx <- c(185,217,249,281)
  yy <- 317+cell*(0:19)+6*rep(0:2,c(2,2,16))
  scale_bar(325,mean(range(yy)),L,"Spearman coefficient",146)
  txt(161,273,"Dietary measure",9,"right",TRUE)
  for(j in 1:2){
    center <- mean(xx[(2*j-1):(2*j)])
    boxx(center-30,265,60,16,"#EDF2F5")
    txt(center,273,drinks[j],9,bold=TRUE)
    txt(center+c(-16,16),295,c("No sugar","Sugar"),8.1)
  }
  ln(24,283,163,283,rule,.65)
  for(i in c(2,4))ln(24,yy[i]+11,298,yy[i]+11,rule,.65)
  txt(161,yy,foods,9.1,"right")
  squares(B,xx[match(B$score,ids)],yy[match(B$trait,labs)],L,cell)
}
radar <- function(){
  tag(367,236,"D")
  txt(386,236,"Diet of participants giving a 9/9 liking score",10,"left",TRUE)
  angle <- 2*pi*(0:15)/16
  u <- sin(angle); v <- -cos(angle)
  cx <- 542;cy <- 425
  radius <- function(z) 116*(z+.4)/.9
  stopifnot(all(C$z>=-.4 & C$z<=.5))
  for(j in c(-.2,0,.2,.4,.5))
    grid.circle(px(cx),py(cy),px(radius(j)),gp=gpar(fill=NA,col=if(j==0)"grey40" else "grey70",lty=2,lwd=if(j==0)1.15 else .55))
  ln(cx,cy,cx+116*u,cy+116*v,"grey70",.55)
  labels <- vapply(foods[5:20],function(z)paste(strwrap(z,width=15),collapse="\n"),"")
  for(j in 1:16)txt(cx+121*u[j],cy+126*v[j],labels[j],8.5,if(abs(u[j])<.01)"centre" else if(u[j]>0)"left" else "right")
  for(k in 1:4){
    a <- C[score==ids[k]][match(unique(B$trait)[5:20],trait)]
    stopifnot(!anyNA(a$z),uniqueN(a$n)==1)
    x <- cx+u*radius(a$z);y <- cy+v*radius(a$z)
    grid.lines(px(c(x,x[1])),py(c(y,y[1])),gp=gpar(col=series[k],lwd=1.25,linejoin="round"))
    dot(x,y,series[k],1.55)
    x <- if(k%%2==1)380 else 550
    y <- if(k<=2)598 else 619
    ln(x,y,x+16,y,series[k],1.4);dot(x+8,y,series[k],1.65)
    txt(x+20,y,paste0(pref[k]," (n = ",format(a$n[1],big.mark=","),")"),8.25,"left")
  }
}
behaviour <- function(){
  tag(6,542,"E")
  txt(25,542,"Lifestyle, cognition, non-cognitive traits and mental health",10,"left",TRUE)
  L <- max(abs(D$r))

  labs <- unique(D$trait)
  sets <- rep(1:4,c(9,3,2,4))
  titles <- c("Lifestyle","Cognition","Non-cognitive","Mental health")
  cell <- 20
  xx <- 173+cell*(0:17)+35*(sets-1)
  yy <- 605+cell*(0:3)
  scale_bar(664,mean(range(yy)),L,"Partial rank correlation",4*cell)
  for(j in 1:4){
    pos <- range(xx[sets==j])
    span <- max(68,diff(pos)+cell)
    boxx(mean(pos)-span/2,570,span,16,"#E3EAF0")
    txt(mean(pos),578,titles[j],8.7)
  }
  txt(154,yy,pref[1:4],9.2,"right")
  squares(D,xx[match(D$trait,labs)],yy[match(D$score,ids)],L,cell)
  txt(xx,681,sub("Moderate / vigorous activity","Moderate / vigorous PA",labs),8.9,"right",rot=65)
}
draw <- function(){
  grid.newpage()
  degree_forest();sugar_side();intake();radar()
  ln(10,c(221,650),710,c(221,650),rule,.65)
  pushViewport(viewport(y=py(H/2+127)))
  behaviour()
  popViewport()
  ln(15,910,706,910,rule,.6)
  txt(360,923,"C and E    Square area represents the absolute correlation. Crosses indicate BH-adjusted P >= 0.05.",8.5)

}
H <- 936
stem <- "Fig1"
render <- function(ext){
  path <- file.path(out,paste0(stem,".",ext))
  if(ext=="pdf")pdf(path,10,H/72,useDingbats=FALSE) else
    png(path,width=10,height=H/72,units="in",res=600,bg="white")
  on.exit(dev.off())
  draw()
}
render("pdf");render("png")
tables <- list(A_degree=A[exposure=="edu_degree"],B_sugar=E,C_intake=B,D_radar=C,E_behavior=D)
for(n in names(tables))fwrite(tables[[n]],csv(n))
writeLines(c(
"Figure 1. Educational attainment, beverage liking and reported behaviour in UK Biobank.",
"A, Adjusted differences in liking (1-9) between participants with and without a university degree. Models include age, sex, ethnicity and region and require both ratings for the drink. The contrast is degree minus no degree. Bars show robust 95% confidence intervals. P values are from two-sided, unadjusted Wald tests computed on the log scale.",
"B, Percentage with at least one recorded sugar addition across up to five Oxford WebQ recalls (UKB 100370 and 100490, including variable amounts). Denominators require reported consumption of that beverage (100240 or 100390), both liking ratings and known degree status. Groups compare the two ratings within each person. Equal indicates tied ratings. No record does not establish habitual non-use. Error bars show Wilson 95% confidence intervals.",
"C, Spearman correlations with intake. Sugar dose includes quantified reports only. Missing values were not assigned a zero dose.",
"D, Mean intake in groups giving a score of 9, relative to all participants with data for the corresponding rating and intake, in reference SD units. Groups can overlap. The centre represents -0.4 SD. Rings represent -0.2, 0, 0.2, 0.4 and 0.5 SD. The darker dashed ring indicates the reference mean.",
"E, Partial rank correlations adjusted for age, sex, ethnicity, region and degree. Task completion and sustained mental effort are self-ratings (UKB 32229 and 32231). In C and E, colour indicates the correlation, square area scales with its absolute value within each panel and crosses indicate BH-adjusted P >= 0.05. Adjustment includes all six preference measures within each panel, including the two contrasts omitted here."
),file.path(out,"Fig1_legend.txt"))
})


