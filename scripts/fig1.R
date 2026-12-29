# Figure 1 | Source this file in RStudio or run Rscript scripts/fig1.R
# 只读取 13_individual.R 的 profiles 汇总结果。更新分析时先运行 run_step("13_profiles")。
local({
library(data.table)
library(grid)
src <- unlist(lapply(rev(sys.frames()),function(e)e[["ofile"]]),use.names=FALSE)
cli <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE))
dirs <- c(dirname(c(src,cli,character())),getwd(),file.path(getwd(),"scripts"))
here <- dirs[file.exists(file.path(dirs,"fig1.R"))][1]
project <- dirname(normalizePath(here,winslash="/",mustWork=TRUE))
source(file.path(project,"scripts/lib/figure_type.R"),local=TRUE,encoding="UTF-8")
input <- file.path(project,"analysis/13_individual")
out <- file.path(project,"analysis",Sys.getenv("FLT_PLOT_DIR","main_plot"))
legends=file.path(out,"legends")
dir.create(legends,recursive=TRUE,showWarnings=FALSE)
ids <- c("p20644","p20643","p20735","p20734")
drinks <- c("Coffee","Tea")
order_a <- c(ids[1:2],"coffee_diff",ids[3:4],"tea_diff")
A <- fread(file.path(input,"profiles/degree.csv"),colClasses=list(character=c("p","p_fdr","p_display")))
stopifnot(nrow(A)==6,setequal(A$exposure,order_a),all(A$outcome=="edu_degree"),
          all(A$model=="base" & A$family=="logistic" & A$status=="ok"),
          all(A$effect_type=="OR / SD FLT"),all(A$lower>0 & A$lower<A$effect & A$effect<A$upper))
A <- A[match(order_a,exposure)]
profile <- function(n) fread(file.path(input,"profiles",paste0(n,".csv")))[score %in% ids]
B <- profile("intake")
C <- profile("radar")
D <- profile("behavior")
stopifnot(nrow(B)==80,nrow(C)==64,nrow(D)==92,
          all(c("Task completion","Sustained mental effort") %in% D$trait))
E <- fread(file.path(input,"profiles/sugar.csv"))
stopifnot(nrow(E)==18,all(E$n>0),all(E$lo<=E$prop & E$prop<=E$hi))
print(E[degree==2,.(drink,preference,n,events,percent=round(100*prop,2))])
# 风格参考 FLT-MDD 的 s9_fig2.R 和 s9_fig3.R。保留本研究 BH 校正与雷达图的 SD 单位。
source(file.path(project,"scripts/lib/figure_style.R"),local=TRUE,encoding="UTF-8")
style_family <- fig_font
style_size <- fig_size
ink <- "#222222"
rule <- "#CCD2D7"
pos <- "#B64332"; neg <- "#176E9B"
series <- c("#3366A5","#C66A27","#16854B","#835FA5")
degree_col <- c(neg,pos)  # 无大学学历、大学学历
tag <- function(x,y,s)txt(x,y,s,0,"left",TRUE,"black")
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
  tag(6,12,"a")
  yy <- c(71,89,107,128,146,164)
  at <- function(z)153+178*log(z)
  stopifnot(all(A$lower>.74 & A$upper<1.35))
  txt(12,34,"Exposure",8.5,"left",TRUE)
  txt(153,34,"OR",8.5,bold=TRUE)
  txt(255,34,"OR (95% CI)",8.5,bold=TRUE)
  txt(333,34,"P value",8.5,bold=TRUE)
  ln(9,45,356,45,ink,.8)
  boxx(9,45,347,16,"#E3EAF0")
  txt(12,53,"EA (University degree)",8.6,"left",TRUE)
  ln(9,117.5,356,117.5,rule,.6)
  ln(at(1),62,at(1),179,"#708898",.8,2)
  txt(12,yy,pref[match(A$exposure,c(ids,"coffee_diff","tea_diff"))],8.1,"left")
  co <- ifelse(A$effect>1,pos,neg)
  ln(at(A$lower),yy,at(A$upper),yy,co,1.7)
  for(ext in list(A$lower,A$upper))ln(at(ext),yy-2.7,at(ext),yy+2.7,co,1)
  dot(at(A$effect),yy,co,1.7)
  txt(255,yy,sprintf("%.3f (%.3f, %.3f)",A$effect,A$lower,A$upper),8.1)
  for(j in seq_len(nrow(A))){
    m <- sprintf("%.2f",A$mantissa[j]); e <- A$exponent[j]
    grid.text(bquote(.(m) %*% 10^.(e)),px(333),py(yy[j]),gp=fig_gp(fontsize=8.1,col=ink))
  }
  ticks <- c(.8,1,1.2)
  ln(at(.74),179,at(1.35),179,ink,.65)
  ln(at(ticks),179,at(ticks),182,ink,.65)
  txt(at(ticks),191,as.character(ticks),8)
  txt(181,211,"Odds ratio for a university degree per 1 SD higher preference score",8.5)
}
sugar_side <- function(){
  tag(367,12,"b")

  for(j in 1:2){
    x <- 422+136*(j-1)
    boxx(x,30,10,9,degree_col[j])
    txt(x+15,35,c("No university degree","University degree")[j],8.8,"left")
  }
  groups <- c("Sweetened","Equal","Unsweetened")
  at <- function(p)181-135*p
  ticks <- seq(0,.8,.2)
  txt(392,at(ticks),paste0(ticks*100,"%"),8.3,"right")
  txt(366,127,"Added sugar (%)",8.6,rot=90)
  for(k in 1:2){
    left <- 397+162*(k-1)
    mid <- left+c(23,72,124)
    boxx(left,46,153,16,"#E3EAF0")
    txt(left+76.5,54,drinks[k],9.6,bold=TRUE)
    ln(left,at(ticks),left+153,at(ticks),rule,.55) 
    ln(left,at(.8),left,181); ln(left,181,left+153,181)
    ln(left-2,at(ticks),left,at(ticks));ln(mid,181,mid,184)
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
  txt(550,211,"Beverage preference",8.8)
}
foods <- c("Coffee intake","Tea intake","Sugar per cup of coffee","Sugar per cup of tea","Alcoholic beverages","Non-alcoholic beverages","Dairy","Eggs","Fats and oils","Fruits","Vegetables","Soybean products","Nuts and seeds","Grains","Red and processed meat","Poultry","Seafood and fish","Meat substitutes","Sweets and desserts","Savoury foods and condiments")
intake <- function(){
  tag(6,236,"c")

  labs <- unique(B$trait)
  L <- max(abs(B$r))
  # C：饮食指标逐行排布，咖啡和茶各占两列。色块保持正方形。
  cell <- 16
  xx <- 199+cell*(0:3)
  yy <- 317+cell*(0:19)+6*rep(0:2,c(2,2,16))
  scale_bar(291,mean(range(yy)),L,"Spearman coefficient",146)
  txt(161,273,"Dietary measure",9,"right",TRUE)
  for(j in 1:2){
    center <- mean(xx[(2*j-1):(2*j)])
    boxx(center-16,236,32,16,"#EDF2F5")
    txt(center,244,drinks[j],9,bold=TRUE)
    txt(center+c(-8,8),305,c("Unsweetened","Sweetened"),7.6,"left",rot=73)
  }
  ln(24,283,163,283,rule,.65)
  for(i in c(2,4))ln(24,yy[i]+11,298,yy[i]+11,rule,.65)
  txt(161,yy,foods,9.1,"right")
  squares(B,xx[match(B$score,ids)],yy[match(B$trait,labs)],L,cell)
}
radar <- function(){
  tag(367,236,"d")

  angle <- 2*pi*(0:15)/16
  u <- sin(angle); v <- -cos(angle)
  cx <- 542;cy <- 425
  radius <- function(z) 116*(z+.4)/.9
  stopifnot(all(C$z>=-.4 & C$z<=.5))
  for(j in c(-.2,0,.2,.4,.5))
    grid.circle(px(cx),py(cy),px(radius(j)),gp=fig_gp(fill=NA,col=if(j==0)"grey40" else "grey70",lty=2,lwd=if(j==0)1.15 else .55))
  ln(cx,cy,cx+116*u,cy+116*v,"grey70",.55)
  labels <- vapply(foods[5:20],function(z)paste(strwrap(z,width=15),collapse="\n"),"")
  for(j in 1:16)txt(cx+121*u[j],cy+126*v[j],labels[j],8.5,if(abs(u[j])<.01)"centre" else if(u[j]>0)"left" else "right")
  for(k in 1:4){
    a <- C[score==ids[k]][match(unique(B$trait)[5:20],trait)]
    stopifnot(!anyNA(a$z),uniqueN(a$n)==1)
    x <- cx+u*radius(a$z);y <- cy+v*radius(a$z)
    grid.lines(px(c(x,x[1])),py(c(y,y[1])),gp=fig_gp(col=series[k],lwd=1.25,linejoin="round"))
    dot(x,y,series[k],1.55)
    x <- if(k%%2==1)380 else 550
    y <- if(k<=2)598 else 619
    ln(x,y,x+16,y,series[k],1.4);dot(x+8,y,series[k],1.65)
    txt(x+20,y,paste0(pref[k]," (n = ",format(a$n[1],big.mark=","),")"),8.25,"left")
  }
}
behaviour <- function(){
  tag(6,542,"e")

  L <- max(abs(D$r))

  labs <- unique(D$trait)
  sets <- rep(1:5,c(11,3,3,2,4))
  titles <- c("Lifestyle","Anthropometric traits","Cognition","Non-cognitive","Mental health")
  cell <- 18.5
  xx <- 138+cell*(seq_along(labs)-1)+c(0,15,30,51,72)[sets]
  yy <- 605+cell*(0:3)
  scale_bar(664,mean(range(yy)),L,"Partial rank correlation",4*cell)
  for(j in seq_along(titles)){
    pos <- range(xx[sets==j])
    span <- if(j==2) 81 else max(58,diff(pos)+cell)
    boxx(mean(pos)-span/2,570,span,16,"#E3EAF0")
    txt(mean(pos),578,titles[j],if(j==2) 7.8 else 8.2)
  }
  txt(124,yy,pref[1:4],9.2,"right")
  squares(D,xx[match(D$trait,labs)],yy[match(D$score,ids)],L,cell)
  txt(xx,674,sub("Moderate / vigorous activity","Moderate / vigorous PA",labs),8.9,"right",rot=65)
}
draw <- function(){
  grid.newpage()
  degree_forest();sugar_side();intake();radar()
  pushViewport(viewport(y=py(H/2+127)))
  behaviour()
  popViewport()

}
H <- 914
stem <- "Fig1"
render <- function(ext){
  path <- file.path(out,paste0(stem,".",ext))
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  fig_device(path,ext,720,H)
  on.exit(dev.off())
  draw()
}
render("pdf");render("png")
writeLines(c(
"Figure 1. Educational attainment, beverage liking and reported behaviour in UK Biobank.",
"Unsweetened and sweetened refer to liking for the drink without and with sugar, respectively. Coffee uses UKB fields 20644 and 20643. Tea uses fields 20735 and 20734.",
"a. EA is operationalised as having a university degree. Separate logistic regressions relate each standardised preference (exposure) to degree status (outcome), adjusting for age, sex, ethnicity and region. Odds ratios (ORs) and 95% confidence intervals are per 1 SD higher score. Difference is sweetened minus unsweetened liking. Each model uses its own complete cases. P values are nominal two-sided Wald tests. These associations do not establish causality.",
"b. Percentage with at least one recorded sugar addition across up to five Oxford WebQ recalls (UKB 100370 and 100490, including variable amounts). Denominators require reported consumption of that beverage (100240 or 100390), both liking ratings and known degree status. Positive differences (sweetened minus unsweetened) indicate greater liking for the sweetened drink. Equal indicates tied ratings. No record does not establish habitual non-use. Error bars show Wilson 95% confidence intervals.",
"c. Spearman correlations with intake. Sugar dose includes quantified reports only. Missing values were not assigned a zero dose.",
"d. Mean intake in groups giving a score of 9, relative to all participants with data for the corresponding rating and intake, in reference SD units. Groups can overlap. The centre represents -0.4 SD. Rings represent -0.2, 0, 0.2, 0.4 and 0.5 SD. The darker dashed ring indicates the reference mean.",
"e. Baseline measures include current smoking (20116, current vs former or never), alcohol intake frequency (1558, ordered from never to daily or almost daily), BMI (21001), body fat percentage (23099) and waist-to-hip ratio (48 divided by 49). Partial rank correlations adjusted for age, sex, ethnicity, region and degree. Task completion and sustained mental effort are self-ratings (UKB 32229 and 32231). In c and e, colour indicates the correlation, square area scales with its absolute value within each panel and crosses indicate BH-adjusted P >= 0.05. Adjustment includes all six preference measures within each panel, including the two contrasts omitted here."
),file.path(legends,"Fig1_legend.txt"))
})

