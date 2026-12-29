# 苦味偏好敏感性分析 | RStudio Source
if (Sys.getenv("FLT_WORKER") != "14_bitter") {
  # 定位当前脚本所在的 scripts 目录，优先使用 Source 传入的文件名。
  .flt_scripts <- local({
    src <- unlist(lapply(rev(sys.frames()), function(e) e[["ofile"]]), use.names=FALSE)
    cli <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
    dirs <- c(dirname(c(src,cli,character())), getwd(), file.path(getwd(),"scripts"))
    ok <- dirs[file.exists(file.path(dirs,"00_run.R"))]
    if (!length(ok)) stop("请保存脚本并用 Source 运行，或先将工作目录设为 flt_edu。")
    normalizePath(ok[1], winslash="/", mustWork=TRUE)
  })
  source(file.path(.flt_scripts,"00_run.R"), local=TRUE, encoding="UTF-8")
  run_step("14_bitter")
} else {

# 苦味偏好 --------------------------------------------------
local({
source("scripts/lib/validation.R",local=TRUE,encoding="UTF-8")
# Default runs an item panel. FLT_MODE=audit or pilot skips new LDSC.
mode <- Sys.getenv("FLT_MODE","full")
stopifnot(mode%in%c("audit","pilot","full","expanded","external"))
dest <- out <- file.path(ana,"14_bitter/specificity",mode)
init5(dest)
wb <- file.path(root,"files/flt.xlsx")
readtab <- function(s)as.data.table(readxl::read_excel(wb,sheet=s,col_types="text"))
h <- readtab("Sheet2");m <- readtab("Sheet5")
stopifnot(!anyDuplicated(m$id),m[id=="G791",name]=="F-Learned",
 m[id=="G706",field_id]=="20616",m[id=="G854",field_id]=="20732")
map <- merge(h,m[,.(name,id,accession,phenotype_catalog,sample_size_initial)],by="name",all.x=TRUE,sort=FALSE)
map[,drink:=grepl("coffee|^tea( |$)",flt_raw,ignore.case=TRUE)]
learn <- map[level_4=="F-Learned"]
stopifnot(nrow(learn)==54,!anyNA(learn$id),!anyDuplicated(learn$id),
 setequal(learn[drink==TRUE,id],c("G739","G741")))
save5(learn,"learned_members")
save5(map[drink==TRUE|id%in%c("G706","G854")],"item_audit")
save5(m[id%in%c("G706","G791","G854")],"catalog_audit")
writeLines(c(paste("Workbook MD5",tools::md5sum(wb)),
 "G706 and G854 map to single UKB questions, but catalog labels say derived factor. Verify source before treating these as pure items.",
 "G791 maps to F-Learned, including G739 and G741. Proxies are not a reconstruction of the original factor."),
 file.path(dest,"audit.txt"))
print(learn[drink==TRUE,.(id,flt_raw,level_4)])
# Independent items, not independent cohorts. Do not meta-analyse these estimates.
screen <- rbindlist(lapply(c("edu","edu_age","edu_degree"),function(x){
 path <- file.path(ana,"01_rg",paste0("flt_ses_",x),"ldsc/ldsc_results.csv")
 if(!file.exists(path))return(NULL)
 q <- fread(path)[trait2==x & is.finite(rg)&is.finite(rg_se)&rg_se>0,
                   .(id=trait1,education=trait2,rg,rg_se,rg_p)]
 stopifnot(!anyDuplicated(q$id))
 q[,q_all:=p.adjust(rg_p,"BH")]
 q
}))
if(nrow(screen)){
 screen <- merge(screen,m[,.(id,item_raw,phenotype_catalog)],by="id")
 save5(screen,"pairwise_all")
 save5(dcast(screen[id%in%c("G706","G791","G854","G738","G855","G752","G774","G707",
  "G712","G714","G721","G784","G801","G709","G724")],id+item_raw~education,value.var="rg"),"pairwise_panel")
}
if(mode!="audit"){
 groups <- list(bitter_examples=c("G752","G774","G707"),vegetables=c("G712","G714"),
   sweet_examples=c("G721","G784","G801"),learned_examples=c("G709","G724","G707","G752"))
 if(mode=="expanded")groups$learned52 <- learn[drink==FALSE,id]
 if(mode=="pilot"){
   f <- readRDS(file.path(prev,"ldsc_S_V.rds"))
   groups <- list(test_only=c("G706","G854"))
 }else{
   tr <- c("edu","G738","G855","G706","G854","G791",unique(unlist(groups)))
   stopifnot(!any(map[id%in%unlist(groups),drink]),all(unlist(groups)%in%map$id),
      all(groups$learned_examples%in%learn$id))
   save5(map[id%in%tr],"panel_items")
   files <- if(mode=="external")external5(tr[-1]) else new5(tr)
   # Keep the analysis role named edu, retain the actual source in sources.tsv.
   names(files)[1] <- "edu"
   f <- fit5(files,"items")
 }
 # Equal-weight sum of standardized genetic components, not a latent GWAS.
 # Use a linear transform on S and its derivatives, including covariance across items.
 # A full item matrix may be non-PD. Reject invalid submatrices via test_fun.
 score <- function(R,y,z){
   v <- sum(R[z,z,drop=FALSE])
   e <- sum(R["edu",z])/sqrt(v); b <- sum(R[y,z])/sqrt(v)
   c(edu_score=e,drink_score=b,conditional=(R["edu",y]-e*b)/sqrt((1-e^2)*(1-b^2)))
 }
 result <- list()
 for(y in c("G738","G855")){
   sets <- c(setNames(as.list(unique(c("G706","G854","G791",unlist(groups)))),
                           unique(c("G706","G854","G791",unlist(groups)))),groups)
   for(k in names(groups))if(length(groups[[k]])>=3 && k!="learned52")
    for(drop in groups[[k]])sets[[paste0(k,"_omit_",drop)]] <- setdiff(groups[[k]],drop)
   for(nm in names(sets)){
    z <- sets[[nm]]
    for(kind in c("edu_score","drink_score","conditional","change","vs_sweet","vs_vegetables")){
     if(kind=="vs_sweet" && (mode=="pilot"||nm=="sweet_examples"))next
     if(kind=="vs_vegetables" && nm!="bitter_examples")next
     extra <- switch(kind,vs_sweet=groups$sweet_examples,vs_vegetables=groups$vegetables,character())
     fn <- function(R){
       v <- score(R,y,z)
       if(kind=="change")return(v["conditional"]-R["edu",y])
       if(length(extra))return(v["conditional"]-score(R,y,extra)["conditional"])
       v[kind]
     }
     a <- test_fun(f,unique(c("edu",y,z,extra)),fn)
     result[[length(result)+1L]] <- cbind(data.table(panel=mode,trait=y,model=nm,
       members=paste(z,collapse=","),family=kind,raw=cov2cor(f$S)[match("edu",colnames(f$S)),match(y,colnames(f$S))]),a)
    }
   }
 }
 if(mode!="pilot"){
  for(y in c("G738","G855"))for(kind in c("dark_vs_milk","dark_vs_milk_adjusted")){
   fn <- function(R)if(kind=="dark_vs_milk")R["edu","G752"]-R["edu","G801"] else
     partial5(R,"edu",y,"G752")-partial5(R,"edu",y,"G801")
   if(kind=="dark_vs_milk" && y=="G855")next
   a <- test_fun(f,c("edu",if(kind!="dark_vs_milk")y,"G752","G801"),fn)
   result[[length(result)+1L]] <- cbind(data.table(panel=mode,trait=if(kind=="dark_vs_milk")"edu" else y,
     model="dark_minus_milk",members="G752,G801",family=kind,raw=NA_real_),a)
  }
 }
 finish5(result,"specificity")
}
})

# 替代教育指标 --------------------------------------------------
Sys.setenv(FLT_COG_MODE="alternative")
source("scripts/lib/decomposition.R",local=TRUE,encoding="UTF-8")

# 敏感性汇总 --------------------------------------------------
local({
source("scripts/lib/validation.R",local=TRUE,encoding="UTF-8")
dest <- file.path(ana,"14_bitter/review")
dir.create(dest,showWarnings=FALSE)
full <- readRDS(file.path(ana,"14_bitter/specificity/full/items.rds"))
main <- readRDS(file.path(prev,"ldsc_S_V.rds"))
alt <- readRDS(file.path(ana,"14_bitter/decomposition/alternative/ukb_alternatives.rds"))
a <- fread(file.path(ana,"14_bitter/specificity/full/specificity.tsv"))
b <- rbindlist(lapply(c("main","alternative"),function(m)fread(file.path(ana,if(m=="main") "02_joint" else "14_bitter","decomposition",m,"decomposition.tsv"))))
stopifnot(nrow(a)==273,nrow(b)==180,all(a$status=="ok"),all(b$status=="ok"))
rows <- list()
add <- function(f,vars,fam,model,drink,fn){
 t <- test_fun(f,unique(vars),fn)
 rows[[length(rows)+1L]] <<- cbind(data.table(panel="posthoc",family=fam,model=model,drink=drink),t)
}
B <- c("G752","G774","G707"); L <- c("G709","G724","G707","G752")
D <- setdiff(L,B); V <- c("G712","G714"); W <- c("G721","G784","G801")
for(y in c("G738","G855")){
 # Equal-weight genetic scores. Condition both traits on one or two scores.
 pc <- function(R,z){
   if(!length(z))return(R["edu",y])
   M <- sapply(c(list("edu",y),z),function(v)as.numeric(colnames(R)%in%v))
   A <- crossprod(M,R%*%M)
   dimnames(A) <- list(colnames(M),colnames(M))
   J <- seq.int(3,ncol(A))
   cov2cor(A[1:2,1:2]-A[1:2,J,drop=FALSE]%*%solve(A[J,J,drop=FALSE],A[J,1:2,drop=FALSE]))[1,2]
 }
 compare <- function(m,s,t){
   add(full,c("edu",y,unlist(s),unlist(t)),"food_contrast",m,y,function(R)pc(R,s)-pc(R,t))
 }
 compare("bitter_minus_learned",list(B),list(L))
 compare("cheese_capers_minus_raw",list(D),list())
 compare("bitter_minus_cheese_capers",list(B),list(D))
 compare("add_cheese_capers_after_bitter",list(B,D),list(B))
 compare("add_bitter_after_cheese_capers",list(B,D),list(D))
 compare("add_sweet_after_bitter",list(B,W),list(B))
 compare("add_bitter_after_sweet",list(B,W),list(W))
 for(m in c("bitter","learned","cheese_capers","both","sweet","vegetables")){
   z <- switch(m,bitter=list(B),learned=list(L),cheese_capers=list(D),both=list(B,D),sweet=list(W),vegetables=list(V))
   add(full,c("edu",y,unlist(z)),"conditional",m,y,function(R)pc(R,z))
 }
}
for(d in c("coffee","tea")){
 s <- if(d=="coffee")"G740" else "G857"
 u <- if(d=="coffee")"G741" else "G858"
 # NonCog advantage on unsweetened minus the sign-reversed advantage on sweetened.
 vars <- c(s,u,"cog","noncog")
 add(main,vars,"drink_asymmetry","components_only",d,function(R)
    R[u,"noncog"]-R[u,"cog"]+R[s,"noncog"]-R[s,"cog"])
 for(x in c("edu","edu_age","edu_degree")){
   f <- if(x=="edu")main else alt
   add(f,c(x,vars),"drink_asymmetry",x,d,function(R)
     partial5(R,x,u,"cog")-partial5(R,x,u,"noncog")+partial5(R,x,s,"cog")-partial5(R,x,s,"noncog"))
 }
}
for(x in c("components_only","edu","edu_age","edu_degree")){
 f <- if(x%in%c("components_only","edu"))main else alt
 vars <- c("G857","G858","G740","G741","cog","noncog",if(x!="components_only")x)
 add(f,vars,"tea_minus_coffee",x,"paired",function(R){
  delta <- function(i)if(x=="components_only")R[i,"noncog"]-R[i,"cog"] else
    partial5(R,x,i,"cog")-partial5(R,x,i,"noncog")
  delta("G857")+delta("G858")-delta("G740")-delta("G741")
 })
}
r <- finish5(rows,"contrasts")
print(r[family!="conditional"|model=="both",.(drink,model,est=round(estimate,4),lo=round(lo,3),hi=round(hi,3),q=signif(q,3))])
save5(b[panel!="components_only"&trait%in%c("G738","G855")],"education")
save5(a[!grepl("omit",model)],"foods")
draw <- function(){
 par(mfrow=c(1,2),mar=c(4,1,3,1),oma=c(2,10,3,1),family="sans",las=1)
 for(y in c("G738","G855")){
  t <- a[trait==y&family=="conditional"]
  z <- t[match(c("sweet_examples","vegetables","learned_examples","bitter_examples"),model),.(estimate,lo,hi)]
  u <- b[panel=="edu"&trait==y]
  z <- rbind(u[family=="raw",.(estimate,lo,hi)],z,u[match(c("adjust_cog","adjust_noncog"),family),.(estimate,lo,hi)])
  i <- c(8,6.5,5.5,4.5,3.5,2,1)
  col <- c("#223549",rep("#087B75",4),rep("#A54A18",2))
  plot(NA,xlim=c(-.51,-.02),ylim=c(.5,8.5),axes=FALSE,xlab="",ylab="",main=if(y=="G738")"Coffee" else "Tea")
  abline(h=i,col="grey93");abline(v=z$estimate[1],lty=2,col="grey57")
  segments(z$lo,i,z$hi,i,col=col,lwd=2)
  points(z$estimate,i,pch=19,col=col,cex=1.2)
  axis(1,at=seq(-.5,-.1,.1))
  if(y=="G738")axis(2,at=i,labels=c("Unadjusted","Sweet foods (3)","Vegetables (2)","Acquired foods (4)","Bitter foods (3)","Cog","NonCog"),tick=FALSE,cex.axis=.92)
 }
 mtext("Education and liking for sweetened over unsweetened drinks",outer=TRUE,side=3,font=2,cex=1.2)
 mtext("Genetic correlation and 95% CI. Each row adjusts for one score. Food scores exclude coffee and tea.",side=1,outer=TRUE,cex=.88)
}
png(file.path(dest,"review.png"),width=1440,height=760,res=140)
draw()
dev.off()
})

# 联合分析 --------------------------------------------------
local({
source("scripts/lib/validation.R",local=TRUE,encoding="UTF-8")
# FLT_JOINT=full (default): one new multivariate LDSC. pilot: old single traits only.
mode <- Sys.getenv("FLT_JOINT","full")
stopifnot(mode%in%c("full","pilot","check"))
dest <- out <- file.path(ana,"14_bitter/joint",mode)
init5(dest)
ocean <- c("openness","conscientiousness","extraversion","agreeableness","neuroticism")
B <- c("G752","G774","G707")
W <- c("G721","G784","G801")
L <- c("G709","G724","G707","G752")
exposures <- c("edu","edu_age","edu_degree")
if(mode=="pilot"){
 B <- "G706"; W <- "G854"; L <- "G791"
 exposures <- "edu"
 f <- readRDS(file.path(prev,"ldsc_S_V.rds"))
 check5(f,manifest$id)
}else{
 # Reuse harmonised files, never splice separately estimated S or V matrices.
 get_paths <- function(path){
  z <- readRDS(file.path(ana,path))$input5
  z$path <- local_inputs(z$path)
  stopifnot(all(file.exists(z$path)),all(file.size(z$path)==z$bytes),
            all(abs(as.numeric(file.mtime(z$path))-z$mtime)<1))
  setNames(z$path,z$trait)
 }
 food <- get_paths("14_bitter/specificity/full/items.rds")
 ukb <- get_paths("14_bitter/decomposition/alternative/ukb_alternatives.rds")
 tr <- unique(c(exposures,targets,"cog","noncog",B,W,L,ocean))
 files <- c(old,food,ukb)[tr]
 stopifnot(identical(names(files),tr),!anyNA(files),all(file.exists(files)),
   !anyDuplicated(normalizePath(files,mustWork=TRUE)))
 save5(data.table(id=tr,path=unname(files)),"input_manifest")
 if(mode=="full")f <- fit5(files,"joint") else {
   # Dry run for composite models on the existing 16-trait food matrix only.
   f <- readRDS(file.path(ana,"14_bitter/specificity/full/items.rds"))
   exposures <- "edu"; targets <- c("G738","G855")
 }
}
# Each vector in the list is ONE equal-weight score on the genetic SD scale.
# The five personality dimensions enter separately; Cog and NonCog never enter together.
nc <- list("noncog"); cg <- list("cog")
sets <- list(M0=list(),M1=list(B),M2=nc,M3=c(list(B),nc),
 M4=c(list(W),nc),M5=c(list(B),cg),M6=c(list(L),nc),M7=c(list(B),as.list(ocean)),
 sweet=list(W),learned=list(L),cog=cg,OCEAN=as.list(ocean))
if(mode=="check")sets <- sets[c("M0","M1","sweet","learned")]
save5(rbindlist(lapply(names(sets),function(k)data.table(model=k,
 controls=paste(vapply(sets[[k]],paste,collapse="+",FUN.VALUE=character(1)),collapse=" | ")))),"models")
# Conditional rg and covariance in the original standardized genetic units.
stat <- function(R,x,y,z){
 A <- R[c(x,y),c(x,y),drop=FALSE]
 if(length(z)){
   M <- vapply(z,function(g)as.numeric(colnames(R)%in%g),numeric(ncol(R)))
   H <- crossprod(M,R%*%M)
   C <- R[c(x,y),,drop=FALSE]%*%M
   A <- A-C%*%solve(H,t(C))
 }
 c(rg=unname(A[1,2]/sqrt(A[1,1]*A[2,2])),cov=unname(A[1,2]),vx=unname(A[1,1]),vy=unname(A[2,2]))
}
R <- cov2cor(f$S);rownames(R) <- colnames(R)
stopifnot(all(c(targets,exposures,unlist(sets))%in%colnames(R)))
res <- list();qc <- list()
for(x in exposures)for(y in targets){
 aligned <- if(y%in%c("G741","G858"))1 else -1
 calc <- function(m,ref=NULL,scale="rg",family="conditional"){
   vars <- unique(c(x,y,unlist(sets[[m]]),if(length(ref))unlist(sets[[ref]])))
   ev <- eigen(R[vars,vars],symmetric=TRUE,only.values=TRUE)$values
   fn <- function(r){
     b <- stat(r,x,y,sets[[m]])[scale]
     if(!length(ref))return(b)
     # Positive = shift toward zero in the hypothesized direction. Inspect sign crossings.
     aligned*(stat(r,x,y,sets[[ref]])[scale]-b)
   }
   t <- test_fun(f,vars,fn)
   res[[length(res)+1L]] <<- cbind(data.table(panel=x,trait=y,family=family,model=m,
      reference=if(length(ref))ref else NA_character_,scale=scale,min_eigen=min(ev)),t)
   if(!length(ref)&&scale=="rg"&&t$status=="ok"){
    v <- stat(R,x,y,sets[[m]])
    qc[[length(qc)+1L]] <<- data.table(education=x,trait=y,model=m,
      residual_edu_var=v["vx"],residual_flt_var=v["vy"],condition=max(ev)/min(ev),
      sign_crossing=v["rg"]*R[x,y]<0,low_residual=min(v[c("vx","vy")])<.05)
   }
 }
 for(m in names(sets)){
   calc(m)
   calc(m,scale="cov",family="covariance")
   if(m!="M0")calc(m,"M0",family="change")
 }
 if(mode!="check"){
   for(ref in c("M1","M2")){
    calc("M3",ref,family="increment")
    calc("M3",ref,"cov","increment_cov")
   }
   for(ref in c("M4","M5","M6","M7"))calc("M3",ref,family="model_contrast")
   for(m in c("M4","M6"))calc(m,"M2",family="secondary")
 }
}
ans <- finish5(res,"joint_results")
save5(rbindlist(qc),"diagnostics")
key <- ans[trait%in%c("G738","G855") & ((family=="conditional"&model%in%c("M0","M1","M2","M3")) | family=="increment")]
save5(key,"primary")
if(mode=="check"){
 prior <- fread(file.path(ana,"14_bitter/specificity/full/specificity.tsv"))
 for(m in c(M1="bitter_examples",sweet="sweet_examples",learned="learned_examples") |> names()){
  id <- switch(m,M1="bitter_examples",sweet="sweet_examples",learned="learned_examples")
  z <- merge(ans[family=="conditional"&model==m],prior[family=="conditional"&model==id],by="trait")
  stopifnot(nrow(z)==2,all(abs(z$estimate.x-z$estimate.y)<1e-6),all(abs(z$se.x-z$se.y)<1e-6))
 }
}
print(key[,.(panel,trait,family,model,reference,estimate,se,q,status)])
})
}
