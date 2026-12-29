# 联合遗传相关与配对差异检验 | RStudio Source
if (Sys.getenv("FLT_WORKER") != "02_joint") {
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
  run_step("02_joint")
} else {

local({
 source("scripts/lib/ldsc.R",local=TRUE,encoding="UTF-8")
 run()
})

# 联合 LDSC --------------------------------------------------
# GenomicSEM multivariate LDSC + conditional genetic correlations.
# Rscript scripts/02_joint.R --pilot uses the existing food-only S,V.
# Default: new LDSC. --reuse reads the completed full S,V.
local({
source("scripts/lib/ldsc.R",local=TRUE,encoding="UTF-8")
dest <- file.path(project,"analysis/02_joint/genomicsem")
foods <- c("G854","G706","G791")
ys <- c("G738","G855","G740","G741","G857","G858")
ocean <- c("openness","conscientiousness","extraversion","agreeableness","neuroticism")
# Existing study-level approximations from Part 1. Separate sensitivity models only.
nn <- c(cp=257828,cog=257700,noncog=510795)
base <- c("edu",ys,foods)
controls <- foods
if(pilot){
 dest <- file.path(dest,"pilot")
 fit <- readRDS(file.path(out,"ldsc_S_V.rds"))
}else{
 controls <- c(controls,ocean,names(nn))
 traits <- c(base,ocean,names(nn))
 cache <- file.path(dest,"ldsc_S_V.rds")
 if("--reuse"%in%args){
   fit <- readRDS(cache)
 }else{
   files <- inputs(base)
   out <- dest
   dir.create(file.path(dest,"inputs"),recursive=TRUE,showWarnings=FALSE)
   ref <- fread(hm,select=c("SNP","A1","A2"))
   stopifnot(!anyDuplicated(ref$SNP))
   for(id in c(ocean,names(nn))){
    files[id] <- if(id%in%ocean)prepare(id,ref,"ocean") else prepare(id,ref,"ses",nn[[id]])
    gc()
   }
   stopifnot(identical(names(files),traits))
   manifest <- rbindlist(lapply(traits,function(id){
    x <- fread(files[[id]],select="N")
    data.table(id=id,path=files[[id]],n_snp=nrow(x),median_N=median(x$N),
      fallback_N=c(edu=765283,nn)[id])
   }))
   fwrite(manifest,file.path(dest,"inputs.tsv"),sep="\t")
   if("--inputs-only"%in%args){print(manifest);quit(save="no")}
   fun <- engine()
   na <- rep(NA_real_,length(traits))
   fit <- fun(traits=unname(files),sample.prev=na,population.prev=na,ld=ld,wld=ld,
      trait.names=traits,stand=FALSE,n.blocks=200,ldsc.log=file.path(dest,"behavior"))
   saveRDS(fit,cache)
 }
 stopifnot(identical(colnames(fit$S),traits))
}
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
stopifnot(all(c(base,controls)%in%colnames(fit$S)),isSymmetric(unname(fit$S),tol=1e-7),
 nrow(fit$V)==sum(lower.tri(fit$S,diag=TRUE)),nrow(fit$V)==ncol(fit$V))
sets <- c(list(unadjusted=character()),setNames(as.list(controls),controls))
if(!pilot)sets$OCEAN <- ocean else sets$joint_foods <- foods
rows <- list()
for(y in ys)for(model in names(sets)){
 z <- sets[[model]]
 xy <- c("edu",y)
 residual <- function(R){
   if(!length(z))return(R["edu",y])
   B <- R[xy,z,drop=FALSE]
   S <- R[xy,xy]-B%*%solve(R[z,z,drop=FALSE],t(B))
   cov2cor(S)[1,2]
 }
 for(k in if(length(z))c("conditional_rg","raw_minus_conditional") else "rg"){
   fn <- if(k=="raw_minus_conditional")function(R)R["edu",y]-residual(R) else residual
   r <- test_fun(fit,c(xy,z),fn)
   rows[[length(rows)+1]] <- cbind(data.table(trait=y,model=model,metric=k,
     sensitivity=model%in%names(nn)),r)
 }
}
a <- rbindlist(rows)
a[,':='(p=2*pnorm(-abs(estimate/se)),lower=estimate-1.96*se,upper=estimate+1.96*se)]
a[,FDR:=p.adjust(p,"BH"),by=metric]
fwrite(a,file.path(dest,"conditional_rg.tsv"),sep="\t",na="NA")
writeLines(capture.output(sessionInfo()),file.path(dest,"sessionInfo.txt"))
print(a[trait%in%c("G738","G855") & model%in%c("unadjusted","G854","openness","OCEAN")])
})

# 认知与非认知成分 --------------------------------------------------
source("scripts/lib/decomposition.R",local=TRUE,encoding="UTF-8")

# 偏好差值 --------------------------------------------------
# Exploratory post hoc check. Run from the flt_edu project root.
local({
 f <- readRDS("analysis/02_joint/genomicsem/ldsc_S_V.rds")
 ids <- c("edu","G740","G741","G857","G858","G854")
 S <- f$S
 k <- match(ids,colnames(S))
 # GenomicSEM sampling covariance uses column-major lower triangle.
 L <- lower.tri(S,diag=TRUE)
 I <- matrix(0,nrow(S),ncol(S))
 I[L] <- seq_len(sum(L))
 I[upper.tri(I)] <- t(I)[upper.tri(I)]
 A <- S[k,k]
 l <- lower.tri(A,diag=TRUE)
 j <- I[k,k][l]
 V <- f$V[j,j]
 stopifnot(!anyNA(k), min(eigen(cov2cor(A),symmetric=TRUE)$values)>0,
           nrow(f$V)==sum(L),min(eigen(V,symmetric=TRUE)$values)> -1e-10)
 stats <- function(x){
   M <- A
   M[l] <- x
   M[upper.tri(M)] <- t(M)[upper.tri(M)]
   R <- cov2cor(M)
   e <- diag(6)
   unit <- function(w) w/sqrt(drop(w%*%R%*%w))
   # Equal weights across drinks after standardising each contrast.
   dc <- unit(e[2,]-e[3,]); dt <- unit(e[4,]-e[5,])
   bc <- unit(e[3,]+e[2,]); bt <- unit(e[5,]+e[4,])
   B <- rbind(e[1,],unit(dc+dt),bc,bt,e[6,])
   C <- B%*%R%*%t(B)
   partial <- function(z){
     H <- C[1:2,z,drop=FALSE]
     cov2cor(C[1:2,1:2]-H%*%solve(C[z,z,drop=FALSE],t(H)))[1,2]
   }
   raw <- C[1,2]
   overall <- drop(e[1,]%*%R%*%unit(bc+bt))
   both <- partial(3:5)
   c(preference=raw,overall=overall,preference_minus_overall=raw-overall,
     adjust_sweet=partial(5),adjust_both_drink_sums=partial(3:4),
     adjust_sums_and_sweet=both,raw_minus_joint=raw-both)
 }
 x <- A[l]
 y <- stats(x)
 G <- numDeriv::jacobian(stats,x)
 se <- sqrt(diag(G%*%V%*%t(G)))
 p <- 2*pnorm(-abs(y/se))
 out <- data.frame(test=names(y),estimate=y,se,lo=y-1.96*se,hi=y+1.96*se,p,
                   holm_within_check=p.adjust(p,"holm"),row.names=NULL)
 print(out,digits=4)
 write.table(out,"analysis/02_joint/tables/S_preference_joint_check.tsv",
             sep="\t",quote=FALSE,row.names=FALSE)
})

# 配对比较 --------------------------------------------------
# Post hoc comparison of two correlated contrasts. Run from flt_edu.
# Uses the complete sampling covariance, not independent errors.
local({
dest <- "analysis/02_joint/revision"
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
f <- readRDS("analysis/02_joint/genomicsem/ldsc_S_V.rds")
S <- f$S
L <- lower.tri(S,diag=TRUE)
I <- matrix(0,nrow(S),ncol(S))
I[L] <- seq_len(sum(L))
I[upper.tri(I)] <- t(I)[upper.tri(I)]
run <- function(traits){
 ids <- c("G740","G741","G857","G858",traits)
 j <- match(ids,colnames(S))
 M <- S[j,j]
 h <- lower.tri(M,diag=TRUE)
 v <- I[j,j][h]
 V <- f$V[v,v]
 stopifnot(!anyNA(j),!anyDuplicated(v),min(eigen(cov2cor(M),symmetric=TRUE)$values)>0,
           min(eigen(V,symmetric=TRUE)$values)> -1e-10)
 stat <- function(x){
   A <- M; A[h] <- x; A[upper.tri(A)] <- t(A)[upper.tri(A)]
   R <- cov2cor(A)
   e <- diag(nrow(A))
   unit <- function(y) y/sqrt(drop(y%*%R%*%y))
   rc <- function(y,z) drop(y%*%R%*%z)
   answers <- c()
   for (k in c("coffee","tea","combined")){
    comp <- function(sign){
     c1 <- unit(e[1,]+sign*e[2,])
     t1 <- unit(e[3,]+sign*e[4,])
     switch(k,coffee=c1,tea=t1,combined=unit(c1+t1))
    }
    pref <- comp(-1); overall <- comp(1)
    t <- c()
    for (i in seq_along(traits)){
     a <- rc(pref,e[i+4,]); b <- rc(overall,e[i+4,])
     t <- c(t,setNames(c(a,b,a-b),paste(traits[i],c("pref","overall","delta"),sep="_")))
    }
    if(length(traits)==2){
     t <- c(t,component_pref=unname(t["noncog_pref"]-t["cog_pref"]),
          component_overall=unname(t["noncog_overall"]-t["cog_overall"]),
          interaction=unname(t["noncog_delta"]-t["cog_delta"]))
    }
    answers <- c(answers,setNames(t,paste(k,names(t),sep=".")))
   }
   answers
 }
 x <- M[h];y <- stat(x);G <- numDeriv::jacobian(stat,x)
 check <- sapply(seq_along(x),function(i) {
   h <- rep(0,length(x)); h[i] <- 1e-7
   (stat(x+h)-stat(x-h))/2e-7
 })
 stopifnot(max(abs(G-check))<1e-5)
 se <- sqrt(diag(G%*%V%*%t(G)))
 data.frame(drink=sub("[.].*","",names(y)),test=sub(".*[.]","",names(y)),
  estimate=y,se=se,lo=y-1.96*se,hi=y+1.96*se,p=2*pnorm(-abs(y/se)),row.names=NULL)
}
res <- rbind(run("edu"),run(c("cog","noncog")))
res$holm_3 <- NA_real_
i <- res$test=="interaction"
res$holm_3[i] <- p.adjust(res$p[i],"holm")
old <- read.delim("analysis/02_joint/tables/S_preference_joint_check.tsv")
r <- subset(res,drink=="combined")
stopifnot(max(abs(r$estimate[1:3]-old$estimate[1:3]))<1e-6,max(abs(r$se[1:3]-old$se[1:3]))<1e-6)
write.table(res,file.path(dest,"paired_contrasts.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
print(subset(res,drink=="combined"|test=="interaction"),digits=4)
})

# 联合检验 --------------------------------------------------
# Parallel to the manuscript's 24 + 10 + 5 + 2 families. Refit from local S,V.
out <- 'analysis/02_joint'
f <- readRDS("analysis/02_joint/genomicsem/ldsc_S_V.rds")
S <- f$S
L <- lower.tri(S,diag=TRUE)
stat <- function(x){
 M <- S; M[L] <- x; M[upper.tri(M)] <- t(M)[upper.tri(M)]
 R <- cov2cor(M)
 e <- diag(ncol(R));colnames(e) <- colnames(R)
 rg <- function(x,y)as.numeric(crossprod(x,R%*%y))
 u <- function(x)x/sqrt(rg(x,x))
 ea <- e[,"edu"]; co <- e[,"cog"]; no <- e[,"noncog"]
 a <- e[,"G738"]; b <- e[,"G855"]; ab <- u(a+b)
 A <- e[,"G741"]; B <- e[,"G740"]; C <- e[,"G858"]; D <- e[,"G857"]
 p <- u(B-A); q <- u(D-C); m <- u(A+B); n <- u(C+D)
 P <- u(p+q); G <- u(m+n)
 delta <- function(t)rg(t,no-co)
 comp <- function(t)c(rg(t,co),rg(t,no),delta(t))
 item <- function(x,y)c(rg(x,ea),rg(y,ea),rg(x-y,ea))
 c(rg(a,ea),rg(b,ea),rg(a,b),rg(ab,ea),rg(a-b,ea),comp(a),comp(b),comp(ab),
 item(p,m),item(q,n),item(P,G),rg(p,q),
 delta(A),delta(B),delta(C),delta(D),delta(A+B),delta(C+D),delta(P),delta(G),delta(P-G),delta(C+D-A-B),
 rg(m,n),rg(p,q)-rg(m,n),rg(B,D),rg(A,C),rg(B,D)-rg(A,C),rg(B-A,ea),rg(D-C,ea))
}
x <- S[L]; est <- stat(x)
J <- sapply(seq_along(x),function(i){h <- x*0;h[i] <- 1e-7;(stat(x+h)-stat(x-h))/2e-7})
se <- sqrt(diag(J%*%f$V%*%t(J)))
p <- 2*pnorm(-abs(est/se))
labels <- c("coffee_EA","tea_EA","coffee_tea_rg","common_EA","difference_in_EA_correlations","coffee_Cog","coffee_NonCog","coffee_NonCog_minus_Cog","tea_Cog","tea_NonCog","tea_NonCog_minus_Cog","common_Cog","common_NonCog","common_NonCog_minus_Cog","coffee_preference_EA","coffee_general_liking_EA","coffee_preference_minus_general_EA","tea_preference_EA","tea_general_liking_EA","tea_preference_minus_general_EA","common_preference_EA","common_general_liking_EA","common_preference_minus_general_EA","cross_drink_item_preference_rg","G741","G740","G858","G857","coffee_asymmetry","tea_asymmetry","preference","overall","specificity","asymmetry_tea_minus_coffee","cross_drink_item_general_rg","preference_minus_general_across_drinks","cross_drink_sweetened_rg","cross_drink_unsweetened_rg","sweetened_minus_unsweetened_across_drinks","coffee_S-U","tea_S-U")
stopifnot(length(est)==41,all(is.finite(p)),all(se>0))
family <- rep(c("direct24","ratings10","cross5","EA2"),c(24,10,5,2))
result <- data.frame(family,contrast=labels,estimate=est,se,lo=est-1.96*se,hi=est+1.96*se,p,
                     Holm=ave(p,family,FUN=function(z)p.adjust(z,"holm")))
write.csv(result,file.path(out,"joint_contrasts.csv"),row.names=FALSE)
# Post hoc signed rating contrasts. Use the full joint covariance, including
# covariance between sweetened and unsweetened ratings. Holm family = last four.
M <- rbind(coffee_U=c(1,0,0,0),tea_U=c(0,0,1,0),
           coffee_S_minus_U=c(-1,1,0,0),tea_S_minus_U=c(0,0,-1,1),
           tea_minus_coffee_U=c(-1,0,1,0),tea_minus_coffee_DID=c(1,-1,-1,1))
idx <- match(c("G741","G740","G858","G857"),labels)
D <- M %*% J[idx,,drop=FALSE]
effect <- drop(M %*% est[idx])
err <- sqrt(diag(D %*% f$V %*% t(D)))
pv <- 2*pnorm(-abs(effect/err))
stopifnot(all(is.finite(pv)),all(err>0))
posthoc <- data.frame(test=rownames(M),estimate=effect,se=err,lo=effect-1.96*err,
                      hi=effect+1.96*err,p=pv,Holm_posthoc4=c(NA,NA,p.adjust(pv[3:6],"holm")))
dir.create(file.path(out,"revision"),recursive=TRUE,showWarnings=FALSE)
write.csv(posthoc,file.path(out,"revision/unsweetened_posthoc.csv"),row.names=FALSE)
print(result[c(8,11,14,25:34),])
}
