# Part 2 | EA 与饮品偏好特异性。Windows / WSL: Rscript scripts/02_joint.R
# 仅生成输入: --prepare ；仅检验统计代码: --self-test。不会写 Part 1。
# 根目录由 scripts/lib/paths.R 识别。
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(TRUE)
source("scripts/lib/paths.R",local=TRUE,encoding="UTF-8")
out <- Sys.getenv("FLT_OUT",file.path(project,"analysis/02_joint/specificity"))
ld <- file.path(root,"data/ldref/ldsc/hm3")
hm <- file.path(ld,"w_hm3.snplist")
setDTthreads(as.integer(Sys.getenv("FLT_THREADS","4")))
# 组内顺序：加糖、不加糖、加糖减不加糖、最高评分
drinks <- list(coffee=c("G740","G741","G738","G739"),tea=c("G857","G858","G855","G856"))
labels <- c(edu="Education",G740="Coffee with sugar",G741="Coffee without sugar",
 G738="Coffee difference",G739="Coffee max",G857="Tea with sugar",G858="Tea without sugar",
 G855="Tea difference",G856="Tea max",G854="Sweet foods",G853="Sweet coffee drinks",
 G763="Fizzy drinks",G755="Diet fizzy drinks",G721="Cake",G784="Ice cream",
 G706="Bitter foods",G791="Acquired taste",G795="Low caloric food",G707="Black olive",
 G752="Dark chocolate",G712="Broccoli",G820="Red wine",G715="Burger",G810="Pizza")
all_ids <- c("edu","G740","G741","G854","G857","G858","G738","G855","G739","G856","G706","G791")
ids <- all_ids
pilot <- "--pilot" %in% args
if(pilot) ids <- ids[1:4]
# 只读 Part 1 已校验的缓存。不存在或校验不通过则在 Part 2 单独生成。
prepare <- function(id,ref,group=if(id=="edu") "ses" else "flt",
                    fill_n=if(id=="edu")765283 else NA_real_) {
 src <- file.path(root,"data/gwas",group,"common",id,"gwas",paste0(id,".gz"))
 paths <- normalizePath(c(src,hm),winslash="/",mustWork=TRUE)
 stat <- file.info(paths)
 stamp <- list(version=1L,method="ldsc",group=group,id=id,paths=paths,size=stat$size,
               mtime=as.numeric(stat$mtime),fill_missing_n=TRUE,study_total_n=fill_n)
 key <- paste0(group,"__",id,".sumstats.gz")
 dest <- file.path(out,"inputs",key)
 for(f in c(file.path(project,"analysis/01_rg/ldsc",key),dest)){
   m <- tryCatch(suppressWarnings(readRDS(paste0(f,".meta.rds"))),error=function(e) NULL)
   if(!is.null(m) && identical(m$stamp,stamp) && file.exists(f) &&
      identical(m$output_size,file.size(f)) && identical(m$output_mtime,as.numeric(file.mtime(f)))) return(f)
 }
 message("Preparing ",id)
 d <- fread(src,select=c("SNP","EA","NEA","N","BETA","SE","P"))
 d <- d[SNP %chin% ref$SNP]
 for(j in c("N","BETA","SE","P")) set(d,j=j,value=as.numeric(d[[j]]))
 if(is.finite(fill_n)) d[is.na(N),N:=fill_n]
 d <- d[is.finite(N)&N>0&is.finite(BETA)&is.finite(P)&P>=0&P<=1]
 d[, ':='(EA=toupper(trimws(EA)),NEA=toupper(trimws(NEA)))]
 d <- merge(d,ref,by="SNP")
 d <- d[(EA==A1 & NEA==A2)|(EA==A2 & NEA==A1)]
 d[,Z:=sign(BETA)*sqrt(qchisq(P,1,lower.tail=FALSE))]
 d[P==0 & is.finite(SE)&SE>0,Z:=BETA/SE]
 d[EA!=A1,Z:=-Z]
 d <- d[is.finite(Z)&!duplicated(SNP)&!duplicated(SNP,fromLast=TRUE)]
 if(nrow(d)<200000) stop(id," HM3 匹配不足 20 万，请核查 GWAS")
 tmp <- tempfile(tmpdir=dirname(dest))
 on.exit(unlink(tmp))
 fwrite(d[,.(SNP,N,Z,A1,A2)],tmp,sep="\t",compress="gzip")
 if(file.exists(dest)) file.remove(dest)
 stopifnot(file.rename(tmp,dest))
 saveRDS(list(stamp=stamp,output_size=file.size(dest),output_mtime=as.numeric(file.mtime(dest))),paste0(dest,".meta.rds"))
 dest
}
inputs <- function(traits){
 dir.create(file.path(out,"inputs"),recursive=TRUE,showWarnings=FALSE)
 ref <- fread(hm,select=c("SNP","A1","A2"))
 stopifnot(!anyDuplicated(ref$SNP))
 files <- setNames(character(length(traits)),traits)
 for(id in traits){files[id] <- prepare(id,ref);gc()}
 files
}
if("--prepare" %in% args) {print(inputs(ids));quit(save="no")}

# GenomicSEM 的 V 对应 S 的下三角（含对角，按列）。
# 对整个函数做 delta method，包括遗传力分母及所有交叉协方差。
test_fun <- function(fit,vars,fun){
 S <- fit$S
 pos <- which(lower.tri(S,diag=TRUE),arr.ind=TRUE)
 k <- which(colnames(S)[pos[,1]] %in% vars & colnames(S)[pos[,2]] %in% vars)
 ix <- which(colnames(S) %in% vars)
 A <- S[ix,ix,drop=FALSE]
 dimnames(A) <- list(colnames(S)[ix],colnames(S)[ix])
 V <- fit$V[k,k,drop=FALSE]
 bad <- function(reason) data.table(estimate=NA_real_,se=NA_real_,status=reason)
 if(any(!is.finite(A))||any(!is.finite(V))||any(diag(A)<=0)) return(bad("invalid_h2_or_covariance"))
 if(min(eigen(cov2cor(A),symmetric=TRUE,only.values=TRUE)$values)<1e-7) return(bad("non_PD_or_singular"))
 l <- lower.tri(A,diag=TRUE)
 eval_s <- function(x){
   B <- A
   B[l] <- x
   B[upper.tri(B)] <- t(B)[upper.tri(B)]
   unname(fun(cov2cor(B)))
 }
 x <- A[l]
 g <- numDeriv::grad(eval_s,x)
 v <- as.numeric(crossprod(g,V%*%g))
 if(!is.finite(v)||v<=0) return(bad("invalid_variance"))
 data.table(estimate=eval_s(x),se=sqrt(v),status="ok")
}
# 条件遗传相关：同时从教育及饮品偏好中投影掉一个对照的遗传成分。
partial <- function(R,y,z) (R["edu",y]-R["edu",z]*R[y,z]) /
 sqrt((1-R["edu",z]^2)*(1-R[y,z]^2))
analyse <- function(fit,groups=drinks){
 S <- fit$S
 stopifnot(isSymmetric(unname(S),tol=1e-7),nrow(fit$V)==sum(lower.tri(S,diag=TRUE)),
           nrow(fit$V)==ncol(fit$V),!anyDuplicated(colnames(S)))
 rows <- list()
 add <- function(family,drink,y,control,fun){
   vars <- c("edu",y,control)
   rows[[length(rows)+1L]] <<- cbind(data.table(family,drink,target=y,reference=control),
       test_fun(fit,vars,fun))
 }
 for(y in setdiff(colnames(S),"edu"))
   add("rg","panel",y,NA_character_,function(R) R["edu",y])
 for(nm in names(groups)){
   a <- groups[[nm]]
   # 主分析: 加糖减不加糖。相关系数之差与差值表型的相关系数是两个检验。
   add("primary_with_minus_without",nm,a[1],a[2],function(R) R["edu",a[1]]-R["edu",a[2]])
   if(length(a)<4){
     if("G854" %in% colnames(S))
       for(y in a) add("partial_sweet",nm,y,"G854",function(R) partial(R,y,"G854"))
     next
   }
   # 正值表示相对加糖方向的相关大于最高评分相关，不是绝对值检验。
   add("secondary_diff_minus_max",nm,a[3],a[4],function(R) R["edu",a[3]]-R["edu",a[4]])
   add("secondary_diff_vs_sweet",nm,a[3],"G854",function(R) R["edu",a[3]]-R["edu","G854"])
   for(y in a[1:3]){
     for(z in c("G854",a[4])){
       add(if(z=="G854") "partial_sweet" else "partial_max",nm,y,z,function(R) partial(R,y,z))
     }
     add("change_after_sweet",nm,y,"G854",function(R) R["edu",y]-partial(R,y,"G854"))
   }
 }
 tab <- rbindlist(rows)
 tab[, ':='(label=unname(labels[target]),lo=estimate-qnorm(.975)*se,hi=estimate+qnorm(.975)*se,
            p=2*pnorm(-abs(estimate/se)))]
 tab[,p_adj:=p.adjust(p,if(family[1]=="primary_with_minus_without") "holm" else "BH",n=.N),by=family]
 tab[]
}
self_test <- function(){
 # 非连续列，V 含交叉项；用解析梯度验证差值方差。
 S <- diag(4)
 colnames(S) <- rownames(S) <- c("G740","G854","edu","G741")
 S[3,1] <- S[1,3] <- -.2
 S[3,4] <- S[4,3] <- .3
 S[2,3] <- S[3,2] <- .1
 S[2,4] <- S[4,2] <- .2
 V <- diag(10)*.001
 V[3,9] <- V[9,3] <- .0003
 f <- list(S=S,V=V)
 a <- analyse(f,list(coffee=c("G740","G741")))[family=="primary_with_minus_without"]
 g <- -c(-.1,0,-1,0,0,0,0,-.25,1,-.15)
 stopifnot(abs(a$estimate+.5)<1e-8,abs(a$se-sqrt(sum(g*(V%*%g))))<1e-7,
   abs(partial(S,"G741","G854")-.28/sqrt(.99*.96))<1e-9)
 S[1,1] <- -1
 stopifnot(test_fun(list(S=S,V=V),c("edu","G740"),sum)$status=="invalid_h2_or_covariance")
 S <- diag(length(all_ids))
 colnames(S) <- all_ids
 S[1,2:3] <- S[2:3,1] <- c(-.1,.2)
 S[1,5:6] <- S[5:6,1] <- c(-.2,.1)
 S[1,4] <- S[4,1] <- .1
 S[2,4] <- S[4,2] <- .3
 test <- analyse(list(S=S,V=diag(sum(lower.tri(S,diag=TRUE)))*.001))
 stopifnot(nrow(test)==35L,all(test$status=="ok"),
    all(abs(test[family=="primary_with_minus_without",estimate]+.3)<1e-8))
 message("delta method / partial rg / invalid h2: OK")
}
if("--self-test" %in% args){self_test();quit(save="no")}

# 推荐安装 GenomicSEM；也可显式指定校验过的官方 ldsc.R，仅补齐日志和导入函数。
engine <- function(){
 src <- Sys.getenv("FLT_LDSC_R")
 if(!nzchar(src) && !requireNamespace("GenomicSEM",quietly=TRUE))
   src <- file.path(project,"scripts/lib/ldsc_fallback.R")
 if(nzchar(src) && !file.exists(src))stop("请安装 GenomicSEM 或配置已校验的 FLT_LDSC_R")
 if(!nzchar(src)){
   if(!requireNamespace("GenomicSEM",quietly=TRUE))
     stop("需要 GenomicSEM，或按说明设置 FLT_LDSC_R。")
   return(GenomicSEM::ldsc)
 }
 stopifnot(unname(tools::md5sum(src))=="f8277a0730f373e9719ca41cbf0ab966")
 env <- new.env(parent=globalenv())
 options(readr.num_threads=getDTthreads())
 env$read_delim <- readr::read_delim
 env$read_csv <- readr::read_csv
 env$str_detect <- stringr::str_detect
 env$object.size <- utils::object.size
 env$.LOG <- function(...,file,print=TRUE) cat(...,"\n",file=file)
 sys.source(src,env)
 attr(env$ldsc,"source_path") <- src
 env$ldsc
}
# Part 1 的探索性参照只提取 edu；不混入旧 ea，不用于差异检验。
panel <- function(){
 files <- Sys.glob(file.path(project,"analysis/01_rg","*","ldsc_hdl_results.csv"))
 rows <- lapply(files,function(f){
   x <- tryCatch(fread(f),error=function(e) NULL)
   if(!all(c("trait1","trait2","method","rg","rg_se","rg_p") %in% names(x)))return(NULL)
   x <- x[trait2 %chin% c("edu","ses/edu") & trait1 %chin% names(labels)]
   if(nrow(x)) x[,.(id=trait1,label=unname(labels[trait1]),method,rg,rg_se,rg_p,source=f)]
 })
 x <- rbindlist(rows)
 if(!nrow(x)){message("尚无 Part 1 edu 结果，可稍后 --panel 单独更新");return(invisible(NULL))}
 fwrite(x,file.path(out,"part1_context.csv"))
}
forest <- function(tab,filename){
 x <- tab[family %chin% c("rg","partial_sweet","partial_max") & status=="ok"]
 if(!nrow(x))return(invisible(NULL))
 pdf(filename,width=9,height=7)
 on.exit(dev.off())
 par(mar=c(4,13,4,1))
 index <- intersect(c(unlist(drinks), "G854","G706","G791"),unique(x$target))
 col <- c(rg="#153C57",partial_sweet="#C46223",partial_max="#008374")
 plot(NA,xlim=range(c(-.1,.1,x$lo,x$hi)),ylim=c(.5,length(index)+.6),yaxt="n",
      ylab="",xlab="Genetic correlation with educational attainment (95% CI)",bty="n")
 axis(2,at=rev(seq_along(index)),labels=labels[index],las=1,tick=FALSE,cex.axis=.85)
 abline(v=0,lty=2,col="grey55")
 y <- length(index)+1-match(x$target,index)+c(.22,0,-.22)[match(x$family,names(col))]
 segments(x$lo,y,x$hi,y,col=col[x$family],lwd=1.4)
 points(x$estimate,y,pch=16,col=col[x$family])
 legend("top",inset=c(0,-.12),xpd=NA,horiz=TRUE,bty="n",col=col,pch=16,
        legend=c("Unadjusted","Given sweet foods","Given beverage max"),cex=.85)
}
run <- function(){
 dir.create(out,recursive=TRUE,showWarnings=FALSE)
 if("--panel" %in% args) return(panel())
 self_test()
 if("--reuse"%in%args && !pilot){
   fit <- readRDS(file.path(out,"ldsc_S_V.rds"))
   stopifnot(identical(colnames(fit$S),ids))
   tab <- analyse(fit,drinks)
   fwrite(tab,file.path(out,"specificity_tests.csv"))
   fwrite(tab[family=="primary_with_minus_without"],file.path(out,"primary.csv"))
   forest(tab,file.path(out,"specificity.pdf"))
   return(panel())
 }
 fun <- engine()
 files <- inputs(ids)
 if(pilot){
   out <- file.path(out,"pilot")
   dir.create(out,recursive=TRUE,showWarnings=FALSE)
 }
 print(files)
 fwrite(data.table(id=ids,label=unname(labels[ids]),file=unname(files)),file.path(out,"manifest.csv"))
 gc()
 fit <- fun(traits=unname(files),sample.prev=rep(NA_real_,length(ids)),
   population.prev=rep(NA_real_,length(ids)),ld=ld,wld=ld,trait.names=ids,
   stand=FALSE,n.blocks=200,ldsc.log=file.path(out,"specificity"))
 stopifnot(identical(colnames(fit$S),ids))
 saveRDS(fit,file.path(out,"ldsc_S_V.rds"))
 h <- diag(fit$S)
 idx <- which(lower.tri(fit$S,diag=TRUE),arr.ind=TRUE)
 se <- sqrt(diag(fit$V)[idx[,1]==idx[,2]])
 fwrite(data.table(id=ids,h2=h,h2_se=se,h2_z=h/se,intercept=diag(fit$I)),file.path(out,"h2_qc.csv"))
 tab <- analyse(fit,if(pilot) list(coffee=drinks$coffee[1:2]) else drinks)
 fwrite(tab,file.path(out,"specificity_tests.csv"))
 fwrite(tab[family=="primary_with_minus_without"],file.path(out,"primary.csv"))
 print(tab[family=="primary_with_minus_without"])
 forest(tab,file.path(out,"specificity.pdf"))
 writeLines(c(paste("source",if(is.null(attr(fun,"source_path"))) "GenomicSEM" else attr(fun,"source_path")),capture.output(sessionInfo())),file.path(out,"sessionInfo.txt"))
 if(!pilot) panel()
}

