# 共享变异（PLACO+） | RStudio Source
# 单独重跑一个教育表型可把 y 改成 "cog" 等。
if (Sys.getenv("FLT_WORKER") != "07_placo") {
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
  run_step("07_placo", y=c("edu","cog","noncog"))
} else {

component <- Sys.getenv("EDU_TRAIT")
stopifnot(component %in% c("edu","cog","noncog"))
if (component=="edu") {

# 教育年限 --------------------------------------------------
suppressPackageStartupMessages({library(data.table);library(R.utils)})
args <- commandArgs(TRUE)
stopifnot(all(args %in% c("--pilot","--classic","--redo","--exact")))
source("scripts/lib/paths.R",local=TRUE,encoding="UTF-8")
helper <- file.path(project,"scripts/lib/placo.R")
source(helper)
impl <- load_placo()
pilot <- "--pilot" %in% args
classic <- "--classic" %in% args
exact <- "--exact" %in% args
method <- if(classic)"PLACO" else "PLACOplus"
traits <- c(G738="coffee_diff",G855="tea_diff",G740="coffee_with_sugar",
            G741="coffee_without_sugar",G857="tea_with_sugar",G858="tea_without_sugar")
ids <- strsplit(Sys.getenv("PLACO_TRAITS","G741 G858"),"[ ,]+")[[1]]
stopifnot(length(ids)>0,!anyDuplicated(ids),all(ids %in% names(traits)))
if(pilot) ids <- ids[1]
setDTthreads(as.integer(Sys.getenv("FLT_THREADS","4")))
out <- file.path(project,"analysis/07_placo",method,if(pilot)"pilot" else "full")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
null_p <- 1e-4
max_z2 <- 80
maf <- .01
suggestive <- 1e-5
gws <- 5e-8
strict <- gws/length(traits)
path <- function(id) file.path(root,"data/gwas",if(id=="edu")"ses" else "flt","common",id,"gwas",paste0(id,".gz"))
# 参考原项目 SNP 质控。先去掉所有重复 rsID，再排除回文和低频 SNP。
read_gwas <- function(id,qc){
 f <- path(id)
 stopifnot(readLines(paste0(f,".grch"),n=1,warn=FALSE)=="38")
 d <- fread(f,select=c("SNP","CHR","POS","EA","NEA","EAF","BETA","SE","P"),
            nrows=if(pilot) 150000L else Inf)
 qc(id,"read",nrow(d))
 d <- d[CHR %in% 1:22 & POS>0 & is.finite(POS) & grepl("^rs[0-9]+$",SNP)]
 d <- d[!duplicated(SNP)&!duplicated(SNP,fromLast=TRUE)]
 qc(id,"unique_autosomal_rsid",nrow(d))
 d <- d[EA %chin% c("A","T","C","G") & NEA %chin% c("A","T","C","G") &
   EA!=NEA & !paste0(EA,NEA) %chin% c("AT","TA","CG","GC") &
   is.finite(BETA)&is.finite(SE)&SE>0&is.finite(P)&P>=0&P<=1]
 qc(id,"valid_nonpalindromic",nrow(d))
 d <- d[is.finite(EAF)&EAF>=maf&EAF<=1-maf]
 qc(id,"maf",nrow(d))
 if(!nrow(d)) stop(id,": no valid common SNPs; check EAF")
 d
}
align <- function(a,b,qc){
 d <- merge(a,b,by=c("SNP","CHR","POS"),suffixes=c("1","2"),sort=FALSE)
 qc("pair","shared_id_position",nrow(d))
 ce <- chartr("ACGT","TGCA",d$EA2)
 cn <- chartr("ACGT","TGCA",d$NEA2)
 same <- with(d,(EA1==EA2&NEA1==NEA2)|(EA1==ce&NEA1==cn))
 rev2 <- with(d,(EA1==NEA2&NEA1==EA2)|(EA1==cn&NEA1==ce))
 d[,flip2:=rev2]
 d <- d[same|rev2]
 qc("pair","alleles_aligned",nrow(d))
 d[flip2==TRUE,':='(BETA2=-BETA2,EAF2=1-EAF2)]
 d[,c("EA2","NEA2"):=NULL]
 setnames(d,c("EA1","NEA1"),c("EA","NEA"))
 d[,':='(Z1=BETA1/SE1,Z2=BETA2/SE2)]
 qc("pair","flag_abs_eaf_diff_gt_0.2",sum(abs(d$EAF1-d$EAF2)>.2))
 d
}
# 和原实现相同的双侧 Bessel 积分，合并左右尾并用指数缩放防止溢出。
# |Z1 Z2| 唯一决定同一组内的 p；默认对非候选值插值，近阈值与候选全部重新积分。
test_p <- function(z1,z2,v,r){
 scale <- 1-r^2
 density <- function(x) besselK(x/scale,0,expon.scaled=TRUE)*
   (exp(-x/(1+r))+exp(-x/(1-r)))/(pi*sqrt(scale))
 tailp <- function(t){
   if(t==0) return(1)
   if(t<.2){
     # K0 在 0 处有对数奇点。x=t*u^4 使被积函数在端点趋于 0。
     smooth <- function(u){
       x <- t*u^4
       y <- numeric(length(u))
       ok <- x>0
       y[ok] <- 4*t*u[ok]^3*density(x[ok])
       y
     }
     return(1-integrate(smooth,0,1,rel.tol=1e-9,abs.tol=1e-14,subdivisions=400L)$value)
   }
   integrate(density,t,Inf,rel.tol=1e-9,abs.tol=1e-90,subdivisions=400L)$value
 }
 single <- function(t)tailp(t/sqrt(v[1]))+tailp(t/sqrt(v[2]))-tailp(t)
 t <- abs(z1*z2)
 if(exact) p <- vapply(t,single,numeric(1)) else {
   grid <- seq(log(1e-10),log(max_z2+1),length.out=2501)
   vals <- vapply(exp(grid),single,numeric(1))
   stopifnot(all(is.finite(vals)&vals>0))
   p <- exp(splinefun(grid,log(vals),method="natural")(log(pmax(t,1e-10))))
   redo <- which(p<=2*suggestive | t<1e-10)
   p[redo] <- vapply(t[redo],single,numeric(1))
 }
 stopifnot(all(is.finite(p)&p>0))
 # 对照原项目内嵌的 PLACO 0.2.0，涵盖显著性边界。
 check <- c(.05,.4,1,3,7,12,15,18,20)
 oracle <- vapply(check,function(x){
   if(classic) impl$env$placo(c(x,1),v,AbsTol=1e-16)$p.placo else
     impl$env$placo.plus(c(x,1),v,r,AbsTol=1e-16)$p.placo.plus
 },numeric(1))
 observed <- if(exact)vapply(check,single,numeric(1)) else exp(splinefun(grid,log(vals),method="natural")(log(check)))
 err <- max(abs(observed/oracle-1))
 if(!is.finite(err)||err>1e-5)stop("PLACO numerical validation failed: ",err)
 list(p=pmin(1,p),error=err)
}
# 仅按 rsID 取 GRCh37 参考坐标，不把 GRCh38 POS 与 LAVA 窗口直接比较。
blocks <- file.path(project,"reference/lava/ref/blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
annotate <- function(h){
 bim <- fread(file.path(project,"reference/lava/ref/EUR_HM3.bim"),select=c(1,2,4),col.names=c("CHR37","SNP","BP37"))
 loc <- fread(blocks)
 setnames(loc,"CHR","CHR37")
 h[,':='(CHR37=bim$CHR37[match(SNP,bim$SNP)],BP37=bim$BP37[match(SNP,bim$SNP)])]
 loc[h,on=.(CHR37,START<=BP37,STOP>=BP37),
     .(SNP=i.SNP,CHR38=i.CHR,POS38=i.POS,P_PLACO=i.P_PLACO,CHR37=i.CHR37,BP37=i.BP37,
       LOC)]
}
run_pair <- function(id){
 prefix <- file.path(out,paste0("edu__",id))
 file <- function(tag)paste0(prefix,"_",tag)
 files <- c(path("edu"),path(id))
 refs <- c(file.path(project,"reference/lava/ref/EUR_HM3.bim"),blocks)
 stamp <- list(files=files,size=file.size(c(files,refs)),time=as.numeric(file.mtime(c(files,refs))),
   code=tools::md5sum(c(helper,file.path(project,"scripts/07_placo.R"))),exact=exact,method=method,pilot=pilot)
 marker <- file("completed.rds")
 required <- file(c("all.tsv.gz","hits.tsv","gws.tsv","blocks37.tsv","summary.tsv","qc.tsv","FUMA.txt.gz","extreme.tsv.gz"))
 if(!"--redo"%in%args && all(file.exists(required)) && file.exists(marker) &&
    identical(readRDS(marker),stamp))return(fread(file("summary.tsv")))
 if(file.exists(marker))stopifnot(file.remove(marker))
 logs <- list()
 qc <- function(label,step,n){
   logs[[length(logs)+1L]] <<- data.table(label,step,n)
   message(label," ",step," ",n)
   fwrite(rbindlist(logs),file("qc.tsv"),sep="\t")
 }
 a <- read_gwas("edu",qc)
 b <- read_gwas(id,qc)
 d <- align(a,b,qc)
 rm(a,b);gc()
 extreme <- d$Z1^2>max_z2|d$Z2^2>max_z2
 fwrite(d[extreme],file("extreme.tsv.gz"),sep="\t")
 d <- d[!extreme]
 qc("pair","tested",nrow(d))
 if(nrow(d)<if(pilot)1000 else 100000)stop("Insufficient coverage; inspect QC")
 u <- 2*pnorm(-abs(d$Z1))>=null_p
 w <- 2*pnorm(-abs(d$Z2))>=null_p
 stopifnot(sum(u&w)>1000)
 # var.placo 排除两边均显著者，cor.pearson 只使用两边均不显著者。
 v <- c(var(d$Z1[u|w]),var(d$Z2[u|w]))
 rho <- cor(d$Z1[u&w],d$Z2[u&w])
 stopifnot(all(is.finite(v)&v>0),is.finite(rho),abs(rho)<1)
 ans <- test_p(d$Z1,d$Z2,v,if(classic)0 else rho)
 d[,':='(P_PLACO=ans$p,T_PLACO=Z1*Z2,direction=sign(Z1*Z2))]
 fwrite(d,file("all.tsv.gz"),sep="\t")
 fwrite(d[,.(SNP,P=P_PLACO)],file("FUMA.txt.gz"),sep="\t")
 h <- d[P_PLACO<suggestive][order(P_PLACO)]
 fwrite(h,file("hits.tsv"),sep="\t")
 fwrite(h[P_PLACO<gws],file("gws.tsv"),sep="\t")
 ann <- annotate(h)
 stopifnot(nrow(ann)==nrow(h))
 fwrite(ann,file("blocks37.tsv"),sep="\t")
 s <- data.table(trait1="edu",trait2=id,label=unname(traits[id]),method,pilot,exact,
   n_tested=nrow(d),n_null=sum(u&w),var1=v[1],var2=v[2],rho_null=rho,max_rel_error=ans$error,
   n_suggestive=nrow(h),n_gws=sum(h$P_PLACO<gws),n_strict=sum(h$P_PLACO<strict),
   n_suggestive_mapped=sum(!is.na(ann$LOC)))
 fwrite(s,file("summary.tsv"),sep="\t")
 saveRDS(stamp,marker)
 s
}
results <- rbindlist(lapply(ids,function(id){gc();message("edu x ",id);run_pair(id)}))
fwrite(results,file.path(out,"summary.tsv"),sep="\t")
print(results)
} else {

# Cog 和 NonCog 共用处理流程 --------------------------------------------------
local({
suppressPackageStartupMessages({library(data.table);library(R.utils)})
args <- if(interactive()) character() else commandArgs(TRUE)
stopifnot(all(args %in% c("--pilot","--classic","--redo","--exact","--six")))
source("scripts/lib/paths.R",local=TRUE,encoding="UTF-8")
helper <- file.path(project,"scripts/lib/placo.R")
source(helper,local=TRUE)
impl <- load_placo()
pilot <- "--pilot" %in% args
classic <- "--classic" %in% args
exact <- "--exact" %in% args
method <- if(classic)"PLACO" else "PLACOplus"
traits <- c(G738="coffee_diff",G855="tea_diff",G740="coffee_with_sugar",
            G741="coffee_without_sugar",G857="tea_with_sugar",G858="tea_without_sugar")
primary <- c("G741","G858")
ids <- if("--six" %in% args) names(traits) else primary
old_threads <- getDTthreads()
setDTthreads(as.integer(Sys.getenv("FLT_THREADS","4")))
out <- file.path(project,"analysis/07_placo",component,method,if(pilot)"pilot" else "full")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
null_p <- 1e-4
max_z2 <- 80
maf <- .01
suggestive <- 1e-5
gws <- 5e-8
strict <- gws/length(traits)
path <- function(id) file.path(root,"data/gwas",if(id==component)"ses" else "flt","common",id,"gwas",paste0(id,".gz"))
raw <- file.path(root,"data/gwas/ses/raw",if(component=="cog") "GCST90011875_buildGRCh37.tsv.gz" else "GCST90011874_buildGRCh37.tsv.gz")
blocks <- file.path(project,"reference/lava/ref/blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
# Raw file is rsID-sorted. Read all of it even for --pilot. Use only MAF and
# separately labelled build-37 coordinates. MAF cannot be used as EAF.
add_maf <- function(d,qc){
 f <- fread(raw,select=c("variant_id","chromosome","base_pair_location",if(component=="cog") "standard_error",
                         "effect_allele","other_allele","MAF"))
 setnames(f,c("SNP","CHR37","BP37",if(component=="cog") "raw_se","A","B","MAF1"))
 if(pilot) f <- f[SNP %chin% d$SNP]
 f <- f[!duplicated(SNP) & !duplicated(SNP,fromLast=TRUE)]
 i <- match(d$SNP,f$SNP)
 qc(component,"matched_unique_raw_id",sum(!is.na(i)))
 # Confirm the raw GWAS matches the harmonised Cog file before using its MAF.
 if(component=="cog"){
 matched_se <- abs(d$SE-f$raw_se[i]) <= 1e-5*d$SE
 qc(component,"matching_raw_se",sum(matched_se,na.rm=TRUE))
 if(!isTRUE(mean(matched_se,na.rm=TRUE)>.99))stop("Cog raw SE mismatch; check accession")
 }
 a <- f$A[i]
 b <- f$B[i]
 ca <- chartr("ACGT","TGCA",a)
 cb <- chartr("ACGT","TGCA",b)
 ok <- with(d,CHR==f$CHR37[i] & ((EA==a&NEA==b)|(EA==b&NEA==a)|
                                 (EA==ca&NEA==cb)|(EA==cb&NEA==ca)))
 d[,':='(MAF1=f$MAF1[i],CHR37=f$CHR37[i],BP37=f$BP37[i])]
 d <- d[which(ok)]
 qc(component,"matched_raw_chr_alleles",nrow(d))
 d[is.finite(MAF1) & MAF1>=maf & MAF1<=0.5]
}
# 参考原项目 SNP 质控。先去掉所有重复 rsID，再排除回文和低频 SNP。
read_gwas <- function(id,qc){
 f <- path(id)
 stopifnot(readLines(paste0(f,".grch"),n=1,warn=FALSE)=="38")
 d <- fread(f,select=c("SNP","CHR","POS","EA","NEA","EAF","BETA","SE","P"),
            nrows=if(pilot) 150000L else Inf)
 qc(id,"read",nrow(d))
 d <- d[CHR %in% 1:22 & POS>0 & is.finite(POS) & grepl("^rs[0-9]+$",SNP)]
 d <- d[!duplicated(SNP)&!duplicated(SNP,fromLast=TRUE)]
 qc(id,"unique_autosomal_rsid",nrow(d))
 d <- d[EA %chin% c("A","T","C","G") & NEA %chin% c("A","T","C","G") &
   EA!=NEA & !paste0(EA,NEA) %chin% c("AT","TA","CG","GC") &
   is.finite(BETA)&is.finite(SE)&SE>0&is.finite(P)&P>=0&P<=1]
 qc(id,"valid_nonpalindromic",nrow(d))
 if(id==component) d <- add_maf(d,qc) else d <- d[is.finite(EAF)&EAF>=maf&EAF<=1-maf]
 qc(id,"maf",nrow(d))
 if(!nrow(d)) stop(id,": no valid common SNPs; check input and allele frequencies")
 d
}
align <- function(a,b,qc){
 d <- merge(a,b,by=c("SNP","CHR","POS"),suffixes=c("1","2"),sort=FALSE)
 qc("pair","shared_id_position",nrow(d))
 ce <- chartr("ACGT","TGCA",d$EA2)
 cn <- chartr("ACGT","TGCA",d$NEA2)
 same <- with(d,(EA1==EA2&NEA1==NEA2)|(EA1==ce&NEA1==cn))
 rev2 <- with(d,(EA1==NEA2&NEA1==EA2)|(EA1==cn&NEA1==ce))
 d[,flip2:=rev2]
 d <- d[same|rev2]
 qc("pair","alleles_aligned",nrow(d))
 d[flip2==TRUE,':='(BETA2=-BETA2,EAF2=1-EAF2)]
 d[,c("EA2","NEA2"):=NULL]
 setnames(d,c("EA1","NEA1"),c("EA","NEA"))
 d[,':='(Z1=BETA1/SE1,Z2=BETA2/SE2)]
 qc("pair","flag_abs_maf_diff_gt_0.2",sum(abs(d$MAF1-pmin(d$EAF2,1-d$EAF2))>.2))
 d
}
# 和原实现相同的双侧 Bessel 积分，合并左右尾并用指数缩放防止溢出。
# |Z1 Z2| 唯一决定同一组内的 p；默认对非候选值插值，近阈值与候选全部重新积分。
test_p <- function(z1,z2,v,r){
 scale <- 1-r^2
 density <- function(x) besselK(x/scale,0,expon.scaled=TRUE)*
   (exp(-x/(1+r))+exp(-x/(1-r)))/(pi*sqrt(scale))
 tailp <- function(t){
   if(t==0) return(1)
   if(t<.2){
     # K0 在 0 处有对数奇点。x=t*u^4 使被积函数在端点趋于 0。
     smooth <- function(u){
       x <- t*u^4
       y <- numeric(length(u))
       ok <- x>0
       y[ok] <- 4*t*u[ok]^3*density(x[ok])
       y
     }
     return(1-integrate(smooth,0,1,rel.tol=1e-9,abs.tol=1e-14,subdivisions=400L)$value)
   }
   integrate(density,t,Inf,rel.tol=1e-9,abs.tol=1e-90,subdivisions=400L)$value
 }
 single <- function(t)tailp(t/sqrt(v[1]))+tailp(t/sqrt(v[2]))-tailp(t)
 t <- abs(z1*z2)
 if(exact) p <- vapply(t,single,numeric(1)) else {
   grid <- seq(log(1e-10),log(max_z2+1),length.out=2501)
   vals <- vapply(exp(grid),single,numeric(1))
   stopifnot(all(is.finite(vals)&vals>0))
   p <- exp(splinefun(grid,log(vals),method="natural")(log(pmax(t,1e-10))))
   redo <- which(p<=2*suggestive | t<1e-10)
   p[redo] <- vapply(t[redo],single,numeric(1))
 }
 stopifnot(all(is.finite(p)&p>0))
 # 对照原项目内嵌的 PLACO 0.2.0，涵盖显著性边界。
 check <- c(.05,.4,1,3,7,12,15,18,20)
 oracle <- vapply(check,function(x){
   if(classic) impl$env$placo(c(x,1),v,AbsTol=1e-16)$p.placo else
     impl$env$placo.plus(c(x,1),v,r,AbsTol=1e-16)$p.placo.plus
 },numeric(1))
 observed <- if(exact)vapply(check,single,numeric(1)) else exp(splinefun(grid,log(vals),method="natural")(log(check)))
 err <- max(abs(observed/oracle-1))
 if(!is.finite(err)||err>1e-5)stop("PLACO numerical validation failed: ",err)
 list(p=pmin(1,p),error=err)
}
# Physical block labels only. Never use local correlation estimates from edu.
annotate <- function(h){
 loc <- fread(blocks)
 setnames(loc,"CHR","CHR37")
 loc[h,on=.(CHR37,START<=BP37,STOP>=BP37),
     .(SNP=i.SNP,CHR38=i.CHR,POS38=i.POS,P_PLACO=i.P_PLACO,CHR37=i.CHR37,BP37=i.BP37,LOC)]
}
# Lazily read component once. Replay the same QC counts for each beverage.
get_component <- local({
 cached <- NULL
 counts <- list()
 function(qc){
   if(is.null(cached)){
     cached <<- read_gwas(component,function(label,step,n){
       counts[[length(counts)+1L]] <<- list(label,step,n)
       qc(label,step,n)
     })
   } else for(entry in counts) do.call(qc,entry)
   cached
 }
})
run_pair <- function(id){
 prefix <- file.path(out,paste0(component,"__",id))
 file <- function(tag)paste0(prefix,"_",tag)
 files <- c(path(component),path(id))
 files <- c(files,paste0(files,".grch"),raw,blocks)
 if(!all(file.exists(files))) stop("Missing input: ",paste(files[!file.exists(files)],collapse=", "))
 stamp <- list(files=files,size=file.size(files),time=as.numeric(file.mtime(files)),
   code=tools::md5sum(c(helper,file.path(project,"scripts/07_placo.R"))),exact=exact,method=method,pilot=pilot)
 marker <- file("completed.rds")
 required <- file(c("all.tsv.gz","hits.tsv","gws.tsv","blocks37.tsv","summary.tsv","qc.tsv","FUMA.txt.gz","extreme.tsv.gz"))
 if(!"--redo"%in%args && all(file.exists(required)) && file.exists(marker) &&
    identical(readRDS(marker),stamp))return(fread(file("summary.tsv")))
 if(file.exists(marker))stopifnot(file.remove(marker))
 logs <- list()
 qc <- function(label,step,n){
   logs[[length(logs)+1L]] <<- data.table(label,step,n)
   message(label," ",step," ",n)
   fwrite(rbindlist(logs),file("qc.tsv"),sep="\t")
 }
 a <- get_component(qc)
 b <- read_gwas(id,qc)
 d <- align(a,b,qc)
 rm(a,b);gc()
 extreme <- d$Z1^2>max_z2|d$Z2^2>max_z2
 fwrite(d[extreme],file("extreme.tsv.gz"),sep="\t")
 d <- d[!extreme]
 qc("pair","tested",nrow(d))
 if(nrow(d)<if(pilot)1000 else 100000)stop("Insufficient coverage; inspect QC")
 u <- 2*pnorm(-abs(d$Z1))>=null_p
 w <- 2*pnorm(-abs(d$Z2))>=null_p
 stopifnot(sum(u&w)>1000)
 # var.placo 排除两边均显著者，cor.pearson 只使用两边均不显著者。
 v <- c(var(d$Z1[u|w]),var(d$Z2[u|w]))
 rho <- cor(d$Z1[u&w],d$Z2[u&w])
 stopifnot(all(is.finite(v)&v>0),is.finite(rho),abs(rho)<1)
 ans <- test_p(d$Z1,d$Z2,v,if(classic)0 else rho)
 d[,':='(P_PLACO=ans$p,T_PLACO=Z1*Z2,direction=sign(Z1*Z2))]
 fwrite(d,file("all.tsv.gz"),sep="\t")
 fwrite(d[,.(SNP,P=P_PLACO)],file("FUMA.txt.gz"),sep="\t")
 h <- d[P_PLACO<suggestive][order(P_PLACO)]
 fwrite(h,file("hits.tsv"),sep="\t")
 fwrite(h[P_PLACO<gws],file("gws.tsv"),sep="\t")
 ann <- annotate(h)
 stopifnot(nrow(ann)==nrow(h))
 fwrite(ann,file("blocks37.tsv"),sep="\t")
 s <- data.table(trait1=component,trait2=id,label=unname(traits[id]),method,pilot,exact,
   n_tested=nrow(d),n_null=sum(u&w),var1=v[1],var2=v[2],rho_null=rho,max_rel_error=ans$error,
   n_suggestive=nrow(h),n_gws=sum(h$P_PLACO<gws),n_strict=sum(h$P_PLACO<strict),
   n_primary=if(id %in% primary)sum(h$P_PLACO<gws/length(primary)) else NA_integer_,
   n_suggestive_mapped=sum(!is.na(ann$LOC)))
 if(component=="cog") s[,n_four_pairs:=sum(h$P_PLACO<gws/4)]
 fwrite(s,file("summary.tsv"),sep="\t")
 saveRDS(stamp,marker)
 s
}
results <- tryCatch(rbindlist(lapply(ids,function(id){
 gc()
 message(component," x ",id," [",method,", ",if(pilot)"pilot" else "full","]")
 run_pair(id)
})),finally=setDTthreads(old_threads))
fwrite(results[trait2 %in% primary],file.path(out,"summary.tsv"),sep="\t")
if("--six" %in% args) fwrite(results,file.path(out,"summary_six.tsv"),sep="\t")
message("Results: ",out)
print(results)
})
}
}
