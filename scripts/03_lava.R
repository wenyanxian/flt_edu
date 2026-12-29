# 局部遗传相关（LAVA） | RStudio Source
if (Sys.getenv("FLT_WORKER") != "03_lava") {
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
  run_step("03_lava")
} else {

Sys.setenv(OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1")
suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
args <- commandArgs(TRUE)
if(any(!args %in% c("--pilot","--check","--redo"))) stop("参数仅支持 --pilot --check --redo")
pilot <- "--pilot" %in% args
source("scripts/lib/paths.R",local=TRUE,encoding="UTF-8")
base <- file.path(project,"analysis/03_lava")
if(.Platform$OS.type!="windows") .libPaths(c(file.path(project,"reference/lava/lib-wsl"),.libPaths()))
if(!requireNamespace("LAVA",quietly=TRUE)) stop("缺少 LAVA，请使用已配置的 WSL 运行")
s2 <- file.path(project,"analysis/02_joint/genomicsem")
out <- file.path(base,if(pilot)"pilot" else "full")
ref <- file.path(project,"reference/lava/ref/EUR_HM3")
locfile <- file.path(project,"reference/lava/ref/blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile")
traits <- c(G741="coffee_without_sugar",G858="tea_without_sugar")
components <- c("edu","noncog","cog")
ids <- c(components,names(traits))
fitfile <- file.path(s2,"ldsc_S_V.rds")
manifest <- file.path(s2,"inputs.tsv")
if(!file.exists(fitfile)||!file.exists(manifest)||file.mtime(fitfile)<file.mtime(manifest))
 stop("请等待 s5_1 完成。需要同一轮的 inputs.tsv 与 ldsc_S_V.rds：",s2)
m <- fread(manifest)
fit <- readRDS(fitfile)
stopifnot(identical(m$id,colnames(fit$S)),!anyDuplicated(m$id),all(ids %in% m$id),
          all(dim(fit$I)==c(nrow(m),nrow(m))))
I <- fit$I
dimnames(I) <- list(m$id,m$id)
paths <- setNames(m$path,m$id)[ids]
paths[] <- local_inputs(paths)
stopifnot(all(basename(paths)==paste0(c("ses","ses","ses",rep("flt",length(traits))),"__",ids,".sumstats.gz")))
refs <- c(paste0(ref,c(".bed",".bim",".fam")),locfile)
for(f in c(paths,refs)) if(!file.exists(f)||file.size(f)==0) stop("缺少文件：",f)
if(any(file.mtime(paths)>file.mtime(fitfile))){
 if(!pilot) stop("输入在 LDSC 之后被更新，请重新运行 s5_1")
 warning("试跑输入已刷新，旧截距仅用于接口测试，不能解读试跑数值")
}
loci <- LAVA::read.loci(locfile)
stopifnot(nrow(loci)==2495L,!anyDuplicated(loci$LOC),all(loci$START<=loci$STOP))
cutoff <- .05/nrow(loci)
if(pilot) loci <- loci[loci$LOC %in% c(848,849,1367),]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
message("LAVA ",packageVersion("LAVA")," | ",nrow(loci)," loci × ",length(traits)*length(components),
        " pairs | univariate p < ",signif(cutoff,5))
# 每个局部只使用一对表型。diff 为加糖减无糖，不翻转符号。
one <- function(i,input,id){
 L <- loci[i,,drop=FALSE]
 set.seed(100000L*as.integer(sub("G","",id))+L$LOC)
 x <- data.table(component=component,LOC=L$LOC,CHR=L$CHR,START=L$START,STOP=L$STOP,trait=id,label=unname(traits[id]),
   n_snps=NA_integer_,K=NA_integer_,h2_component=NA_real_,p_component=NA_real_,h2_flt=NA_real_,p_flt=NA_real_,
   eligible=FALSE,rho=NA_real_,rho_lower=NA_real_,rho_upper=NA_real_,p=NA_real_,status="no_locus",detail="")
 tryCatch({
   obj <- LAVA::process.locus(L,input)
   if(is.null(obj))return(x)
   x[,':='(n_snps=as.integer(obj$n.snps),K=as.integer(obj$K))]
   u <- LAVA::run.univ(obj)
   if(is.null(u)||!all(c(component,id)%in%u$phen))return(x[,status:="missing_phenotype"])
   u <- u[match(c(component,id),u$phen),]
   x[,':='(h2_component=u$h2.obs[1],p_component=u$p[1],h2_flt=u$h2.obs[2],p_flt=u$p[2])]
   if(any(!is.finite(u$p)))return(x[,status:="invalid_univ"])
   if(any(u$p>=cutoff))return(x[,status:="screened_out"])
   x[,eligible:=TRUE]
   b <- LAVA::run.bivar(obj,phenos=c(component,id),CIs=TRUE)
   if(is.null(b)||nrow(b)!=1L)return(x[,status:="no_bivar"])
   x[,':='(rho=b$rho,rho_lower=b$rho.lower,rho_upper=b$rho.upper,p=b$p)]
   x[,status:=if(is.finite(p)&&p>=0&&p<=1&&is.finite(rho)) "ok" else "invalid_bivar"]
   x
 },error=function(e) x[,':='(status="error",detail=conditionMessage(e))])
}
pair <- function(id){
 nm <- c(component,id)
 d <- file.path(out,component,id)
 dir.create(d,recursive=TRUE,showWarnings=FALSE)
 mat <- I[nm,nm,drop=FALSE]
 stopifnot(all(is.finite(mat)),isSymmetric(mat),all(diag(mat)>0))
 overlap <- cov2cor(mat)
 if(abs(overlap[1,2])>=1)stop("无效 LDSC 截距矩阵：",id)
 info <- file.path(d,"input.info")
 ov <- file.path(d,"overlap.txt")
 write.table(data.frame(phenotype=nm,cases=NA_integer_,controls=NA_integer_,filename=unname(paths[nm])),
             info,row.names=FALSE,quote=TRUE,sep="\t")
 write.table(overlap,ov,quote=FALSE,sep="\t")
 message(id," | overlap r = ",signif(overlap[1,2],4))
 if("--check"%in%args)return(NULL)
 ff <- c(paths[nm],refs,fitfile)
 stamp <- list(version=1L,lava=as.character(packageVersion("LAVA")),files=ff,size=file.size(ff),
   mtime=as.numeric(file.mtime(ff)),cutoff=cutoff,overlap=overlap,loci=loci$LOC)
 input <- LAVA::process.input(info,ov,ref)
 stopifnot(identical(as.character(input$info$phenotype),nm),length(input$analysis.snps)>200000L,
   max(abs(input$sample.overlap-overlap))<1e-7)
 message("Aligned SNPs: ",length(input$analysis.snps))
 bim <- input$reference$snp.info
 idx <- split(seq_len(nrow(bim)),bim$CHR)
 rows <- split(seq_along(input$analysis.snps),bim$CHR[match(input$analysis.snps,bim$SNP)])
 work <- function(ch){
   file <- file.path(d,sprintf("chr%02d.rds",ch))
   z <- if(file.exists(file)&&!"--redo"%in%args)tryCatch(readRDS(file),error=function(e) NULL)
   if(is.null(z)||!identical(z$stamp,stamp)||any(z$tab$status=="error")){
     jj <- idx[[as.character(ch)]]
     ii <- rows[[as.character(ch)]]
     stopifnot(all(diff(jj)==1))
     prefix <- tempfile()
     bed <- base::file(paste0(ref,".bed"),"rb")
     header <- readBin(bed,"raw",3)
     stopifnot(identical(as.integer(header),c(108L,27L,1L)))
     stride <- ceiling(input$reference$sample.size/4)
     seek(bed,3+(jj[1]-1)*stride)
     buf <- readBin(bed,"raw",length(jj)*stride)
     close(bed)
     stopifnot(length(buf)==length(jj)*stride)
     writeBin(c(header,buf),paste0(prefix,".bed"))
     on.exit(unlink(paste0(prefix,".bed")))
     sub <- list2env(as.list(input))
     sub$reference <- list2env(as.list(input$reference))
     sub$reference$prefix <- prefix
     sub$reference$snp.info <- bim[jj,,drop=FALSE]
     sub$analysis.snps <- input$analysis.snps[ii]
     sub$sum.stats <- lapply(input$sum.stats,function(a)a[ii,,drop=FALSE])
     message(component," ",id," chr",ch)
     tab <- rbindlist(lapply(which(loci$CHR==ch),one,input=sub,id=id))
     if(ch==5){ gold <- one(match(849,loci$LOC),input,id);cmp <- all.equal(gold,tab[LOC==849],tolerance=1e-8); if(!isTRUE(cmp)){print(gold);print(tab);stop(paste(cmp,collapse=" "))}}
     if(all(tab$status=="error"))stop(id," chr",ch," 全部失败：",tab$detail[1])
     z <- list(stamp=stamp,tab=tab)
     saveRDS(z,file)
   }
   z$tab
 }
 pieces <- parallel::mclapply(unique(loci$CHR),work,mc.cores=as.integer(Sys.getenv("LAVA_CORES","9")),mc.preschedule=FALSE)
 for(chunk in pieces)if(!is.data.frame(chunk))stop(as.character(chunk))
 rbindlist(pieces)
}
ans <- list()
for(component in components)for(id in names(traits)){ans[[paste(component,id)]] <- pair(id);gc()}
if("--check"%in%args)quit(save="no")
res <- rbindlist(ans)
stopifnot(nrow(res)==nrow(loci)*length(traits)*length(components),!anyDuplicated(res,by=c("component","trait","LOC")))
res[,':='(p_bonf=NA_real_,q_bh=NA_real_,p_all_regions=NA_real_)]
if(!pilot && any(res$eligible)){
 n <- sum(res$eligible)
 res[status=="ok",':='(p_bonf=p.adjust(p,"bonferroni",n=n),q_bh=p.adjust(p,"BH",n=n),
                         p_all_regions=p.adjust(p,"bonferroni",n=nrow(res)))]
}
fwrite(res,file.path(out,"all_loci.csv"))
fwrite(res[eligible==TRUE][order(p,na.last=TRUE)],file.path(out,"bivariate.csv"))
fwrite(res[,.(regions=.N,univ_both=sum(eligible),tested=sum(status=="ok"),
  significant=sum(p_bonf<.05,na.rm=TRUE),errors=sum(status=="error"),
  unavailable=sum(!status%in%c("ok","screened_out"))),by=.(component,trait,label)],file.path(out,"summary.csv"))
if(!pilot)fwrite(res[!is.na(p_bonf)&p_bonf<.05][order(p)],file.path(out,"hits.csv"))
writeLines(c(paste("LAVA",packageVersion("LAVA")),paste("univ cutoff",cutoff),capture.output(sessionInfo())),
           file.path(out,"sessionInfo.txt"))
print(res[,.N,by=.(component,trait,status)])
if(any(res$status=="error"))stop("存在运行错误，请核对 all_loci.csv 的 detail 并重跑")
message("Saved: ",out)
}
