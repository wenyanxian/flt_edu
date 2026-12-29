# 网站上传文件准备 | RStudio Source
if (Sys.getenv("FLT_WORKER") != "08_export") {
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
  run_step("08_export")
} else {

# 直接使用 07 的六个 PLACO+ 文件在 FUMA 内运行 MAGMA。
# SMR --------------------------------------------------
# SMR Portal: five separate genome-wide GWAS. No PLACO statistics.
local({
 suppressPackageStartupMessages({library(data.table);library(R.utils)})
 source("scripts/lib/paths.R",local=TRUE,encoding="UTF-8")
 out <- file.path(project,"analysis/08_export/SMR_input")
 dir.create(out,recursive=TRUE,showWarnings=FALSE)
 # Reference A1 frequencies are proxies, not study EAF. Do not use unsigned GWAS MAF.
 reference <- function(){
   ref <- rbindlist(lapply(1:22,function(k){
     f <- file.path(root,"data/ldref/ldsc/1000G/1000G_Phase3_frq",sprintf("1000G.EUR.QC.%d.frq",k))
     x <- fread(f,nThread=4)
     stopifnot(all(x$CHR==k))
     x[MAF>0 & MAF<=.5 & NCHROBS>0,.(CHR,SNP,R1=A1,R2=A2,F=MAF)]
   }))
   ref[!duplicated(SNP)&!duplicated(SNP,fromLast=TRUE)]
 }
 convert <- function(id,ref=NULL){
   proxy <- !is.null(ref)
   src <- file.path(root,"data/gwas",if(proxy || id=="edu")"ses" else "flt","common",id,"gwas",paste0(id,".gz"))
   message("Reading ",src)
   cols <- c(SNP="SNP",CHR="CHR",A1="EA",A2="NEA",freq="EAF",b="BETA",se="SE",p="P",n="N")
   d <- fread(src,select=unname(cols),nThread=4)
   setnames(d,unname(cols),names(cols))
   total <- nrow(d)
   d <- d[CHR %in% 1:22 & grepl("^rs[0-9]+$",SNP) & grepl("^[ACGT]+$",A1) &
     grepl("^[ACGT]+$",A2) & A1!=A2 & is.finite(b) & is.finite(se) & se>0 & is.finite(p) & p>=0 & p<=1]
   d <- unique(d)
   dup <- unique(d$SNP[duplicated(d$SNP)])
   d <- d[!SNP %chin% dup]
   before <- nrow(d)
   ambiguous <- 0L
   if(proxy){
     stopifnot(all(is.na(d$freq)),all(is.na(d$n)))
     keep <- !paste0(d$A1,d$A2) %chin% c("AT","TA","GC","CG")
     ambiguous <- sum(!keep)
     d <- d[keep]
     i <- ref[d,on=.(CHR,SNP),which=TRUE]
     a <- ref$R1[i]; z <- ref$R2[i]
     ca <- chartr("ACGT","TGCA",a); cz <- chartr("ACGT","TGCA",z)
     same <- with(d,(A1==a & A2==z)|(A1==ca & A2==cz))
     flip <- with(d,(A1==z & A2==a)|(A1==cz & A2==ca))
     f <- ref$F[i]
     d[,freq:=NULL]
     d[,freq:=fifelse(same,f,1-f)]
     d <- d[which(xor(same,flip))]
     stopifnot(nrow(d)>1e6)
   } else {
     stopifnot(all(d$n==c(edu=765283,G741=158240,G858=158072)[[id]]))
     d <- d[is.finite(freq)&freq>0&freq<1]
   }
   stopifnot(all(d$freq>0 & d$freq<1),uniqueN(d$CHR)==22,!anyDuplicated(d$SNP))
   d[,CHR:=NULL]
   setcolorder(d,c("SNP","A1","A2","freq","b","se","p","n"))
   name <- paste0(id,if(proxy)"_1000G_EUR_proxy" else "",".txt.gz")
   dest <- file.path(out,name)
   fwrite(d,dest,sep="\t",quote=FALSE,na="NA",compress="gzip",compressLevel=2,nThread=4)
   con <- gzfile(dest,"rt")
   stopifnot(identical(readLines(con,1),paste(names(d),collapse="\t")))
   close(con)
   message(name,": ",nrow(d))
   data.table(id,file=name,input_rows=total,conflicting_ids=length(dup),before_freq=before,
     palindromic_removed=ambiguous,other_freq_excluded=before-ambiguous-nrow(d),
     written=nrow(d),freq_source=if(proxy)"1000G_EUR_proxy" else "GWAS",missing_n=sum(is.na(d$n)))
 }
 qc <- list()
 for(id in c("edu","G741","G858","cog","noncog")){
   gc()
   if(id=="cog") eur <- reference()
   qc[[id]] <- if(id %in% c("cog","noncog")) convert(id,eur) else convert(id)
   fwrite(rbindlist(qc),file.path(out,"qc.tsv"),sep="\t")
 }
 print(rbindlist(qc))
})
}
