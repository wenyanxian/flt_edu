source("scripts/lib/paths.R",local=TRUE,encoding="UTF-8")
message("Project: ",project," | Root: ",dir0)
for(f in list.files("scripts",pattern="[.]R$",full.names=TRUE,recursive=TRUE))parse(f,encoding="UTF-8")
pkgs <- c("data.table","R.utils","GenomicSEM","HDL","numDeriv","TwoSampleMR","openxlsx","MRlap","dplyr","readxl","ukbjobs","ordinal","sandwich","coloc")
versions <- vapply(pkgs,function(p)as.character(packageVersion(p)),character(1))
print(versions)
ids <- c("edu","cog","noncog","G738","G740","G741","G855","G857","G858")
files <- file.path(dir0,"data/gwas",ifelse(grepl("^G",ids),"flt","ses"),"common",ids,"gwas",paste0(ids,".gz"))
for(f in files){
 stopifnot(readLines(paste0(f,".grch"),n=1,warn=FALSE)=="38")
 h <- local({con <- gzfile(f,"rt");on.exit(close(con));strsplit(readLines(con,n=1),"\t")[[1]]})
 stopifnot(all(c("SNP","CHR","POS","EA","NEA","BETA","SE","EAF","N","P")%in%h))
}
deps <- c(file.path(dir0,"data/ldref/ldsc/hm3/w_hm3.snplist"),file.path(dir0,"data/ldref/hdl/UKB_imputed_SVD_eigen99_extraction"),
Sys.getenv("PLINK_BIN",file.path(dir0,if(.Platform$OS.type=="windows") "software/windows/plink/plink.exe" else "software/linux/plink/plink")),file.path(dir0,"data/ldref/opengwas/1kg.v3/EUR.bed"),file.path(dir0,"files/flt.xlsx"),
file.path(dir0,"data/phe/ukb/phe/Rdata/all.rds"),file.path(dir0,"data/phe/ukb/phe/Rdata/flt.rds"),file.path(dir0,"data/phe/ukb/phe/rap/job.tab.gz"),
paste0("reference/lava/ref/EUR_HM3.",c("bed","bim","fam")),
"reference/lava/grch38/aligned_blocks.csv","scripts/lib/ldsc_fallback.R","scripts/lib/BWMR_updated.R")
print(deps[!file.exists(deps)])
stopifnot(all(file.exists(deps)),nzchar(Sys.which(if(.Platform$OS.type=="windows") "python" else "python3")))
write.csv(data.frame(package=pkgs,version=versions),"logs/R_packages.csv",row.names=FALSE)
cat("R preflight OK\n")
