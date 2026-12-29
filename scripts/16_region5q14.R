# 5q14.3 regional associations and allele-aligned GWAS effects
if (Sys.getenv("FLT_WORKER") != "16_region5q14") {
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
  run_step("16_region5q14")
} else {

source("scripts/lib/paths.R",local=TRUE,encoding="UTF-8")
library(data.table)
setDTthreads(4)
out=file.path(project,"analysis/16_region5q14")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
win=.Platform$OS.type=="windows"
plink=Sys.getenv("PLINK19",unset=file.path(dir0,"software/windows/plink/plink.exe"))
if(!win || !file.exists(plink)) plink=Sys.getenv("PLINK19",unset=Sys.which("plink"))
stopifnot(nzchar(plink),file.exists(plink))
ref=c("rs6452792","rs10061788","rs72771860")
writeLines(ref,file.path(out,"leads.txt"))
ldref=file.path(dir0,"data/ldref/opengwas/1kg.v3/EUR")
args=c("--bfile",shQuote(ldref),"--chr","5","--from-bp","87300000","--to-bp","88300000",
       "--ld-snp-list",shQuote(file.path(out,"leads.txt")),"--ld-window","99999",
       "--ld-window-kb","1200","--ld-window-r2","0","--r2","--out",shQuote(file.path(out,"eur")))
stopifnot(system2(plink,args)==0)
# Tabix queries use GRCh38. Only effect alleles, never trait signs, are harmonised.
query=function(id){
 f=file.path(dir0,"data/gwas",if(startsWith(id,"G"))"flt" else "ses","common",id,"gwas",paste0(id,".gz"))
 stopifnot(file.exists(f),any(grepl("38",readLines(paste0(f,".grch"),warn=FALSE))))
 use_wsl=win && !nzchar(Sys.which("tabix"))
 if(use_wsl) f=paste0("/mnt/",tolower(substr(f,1,1)),substring(f,3))
 lines=system2(if(use_wsl)"wsl.exe" else "tabix",
   c(if(use_wsl)c("-e","tabix"),shQuote(f),"5:88497027-88497027","5:88673046-88673046"),stdout=TRUE)
 z=grep("^(rs6452792|rs6882046)\t",lines,value=TRUE)
 stopifnot(is.null(attr(lines,"status")),length(z)==2L)
 paste(id,z,sep="\t")
}
raw=unlist(lapply(c("noncog","cog","G741","G740","G858","G857","G738","G855"),query))
writeLines(raw,file.path(out,"allele_raw.tsv"))
# Stream PLACO+ so that only a small slice needs to be held in memory.
extract=function(group,id){
 src=file.path(project,"analysis/07_placo",group,"PLACOplus/full",paste0(group,"__",id,"_all.tsv.gz"))
 message("Extracting ",src)
 con=gzfile(src,"rt")
 on.exit(close(con))
 header=readLines(con,1L)
 rows=list()
 repeat{
   lines=readLines(con,100000L)
   if(!length(lines))break
   hits=lines[grepl("\t5\t8",lines,fixed=TRUE,useBytes=TRUE)]
   if(length(hits))rows[[length(rows)+1L]]=hits
 }
 t=fread(text=c(header,unlist(rows)),sep="\t",header=TRUE,na.strings=c("","NA"))
 t=t[CHR==5 & CHR37==5 & between(BP37,87300000,88300000)]
 stopifnot(nrow(t)>0,!anyDuplicated(t$SNP))
 fwrite(t,file.path(out,paste0(if(group=="cog")"cog_" else "",id,".tsv")),sep="\t")
}
for(group in c("noncog","cog"))for(id in c("G741","G858"))extract(group,id)
setwd(out)
a=read.delim("G741.tsv"); b=read.delim("G858.tsv"); c1=read.delim("cog_G741.tsv"); d=read.delim("cog_G858.tsv")
for(t in list(a,b,c1,d)){print(c(n=nrow(t),hits=sum(t$P_PLACO<5e-8),min=t$SNP[which.min(t$P_PLACO)],p=min(t$P_PLACO)))}
stopifnot(all(sapply(list(b,c1,d),function(t)setequal(a$SNP,t$SNP))))
align=function(t){t=t[match(a$SNP,t$SNP),];stopifnot(all(t$EA==a$EA),all(t$NEA==a$NEA));t}
b=align(b);c1=align(c1);d=align(d)
p=cbind(NCoffee=a$P_PLACO,NTea=b$P_PLACO,CCoffee=c1$P_PLACO,CTea=d$P_PLACO)
tab=data.frame(a[,c("SNP","BP37","EA","NEA")],NonCog_P=a$P1,Cog_P=c1$P1,Coffee_P=a$P2,Tea_P=b$P2,p)
write.csv(tab,"compare.csv",row.names=FALSE)
# Use the SNP order and alleles checked above for the regional table.
stopifnot(all(a$P1==b$P1))
d=read.table("eur.ld",header=TRUE)
ii=match(ref,a$SNP)
r=d[d$SNP_A==ref[1],];ld=r$R2[match(a$SNP,r$SNP_B)]
stopifnot(all(is.finite(ld)),all(ld>=0 & ld<=1),!anyNA(ii))
p=cbind(NonCogEA=a$P1,Coffee=a$P2,Tea=b$P2,PLACO_coffee=a$P_PLACO,PLACO_tea=b$P_PLACO)
write.csv(data.frame(a[,c("SNP","BP37","EA","NEA")],ld,p,beta_N=a$BETA1,beta_C=a$BETA2,beta_T=b$BETA2),"region.csv",row.names=F)
write.csv(subset(d,SNP_B%in%ref & BP_A<BP_B),"lead_ld.csv",row.names=F)
# Eight GWAS traits for each of the two selected variants.
d=read.delim("allele_raw.tsv",header=FALSE,col.names=c("id","snp","chr","pos38","original_EA","original_NEA","original_EAF","N","original_beta","se","p","logp"))
stopifnot(all(table(d$id,d$snp)==1),nrow(d)==16,all(d$chr==5),all(paste0(d$original_EA,d$original_NEA)%in%c("AG","GA")))
d$EA=ifelse(d$snp=="rs6452792","G","A")
d$NEA=ifelse(d$EA=="G","A","G")
d$beta=with(d,original_beta*ifelse(EA==original_EA,1,-1))
d$lo=d$beta-1.96*d$se; d$hi=d$beta+1.96*d$se
labs=c(noncog="NonCogEA",cog="CogEA",G741="Unsweetened coffee",G740="Sweetened coffee",G858="Unsweetened tea",G857="Sweetened tea",G738="Coffee difference",G855="Tea difference")
d$trait=labs[d$id]
stopifnot(setequal(d$id,names(labs)),setequal(d$snp,c("rs6452792","rs6882046")))
# Preserve original GWAS phenotype coding. Only align the effect allele.
d$definition=ifelse(d$id=="G738","Sweetened coffee minus unsweetened coffee",
             ifelse(d$id=="G855","Sweetened tea minus unsweetened tea",d$trait))
d$original_lo=d$original_beta-1.96*d$se
d$original_hi=d$original_beta+1.96*d$se
stopifnot(all(ifelse(d$EA==d$original_EA,d$beta,-d$beta)==d$original_beta))
d$holm16=p.adjust(d$p,"holm")
write.csv(d,"allele_effects.csv",row.names=FALSE)
print(d[,c("id","snp","beta","lo","hi","p","holm16")],digits=4)

message("Saved ",out)
}
