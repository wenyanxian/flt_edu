# 候选区域共定位 | RStudio Source
if (Sys.getenv("FLT_WORKER") != "12_coloc") {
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
  run_step("12_coloc")
} else {

local({
library(data.table)
an <- "analysis"
save4 <- function(x,name,dir)fwrite(x,file.path(dir,paste0(name,".tsv")),sep="\t",na="NA")
clean4 <- function(d){
  d <- d[grepl("^rs[0-9]+$",SNP)&EA%chin%c("A","G","C","T")&NEA%chin%c("A","G","C","T")&
       EA!=NEA&!paste0(EA,NEA)%chin%c("AT","TA","GC","CG") & is.finite(BETA)&is.finite(SE)&SE>0 &
       (is.na(EAF)|(EAF>=.01 & EAF<=.99))]
  d[!duplicated(SNP)&!duplicated(SNP,fromLast=TRUE)]
}
align4 <- function(a,b){
 h <- merge(a,b,by=c("SNP","CHR","POS"),suffixes=c("1","2"),sort=FALSE)
 ce <- chartr("ACGT","TGCA",h$EA2);cn <- chartr("ACGT","TGCA",h$NEA2)
 same <- with(h,(EA1==EA2&NEA1==NEA2)|(EA1==ce&NEA1==cn))
 rev <- with(h,(EA1==NEA2&NEA1==EA2)|(EA1==cn&NEA1==ce))
 h[,flip:=rev]
 h <- h[same|rev]
 h[flip==TRUE,':='(BETA2=-BETA2,EAF2=1-EAF2)]
 h[is.na(EAF1)|is.na(EAF2)|abs(EAF1-EAF2)<=.2]
}
sd4 <- function(d){
  fixed <- data.table(id=character(),sdY_est=numeric())
  sd <- setNames(rep(1,length(d)),names(d))
  sd[fixed$id] <- fixed$sdY_est
  for(id in intersect(c("G741","G858","edu"),names(d))){
    x <- d[[id]][is.finite(N)&is.finite(EAF)]
    sd[id] <- sqrt(sum(2*x$N*x$EAF*(1-x$EAF)/x$SE^2)/sum(1/x$SE^4))
  }
  sd
}
test4 <- function(h,x,y,sx,sy){
 n <- nrow(h)
 if(n<100)return(data.table(nsnp=n,status="low_coverage"))
 # Symmetric effect priors; ABF needs beta and varbeta, no imputed frequencies.
 ds <- function(j,s)list(snp=h$SNP,type="quant",sdY=as.numeric(s),
      beta=h[[paste0("BETA",j)]],varbeta=h[[paste0("SE",j)]]^2)
 pri <- min(1e-4,1/(n+1))
 invisible(capture.output(f <- withCallingHandlers(suppressMessages(coloc::coloc.abf(ds(1,sx),ds(2,sy),
   p1=pri,p2=pri,p12=1e-5)),warning=function(w)if(grepl("minimum p value",conditionMessage(w)))invokeRestart("muffleWarning"))))
 p <- as.numeric(f$summary[paste0("PP.H",0:4,".abf")])
 stopifnot(abs(sum(p)-1)<1e-6)
 # Only H4's unnormalised weight changes when varying p12 in coloc.abf.
 sens <- function(k) k*p[5]/(sum(p[1:4])+k*p[5])
 pp <- f$results$SNP.PP.H4
 best <- f$results$snp[which.max(pp)]
 j <- match(best,h$SNP)
 data.table(status="ok",nsnp=n,H0=p[1],H1=p[2],H2=p[3],H3=p[4],H4=p[5],
  H4_5e6=sens(.5),H4_1e6=sens(.1),top=best,pos38=h$POS[j],EA=h$EA1[j],
  beta1=h$BETA1[j],beta2=h$BETA2[j],conditional_pp=max(pp),
  min_p1=2*pnorm(-max(abs(h$BETA1/h$SE1))),min_p2=2*pnorm(-max(abs(h$BETA2/h$SE2))),
  n_freq_checked=sum(is.finite(h$EAF1)&is.finite(h$EAF2)),sd1=unname(sx),sd2=unname(sy))
}

dest <- file.path(an,"12_coloc/four")
raw <- file.path(dest,"raw")
traits <- c("edu","cog","noncog","G741","G858")
genes <- c(NEGR1=1,TMEM161B=5,MEF2C=5,FAM76B=11,CEP57=11,MTMR2=11)
data <- lapply(setNames(traits,traits),function(id){
 x <- fread(file.path(raw,paste0(id,".tsv")),header=FALSE,col.names=c("SNP","CHR","POS","EA","NEA","EAF","N","BETA","SE","P","LOG10P"))
 x[,EAF:=as.numeric(EAF)]
 clean4(x)
})
sds <- sd4(data)
sds[names(genes)] <- 1
blocks <- fread("reference/lava/grch38/aligned_blocks.csv")
for(g in names(genes)){
 k <- genes[[g]]
 b <- blocks[CHR37==k & CHR38==as.character(k) & strand=="+"][order(START37)]
 q <- fread(file.path(raw,paste0(g,if(k==11|g=="MEF2C")".blood.tsv" else ".txt")),na.strings=c("NA","nan"))
 stopifnot(uniqueN(q$Probe)==1)
 q <- q[Chr==k,.(SNP,CHR=Chr,EA=A1,NEA=A2,EAF=as.numeric(Freq),SRC=BP,BETA=b,SE)]
 q[,i:=findInterval(SRC,b$START37)]
 q <- q[i>0][SRC<=b$STOP37[i]]
 q[,POS:=SRC-b$START37[i]+b$START38[i]]
 data[[g]] <- clean4(q)
}
res <- list()
for(k in c(1,5,6,11)){
 pairs <- combn(traits,2,simplify=FALSE)
 for(g in names(genes)[genes==k])for(t in traits)pairs <- c(pairs,list(c(t,g)))
 for(pair in pairs){
  a <- pair[1]; z <- pair[2]
  x <- data[[a]][CHR==k]; y <- data[[z]][CHR==k]
  h <- align4(x,y)
  stopifnot(nrow(h)>100)
  fit <- function(m) test4(h,a,z,sds[a]*ifelse(a%in%c("noncog","cog"),m,1),sds[z]*ifelse(z%in%c("G741","G858","edu"),1,m))
  r <- fit(1)
  res[[length(res)+1]] <- cbind(data.table(chr=k,a=a,b=z,source=if(z%in%traits)"GWAS" else if(k==11|z=="MEF2C")"eQTLGen" else "BrainMeta",
     n1=nrow(x),n2=nrow(y),H4_half=fit(.5)$H4,H4_double=fit(2)$H4,rs11740532="rs11740532"%chin%h$SNP),r)
 }
}
v <- rbindlist(res)
stopifnot(nrow(v)==70)
save4(v,"results",dest)
print(v[,.(chr,a,b,nsnp,H3=round(H3,3),H4=round(H4,3),strict=round(H4_1e6,3),top)])
})
}
