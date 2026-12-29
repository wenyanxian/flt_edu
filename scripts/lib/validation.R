source("scripts/lib/ldsc.R",local=TRUE,encoding="UTF-8")
win <- .Platform$OS.type=="windows"
ana <- file.path(project,"analysis")
prev <- file.path(ana,"02_joint/genomicsem")
manifest <- fread(file.path(prev,"inputs.tsv"))
old <- setNames(manifest$path,manifest$id)
old[] <- local_inputs(old)
targets <- c("G738","G855","G740","G741","G857","G858")
save5 <- function(x,name)fwrite(x,file.path(dest,paste0(name,".tsv")),sep="\t",na="NA")
# Retain only the dimensions needed for each contrast. Never smooth an invalid matrix.
finish5 <- function(rows,file){
 x <- rbindlist(rows,fill=TRUE)
 x[,':='(lo=estimate-1.96*se,hi=estimate+1.96*se,p=2*pnorm(-abs(estimate/se)))]
 x[,q:=p.adjust(p,"BH"),by=.(panel,family)]
 save5(x,file)
 print(x[,.N,by=.(panel,status)])
 invisible(x)
}
check5 <- function(f,tr){
 stopifnot(identical(colnames(f$S),tr),isSymmetric(unname(f$S),tol=1e-7),
   all(dim(f$V)==sum(lower.tri(f$S,diag=TRUE))),all(is.finite(f$V)),all(is.finite(f$S)))
}
# input files for old traits come directly from s5_1. New files use the same prepare().
fit5 <- function(files,key){
 nm <- names(files)
 stopifnot(!anyDuplicated(nm),all(file.exists(files)))
 paths <- normalizePath(files,winslash="/",mustWork=TRUE)
 stamp <- data.table(trait=nm,path=paths,bytes=file.size(paths),mtime=as.numeric(file.mtime(paths)))
 cache <- file.path(dest,paste0(key,".rds"))
 if(file.exists(cache)&&Sys.getenv("FLT_REBUILD")!="1"){
   f <- readRDS(cache)
   if(identical(as.data.frame(f$input5),as.data.frame(stamp))){
     check5(f,nm);return(f)
   }
 }
 save5(stamp,paste0(key,"_inputs"))
 fun <- engine()
 na <- rep(NA_real_,length(nm))
 f <- fun(traits=unname(paths),sample.prev=na,population.prev=na,ld=ld,wld=ld,
     trait.names=nm,stand=FALSE,n.blocks=200,ldsc.log=file.path(dest,key))
 check5(f,nm)
 f$input5 <- stamp
 saveRDS(f,cache)
 f
}
# Effects of removing the genetic projection of z from both traits
partial5 <- function(R,x,y,z){
 if(!length(z))return(R[x,y])
 B <- R[c(x,y),z,drop=FALSE]
 cov2cor(R[c(x,y),c(x,y)]-B%*%solve(R[z,z,drop=FALSE],t(B)))[1,2]
}
new5 <- function(tr){
 ref <- fread(hm,select=c("SNP","A1","A2"))
 stopifnot(!anyDuplicated(ref$SNP))
 files <- setNames(character(length(tr)),tr)
 for(i in tr){
   if(i%in%names(old))files[i] <- old[[i]] else {
     files[i] <- prepare(i,ref,if(startsWith(i,"G"))"flt" else "ses")
     gc()
   }
 }
 files
}
init5 <- function(path){
 dir.create(file.path(path,"inputs"),showWarnings=FALSE,recursive=TRUE)
 writeLines(capture.output(sessionInfo()),file.path(path,"sessionInfo.txt"))
}

external5 <- function(traits){
 # Independent cohorts cannot be established from an intercept; document each source.
 spec <- fread(Sys.getenv("FLT_EXTERNAL_MANIFEST",file.path(ana,"14_bitter/decomposition","external.tsv")),colClasses="character")
 stopifnot(all(c("trait","path","source","ancestry","overlap","direction")%in%names(spec)),
   !anyDuplicated(spec$trait),all(spec$trait%in%c("edu_ext",traits)),"edu_ext"%in%spec$trait,
   all(spec$direction=="aligned"),all(spec$ancestry=="EUR"),all(nzchar(spec$source)),
   !anyNA(spec),all(spec$overlap%in%c("none_documented","unknown","overlap")))
 files <- c(edu_ext=NA_character_,new5(setdiff(traits,spec$trait)))
 ref <- fread(hm,select=c("SNP","A1","A2"))
 for(i in seq_len(nrow(spec))){
  path <- spec$path[i]
  v <- fread(path,select=c("SNP","N","A1","A2","Z"))
  j <- match(v$SNP,ref$SNP)
  stopifnot(all(c("SNP","N","A1","A2","Z")%in%names(v)),nrow(v)>=200000,
    !anyNA(j),!anyDuplicated(v$SNP),all(is.finite(v$Z)),all(is.finite(v$N)&v$N>0),
    all(v$A1==ref$A1[j]&v$A2==ref$A2[j]))
  files[spec$trait[i]] <- path
 }
 stopifnot(!anyDuplicated(normalizePath(files,mustWork=TRUE)),
    !tools::md5sum(files[1])[[1]]%in%unname(tools::md5sum(old["edu"])))
 save5(spec,"sources")
 files[c("edu_ext",traits)]
}
