local({
source("scripts/lib/validation.R",local=TRUE,encoding="UTF-8")
# FLT_COG_MODE=main (existing S,V), alternative (UKB), external (HM3 manifest).
mode <- Sys.getenv("FLT_COG_MODE","main")
stopifnot(mode%in%c("main","alternative","external"))
dest <- out <- file.path(ana,if(mode=="main") "02_joint" else "14_bitter","decomposition",mode)
init5(dest)
traits <- c("cog","noncog",targets)
if(mode=="main"){
 f <- readRDS(file.path(prev,"ldsc_S_V.rds"))
 check5(f,manifest$id)
 exposures <- "edu"
}else if(mode=="alternative"){
 exposures <- c("edu_age","edu_degree")
 if("--reuse"%in%commandArgs(TRUE)){
   f <- readRDS(file.path(dest,"ukb_alternatives.rds"))
   check5(f,c(exposures,traits))
 } else f <- fit5(new5(c(exposures,traits)),"ukb_alternatives")
}else{
 exposures <- "edu_ext"
 files <- external5(traits)
 f <- fit5(files,"external")
}
S <- f$S;R <- cov2cor(S);rownames(R) <- colnames(R)
parts <- c("cog","noncog")
rows <- list();qc <- list()
for(x in exposures)for(y in targets){
 xyz <- c(x,y,parts)
 A <- R[xyz,xyz]
 e <- eigen(A,symmetric=TRUE,only.values=TRUE)$values
 w <- solve(A[parts,parts],A[parts,x])
 left <- 1-sum(w*A[parts,x])
 qc[[length(qc)+1L]] <- data.table(panel=x,trait=y,min_eigen=min(e),
   condition=if(min(e)>0)max(e)/min(e) else Inf,cog_noncog=A["cog","noncog"],
   residual_var_education=left,near_dependency=left<.05||min(e)<.01,
   beta_cog=w[1],beta_noncog=w[2])
 # Direct signed contrasts require only the drink and both components.
 # Preserve the original phenotype orientation for signed contrasts.
 functions <- list(
  rg_cog=function(B)B[y,"cog"],
  rg_noncog=function(B)B[y,"noncog"],
  signed_direct=function(B)(B[y,"noncog"]-B[y,"cog"]),
  raw=function(B)B[x,y],
  adjust_cog=function(B)partial5(B,x,y,"cog"),
  adjust_noncog=function(B)partial5(B,x,y,"noncog"),
  signed_partial_difference=function(B)(partial5(B,x,y,"cog")-partial5(B,x,y,"noncog")),
  projection_cog=function(B)solve(B[parts,parts],B[parts,x])[1]*B["cog",y],
  projection_noncog=function(B)solve(B[parts,parts],B[parts,x])[2]*B["noncog",y],
  residual_cov=function(B)B[x,y]-sum(solve(B[parts,parts],B[parts,x])*B[parts,y]),
  signed_projection_diff=function(B){
    u <- solve(B[parts,parts],B[parts,x])*B[parts,y]
    (u[2]-u[1])
  })
 for(k in names(functions)){
   independent_x <- k%in%c("rg_cog","rg_noncog","signed_direct")
   if(independent_x&&x!=exposures[1])next
   need <- switch(k,rg_cog=c(y,"cog"),rg_noncog=c(y,"noncog"),signed_direct=c(y,parts),
     raw=c(x,y),adjust_cog=c(x,y,"cog"),adjust_noncog=c(x,y,"noncog"),xyz)
   t <- test_fun(f,need,functions[[k]])
   rows[[length(rows)+1L]] <- cbind(data.table(panel=if(independent_x)"components_only" else x,
     trait=y,family=k),t)
 }
}
save5(rbindlist(qc),"dependency_qc")
ans <- finish5(rows,"decomposition")
print(ans[family%in%c("signed_direct","signed_partial_difference"),.(panel,trait,estimate,se,q,status)])
# No EA residual correlation after conditioning jointly on Cog and NonCog:
# the denominator is almost zero by construction.
if(mode=="main"){
 prior <- fread(file.path(prev,"conditional_rg.tsv"))
 for(i in parts){
  z <- merge(ans[family==paste0("adjust_",i)],prior[metric=="conditional_rg"&model==i],by="trait")
  stopifnot(nrow(z)==6,max(abs(z$estimate.x-z$estimate.y))<1e-6,max(abs(z$se.x-z$se.y))<1e-6)
 }
}
})
