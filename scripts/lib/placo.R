load_placo <- function() {
  env <- new.env(parent = globalenv())
  evalq({
    message("====================================================================")
    message("                  PLACO v0.2.0 is loaded")
    message("====================================================================")
    message("If you use this software, please cite:")
    message("")
    message("Original PLACO paper -->")
    message("Ray and Chatterjee (2020) A powerful method for pleiotropic analysis")
    message("    under composite null hypothesis identifies novel shared")
    message("    loci between type 2 diabetes and prostate cancer.")
    message("    PLoS Genetics 16(12): e1009218")
    message("")
    message("PLACO+ paper -->")
    message("Park and Ray (2025+) A robust pleiotropy method with")
    message("    applications to lipid traits and to inflammatory bowel")
    message("    disease subtypes with sample overlap. Submitted.")
    message("")
    message("**See https://github.com/RayDebashree/PLACO for updated citations")
    message("--------------------------------------------------------------------")
    message("")
    .pdfx<-function(x) besselK(x=abs(x),nu=0)/pi
    .p.bessel<-function(z, varz, AbsTol=1e-13){
    	p1 <- 2*as.double(integrate(Vectorize(.pdfx), abs(z[1]*z[2]/sqrt(varz[1])), Inf, abs.tol=AbsTol)$value)
    	p2 <- 2*as.double(integrate(Vectorize(.pdfx), abs(z[1]*z[2]/sqrt(varz[2])), Inf, abs.tol=AbsTol)$value)
    	p0 <- 2*as.double(integrate(Vectorize(.pdfx), abs(z[1]*z[2]), Inf, abs.tol=AbsTol)$value)
    	pval.compnull <- p1 + p2 - p0
    	return(pval.compnull)
    }
    .pdfx.cor<-function(x, corz){ 
      f1 <- besselK(x=(abs(x)/(1-corz^2)), nu=0)
      f2 <- exp(corz*x/(1-corz^2))/(pi*sqrt(1-corz^2))
      y<-f1*f2
      for(i in 1:length(y)){
        if(f1[i]==0){ y[i]<-0 }else{ y[i] <- f1[i]*f2[i] }
      }
      return(y)}
    .p.bessel.cor<-function(z, varz, corz, AbsTol=1e-13){
      p1 <- as.double(integrate(Vectorize(.pdfx.cor), abs(z[1]*z[2]/sqrt(varz[1])), Inf, corz=corz, abs.tol=AbsTol)$value + integrate(Vectorize(.pdfx.cor), -Inf, -abs(z[1]*z[2]/sqrt(varz[1])), corz=corz, abs.tol=AbsTol)$value)
      p2 <- as.double(integrate(Vectorize(.pdfx.cor), abs(z[1]*z[2]/sqrt(varz[2])), Inf, corz=corz, abs.tol=AbsTol)$value + integrate(Vectorize(.pdfx.cor), -Inf, -abs(z[1]*z[2]/sqrt(varz[2])), corz=corz, abs.tol=AbsTol)$value)
      p0 <- as.double(integrate(Vectorize(.pdfx.cor), abs(z[1]*z[2]), Inf, corz=corz, abs.tol=AbsTol)$value + integrate(Vectorize(.pdfx.cor), -Inf, -abs(z[1]*z[2]), corz=corz, abs.tol=AbsTol)$value)
      pval.compnull <- p1 + p2 - p0
      return(pval.compnull)
    }
    var.placo<-function(Z.matrix, P.matrix, p.threshold=1e-4){
      k<-ncol(Z.matrix)
      if(k!=2) stop("This method is meant for 2 traits only. Columns correspond to traits.")
      ZP<-cbind(Z.matrix,P.matrix)
      ZP<-na.omit(ZP)
      rows.alt<-which(ZP[,3]<p.threshold & ZP[,4]<p.threshold)
      if(length(rows.alt)>0){
        ZP<-ZP[-rows.alt,]
        if(nrow(ZP)==0) stop(paste("No 'null' variant left at p-value threshold",p.threshold))
        if(nrow(ZP)<30) warning(paste("Too few 'null' variants at p-value threshold",p.threshold))
      }
      varz<-diag(var(ZP[,c(1,2)]))
      return(varz)
    }
    cor.pearson<-function(Z.matrix, P.matrix, p.threshold=1e-4, returnMatrix=TRUE){
      k <- ncol(Z.matrix)
      if(k!=2) stop("This method is meant for 2 traits only.")
        row.exclude <- which( apply(P.matrix, MARGIN = 1, function(x) any(x < p.threshold)) == TRUE )
        if(length(row.exclude)>0) Z.matrix<-Z.matrix[-row.exclude,]
      R <- cor(Z.matrix)
      if(isTRUE(returnMatrix)){ return(R) }else{ return(R[1,2]) }
    }
    placo <- function(Z, VarZ, AbsTol=.Machine$double.eps^0.8){
       k <- length(Z)		
       if(k!=2) stop("This method is meant for 2 traits only.")
       if(length(VarZ)!=k) stop("Provide variance estimates for 2 traits as obtained using var.placo() function.")
       pvalue.b = .p.bessel(z=Z, varz=VarZ, AbsTol=AbsTol)
       return(list(T.placo=prod(Z), p.placo=pvalue.b))
    }
    placo.plus <- function(Z, VarZ, CorZ, AbsTol=.Machine$double.eps^0.8){
      k <- length(Z)		
      if(k!=2) stop("This method is meant for 2 traits only.")
      if(length(VarZ)!=k) stop("Provide variance estimates for 2 traits as obtained using var.placo() function.")
      if(is.matrix(CorZ)) stop("CorZ is estimated correlation parameter (scalar), not a matrix. Use cor.pearson() function with returnMatrix=FALSE to obtain it.")
      if(CorZ < -1 | CorZ > 1) stop("Estimated correlation parameter (CorZ) must be between -1 and 1. Use cor.pearson() function to obtain it.")
      pvalue.b = .p.bessel.cor(z=Z, varz=VarZ, corz=CorZ, AbsTol=AbsTol)
      return(list(T.placo.plus=prod(Z), p.placo.plus=pvalue.b))
    }
  }, envir = env)
  stopifnot(is.function(env$placo), is.function(env$placo.plus), is.function(env$var.placo))
  message("PLACO functions ready (embedded offline version; no download).")
  list(env = env, source_md5 = "ca5b88d24031f02ba9c8f217f52621aa",
       url = "https://github.com/RayDebashree/PLACO/blob/3ba3cae1d323ad117fb4540e620bcefa79f70663/PLACO_v0.2.0.R")
}
