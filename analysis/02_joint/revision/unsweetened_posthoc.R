# Post hoc paired contrasts using the same GenomicSEM vech convention as 02_joint.R.
# Run from the analysis directory. Rg difference is signed, not absolute.
f <- readRDS("02_joint/genomicsem/ldsc_S_V.rds")
S <- f$S
L <- lower.tri(S,diag=TRUE)
calc <- function(x){
 M <- S; M[L] <- x; M[upper.tri(M)] <- t(M)[upper.tri(M)]
 R <- cov2cor(M); rownames(R) <- colnames(R)
 delta <- function(id) unname(R[id,"noncog"]-R[id,"cog"])
 a <- delta("G741"); b <- delta("G740"); c1 <- delta("G858"); d <- delta("G857")
 c(coffee_U=a,tea_U=c1,coffee_U_minus_S=a-b,tea_U_minus_S=c1-d,
   tea_minus_coffee_U=c1-a,tea_minus_coffee_DID=(c1-d)-(a-b))
}
x <- S[L];est <- calc(x)
J <- sapply(seq_along(x),function(i){h<-0*x;h[i]<-1e-7;(calc(x+h)-calc(x-h))/2e-7})
se <- sqrt(diag(J%*%f$V%*%t(J)))
stopifnot(max(abs(est[1:2]-c(.160166673,.283034327)))<1e-6,max(abs(se[1:2]-c(.049622771,.055975595)))<1e-6)
p <- 2*pnorm(-abs(est/se))
tab <- data.frame(test=names(est),estimate=est,se,lo=est-1.96*se,hi=est+1.96*se,p,Holm_posthoc4=c(NA,NA,p.adjust(p[3:6],"holm")))
print(tab,digits=4,row.names=FALSE)
write.csv(tab,"02_joint/revision/unsweetened_posthoc.csv",row.names=FALSE)

