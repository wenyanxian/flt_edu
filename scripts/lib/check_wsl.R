.libPaths(c("reference/lava/lib-wsl",.libPaths()))
library(LAVA)
stopifnot(nrow(read.loci("reference/lava/ref/blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile"))==2495,
          nzchar(Sys.which("tabix")),nzchar(Sys.which("python3")))
print(packageVersion("LAVA"))
stopifnot(requireNamespace("keep",quietly=TRUE),requireNamespace("matrixsampling",quietly=TRUE))
