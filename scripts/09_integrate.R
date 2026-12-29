# PLACO+ leadP=1e-5；按 params.config 识别六个解压目录，匹配 07 的 *_hits.tsv。
# 需五份 SMR；LAVA 可选。输出 review_1e5/ 和 lead_lava.tsv。
# FUMA与SMR结果整合 | RStudio Source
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
run_step("09_integrate")
