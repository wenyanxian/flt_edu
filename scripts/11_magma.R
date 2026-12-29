# 直接汇总 09_integrate/fuma_result 中六个 PLACO+ 任务的 MAGMA 文件，独立于 SMR。
# MAGMA基因、通路及组织富集 | RStudio Source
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
run_step("11_magma")
