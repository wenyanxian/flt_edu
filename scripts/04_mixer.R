# 多基因共享（MiXeR） | RStudio Source
# Source 只做格式转换。之后在控制台运行下列命令。
# run_step("04_mixer_check")
# 全量模式和分窗口模式二选一，不能同时启动。
# run_step("04_mixer_uni")  # 全量，各表型内并发 3 个重复
# 分窗口模式：每个独立 R 会话先 Source 00_run.R，再选一行运行。最多同时 3 个。
# run_step("04_mixer_uni", y="edu")
# run_step("04_mixer_uni", y="cog")
# run_step("04_mixer_uni", y="noncog")
# run_step("04_mixer_uni", y="G741")
# run_step("04_mixer_uni", y="G858")
# run_step("04_mixer_report")  # 所有窗口结束后刷新总表，不重跑模型
# run_step("04_mixer_status")  # progress during an active run
# 检查单性状拟合后运行 run_step("04_mixer_bi")。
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
run_step("04_mixer_prep")
