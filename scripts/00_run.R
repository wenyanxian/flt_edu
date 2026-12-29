# RStudio 中可直接 Source 任一编号分析脚本，也可在这里选中下面的命令分段运行。


# 1. 当前文稿的全局相关和配对差异
# run_step("01_rg")
# run_step("02_joint")

# 2. 六组 PLACO+、准备网站输入。按 analysis/08_export/upload.tsv 手动提交。
# run_step("07_placo", "08_export")

# 3. 等网站期间可跑双向 MR 和 UKB
# run_step("05_uvmr")
# run_step("06_mrlap")  # 可先于 05，也可在另一个 R 会话并行运行
# run_step("mr_compare") # 可选，两项完成后仅合并结果
# run_step("13_paper")       # 当前文稿，跳过 MRI
# run_step("13_individual")  # 完整个体分析，含 MRI
# run_step("13_profiles")  # 复用 13 的基础结果，重跑摄入和行为分析及绘图
# run_step("13_mri")       # 仅 MRI 分析与绘图
# run_step("13_anatomy")  # 参考图谱，需 MRI 绘图环境
# run_step("13_mri_plots") # 仅重画 MRI 图
# run_step("13_plots")     # 仅重新绘图

# 4. 网站返回后，解压目录见 README.md
# run_step("09_integrate", "10_phewas")
# run_step("11_magma")
# run_step("16_region5q14")  # 07 PLACO+, tabix, PLINK 1.9 and EUR LD reference
# run_step("15_enrichment")  # 09 和 11 完成后

# 5. 保留的探索性分析，当前文稿未使用
# run_step("03_lava")  # 可选绘图见 scripts/fig_lava.R
# run_step("04_mixer_prep")
# run_step("04_mixer_check")
# run_step("04_mixer_uni")
# 查看单性状拟合后决定是否执行下一行
# run_step("04_mixer_bi")
# run_step("12_coloc")
# run_step("14_bitter")

# 以下为运行环境和任务调度。Source 本文件只加载函数。
# RStudio: Source 本文件，然后运行 run_step("check")
# run_step("check") or run_step("01_rg","02_joint") etc. Source alone never launches jobs.
# 定位当前脚本所在的 scripts 目录，优先使用 Source 传入的文件名。
.flt_scripts <- local({
  src <- unlist(lapply(rev(sys.frames()), function(e) e[["ofile"]]), use.names=FALSE)
  cli <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
  dirs <- c(dirname(c(src,cli,character())), getwd(), file.path(getwd(),"scripts"))
  ok <- dirs[file.exists(file.path(dirs,"00_run.R"))]
  if (!length(ok)) stop("请保存脚本并用 Source 运行，或先将工作目录设为 flt_edu。")
  normalizePath(ok[1], winslash="/", mustWork=TRUE)
})
edu_root <- dirname(.flt_scripts)
dir0 <- sub("/$","",dirname(dirname(edu_root)))
message("Project: ",edu_root,"\nData: ",file.path(dir0,"data"))
steps <- c("check","01_rg","02_joint","03_lava","04_mixer_status","04_mixer_report","04_mixer_check","04_mixer_prep","04_mixer_uni","04_mixer_bi",
           "05_uvmr","06_mrlap","mr_compare","07_placo","08_export","09_integrate","10_phewas","10_local",
           "11_magma","12_coloc","13_individual","13_paper","14_bitter","15_enrichment","16_region5q14","13_profiles","13_plots","13_mri","13_mri_plots","13_anatomy")
run_step <- function(..., y=c("edu","cog","noncog")){
 stages <- unlist(list(...))
 if(!length(stages)) stages <- "check"
 single_mixer <- "04_mixer_uni" %in% stages && !missing(y)
 if (single_mixer) {
   if (!is.character(y) || length(y)!=1L || !y %in% c("edu","cog","noncog","G741","G858"))
     stop("MiXeR 单窗口只选一个表型：edu、cog、noncog、G741 或 G858。全部运行请省略 y。")
   if (any(stages %in% c("01_rg","05_uvmr","06_mrlap","07_placo")))
     stop("请分开调用 MiXeR 和其他带 y 参数的分析。")
 }
 stopifnot(all(stages %in% steps),length(y)>0,single_mixer || all(y %in% c("edu","cog","noncog")))
 win <- .Platform$OS.type=="windows"
 wd <- setwd(edu_root); on.exit(setwd(wd))
 dir.create("logs",showWarnings=FALSE,recursive=TRUE)
 if(any(stages!="check")) dir.create("analysis",showWarnings=FALSE,recursive=TRUE)
 launch <- function(cmd,args,tag,env=character()){
   log <- file.path("logs",paste0(format(Sys.time(),"%Y%m%d_%H%M%S"),"_",tag,".log"))
   message("Running ",tag," -> ",log)
   code <- system2(cmd,args,env=env,stdout=log,stderr=log)
   if(code!=0){
     message(paste(tail(readLines(log,warn=FALSE),14),collapse="\n"))
     stop("Failed: ",tag,". See ",log)
   }
 }
 R <- function(f,...,id="edu",extra=character(),tag=NULL){
  # Use a clean process to keep project options and working directories isolated.
  vars <- c(FLT_WORKER=f,LC_ALL=if(win) "English_United States.utf8" else "C.UTF-8",EDU_TRAIT=id,FLT_ROOT=dir0,FLT_PROJECT=edu_root,FLT_OUT=paste0(edu_root,"/analysis/02_joint/specificity"),
    FLT_MODE="full",FLT_JOINT="full",FLT_COG_MODE="main",PLACO_TRAITS="G741 G858",extra)
  vars <- vars[!duplicated(names(vars),fromLast=TRUE)]
  prev <- setNames(Sys.getenv(names(vars),unset=NA_character_),names(vars))
  on.exit({Sys.unsetenv(names(vars));if(any(!is.na(prev)))do.call(Sys.setenv,as.list(prev[!is.na(prev)]))})
  do.call(Sys.setenv,as.list(vars))
  launch(file.path(R.home("bin"),if(win) "Rscript.exe" else "Rscript"),c("--vanilla",paste0("scripts/",f,".R"),...),if(!is.null(tag)) tag else paste0(basename(f),"_",id,"_",vars["FLT_COG_MODE"]))
 }
 py <- function(f,...) launch(if(win) "python" else "python3",c("-X","utf8",paste0("scripts/lib/",f,".py"),...),f)
 linux <- function(tag,...){
   cmd <- paste(...,collapse=" ")
   if(win) launch("wsl.exe",c("--cd",shQuote(edu_root),"-e","bash","-c",shQuote(cmd)),tag)
   else launch("bash",c("-c",shQuote(cmd)),tag)
 }
 need <- function(files){
   missing <- files[!file.exists(files)]
   if(length(missing))stop("Missing:\n",paste(missing,collapse="\n"))
 }
 for(stage in stages){
  message("=== ",stage," ===")
  switch(stage,
   check={
    R("lib/check")
    linux("wsl_check","Rscript scripts/lib/check_wsl.R && MIXER_OUT=logs/mixer_check bash scripts/lib/mixer.sh check")
   },
   "01_rg"={for(i in y)R("01_rg",id=i);if(length(unique(y))==3)py("rg_summary","global")},
   "02_joint"={
    dir.create("analysis/02_joint/tables",showWarnings=FALSE,recursive=TRUE)
    R("02_joint")
   },
   "03_lava"={
    need("analysis/02_joint/genomicsem/ldsc_S_V.rds")
    linux("lava","FLT_WORKER=03_lava Rscript scripts/03_lava.R")
    py("rg_summary","lava")
   },
   "04_mixer_status"={
     for (trait in c("edu","cog","noncog","G858","G741")) {
       folder <- file.path("analysis/04_mixer/full",trait)
       count <- function(stage) {
         prefix <- file.path(folder,paste0(trait,".",stage,".rep",1:20))
         sum(file.exists(paste0(prefix,".ok")) & file.exists(paste0(prefix,".json")))
       }
       message(sprintf("%-8s fit %2d/20   test %2d/20",trait,count("fit"),count("test")))
     }
   },
   "04_mixer_check"=linux("mixer_check","bash scripts/lib/mixer.sh check"),
   "04_mixer_prep"=linux("mixer_prep","bash scripts/lib/mixer.sh prep"),
   "04_mixer_report"=linux("mixer_report","bash scripts/lib/mixer.sh report"),
   "04_mixer_uni"={
     if(single_mixer) {
       linux(paste0("mixer_uni_",y,"_",Sys.getpid()),"python3 -u scripts/lib/mixer.py uni --threads 10 --jobs 1 --single",unname(y))
     } else linux("mixer_uni","MIXER_JOBS=3 MIXER_THREADS=10 bash scripts/lib/mixer.sh uni")
   },
   "04_mixer_bi"=linux("mixer_bi","MIXER_THREADS=24 bash scripts/lib/mixer.sh bi"),
   "05_uvmr"={for(i in y)R("05_uvmr",id=i);if(length(unique(y))==3)py("mr_summary","uvmr")},
   "06_mrlap"={for(i in y)R("06_mrlap",id=i);if(length(unique(y))==3)R("06_mrlap","--summary",tag="06_mrlap_summary")},
   "mr_compare"=py("mr_summary","compare"),
   "07_placo"={
    for(i in y) R("07_placo",id=i)
    if(length(unique(y))==3)py("portal","placo")
   },
   "08_export"={R("08_export");py("portal","manifest")},
   "09_integrate"={py("portal","match");py("integrate")},
   "10_phewas"=R("10_phewas"),
   "10_local"=linux("phewas","python3 scripts/lib/phewas.py"),
   "11_magma"=py("magma"),
   "12_coloc"={linux("extract","bash scripts/lib/extract.sh");py("blood");R("12_coloc")},
   "13_individual"=R("13_individual"),
   "13_paper"=R("13_individual","--paper",tag="13_paper"),
   "14_bitter"=R("14_bitter"),
   "13_mri"=R("13_individual","--mri",tag="13_mri"),
   "13_anatomy"={
     need("analysis/13_individual/mri/mri_results.csv")
     python <- Sys.getenv("FLT_MRI_PYTHON",unset="")
     if(!nzchar(python)){
       local_py <- file.path(Sys.getenv("USERPROFILE"),"conda_envs/ai/python.exe")
       python <- if(win && file.exists(local_py))local_py else if(win)"python" else "python3"
     }
     launch(python,c("-X","utf8","scripts/lib/mri_anatomy.py"),"13_anatomy")
   },
   "13_mri_plots"=R("13_individual","--mri-plots",tag="13_mri_plots"),
   "13_profiles"=R("13_individual","--profiles",tag="13_profiles"),
   "13_plots"=R("13_individual","--plots",tag="13_plots"),
   "15_enrichment"=R("15_enrichment"),
   "16_region5q14"=R("16_region5q14",tag="16_region5q14")
  )
  message("Finished ",stage)
 }
 invisible(stages)
}
if(sys.nframe()==0L)run_step(commandArgs(TRUE))
