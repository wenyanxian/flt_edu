# 当前文稿请在加载 00_run.R 后运行 run_step("13_paper")，跳过 MRI。
# 仅脑影像 run_step("13_mri")，仅重画 MRI 图 run_step("13_mri_plots")。
# UKB 个体分析 | Source 运行全部。已有基础结果时可用 run_step("13_profiles")，只重画图用 run_step("13_plots")。
if (Sys.getenv("FLT_WORKER") != "13_individual") {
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
  run_step("13_individual")
} else {

part <- commandArgs(trailingOnly=TRUE)
stopifnot(!length(part) || part %in% c("--paper","--profiles","--plots","--mri","--mri-plots"))
if (!any(part %in% c("--mri","--mri-plots"))) {
if (!length(part) || identical(part,"--paper")) {
# 数据准备 --------------------------------------------------
local({
library(dplyr)
library(readxl)
library(ukbjobs)

# 1. 路径与变量 -------------------------------------------------------------
source("scripts/lib/paths.R",local=TRUE,encoding="UTF-8")
indir <- file.path(dir0,"data/phe/ukb/phe")
flt_dictionary <- file.path(dir0,"files/flt.xlsx")
outdir <- file.path(project, "analysis/13_individual/data")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

source_map <- c(edu_age = "age_edu", edu_degree = "edu", occupation = "camsis", income = "inc", tdi = "tdi")
base_sources <- c("age", "sex", "ethnic.c", "center", "birth_year", "date_attend")
sensitivity_sources <- c("bmi", "smoke_status", "alcohol_status", "pa_met_tot")

# 2. 读取与合并：核对 ID；不因某项 SES 缺失而删除整个人 -----------------------
read_input <- function(file) {
  if (!file.exists(file)) stop("Missing input: ", file)
  x <- as.data.frame(readRDS(file))
  if (!"eid" %in% names(x)) stop("Missing eid: ", file)
  x$eid <- trimws(as.character(x$eid))
  if (anyNA(x$eid) || any(!nzchar(x$eid)) || anyDuplicated(x$eid))
    stop("Missing/duplicate eid: ", file)
  x
}
dat0 <- read_input(file.path(indir, "Rdata/all.rds"))

# 修正 CAMSIS：all.rds 提供 eid/sex；历史职业 a0 已被上游删除，需从原表补入。
# 不使用 all.rds 的 job_code 替代历史职业；不写入 ses.rds 或 all.rds。
job <- data.table::fread(file.path(indir, "rap/job.tab.gz"),
                        select = c("eid", "p22617_a0"), data.table = FALSE) %>%
  mutate(eid = as.character(eid))
stopifnot(!anyNA(job$eid), !anyDuplicated(job$eid))
job <- dat0 %>%
  transmute(eid, sex = case_when(
    as.character(sex) == "1" ~ "Male",
    as.character(sex) == "0" ~ "Female",
    TRUE ~ NA_character_
  )) %>%
  left_join(job, by = "eid", relationship = "one-to-one") %>%
  ukbjobs::add_occ_status(soc2000_var = "p22617_a0", sex_var = "sex")
stopifnot(!anyDuplicated(job$eid), nrow(job) == nrow(dat0))
camsis_new <- job$camsis[match(dat0$eid, job$eid)]
camsis_audit <- dat0 %>%
  transmute(sex, old = camsis, new = camsis_new) %>%
  group_by(sex) %>%
  summarise(n = n(), observed = sum(!is.na(new)),
            changed = sum(abs(new - old) > 1e-8, na.rm = TRUE),
            missing_changed = sum(is.na(new) != is.na(old)), .groups = "drop")
print(camsis_audit)
dat0$camsis <- camsis_new
rm(job, camsis_new)

flt <- read_input(file.path(indir, "Rdata/flt.rds"))
flt_vars <- read_excel(flt_dictionary, sheet = "Sheet5") %>% pull(name) %>% as.character()
num <- function(x) { y <- suppressWarnings(as.numeric(as.character(x))); y[!is.finite(y)] <- NA_real_; y }
stopifnot(all(vapply(flt[flt_vars], is.numeric, logical(1))))
flt <- flt %>% mutate(across(all_of(flt_vars), ~ replace(.x, !is.finite(.x), NA_real_)))
pc_vars <- grep("^PC[0-9]+$", names(dat0), value = TRUE)
source_audit <- data.frame(variable = unique(c(unname(source_map), base_sources, sensitivity_sources, paste0("PC", 1:10))))
source_audit$present <- source_audit$variable %in% names(dat0)
write.csv(source_audit, file.path(outdir, "source_audit.csv"), row.names = FALSE)

# 核心字段缺失时停止；可选字段缺失时提醒，不能默默减少调整变量。
required <- unique(c(unname(source_map), base_sources))
missing_required <- setdiff(required, names(dat0))
if (length(missing_required)) stop("缺少核心字段：", paste(missing_required, collapse = ", "))
missing_optional <- setdiff(c(sensitivity_sources, paste0("PC", 1:10)), names(dat0))
if (length(missing_optional)) warning("部分敏感性模型不可用，缺少：", paste(missing_optional, collapse = ", "))
for (v in intersect(missing_optional, sensitivity_sources)) dat0[[v]] <- NA_real_
keep <- unique(c("eid", unname(source_map), base_sources, sensitivity_sources, pc_vars))
if (length(intersect(setdiff(keep, "eid"), flt_vars))) stop("FLT and phenotype names overlap")
dat <- flt %>%
  select(eid, all_of(flt_vars), any_of("p20750")) %>%
  inner_join(dat0 %>% select(all_of(keep)), by = "eid", relationship = "one-to-one", na_matches = "never")
flow <- data.frame(step = c("all.rds", "flt.rds", "matched"), n = c(nrow(dat0), nrow(flt), nrow(dat)))
rm(dat0, flt)
if (!nrow(dat)) stop("No matched IDs")

# 3. 五项 SES：已有变量的分析编码，不重新提取 UKB 数据 -----------------------
# 教育年龄：Field 845 仅询问非大学毕业者，不用 edu.years 替代。
# https://biobank.ndph.ox.ac.uk/ukb/field.cgi?id=845
# 大学学位：从 edu 精确识别代码 1；兼容 phe.R 的 -7 -> 7；缺失不记为 0。
degree <- function(x) vapply(strsplit(ifelse(is.na(x), "", as.character(x)), "|", fixed = TRUE), function(z) {
  z <- trimws(z)
  if (!length(z) || any(!z %in% c(as.character(1:7), "-7"))) return(NA_integer_)
  if (any(z %in% c("7", "-7")) && length(z) > 1) return(NA_integer_)
  as.integer("1" %in% z)
}, integer(1))
# CAMSIS 已在本脚本读取阶段按 p22617_a0 和正确性别标签重新映射。
# a0 对应的工作经历仍需核实，不能直接称为当前职业地位。
dat <- dat %>% mutate(
  age = num(age),
  edu_degree = degree(edu),
  edu_age_raw = num(age_edu),
  edu_age = if_else(edu_degree == 0 & edu_age_raw >= 5 & edu_age_raw <= age,
                    edu_age_raw, NA_real_, missing = NA_real_),
  occupation = num(camsis),
  income = ordered(num(inc), levels = 1:5),
  tdi = num(tdi) # 越高越贫困，负值有效；不用 tdi.i。
)

# 4. 协变量与测量时间 -------------------------------------------------------
# age 保留原名以兼容后续代码，它是基线评估年龄，不是 FLT 问卷年龄。
regions <- list(
  London = c(11012, 11020, 11018),
  `North West` = c(11001, 11016, 10003, 11024, 11025, 11008),
  `North East` = c(11017, 11009, 11027),
  Yorkshire = c(11010, 11014),
  `West Midlands` = c(11021, 11006),
  `East Midlands` = 11013,
  `South East` = c(11002, 11007, 11026),
  `South West` = c(11011, 11028),
  Scotland = c(11005, 11004),
  Wales = c(11003, 11022, 11023)
)
# 将中心代码映射为地区；region 是评估中心地区的代理变量。
region_map <- setNames(rep(names(regions), lengths(regions)), unlist(regions, use.names = FALSE))
if (!"p20750" %in% names(dat)) dat$p20750 <- as.Date(NA)
dat <- dat %>% mutate(
  age_baseline = age,
  sex = factor(num(sex), 0:1, c("Female", "Male")),
  across(c(ethnic.c, center), factor),
  region = factor(unname(region_map[sub("^c", "", trimws(as.character(center)))]), levels = names(regions)),
  birth_year = num(birth_year),
  birth_cohort = factor(5 * floor(birth_year / 5)),
  across(all_of(c("bmi", "pa_met_tot", pc_vars)), num),
  across(c(smoke_status, alcohol_status), ~ factor(num(.x), levels = 0:2)),
  date_attend = as.Date(date_attend),
  date_flt = as.Date(p20750),
  flt_interval_years = as.numeric(date_flt - date_attend) / 365.25
)
unmapped <- dat %>% filter(!is.na(center), is.na(region)) %>% distinct(center) %>% pull(center)
if (length(unmapped)) warning("未映射的 center：", paste(unmapped, collapse = ", "))
center_region_audit <- dat %>% count(center, region, name = "n")
# 时间间隔仅用于描述和另行指定的敏感性分析，不自动加入基础模型。

# 5. 统一尺度：合并样本中各变量的非缺失值作为固定标准化参考 -------------------
# FLT 每增加 1 SD；连续结局用 SD 单位；二元/有序结局保持原编码。
# 保留原值；不做逆正态转换，不随结局或模型重新标准化。
scaling <- list()
for (v in c(flt_vars, "edu_age", "occupation", "tdi")) {
  x <- dat[[v]]; n <- sum(!is.na(x)); mu <- if (n) mean(x, na.rm = TRUE) else NA_real_
  s <- if (n > 1) sd(x, na.rm = TRUE) else NA_real_
  dat[[paste0(v, ".z")]] <- if (is.finite(s) && s > 0) (x - mu) / s else rep(NA_real_, length(x))
  scaling[[v]] <- data.frame(variable = v, n = n, mean = mu, sd = s)
}
scaling <- bind_rows(scaling)
# 6. 模型配置与样本量 -------------------------------------------------------
Ys <- names(source_map)
outcomes <- data.frame(outcome = Ys, model = c("linear", "logistic", "linear", "ordinal_logistic", "linear"),
                       analysis_variable = c("edu_age.z", "edu_degree", "occupation.z", "income", "tdi.z"),
                       direction = c("older leaving age", "university degree", "higher CAMSIS", "higher income", "more deprived"))
# Age and birth cohort are strongly linked. Base uses age; cohort is a separate
# sensitivity specification (replace age), not an automatic simultaneous adjustment.
covs.base <- c("age", "sex", "ethnic.c", "region")
model_covariates <- list(
  base = covs.base,
  cohort = c("birth_cohort", "sex", "ethnic.c", "region"),
  lifestyle = c(covs.base, "smoke_status", "alcohol_status", "pa_met_tot"),
  bmi = c(covs.base, "bmi")
)
# 健康模型：待明确疾病指标和测量时间后添加，BMI 不代表完整健康状态。
# 条件模型：待明确具体问题和因果图后添加，不默认互调全部 SES。
# Genetic sensitivity is only runnable if all requested PCs exist; no silent dropping.
model_covariates$genetic <- c(covs.base, paste0("PC", 1:10))
for (m in names(model_covariates)) {
  vv <- model_covariates[[m]]
  dat[[paste0("complete_", m)]] <- if (all(vv %in% names(dat))) complete.cases(dat[vv]) else rep(FALSE, nrow(dat))
}
# Per-pair sample sizes: availability != adequate power or a full-rank design matrix.
pair_counts <- bind_rows(lapply(seq_len(nrow(outcomes)), function(i) {
  y <- outcomes$analysis_variable[i]
  bind_rows(lapply(flt_vars, function(x) {
    observed <- !is.na(dat[[paste0(x, ".z")]]) & !is.na(dat[[y]])
    bind_rows(lapply(names(model_covariates), function(m) data.frame(
      exposure = x, outcome = outcomes$outcome[i], model = m,
      n = sum(observed & dat[[paste0("complete_", m)]]))))
  }))
}))
missingness <- bind_rows(lapply(unique(c(flt_vars, Ys, base_sources, "region", sensitivity_sources, pc_vars)), function(v) {
  x <- dat[[v]]
  data.frame(variable = v, n = length(x), missing = sum(is.na(x)), pct_missing = 100 * mean(is.na(x)))
}))
# 7. 保存：不插补；后续按每个 FLT × SES × 模型选择完整病例 --------------------
config <- list(flt_vars = flt_vars, Xs = paste0(flt_vars, ".z"), Ys = Ys, outcomes = outcomes,
               model_covariates = model_covariates, source_map = source_map, regions = regions,
               scaling_reference = "matched cohort; observed values per variable",
               primary_data_file = "dat.base.rds",
               notes = c("No imputation. Select complete cases per exposure/outcome/model.",
                         "Conditional SES models require a specific question/DAG; not prespecified here.",
                         "Check ordinal proportional odds during fitting; binary/ordinal report OR per SD FLT.",
                         "Continuous outcomes report SD outcome per SD FLT; raw outcomes retained.",
                         "Check rank/levels and nonlinear age during fitting.",
                         "Adult FLT cannot establish effects on prior education.",
                         "PC adjustment alone does not account for relatedness."))
saveRDS(dat, file.path(outdir, "dat.base.rds"))
saveRDS(config, file.path(outdir, "analysis_config.rds"))
for (nm in c("flow", "scaling", "outcomes", "pair_counts", "missingness", "center_region_audit"))
  write.csv(get(nm), file.path(outdir, paste0(nm, ".csv")), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo.txt"))
print(flow)
print(source_audit[!source_audit$present, ])
message("Saved: ", outdir, "; inspect source_audit.csv and pair_counts.csv before fitting.")
})
gc()

# 关联分析 --------------------------------------------------
local({
library(dplyr)
library(sandwich)
library(ordinal)

# 1. 路径与设置 -------------------------------------------------------------
source("scripts/lib/paths.R",local=TRUE,encoding="UTF-8")
indir <- file.path(project, "analysis/13_individual/data")
outdir <- file.path(project, "analysis/13_individual/association")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
models <- c("age_sex", "base")
# 其他可选模型：cohort、lifestyle、bmi、genetic、age_spline；按需加入 models。
check_income <- FALSE

# 2. 读取：沿用准备阶段的变量、标准化尺度和协变量 -----------------------------
dat <- as.data.frame(readRDS(file.path(indir, "dat.base.rds")))
config <- readRDS(file.path(indir, "analysis_config.rds"))
scaling <- read.csv(file.path(indir, "scaling.csv"))
Xs <- c("p20643","p20644","p20734","p20735","coffee_diff","tea_diff")
outcomes <- subset(config$outcomes,outcome %in% c("edu_degree","edu_age"))
covs <- c(list(age_sex = c("age", "sex")), config$model_covariates)
covs$age_spline <- covs$base
stopifnot(length(Xs) > 0, !anyNA(Xs), !anyDuplicated(Xs),
          !anyNA(dat$eid), !anyDuplicated(dat$eid),
          !anyDuplicated(models), all(models %in% names(covs)))
required <- unique(c(paste0(Xs, ".z"), outcomes$analysis_variable))
if (length(setdiff(required, names(dat)))) stop("缺少分析变量：", paste(setdiff(required, names(dat)), collapse = ", "))
stopifnot(is.numeric(dat$edu_degree), all(na.omit(dat$edu_degree) %in% 0:1),
          is.ordered(dat$income), identical(levels(dat$income), as.character(1:5)),
          all(vapply(dat[paste0(Xs, ".z")], is.numeric, logical(1))))
# 不重新计算 occupation：当前来源仍是准备脚本中的历史职业 p22617_a0。

# 3. 回归函数：每次只拟合一个 FLT × SES -------------------------------------
# 连续结局：HC3 标准误；二元/有序结局：Wald 标准误。
# beta 对二元/有序结局是 log(OR)；effect 及其 CI 已转换成 OR。
fit_model <- function(d, formula, type) {
  result <- data.frame(n = nrow(d), n_positive = NA_integer_, beta = NA_real_, se = NA_real_,
    effect = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_, status = "failed", note = "")
  warnings <- character()
  fit <- NULL
  tryCatch(withCallingHandlers({
    if (!nrow(d)) stop("No complete cases")
    if (length(unique(d$X)) < 2 || length(unique(d$Y)) < 2) stop("Constant exposure/outcome")
    if (any(vapply(d, function(z) is.factor(z) && nlevels(z) < 2, logical(1)))) stop("Single-level factor")
    mm <- model.matrix(formula, d)
    if (qr(mm)$rank < ncol(mm)) stop("Rank-deficient model; covariates were not removed")
    if (nrow(d) <= ncol(mm) + 2) stop("Insufficient residual degrees of freedom")
    if (type == "linear") {
      fit <- lm(formula, d, na.action = na.fail)
      se <- sqrt(sandwich::vcovHC(fit, type = "HC3")["X", "X"])
      df <- df.residual(fit)
    } else if (type == "logistic") {
      if (!is.numeric(d$Y) || !all(d$Y %in% 0:1)) stop("Binary outcome must be numeric 0/1")
      result$n_positive <- sum(d$Y == 1)
      fit <- glm(formula, d, family = binomial(), na.action = na.fail)
      if (!isTRUE(fit$converged) || isTRUE(fit$boundary)) stop("Logistic convergence/boundary problem")
      se <- sqrt(vcov(fit)["X", "X"])
      df <- Inf
    } else if (type == "ordinal_logistic") {
      if (!is.ordered(d$Y) || nlevels(d$Y) < 3) stop("Need >=3 observed ordered levels")
      fit <- ordinal::clm(formula, data = d, link = "logit", na.action = na.fail)
      conv <- fit$convergence
      if (is.list(conv)) conv <- conv$code
      if (!length(conv) || anyNA(conv) || any(conv != 0)) stop("Ordinal convergence/identification problem")
      se <- sqrt(vcov(fit)["X", "X"])
      df <- Inf
    } else stop("Unknown model type: ", type)
    beta <- unname(coef(fit)["X"])
    if (!all(is.finite(c(beta, se))) || se <= 0) stop("Invalid coefficient/SE")
    ci <- beta + c(-1, 1) * qt(0.975, df) * se
    effect <- if (type == "linear") c(beta, ci) else exp(c(beta, ci))
    result[1, c("beta", "se", "effect", "lower", "upper", "p")] <-
      c(beta, se, effect, 2 * pt(-abs(beta / se), df))
    result$status <- "ok"
  }, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error = function(e) result$note <<- conditionMessage(e))
  if (length(warnings)) {
    result$note <- paste(c(result$note[nzchar(result$note)], unique(warnings)), collapse = " | ")
    if (result$status == "ok") result$status <- "warning"
  }
  list(result = result, fit = fit)
}

# 4. 逐项分析：每个 FLT 分别入模；每个模型分别选择完整病例 -------------------
results <- income_po <- income_thresholds <- list()
for (m in models) {
  for (i in seq_len(nrow(outcomes))) {
    y <- outcomes$analysis_variable[i]
    type <- outcomes$model[i]
    cv <- covs[[m]]
    terms <- c("X", cv)
    if (m == "age_spline") terms[terms == "age"] <- "splines::ns(age, df = 3)"
    formula <- reformulate(terms, response = "Y")
    message("Fitting ", m, ": ", outcomes$outcome[i])
    for (x in Xs) {
      label <- data.frame(exposure = x, outcome = outcomes$outcome[i], model = m, family = type)
      if (length(setdiff(cv, names(dat)))) {
        failed <- fit_model(data.frame(), formula, type)$result
        failed$note <- paste("Missing covariate:", paste(setdiff(cv, names(dat)), collapse = ", "))
        results[[length(results) + 1L]] <- bind_cols(label, failed)
        next
      }
      d <- dat[, c(paste0(x, ".z"), y, cv), drop = FALSE]
      names(d)[1:2] <- c("X", "Y")
      for (v in names(d)[vapply(d, is.numeric, logical(1))]) d[[v]][!is.finite(d[[v]])] <- NA_real_
      d <- droplevels(d[complete.cases(d), , drop = FALSE])
      # 只缩放连续协变量以改善数值稳定性；FLT/SES 保留准备阶段的固定尺度。
      for (v in cv[vapply(d[cv], is.numeric, logical(1))]) {
        if (nrow(d) > 1 && sd(d[[v]]) > 0) d[[v]] <- as.numeric(scale(d[[v]]))
      }
      answer <- fit_model(d, formula, type)
      results[[length(results) + 1L]] <- bind_cols(label, answer$result)

      # 5. 收入诊断：只针对 base；单独记录，不改变主模型结果 -----------------
      if (!check_income || m != "base" || type != "ordinal_logistic" || answer$result$status == "failed") next
      po <- data.frame(exposure = x, n = nrow(d), p = NA_real_, status = "failed", note = "")
      po_warnings <- character()
      tryCatch(withCallingHandlers({
        alt <- ordinal::clm(formula, nominal = ~ X, data = d, link = "logit", na.action = na.fail)
        conv <- alt$convergence
        if (is.list(conv)) conv <- conv$code
        if (!length(conv) || anyNA(conv) || any(conv != 0)) stop("Partial-PO convergence/identification problem")
        ll0 <- logLik(answer$fit)
        ll1 <- logLik(alt)
        df <- attr(ll1, "df") - attr(ll0, "df")
        lr <- 2 * as.numeric(ll1 - ll0)
        if (!is.finite(lr) || df <= 0 || lr < -1e-5) stop("Invalid PO likelihood comparison")
        po$p <- pchisq(max(0, lr), df, lower.tail = FALSE)
        po$status <- "ok"
      }, warning = function(w) {
        po_warnings <<- c(po_warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = function(e) po$note <<- conditionMessage(e))
      if (length(po_warnings)) {
        po$note <- paste(c(po$note[nzchar(po$note)], unique(po_warnings)), collapse = " | ")
        if (po$status == "ok") po$status <- "warning"
      }
      income_po[[length(income_po) + 1L]] <- po
      # PO 检验只检验 FLT 效应，协变量在两模型中仍服从比例优势假设。
      # 四个收入分界点使用完全相同的样本；结果仅用于诊断，不属于主检验。
      for (k in 1:4) {
        dd <- d
        dd$Y <- as.integer(as.integer(as.character(d$Y)) > k)
        z <- fit_model(dd, formula, "logistic")
        income_thresholds[[length(income_thresholds) + 1L]] <- bind_cols(
          data.frame(exposure = x, threshold = paste0("income > ", k)), z$result)
      }
    }
  }
}

# 6. 效应尺度与多重校正 -----------------------------------------------------
# 每个模型分别校正全部 FLT × SES；失败的检验仍计入预定检验数。
res <- bind_rows(results) %>%
  mutate(effect_type = if_else(family == "linear", "SD outcome / SD FLT", "OR / SD FLT")) %>%
  group_by(model) %>% mutate(n_tests_planned = n(), p_fdr = p.adjust(p, "BH", n = n()),
    p_bonferroni = p.adjust(p, "bonferroni", n = n())) %>% ungroup() %>%
  group_by(model, outcome) %>% mutate(p_fdr_within_outcome = p.adjust(p, "BH", n = n())) %>% ungroup()
# 连续结局额外输出原始单位效应：年、CAMSIS 分、TDI 分 / SD FLT。
res$outcome_sd <- scaling$sd[match(res$outcome, scaling$variable)]
res <- res %>% mutate(raw_effect = if_else(family == "linear", effect * outcome_sd, NA_real_),
  raw_lower = if_else(family == "linear", lower * outcome_sd, NA_real_),
  raw_upper = if_else(family == "linear", upper * outcome_sd, NA_real_))

# 7. 保存 ------------------------------------------------------------------
write.csv(res, file.path(outdir, "associations_all.csv"), row.names = FALSE)
for (m in models) write.csv(filter(res, model == m), file.path(outdir, paste0("associations_", m, ".csv")), row.names = FALSE)
write.csv(filter(res, status != "ok"), file.path(outdir, "fit_issues.csv"), row.names = FALSE)
if (check_income && "base" %in% models) {
  po <- bind_rows(income_po)
  if (nrow(po)) po$p_fdr <- p.adjust(po$p, "BH", n = length(Xs))
  write.csv(po, file.path(outdir, "income_PO_test.csv"), row.names = FALSE)
  write.csv(bind_rows(income_thresholds), file.path(outdir, "income_threshold_diagnostics.csv"), row.names = FALSE)
}
model_covariates <- data.frame(model = models, covariates = vapply(models, function(m) {
  z <- covs[[m]]
  if (m == "age_spline") z[z == "age"] <- "splines::ns(age, df = 3)"
  paste(z, collapse = " + ")
}, character(1)))
write.csv(model_covariates, file.path(outdir, "model_covariates.csv"), row.names = FALSE)
saveRDS(list(results = res, config = config, model_covariates = model_covariates), file.path(outdir, "associations.rds"))
capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo.txt"))
print(res %>% count(model, outcome, status), n = Inf)
message("Saved: ", outdir)
# base 为主分析；age_sex 为最低调整模型。敏感性模型的完整病例样本可能不同。
# 收入 OR >1 表示更高收入等级；TDI beta >0 表示更贫困。
# 当前 occupation 仍是历史职业 a0 的评分；结果仅解释为关联，不推断因果。
})
gc()

# 配对评分 --------------------------------------------------
# UKB paired ratings: education is the predictor. No individual records exported.
local({
library(data.table)
setDTthreads(3)
source("scripts/lib/paths.R",local=TRUE,encoding="UTF-8")
dest <- file.path(project,"analysis/13_individual/asymmetry")
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
cols <- c("eid","edu_degree","edu_age","age","sex","ethnic.c","region","p20643","p20644","p20734","p20735","coffee_diff","tea_diff")
d <- as.data.table(readRDS(file.path(project,"analysis/13_individual/data/dat.base.rds")))[,..cols]
stopifnot(!anyDuplicated(d$eid),!anyNA(d$eid),all(na.omit(d$edu_degree)%in%0:1),
          all(d[!is.na(edu_age),edu_degree]==0))
pairs <- list(coffee=c("p20643","p20644"),tea=c("p20734","p20735"))
for(k in names(pairs)){
 j <- pairs[[k]]
 for(v in j)stopifnot(all(na.omit(d[[v]])%in%1:9))
 diff0 <- d[[j[1]]]-d[[j[2]]]
 stopifnot(isTRUE(all.equal(diff0,d[[paste0(k,"_diff")]],check.attributes=FALSE)))
}
save6 <- function(x,n)fwrite(x,file.path(dest,paste0(n,".tsv")),sep="\t",na="NA")
# OLS + subject-level influence functions. Cross-outcome covariance retained.
ols <- function(X,y){
 A <- chol2inv(chol(crossprod(X)))
 b <- as.vector(A%*%crossprod(X,y))
 i <- match("education",colnames(X))
 u <- as.vector(y-X%*%b)*as.vector(X%*%A[,i])*sqrt(nrow(X)/(nrow(X)-ncol(X)))
 list(b=b[i],u=u)
}
combine <- function(a,b,s=1)list(b=a$b+s*b$b,u=a$u+s*b$u)
rows <- qc <- groups <- list()
for(ex in c("edu_degree","edu_age")){
 for(sample in c("coffee","tea","paired")){
  dd <- if(sample=="paired")names(pairs) else sample
  needed <- c(ex,"age","sex","ethnic.c","region",unlist(pairs[dd]))
  z <- droplevels(d[complete.cases(d[,..needed]),..needed])
  z[,education:=get(ex)]
  X <- model.matrix(~education+age+sex+ethnic.c+region,z)
  stopifnot(qr(X)$rank==ncol(X),nrow(X)>1000)
  add <- function(obj,drink,term,unit,model){
    rows[[length(rows)+1L]] <<- data.table(exposure=ex,sample_set=sample,drink=drink,
       unit=unit,model=model,term=term,n=nrow(z),estimate=obj$b,se=sqrt(sum(obj$u^2)))
  }
  for(unit in c("points","SD")){
   for(model in c("marginal","mutual")){
    sums <- list()
    for(k in dd){
     s <- z[[pairs[[k]][1]]];u <- z[[pairs[[k]][2]]]
     if(unit=="SD"){s <- as.numeric(scale(s));u <- as.numeric(scale(u))}
     a <- ols(if(model=="mutual")cbind(X,other=u) else X,s)
     b <- ols(if(model=="mutual")cbind(X,other=s) else X,u)
     # If sweet slope < 0 and unsweet slope > 0, sum compares their magnitudes.
     sums[[k]] <- combine(b,a)
     if(sample!="paired"){
      add(a,k,"sweet",unit,model);add(b,k,"unsweet",unit,model)
      add(sums[[k]],k,"asymmetry",unit,model)
      if(model=="marginal"){
       add(combine(a,b,-1),k,"sweet_minus_unsweet",unit,model)
       ref <- ols(X,u+s)
       stopifnot(abs(ref$b-sums[[k]]$b)<1e-8,max(abs(ref$u-sums[[k]]$u))<1e-8)
      }
     }
    }
    if(sample=="paired")add(combine(sums$tea,sums$coffee,-1),"tea_minus_coffee","asymmetry",unit,model)
   }
  }
  if(sample!="paired"){
   s <- z[[pairs[[sample]][1]]];u <- z[[pairs[[sample]][2]]]
   qc[[length(qc)+1L]] <- data.table(exposure=ex,drink=sample,n_total=nrow(d),n_complete=nrow(z),
      r=cor(s,u),sweet_floor=mean(s==1),unsweet_ceiling=mean(u==9),mean_s=mean(s),mean_u=mean(u))
   if(ex=="edu_degree"){
    # Neutral 5 kept separate, so no silent reassignment of neutral ratings.
    level <- function(x)ifelse(x==5,"neutral",ifelse(x>5,"high","low"))
    g <- data.table(drink=sample,sweet=level(s),unsweet=level(u),degree=z$education)
    groups[[sample]] <- g[,.(n=.N,degree_fraction=mean(degree)),by=.(drink,sweet,unsweet)]
   }
  }
 }
}
a <- rbindlist(rows)
stopifnot(nrow(a)==64,all(is.finite(a$se)&a$se>0))
a[,':='(lo=estimate-1.96*se,hi=estimate+1.96*se,p=2*pnorm(-abs(estimate/se)))]
a[,q:=p.adjust(p,"BH"),by=.(term,model,unit)]
save6(a,"estimates")
primary <- a[model=="marginal"&unit=="points"&term=="asymmetry"]
save6(primary,"primary")
save6(rbindlist(groups),"descriptive_groups")
save6(rbindlist(qc),"qc")
writeLines(capture.output(sessionInfo()),file.path(dest,"sessionInfo.txt"))
print(primary[,.(exposure,drink,n,estimate,se,q)])
})

# 饮料间差异 --------------------------------------------------
# Paired differences estimate education × preparation, and a difference of
# differences estimates education × preparation × drink on the rating scale.
local({
library(data.table)
dest <- 'analysis/13_individual/asymmetry'
d <- as.data.frame(readRDS('analysis/13_individual/data/dat.base.rds'))
stopifnot(!anyDuplicated(d$eid))
d$coffee <- d$p20643-d$p20644
d$tea <- d$p20734-d$p20735
d$tea_minus_coffee <- d$tea-d$coffee
d$coffee_mean <- (d$p20644+d$p20643)/2
d$tea_mean <- (d$p20735+d$p20734)/2
rows <- list()
for(e in c('edu_degree','edu_age'))for(y in c('coffee','tea','tea_minus_coffee','coffee_mean','tea_mean')){
 f <- lm(reformulate(c(e,'age','sex','ethnic.c','region'),response=y),data=d,na.action=na.omit)
 b <- coef(f)[[e]]
 se <- sqrt(sandwich::vcovHC(f,type="HC3")[e,e])
 rows[[length(rows)+1]] <- data.table(exposure=e,contrast=y,N=nobs(f),beta=b,se=se,lo=b-1.96*se,hi=b+1.96*se,p=2*pnorm(-abs(b/se)))
}
t <- rbindlist(rows)
t[,holm10:=p.adjust(p,"holm")]
fwrite(t,file.path(dest,'education_sugar_interactions.tsv'),sep="\t")
print(t)
})
}

# 饮食、加糖量、行为关联和最高偏好组的摄入特征 ----------------------------
if (!identical(part,"--plots")) {
  inputs <- file.path("analysis/13_individual", c("data/dat.base.rds","association/associations_base.csv"))
  if (!all(file.exists(inputs))) stop("请先运行 13_individual，缺少 ",paste(inputs[!file.exists(inputs)],collapse=", "))
  gc()
local({
library(data.table)
setDTthreads(4)
source("scripts/lib/paths.R",local=TRUE,encoding="UTF-8")
dest <- "analysis/13_individual/profiles"
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
save_tab <- function(t,n) fwrite(t,file.path(dest,paste0(n,".csv")))
base <- "analysis/13_individual"
folder <- file.path(dir0,"data/phe/ukb/phe")
readuk <- function(n) as.data.frame(readRDS(file.path(folder,"Rdata",paste0(n,".rds"))))
d <- as.data.frame(readRDS(file.path(base,"data/dat.base.rds")))[,c("eid","age","sex","ethnic.c","region","edu_degree","p20643","p20644","p20734","p20735")]
stopifnot(!anyDuplicated(d$eid),!anyNA(d$eid))
idx <- function(t){
 stopifnot(!anyDuplicated(t$eid),!anyNA(t$eid))
 i <- match(as.character(d$eid),as.character(t$eid))
 stopifnot(any(!is.na(i)));i
}
x <- d[c("p20644","p20643","p20735","p20734")]
stopifnot(all(na.omit(unlist(x)) %in% 1:9))
x$coffee_diff <- x$p20643-x$p20644
x$tea_diff <- x$p20734-x$p20735
labels <- c("Unsweetened coffee","Sweetened coffee","Unsweetened tea","Sweetened tea","Coffee difference","Tea difference")
# RAP 原始宽表分块读取。仅缓存三列，源文件大小或修改时间变化时重建。
read_noncog <- function(path, cache) {
  wanted <- c("eid","p32229","p32231")
  if (!file.exists(path)) stop("缺少 UKB 原始文件: ",path)
  stamp <- list(size=file.size(path),mtime=as.numeric(file.mtime(path)))
  if (file.exists(cache)) {
    saved <- readRDS(cache)
    if (identical(attr(saved,"source_stamp"),stamp) && identical(names(saved),wanted)) return(saved)
  }
  con <- gzfile(path,"rt")
  on.exit(close(con))
  header <- strsplit(readLines(con,1L),"\t",fixed=TRUE)[[1]]
  header <- gsub('"','',header,fixed=TRUE)
  cols <- match(wanted,header)
  if (anyNA(cols)) stop("缺少字段: ",paste(wanted[is.na(cols)],collapse=", "))
  chunks <- list()
  message("正在提取 p32229 和 p32231，首次读取需要较长时间 ...")
  repeat {
    lines <- readLines(con,n=1000L)
    if (!length(lines)) break
    z <- fread(text=lines,header=FALSE,sep="\t",quote="",select=cols,
               colClasses="character",nThread=4,showProgress=FALSE)
    stopifnot(nrow(z)==length(lines),ncol(z)==3L)
    chunks[[length(chunks)+1L]] <- setnames(z,wanted)
    if (length(chunks) %% 25L == 0L) message("已读取 ",length(chunks)*1000L," 行")
  }
  out <- rbindlist(chunks)
  stopifnot(nrow(out)>0L,!anyDuplicated(out$eid),!anyNA(out$eid),all(nzchar(out$eid)))
  for (k in wanted[-1]) {
    value <- suppressWarnings(as.numeric(out[[k]]))
    value[!value %in% 1:7] <- NA_real_
    stopifnot(any(!is.na(value)))
    set(out,j=k,value=as.integer(value))
  }
  attr(out,"source_stamp") <- stamp
  saveRDS(out,cache)
  out
}
noncog <- read_noncog(file.path(folder,"rap/raw/pheno.tab.gz"),file.path(base,"data/noncog.rds"))
nc_idx <- idx(noncog)
# WebQ grouping from FLT s1_2_intake_spearman.R
diet_fields <- list(
  `Alcoholic Beverages` = c(26067,26138,26151,26152,26153),
  `Non-alcoholic Beverages` = c(26081,26082,26095,26124,26126,26127,26141,26142,26148),
  Dairy = c(26084,26087,26096,26099,26102,26103,26131,26133,26150,26154),
  Eggs = 26088,
  `Fats and Oils` = c(26062,26063,26110,26111,26112),
  Fruits = 26089:26094,
  Vegetables = c(26065,26098,26123,26125,26143,26144,26146,26147,26101,26115,26118,26119,26120),
  `Soybean Products` = c(26086,26136,26137),
  `Nuts and Seeds` = 26106:26108,
   `Grains` = c(26071,26074,26076,26077,26105,26114,26072,26073,26075,26078,26079,26083,26097,26113,26128,26139),
  `Red and Processed Meat` = c(26066,26100,26104,26117,26122),
  Poultry = c(26069,26121),
  `Seafood and Fish` = c(26070,26109,26132,26149),
  `Meat Substitutes` = 26145,
  `Sweets and Desserts` = c(26064,26068,26080,26085,26140),
  `Savoury Foods and Condiments` = c(26116,26129,26130,26134,26135)
)

diet <- readuk("diet.fudan")
i <- idx(diet)
fields <- c(list("Coffee total"=26081:26082,"Tea total"=26141:26142),diet_fields)
intake <- lapply(fields,function(ids){
 w <- diet[paste0("w.p",ids)]
 stopifnot(all(vapply(w,is.numeric,logical(1))),all(unlist(w)>=0,na.rm=TRUE))
 rowSums(w)[i]
})
save_tab(data.table(group=names(fields),ids=sapply(fields,paste,collapse=";")),"webq_mapping")
rm(diet);gc()
# Exact dose reports only. Missing is not zero, 111 is variable and 300 is top-coded.
scols <- function(id) paste0("p",id,"_i",0:4)
s <- fread(file.path(folder,"rap/diet.tab.gz"),select=c("eid",scols(100240),scols(100370),scols(100390),scols(100490)),nThread=4)
si <- idx(s)
# One observation per person and drink across WebQ recalls. Count only recorded additions.
sugar_data <- function(){
  ids <- names(x)[1:4]
  drinks <- c("Coffee","Tea")
  mat <- function(id) as.matrix(s[,scols(id),with=FALSE])[si,,drop=FALSE]
  tabs <- lapply(1:2,function(i){
    drink <- mat(c(100240,100390)[i])
    sugar <- mat(c(100370,100490)[i])
    stopifnot(all(na.omit(c(drink)) %in% 0:1),all(na.omit(c(sugar)) %in% c(1,2,111,300,555)))
    # 111 = variable amount, 300 = 3+ tsp, 555 = half tsp
    use <- rowSums(drink==1,na.rm=TRUE)>0
    added <- rowSums(drink==1 & !is.na(sugar),na.rm=TRUE)>0
    diff <- d[[ids[2*i]]]-d[[ids[2*i-1]]]
    g <- data.table(drink=drinks[i],preference=c("Unsweetened","Equal","Sweetened")[sign(diff)+2],
                    degree=d$edu_degree,added=added)
    g <- g[use & !is.na(preference) & degree %in% 0:1]
    rbind(g[,.(n=.N,events=sum(added)),by=.(drink,preference,degree)],
          g[,.(n=.N,events=sum(added),degree=2),by=.(drink,preference)],use.names=TRUE)
  })
  t <- rbindlist(tabs)
  t[,group:=c("No degree","Degree","Overall")[degree+1]]
  z <- qnorm(.975)
  t[,prop:=events/n]
  t[,mid:=(prop+z^2/(2*n))/(1+z^2/n)]
  t[,margin:=z*sqrt(prop*(1-prop)/n+z^2/(4*n^2))/(1+z^2/n)]
  t[,c("lo","hi"):=list(mid-margin,mid+margin)]
  t[,c("mid","margin"):=NULL]
  t
}
save_tab(sugar_data(),"sugar")
dose <- function(id){
 a <- as.matrix(s[,scols(id),with=FALSE])
 stopifnot(all(na.omit(as.vector(a)) %in% c(555,1,2,300,111)))
 a[a==111] <- NA; a[a==555] <- .5; a[a==300] <- 3
 rowMeans(a,na.rm=TRUE)[si]
}
intake <- c(intake[1:2],list("Coffee sugar dose"=dose(100370),"Tea sugar dose"=dose(100490)),intake[-(1:2)])
rm(s);gc()
# Pairwise Spearman and covariate-adjusted partial rank correlations.
assoc <- function(v,adjust=FALSE){
 t <- rbindlist(lapply(names(v),function(k)rbindlist(lapply(names(x),function(j){
  a <- x[[j]]; b <- v[[k]]
  ok <- is.finite(a)&is.finite(b)
  if(adjust) ok <- ok & complete.cases(d[c("age","sex","ethnic.c","region","edu_degree")])
  n <- sum(ok)
  z <- cbind(rank(a[ok]),rank(b[ok]))
  df <- n-2
  if(adjust){
   m <- model.matrix(~age+sex+ethnic.c+region+edu_degree,data=d[ok,])
   fit <- lm.fit(m,z)
   z <- fit$residuals;df <- n-fit$rank-1
  }
  r <- cor(z[,1],z[,2])
  data.table(score=j,trait=k,n=n,r=r,p=2*pt(-abs(r)*sqrt(df/(1-r*r)),df))
 }))))
 stopifnot(all(is.finite(t$r)))
 t[,q:=p.adjust(p,"BH")]
 t
}
# Direct association of degree with quantitative reports (descriptive, not mediation).
check <- rbindlist(lapply(c(names(intake)[1:4],"Sweets and Desserts"),function(k){
 dd <- d
 dd$response <- intake[[k]]
 f <- lm(response~edu_degree+age+sex+ethnic.c+region,data=dd,na.action=na.omit)
 se <- sqrt(sandwich::vcovHC(f,type="HC3")["edu_degree","edu_degree"])
 est <- unname(coef(f)["edu_degree"])
 data.table(trait=k,n=nobs(f),degree_difference=est,se=se,lo=est-1.96*se,hi=est+1.96*se,p=2*pnorm(-abs(est/se)))
}))
check[,holm:=p.adjust(p,"holm")]
save_tab(check,"degree_intake")
a <- assoc(intake)
save_tab(a,"intake")
print(a[trait %in% names(intake)[1:4]])
# Exact 9/9 on raw ratings. Same denominator definition on each axis.
rad <- rbindlist(lapply(names(x)[1:4],function(j)rbindlist(lapply(names(diet_fields),function(k){
 w <- intake[[k]]; valid <- is.finite(w)&is.finite(x[[j]])
 high <- valid & x[[j]]==9
 data.table(score=j,trait=k,n=sum(high),reference_n=sum(valid),g_day=mean(w[high]),reference_g_day=mean(w[valid]),z=(mean(w[high])-mean(w[valid]))/sd(w[valid]))
}))))
rad[,min_max:=(g_day-min(g_day))/diff(range(g_day)),by=trait]
save_tab(rad,"radar")
life <- readuk("lifestyle_36vars"); brain <- readuk("behavioral")
vars <- c("sleep_duration","tv_time","computer_time","pa_met_tot","summed_mvpa","walking_duration","liking_gym","liking_stairs","liking_sweat")
mental <- paste0(c("fluid_intelligence","reaction_time","numeric_memory","life_satisfaction","subjective_wellbeing","phq4","gad7"),".z")
v <- c(as.list(life[idx(life),vars]),as.list(brain[idx(brain),mental]))
names(v) <- c("Sleep duration","TV time","Computer time","Physical activity","Moderate / vigorous activity","Walking duration","Liking gym","Liking stairs","Liking sweating","Fluid intelligence","Reaction time","Numeric memory","Life satisfaction","Subjective well-being","PHQ-4","GAD-7")
rm(life,brain);gc()
v <- append(v,list("Task completion"=noncog$p32229[nc_idx],
                   "Sustained mental effort"=noncog$p32231[nc_idx]),after=12L)
# Baseline UKB measures. Keep all original beverage ratings and contrasts.
meas <- fread(file.path(folder,"rap/vip.tab.gz"),nThread=4,
 select=c("eid","p20116_i0","p1558_i0","p21001_i0","p23099_i0","p48_i0","p49_i0"))
meas <- meas[idx(meas)]
extra <- with(meas,list(
 "Current smoking"=ifelse(p20116_i0 %in% 0:2,as.numeric(p20116_i0==2),NA_real_),
 "Alcohol intake frequency"=ifelse(p1558_i0 %in% 1:6,7-p1558_i0,NA_real_),
 "BMI"=ifelse(p21001_i0>0,p21001_i0,NA_real_),
 "Body fat percentage"=ifelse(p23099_i0>0 & p23099_i0<=100,p23099_i0,NA_real_),
 "Waist-to-hip ratio"=ifelse(p48_i0>0 & p49_i0>0,p48_i0/p49_i0,NA_real_)))
v <- append(v,extra,after=length(vars))
b <- assoc(v,TRUE);save_tab(b,"behavior")
print(b[order(-abs(r))][1:8])
# Reuse the exact effects and intervals from the individual base models.
e <- fread(file.path(base,"association/associations_base.csv"),colClasses=list(character=c("p","p_fdr")))
stopifnot(nrow(e)==12,all(e$status=="ok"),all(e$model=="base"),
          all(e[outcome=="edu_degree",family=="logistic" & effect_type=="OR / SD FLT"]))
save_tab(e[,.(exposure,outcome,n,estimate=effect,lo=lower,hi=upper,p,p_fdr)],"education")
# Preserve very small two-sided Wald probabilities on the log scale for display.
degree_results <- e[outcome=="edu_degree"]
degree_results[,log10_p:=(log(2)+pnorm(-abs(beta/se),log.p=TRUE))/log(10)]
degree_results[,exponent:=floor(log10_p)]
degree_results[,mantissa:=round(10^(log10_p-exponent),2)]
degree_results[mantissa>=10,c("mantissa","exponent"):=list(1,exponent+1)]
degree_results[,p_display:=sprintf("%.2fe%d",mantissa,as.integer(exponent))]
save_tab(degree_results,"degree")

})
# Check whether dessert patterns persist without the added sugars and preserves category.
local({
 library(data.table)
 source("scripts/lib/paths.R",local=TRUE,encoding="UTF-8")
 d <- as.data.frame(readRDS("analysis/13_individual/data/dat.base.rds"))
 w <- as.data.frame(readRDS(file.path(dir0,"data/phe/ukb/phe/Rdata/diet.fudan.rds")))
 stopifnot(!anyDuplicated(w$eid),!anyDuplicated(d$eid))
 i <- match(as.character(d$eid),as.character(w$eid))
 y <- rowSums(w[paste0("w.p",c(26068,26080,26085,26140))])[i]
 a <- rbindlist(lapply(c("p20644","p20643","p20735","p20734"),function(k){
  x <- d[[k]]
  z <- which(x==9 & is.finite(y))
  data.table(score=k,n=length(z),mean_g_day=mean(y[z]),spearman=cor(x,y,use="complete.obs",method="spearman"))
 }))
 print(a)
 fwrite(a,"analysis/13_individual/profiles/desserts_excluding_added_sugars.csv")
})

}

# 仅使用汇总表绘图 ---------------------------------------------------------
local({
library(data.table)
source("scripts/lib/figure_style.R",local=TRUE,encoding="UTF-8")
dest <- "analysis/13_individual/profiles"
read <- function(n) fread(file.path(dest,paste0(n,".csv")))
ids <- c("p20644","p20643","p20735","p20734","coffee_diff","tea_diff")
education <- function(){
 headrow("A","Education and beverage preferences")
 t <- read("education")
 y <- seq(54,154,20)
 txt(134,y,pref,9.2,"right");boxx(139,y-8,4,16,pcols)
 for(k in 1:2){
  a <- t[outcome==c("edu_degree","edu_age")[k]];a <- a[match(ids,exposure)]
  x <- c(162,448)[k]
  ticks <- if(k==1)c(.7,1,1.3) else c(-.06,0,.06)
  pos <- function(z)x+130*(z-min(ticks))/diff(range(ticks))
  txt(x+124,33,c("University degree   /   OR (95% CI)","School-leaving age   /   SD (95% CI)")[k],9.5,bold=TRUE)
  for(v in ticks)ln(pos(v),43,pos(v),165,"#A0B1C3",.65,2)
  co <- ifelse(a$estimate>ticks[2],red,blue)
  ln(pos(a$lo),y,pos(a$hi),y,co,1.6)
  dot(pos(a$estimate),y,co,2.5)
  ln(x,165,x+130,165);txt(pos(ticks),175,format(ticks),8)
  txt(x+146,y,sprintf("%.3f (%.3f, %.3f)",a$estimate,a$lo,a$hi),8.6,"left")
 }
 txt(370,193,"Per SD of preference. Differences are sweetened minus unsweetened. Leaving age is assessed among non-graduates.",8.4)
}
heat <- function(food){
 a <- read(if(food)"intake" else "behavior")
 labs <- unique(a$trait)
 h <- if(food) 24 else 22
 has_nc <- all(c("Task completion","Sustained mental effort") %in% labs)
 gap <- if(food) c(2,4) else c(11,14,17,19)
 titles <- if(food)c("Total","Sugar","Food groups") else c("Lifestyle","Anthropometric\ntraits","Cognition",if(has_nc)"Non-cognitive\ntraits","Mental health")
 headrow(if(food)"B" else "D",if(food)"Reported intake and sugar added per cup" else "Lifestyle, anthropometry, cognition, non-cognitive traits and mental health")
 L <- ceiling(max(abs(a$r))*100)/100
 key(620,28,L,if(food)"Spearman correlation" else "Partial rank correlation")
 txt(26,35,"Square area shows magnitude. A cross marks BH q >= 0.05.",8.4,"left")
 group <- 1+findInterval(seq_along(labs)-1,gap)
 xx <- 154+h*(seq_along(labs)-1)+(group-1)*12
 yy <- 79+h*0:5
 for(j in seq_along(titles)) txt(mean(xx[group==j]),if(food)55 else 53,titles[j],8.6,bold=TRUE)
 glyph(xx[match(a$trait,labs)],yy[match(a$score,ids)],a$r,a$q,L,h)
 txt(135,yy,pref,9.1,"right")
 labels <- if(food)c("Coffee","Tea","Coffee","Tea","Alcoholic beverages","Non-alcoholic drinks","Dairy","Eggs","Fats and oils","Fruit","Vegetables","Soy products","Nuts and seeds","Grains","Red / processed meat","Poultry","Seafood and fish","Meat substitutes","Sweets and desserts","Savoury foods") else sub("Moderate / vigorous activity","Moderate / vigorous PA",labs)
 txt(xx,max(yy)+h/2+5,labels,8.4,"right",rot=90)
 txt(370,if(food)316 else 332,if(food)"Sugar dose includes quantified reports only. Missing responses are not coded as zero." else "Adjusted for age, sex, ethnicity, region and university degree.",8.2)
}
radar <- function(){
 headrow("C","Dietary intake among participants rating a drink 9 out of 9")
 t <- read("radar");tr <- unique(t$trait)
 lab <- c("Alcohol","Non-alcoholic\ndrinks","Dairy","Eggs","Fats and oils","Fruit","Vegetables","Soy products","Nuts and seeds","Grains","Red / processed\nmeat","Poultry","Seafood","Meat substitutes","Sweets and\ndesserts","Savoury foods")
 a <- 2*pi*0:15/16;u <- sin(a);v <- -cos(a)
 for(k in 1:2){
  x <- c(188,542)[k];y <- 146
  txt(x,35,c("Coffee","Tea")[k],10,bold=TRUE)
  grid.circle(px(x),py(y),px(seq(16,80,16)),gp=gpar(fill=NA,col="grey65",lwd=.6,lty=2))
  ln(x,y,x+80*u,y+80*v,"grey70",.5)
  for(j in 1:2){
   id <- ids[(k-1)*2+j];z <- t[score==id];z <- z[match(tr,trait)]
   r <- 80*z$min_max;cl <- c(blue,green)[j]
   grid.polygon(px(x+u*r),py(y+v*r),gp=gpar(fill=NA,col=cl,lwd=1.3))
   dot(x+u*r,y+v*r,cl,1.6)
   xx <- x+c(-115,12)[j]
   ln(xx,259,xx+16,259,cl,1.5);dot(xx+8,259,cl,1.6)
   txt(xx+20,259,paste0(c("Unsweetened","Sweetened")[j]," (n = ",format(z$n[1],big.mark=","),")"),8.1,"left")
  }
  for(i in seq_along(u))txt(x+87*u[i],y+89*v[i],lab[i],8.1,if(abs(u[i])<.1)"centre" else if(u[i]>0)"left" else "right")
 }
 txt(370,280,"Mean intake scaled from 0 to 1 across all four groups within each axis. Groups may overlap.",8.3)
}
intake <- function()heat(TRUE)
behavior <- function()heat(FALSE)
fig("education_forest",204,education)
fig("intake_heatmap",326,intake)
fig("intake_radar",292,radar)
fig("behavior_heatmap",342,behavior)
fig("individual_profiles",1170,function(){
 block(education,0,204);block(intake,205,326);block(radar,532,292);block(behavior,826,342)
})
})
}

# 脑影像：同一参与者首次影像访视，按每项指标可用样本分析 ------------------
if (!length(part) || identical(part,"--mri")) local({
 library(data.table)
 setDTthreads(4)
 dest <- "analysis/13_individual/mri"
 save_mri <- function(x,name) fwrite(x,file.path(dest,paste0(name,".csv")))
 cohort <- "analysis/13_individual/data/dat.base.rds"
 if(!file.exists(cohort)) stop("请先运行 13_individual 生成 dat.base.rds")
 py <- if(.Platform$OS.type=="windows") "python" else "python3"
 if(system2(py,c("-X","utf8","scripts/lib/mri_inputs.py"))!=0) stop("MRI input extraction failed")
 dict <- fread("reference/mri/dictionary.csv")
 stopifnot(nrow(dict)==260,!anyDuplicated(dict$field_id))
 dict[,column:=paste0("p",field_id,"_i2")]
 dict[,icv:=family %in% c("Volume139","WMH")]
 keys <- c("p20644","p20643","p20735","p20734","coffee_delta","tea_delta","edu_degree","edu_age")
 covs <- c("age_scan","age2","sex","ethnic.c","site")
 extra <- c("bmi","smoke_status","alcohol_status","pa_met_tot","income","tdi")
 dat <- as.data.frame(readRDS(cohort))[c("eid",keys[c(1:4,7:8)],"sex","ethnic.c","date_flt",extra)]
 v <- fread(file.path(dest,"inputs/visit.tsv"))
 m <- fread(file.path(dest,"inputs/mri.tsv"))
 for(t in list(dat,v,m)) stopifnot(!anyNA(t$eid),!anyDuplicated(t$eid))
 i <- match(dat$eid,v$eid); j <- match(dat$eid,m$eid)
 keep <- which(!is.na(i)&!is.na(j))
 n0 <- nrow(dat)
 dat <- dat[keep,];v <- v[i[keep]];m <- m[j[keep]]
 dat$age_scan <- v$p21003_i2
 dat$age2 <- (dat$age_scan-60)^2
 dat$site <- factor(v$p54_i2)
 dat$icv <- m$p26521_i2;dat$icv[dat$icv<=0] <- NA_real_
 dat$coffee_delta <- dat$p20643-dat$p20644
 dat$tea_delta <- dat$p20734-dat$p20735
 yy <- as.matrix(m[,dict$column,with=FALSE]);rm(m);gc()
 stopifnot(is.numeric(yy),nrow(yy)>100)
 yy[!is.finite(yy)|yy<0] <- NA_real_
 for(k in which(dict$family=="ThicknessDK")) yy[which(yy[,k]==0),k] <- NA_real_
 for(k in which(dict$family=="FA27")) yy[which(yy[,k]>1),k] <- NA_real_
 any_mri <- rowSums(!is.na(yy))>0
 days <- as.numeric(as.Date(v$p53_i2)-as.Date(dat$date_flt))[any_mri]
 save_mri(data.table(cohort=n0,visit_match=nrow(dat),observed=sum(any_mri),scan_before=sum(days<0,na.rm=TRUE),
    same_day=sum(days==0,na.rm=TRUE),scan_after=sum(days>0,na.rm=TRUE),timing_missing=sum(is.na(days)),
    median_days=median(days,na.rm=TRUE)),"eligibility")
 dat <- dat[any_mri,];yy <- yy[any_mri,,drop=FALSE]
 dict[,n_observed:=colSums(!is.na(yy))]
 save_mri(dict[,.(field_id,label,family,column,icv,n_observed)],"fields")
 # Group only identical outcome masks and identical ICV requirements.
 masks <- vapply(seq_len(ncol(yy)),function(k)paste0(dict$icv[k],":",paste(which(is.na(yy[,k])),collapse=",")),character(1))
 groups <- split(seq_len(ncol(yy)),match(masks,unique(masks)))
 fit_block <- function(e,model) {
   adj <- c(covs,if(e %in% keys[1:6]) "edu_degree",if(model=="extended") extra)
   message(model," / ",e)
   rbindlist(lapply(groups,function(g){
     cols <- c(adj,if(dict$icv[g[1]])"icv")
     ok <- complete.cases(dat[c(e,cols)]) & !is.na(yy[,g[1]])
     n <- sum(ok)
     ans <- dict[g,.(field_id,family,label,atlas_key,icv)]
     ans[,':='(exposure=e,model=model,N=n,beta=NA_real_,SE=NA_real_,P=NA_real_,LCI=NA_real_,HCI=NA_real_,status="insufficient_N")]
     if(n<100) return(ans)
     z <- droplevels(dat[ok,cols,drop=FALSE])
     z <- z[vapply(z,function(a)length(unique(a))>1L,logical(1))]
     X <- model.matrix(~.,z)
     # Residualized predictor gives the full-model slope and its HC1 influence.
     x <- dat[[e]][ok]
     if(e!="edu_degree") x <- as.numeric(scale(x))
     if(anyNA(x))return(ans[,status:="constant_exposure"])
     Q <- qr(X)
     u <- qr.resid(Q,x)
     ss <- sum(u^2)
     df <- n-Q$rank-1L
     if(ss<1e-9 || df<=0) return(ans[,status:="not_estimable"])
     Y <- scale(yy[ok,g,drop=FALSE])
     bh <- drop(crossprod(u,Y))/ss
     res <- qr.resid(Q,Y)-outer(u,as.numeric(bh))
     sh <- sqrt(n/df*colSums((res*u)^2))/ss
     ans[,':='(beta=as.numeric(bh),SE=as.numeric(sh))]
     ans[,':='(LCI=beta-qt(.975,df)*SE,HCI=beta+qt(.975,df)*SE,P=2*pt(-abs(beta/SE),df),
               status=ifelse(is.finite(beta)&is.finite(SE)&SE>0,"ok","not_estimable"))]
     ans[status!="ok",P:=NA_real_]
     ans
   }))
 }
 r <- rbindlist(lapply(c("primary","extended"),function(mo) rbindlist(lapply(keys,fit_block,model=mo))))
 stopifnot(nrow(r)==4160,!anyDuplicated(r,by=c("exposure","model","field_id")))
 r[,domain:=ifelse(exposure %in% keys[1:6],"preference","education")]
 r[,q_domain:=p.adjust(P,"BH",n=.N),by=.(domain,model)]
 r[,q_family:=p.adjust(P,"BH",n=.N),by=.(exposure,family,model)]
 r[,q_all:=p.adjust(P,"BH",n=.N),by=model]
 r[,adjustment:=ifelse(domain=="preference","age_scan + age_scan^2 + sex + ethnicity + site + degree","age_scan + age_scan^2 + sex + ethnicity + site")]
 r[model=="extended",adjustment:=paste(adjustment,paste(extra,collapse=" + "),sep=" + ")]
 r[icv==TRUE,adjustment:=paste(adjustment,"+ ICV")]
 save_mri(r,"mri_results")
 save_mri(r[model=="primary" & q_domain<.05][order(P)],"mri_hits")
 save_mri(r[,.(planned=.N,valid=sum(status=="ok"),min_n=min(N),max_n=max(N),
   hits_domain=sum(q_domain<.05,na.rm=TRUE),hits_all=sum(q_all<.05,na.rm=TRUE)),by=.(model,exposure,family)],"summary")
 if(any(r$status!="ok"))warning("Some MRI tests were not estimable. Inspect mri_results.csv")
})


if (!length(part) || any(part %in% c("--mri","--mri-plots"))) local({
 library(data.table)
 dest <- "analysis/13_individual/mri"
 r <- fread(file.path(dest,"mri_results.csv"))
 lab <- c(p20644="Unsweetened\ncoffee",p20643="Sweetened\ncoffee",p20735="Unsweetened\ntea",p20734="Sweetened\ntea",
          coffee_delta="Coffee\ndiff.",tea_delta="Tea\ndiff.",edu_degree="University\ndegree",edu_age="Leaving\nage")
 fam <- c(ThicknessDK="Cortical thickness",Volume139="Grey matter volume",FA27="Fractional anisotropy",
          MD27="Mean diffusivity",WMH="White matter hyperintensity volume")
 ink <- "#17324A"
 # Same MRI endpoint for a preference and education. Conjunction tests, no mediation.
 joint <- merge(r[domain=="preference",.(field_id,family,label,model,preference=exposure,b_pref=beta,p_pref=P)],
                r[domain=="education",.(field_id,model,education=exposure,b_edu=beta,p_edu=P)],
                by=c("field_id","model"),allow.cartesian=TRUE)
 joint[,p_both:=pmax(p_pref,p_edu)]
 joint[,q_both:=p.adjust(p_both,method="BH",n=.N),by=model]
 joint[,same_direction:=sign(b_pref)==sign(b_edu)]
 fwrite(joint[order(model,p_both)],file.path(dest,"mri_education_overlap.csv"))
 fwrite(joint[,.(tests=.N,hits=sum(q_both<.05,na.rm=TRUE),same=sum(same_direction & q_both<.05,na.rm=TRUE)),
   by=.(model,preference,education)],file.path(dest,"overlap_counts.csv"))
 a <- r[model=="primary"]
 stopifnot(nrow(a)==2080,!anyDuplicated(a,by=c("field_id","exposure")))
 limits <- max(.01,ceiling(max(abs(a$beta),na.rm=TRUE)*100)/100)
 source("scripts/lib/figure_style.R",local=TRUE,encoding="UTF-8")
 short <- function(x) {
  x <- sub(" generated by parcellation.*","",x)
  x <- sub("^Weighted-mean (FA|MD) .*in tract ","",x)
  x <- sub(" [(]from [dT].*$","",x)
  x <- sub("^Volume of grey matter in |^Mean thickness of ","",x)
  x <- sub(" in the left hemisphere"," (L)",x)
  x <- sub(" in the right hemisphere"," (R)",x)
  x <- sub("Total volume of white matter hyperintensities.*","White matter hyperintensities",x)
  gsub("right","R",gsub("left","L",x))
 }
 modality <- c(Volume139="GMV",ThicknessDK="Thickness",FA27="FA",MD27="MD",WMH="WMH")
 draw <- function(y,title,H){
   id <- unique(y$field_id); n <- length(id)
   headrow("A",title)
   labels <- short(y$label[match(id,y$field_id)])
   if(uniqueN(y$family)>1)labels <- paste(modality[y$family[match(id,y$field_id)]],labels,sep="   /   ")
   ht <- min(23,(H-149)/n)
   xx <- 382+39*(0:7)+c(rep(0,6),14,14)
   yy <- 109+ht*(seq_len(n)-1)
   txt(26,39,"Square area shows magnitude. Crosses mark domain BH q >= 0.05.",8.2,"left")
   key(630,32,limits,"MRI coefficient")
   boxx(363,57,233,14,bar);boxx(611,57,77,14,bar)
   txt(c(479,650),64,c("Beverage preferences","Education"),8.3,bold=TRUE)
   txt(xx,84,unname(lab),8)
   glyph(xx[match(y$exposure,names(lab))],yy[match(y$field_id,id)],y$beta,y$q_domain,limits,39,ht)
   txt(355,yy,labels,min(8.7,625/max(nchar(labels))),"right")
   txt(360,H-22,"Effect in MRI SD per predictor SD or degree vs no degree. Preference models adjust for degree.",8.1)
   txt(360,H-10,"Diff. = sweetened minus unsweetened. Leaving age is measured among non-graduates.",8.1)
 }
 pdf(file.path(dest,"mri_heatmaps.pdf"),width=10,height=9,useDingbats=FALSE)
 for(f in names(fam)){
   ids <- sort(unique(a[family==f,field_id]))
   chunks <- split(ids,ceiling(seq_along(ids)/24))
   for(k in seq_along(chunks)){
     grid.newpage()
     draw(a[field_id %in% chunks[[k]]][order(field_id)],sprintf("%s    /    %d of %d",fam[f],k,length(chunks)),648)
   }
 }
 dev.off()
 best <- unique(a[domain=="preference" & status=="ok"][order(P)],by="field_id")[1:12]
 pick <- a[field_id %in% best$field_id][order(match(field_id,best$field_id))]
 fig("mri_overview",425,function() draw(pick,"MRI measures ranked by the smallest preference P value",425))
 s <- merge(best,r[model=="extended",.(exposure,field_id,beta_ext=beta,lo_ext=LCI,hi_ext=HCI,q_ext=q_domain)],by=c("exposure","field_id"))
 setorder(s,P)
 fwrite(s,file.path(dest,"mri_top12.csv"))
 fig("mri_forest",420,function(){
   headrow("B","Associations with selected MRI measures")
   xx <- c(405,597)
   txt(c(78,242,405,597),39,c("Preference","MRI measure","Primary","Extended adjustment"),9.2,bold=TRUE)
   yy <- seq(66,352,26)
   ss <- s[order(match(exposure,names(lab)),P)]
   z <- match(ss$exposure,names(lab))
   for(j in unique(z)){
     w <- which(z==j)
     boxx(25,min(yy[w])-12,108,length(w)*26-1,c(pcols,"#5C5980","#5C5980")[j])
     txt(79,mean(yy[w]),pref[j],8.5,bold=TRUE,color="white")
   }
   regions <- paste(modality[ss$family],short(ss$label),sep=" / ")
   for(j in seq_along(yy)){
     boxx(137,yy[j]-12,177,24,NA,"#B8C3CB")
     txt(142,yy[j],paste(strwrap(regions[j],width=42),collapse="\n"),7.8,"left")
   }
   L <- ceiling(100*max(abs(c(ss$LCI,ss$HCI,ss$lo_ext,ss$hi_ext)),na.rm=TRUE))/100
   for(j in 1:2){
     x <- xx[j]
     b <- if(j==1)ss$beta else ss$beta_ext
     lo <- if(j==1)ss$LCI else ss$lo_ext
     hi <- if(j==1)ss$HCI else ss$hi_ext
     q <- if(j==1)ss$q_domain else ss$q_ext
     col <- if(j==1)ifelse(b>0,red,blue) else rep("#536378",length(b))
     ln(x,53,x,369,"#8BA2B6",.7,2)
     ln(x+lo/L*72,yy,x+hi/L*72,yy,col,1.3)
     dot(x+b/L*72,yy,col,2.4)
     ln(x-72,369,x+72,369,"#536378")
     txt(x+c(-72,0,72),379,c(-L,0,L),8)
     txt(x+86,yy,ifelse(q<.05,"*",""),10,bold=TRUE)
   }
   txt(365,396,"MRI SD per SD of preference (95% CI). Asterisks mark domain BH q < 0.05.",8.4)
   txt(365,409,"One preference per MRI measure, selected by primary P value. Differences are sweetened minus unsweetened.",8.1)
 })
})
}
