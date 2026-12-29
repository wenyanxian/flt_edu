# FLT × 教育重跑指南

在 Windows RStudio 中，直接打开 01 至 14 对应的 R 文件并点击 Source 即可启动该项分析。长任务会立即运行。04_mixer.R 默认只准备数据，准备数据不依赖容器。拟合前在控制台执行 run_step("04_mixer_check")，检查当前 WSL 的容器运行环境和参考文件。00_run.R 是批量入口，Source 只加载函数。lib 存放共用函数、汇总和跨语言依赖，无需单独运行。首次建议按下列顺序执行。

~~~r
# 先在 RStudio 中打开当前项目 scripts/00_run.R 并点击 Source
# 或使用 source(file.choose(), encoding="UTF-8") 选中 00_run.R
run_step("check")
run_step("01_rg", "02_joint", "03_lava")
# 下面这行可以独立运行
run_step("07_placo", "08_export")
~~~

脚本自己切换目录。分析结果、中间文件和网站返回结果放在 项目的 analysis 下。每个编号脚本的输出目录与文件同名（去掉 .R），例如 01_rg.R 对应 analysis/01_rg/。下表的路径相对 analysis。运行入口日志在项目根目录的 logs 下。原始 GWAS、LD 参考和 UKB 继续读取根目录下的 data，依赖本机 Windows R、Python 和 WSL。请保留 reference/lava 和 scripts/lib。可以从空的 analysis 目录启动全流程。清空前停止任务，并备份要保留的结果，尤其是 FUMA、SMR 和 MAGMA 下载文件。清空后需从头重跑，08_export 会重新创建网站结果目录。旧项目无需参与正式运行。部分步骤复用缓存或覆盖同名表，切换输入前先备份。不要同时启动写入同一目录的任务。

## 本地和服务器路径

保留同一目录结构，根目录下有 projects/flt_edu、data、files 和 software。Windows 本地根目录为 D:/，服务器为 D:/用户/sph-xwy。脚本从当前文件位置自动定位根目录。更新时完整替换 scripts（含 lib），重新 Source 本机的 00_run.R，核对控制台 Project 和 Data。直接 Source 已保存的编号脚本同样适用。若只运行选中行，请先切换到项目根目录。

Windows 由 wsl.exe 切换到对应项目目录，Linux 端按自身工作目录定位数据。WSL 相关步骤仍需安装对应软件、R 包和参考资源。切换机器后建议重跑 02_joint，以刷新中间文件和时间戳。

## 分析集

咖啡无糖 G741、加糖 G740、差值 G738，茶无糖 G858、加糖 G857、差值 G855。教育使用 ses/edu、ses/cog、ses/noncog。两项原始差值均为加糖减无糖，global18.csv、joint_contrasts.csv 和双向 MR 主汇总统一为无糖减加糖。原始 GWAS 和部分中间表保留原方向。UKB 配对模型直接计算无糖减加糖。

|运行名|分析及主要输出|
|---|---|
|01_rg|18 对 LDSC 和 HDL。01_rg/global18.csv 每种方法单独校正 18 项|
|02_joint|联合 LDSC、GenomicSEM、条件相关及配对检验。02_joint/joint_contrasts.csv 含 NonCog 减 Cog 的差值、区间和分组 Holm 校正。02_joint/genomicsem 保存 S、V 和截距。另用食物、人格、认知等辅助性状|
|03_lava|依赖 02。2 个无糖表型 × 3 个教育表型，2495 个区域。03_lava/full/all_loci.csv 保留未通过筛选和报错状态。03_lava/lava_summary.csv、lava_six.csv 汇总可检验结果。未通过筛选不能当作零相关|
|07_placo|可直接运行，无需 01–03。blocks37.tsv 只标记参考分区。六对 PLACO+，07_placo 保存全量结果，07_placo/PLACO_six.tsv 列出 1e-5、5e-8 及 5e-8/6 计数|
|08_export|依赖 07。产生 08_export/upload.tsv，逐行给出 11 项任务的输入、N、是否开启 MAGMA|
|05_uvmr|独立运行 18 对双向 MR。05_uvmr/uvmr36_only.csv 和 uvmr_methods.csv。每个方向按 18 项校正 IVW。先检查状态、工具数、F、异质性、Egger 和 Steiger|
|06_mrlap|独立运行，可与 05 分别启动。06_mrlap/mrlap36.csv 保留 36 个计划方向，查看 status 区分成功、校正无效与失败。两个方向有信号也不能直接认定双向因果|
|09_integrate|六个 FUMA 和五个 SMR 返回后运行。09_integrate/lead_lava.tsv 在有 LAVA 结果时按 GRCh37 匹配区域，缺失时标记 not_available。后补 LAVA 后重跑 09 即可，09_integrate/review_1e5 汇总映射、跨饮品基因和同探针 SMR、HEIDI|
|10_phewas|依赖 09。按 FUMA lead rsID 查询 GWAS Catalog、OpenGWAS，导入 GWAS_Atlas/rsID.csv。P < 1e-5，Catalog 补查关联的 IndSig SNP。主图只用覆盖全部 lead 的数据库，见 plot_phenotypes.tsv。|
|10_local|可选，本地 GWAS 扫描（GRCh38），单独输出 lead_associations.tsv|
|11_magma|六个 PLACO+ 的 FUMA 结果齐全即可，独立于 SMR。11_magma/MAGMA_summary.tsv 汇总基因、基因集、两层组织。保留原始 P，并输出每个配对每类的 BH、Bonferroni 以及跨六对同类的校正。|
|13_individual|可独立运行。UKB 学位和离校年龄、六项偏好，以及同一人加糖与无糖评分差、茶与咖啡差异。13_individual/data、13_individual/association、13_individual/asymmetry。摄入、行为、教育森林图、两张热图和最高偏好组雷达图在 13_individual/profiles 下。离校年龄限无学位人群，个体数据留在本地|
|04_mixer_prep、04_mixer_check、04_mixer_uni、04_mixer_bi|可选。先检查 04_mixer/univariate.tsv 和拟合日志，确认单性状可解释再运行双性状|
|12_coloc|可选。12_coloc/four 仅复核旧研究选定的四个区域。新发现需重新选区和探针|
|14_bitter|可选。输出位于 14_bitter。完成 02 后进行苦味偏好和替代认知指标敏感性分析|

05 和 06 可任意顺序运行，也可在两个 R 会话并行运行。两项均结束后可选运行 `run_step("mr_compare")`，仅生成 06_mrlap/uvmr36.csv 和配套方法表，无需重跑模型。单独重跑后如需更新联合表，请再次执行该命令。

01、05、06、07 可指定单个教育表型，例如 run_step("05_uvmr", y="cog")。只有默认一次指定三个教育表型才会自动生成跨表型汇总。失败时先看 logs 最新日志，修复后从相应步骤继续。目录名 flt_ses_edu 表示 FLT 和 ses/edu 的配对。

## 网站提交与下载

1. 先看 08_export/upload.tsv。六个 PLACO+ 上传 SNP2GENE，保持原文件名。统一使用 leadP=1e-5、gwasP=0.05、1000G EUR、独立显著 SNP 和 lead SNP 的 r² 阈值 0.6、0.1，合并距离 250 kb，位置映射 10 kb。建议统一 GTEx v8 全部 13 个脑组织、全血及 eQTLGen，并保持 MHC、染色质互作等设置一致。咖啡 158240、茶 158072 仅为网站占位 N，PLACO+ 无单一真实 N。每个任务开启 MAGMA 和 GTEx v8 组织分析。N 为代理值，记录实际设置并谨慎解释。
2. 六个下载包分别解压到 09_integrate/fuma_result/<job>/。可保留 FUMA_job 编号或使用 EA_Coffee_PLACOplus_1e-5 等名称。09 递归查找 params.config，按原始上传文件名、leadP=1e-5、EUR 和 GRCh37 核对，跳过旧阈值。同一输入只保留一份符合条件的结果。确保 params.config、genes.txt、leadSNPs.txt 等直接位于该层。EA 对应 edu。
3. 直接使用上述六个下载包中的 MAGMA 输出。无需上传 MAGMA_input。确认有 magma.genes.out、magma.gsa.out 和两层 GTEx 组织结果。若未勾选 MAGMA，只需补跑对应 PLACO+ 任务，同一配对只保留一个完整下载包在结果目录中。
4. 五个 SMR 输入在 08_export/SMR_input。Cog 和 NonCog 使用 1000G EUR 代理频率、剔除回文位点并保留缺失 N。统一选择相同脑和血液数据源。下载的合并表放入 09_integrate/smr_result，依次命名为 edu_eSMR.merged.tsv、cog_eSMR.merged.tsv、non-cog_eSMR.merged.tsv、G741_eSMR.merged.tsv、G858_eSMR.merged.tsv。注意 non-cog 有连字符。缺失 HEIDI 不算通过。
5. 文件齐全后运行 run_step("09_integrate","10_phewas") 和 run_step("11_magma")。映射、SMR 及落在同一区域只能支持候选基因或区域，不能据此断言共享因果变异。

当前流程不含教育改革自然实验、实际加糖摄入验证、独立队列 PGS 和最终论文组图。全局差异有正式检验，局部 LAVA 仅分别估计六对。

09 使用 07 的 *_hits.tsv 匹配 lead SNP，核对 rsID、染色体和 P 值。review_1e5/lead_match_qc.tsv 记录每个任务的目录与匹配数。lead_lava.tsv 中 pass_5e8 和 pass_strict6 分别标记 P < 5e-8 及 P < 5e-8/6。10_phewas 读取全部已匹配的 lead SNP。

参考 Jiang 等，Nature Communications 2025，https://doi.org/10.1038/s41467-025-59945-2 。沿用 PLACO 汇总统计量进入 FUMA/MAGMA 的流程，本研究使用 PLACO+。1e-5 用于探索性选位点，5e-8 单独标记。11 不执行额外的 deTS 或 Metascape 分析。

## 15_enrichment

完成 09 和 11 后 Source 15_enrichment.R。依赖 data.table、ggplot2 和 deTS。输出在 analysis/15_enrichment。每个配对使用 FUMA 映射基因与 MAGMA 组内 Bonferroni 显著基因的并集，按 Ensembl ID 去重。deTS 按去重基因符号匹配两个参考，取表达特异性分数最高的 5%（严格高于第 95 百分位数），单侧 Fisher 检验，报告组内和每个参考跨六组 BH。另排除 GRCh37 chr6 25–34 Mb 的候选基因作为敏感性分析。图和表均为 PLACO+ 配对分析，网站 N 为饮料样本量代理。
 
Metascape/key.tsv 给出 L1 到 L6 的对应关系。为保留独立的组内结果，分别提交 L1.txt 至 L6.txt，物种均选人，记录网站版本、背景及识别基因数。把每个原生结果包分别解压到 Metascape/L1 至 L6 下，保留 Enrichment_GO/_FINAL_GO.csv，重跑 15 即可读取原生 q 值并选择各簇代表。six_lists.csv 可额外用于网站多列表比较，该模式的合并结果不能当作六个独立结果导入。

## 个体分析

直接 Source 13_individual.R 会从数据准备开始运行全部个体分析。若已有基础结果，先 Source 00_run.R，按需选择一行。

~~~r
run_step("13_profiles")  # 复用 data/dat.base.rds 和 association/associations_base.csv
run_step("13_plots")     # 仅用 profiles 中的 education、intake、radar、behavior 四张 CSV 重画图
~~~

两种模式都只写入 analysis/13_individual/profiles。完整运行和 13_profiles 需提供 Rdata 中的 diet.fudan、behavioral、lifestyle_36vars 以及 rap/diet.tab.gz。无糖减加糖的差值方向用于图表。加糖量只在报告可量化剂量的人群中分析，缺失不视作零。最高偏好组为原始评分 9 分，组间允许重叠。

## 脑影像分析（合并在 13_individual.R）

完整 13_individual 在饮食与行为分析之后自动执行 MRI。已生成 data/dat.base.rds 可直接从 00_run.R 调用 run_step("13_mri")。run_step("13_mri_plots") 只读 mri_results.csv 更新共同关联表和图，不重新拟合。13_plots 仍只画摄入、教育和行为图。

服务器保留项目中的 reference/mri/dictionary.csv、scripts/lib/mri_inputs.py。原始 UKB 文件为根目录下 data/phe/ukb/phe/rap/img.tab.gz 和 rap/raw/pheno.tab.gz。首次从大表按列提取需要数分钟，之后按路径、文件大小和修改时间复用缓存。analysis/13_individual/mri/inputs 含个体级数据，只留在授权环境，勿分享。不要同时启动两个 MRI 任务。

- 影像访视 instance 2。扫描年龄 21003、中心 54、日期 53。体积与 WMH 加调颅内容积 26521。每个模型单独使用完整观测，排除负值、零厚度和 FA 大于 1 的值。WMH 沿用原项目直接标准化。
- 分别拟合六项偏好和学位、离校年龄。差值为无糖减加糖。MRI 和连续预测变量按各模型分析样本标准化，学位按有与无比较。离校年龄只分析无学位者。采用 HC1 稳健标准误。饮品模型调整学位，教育模型不调整偏好。共同协变量为扫描年龄及其平方、性别、族群及扫描中心。扩展模型再调 BMI、吸烟、饮酒、身体活动、收入和 TDI。扩展模型样本可能不同，不能把效应变化直接解释为中介。
- 主结果看 mri_results.csv 的 primary 和 q_domain，每套模型分别对 1560 项偏好或 520 项教育关联做 BH 校正。q_all 覆盖该模型的 2080 项。另保留单个预测变量各影像类别的 q_family。热图星号采用 q_domain < 0.05。
- mri_education_overlap.csv 按同一个 MRI 指标匹配两侧，p_both 取两个 P 的较大值，每套模型对 3120 个联合检验做 BH 校正。overlap_counts.csv 中 hits 为 q_both < 0.05 的数量，same 为其中同向数量。只反映共同表型关联，不能证明共享遗传、因果或脑影像中介。图中前 12 项按主模型最小偏好 P 值选择，每个 MRI 指标只保留一个偏好。扫描和问卷先后顺序见 eligibility.csv。

## FLT–MDD 风格的个体图和脑影像图

Source 00_run.R 后，run_step("13_plots", "13_mri_plots") 仅用汇总表更新图。profiles/individual_profiles.pdf 为单页 A–D 四联图，单图有 PDF 和 PNG。雷达图按每个摄入类别在四个 9 分组之间做 min-max 缩放，原始克数见 radar.csv。热图方块面积为绝对效应的相对大小，蓝负红正，叉号表示 BH q ≥ 0.05。mri/mri_overview.pdf 为筛选的 12 项，mri/mri_heatmaps.pdf 含全部 260 项，mri/mri_forest.pdf 比较两套调整模型。

run_step("13_anatomy") 单独生成 mri/mri_anatomy.pdf 和 PNG，使用当前主模型 q_domain < 0.05 的皮层厚度、FA 和 MD 结果。图谱为 ENIGMA fsa5 与 UKB 群体平均白质束。灰色区域含未测量与未达阈值区域，每行及每类各用独立色标。图谱不代表个体影像。更新回归后需要另运行该步骤。需要兼容的 Python 3.12 及本地共享图谱和绘图依赖，默认从同级 dose/.tools 加载 enigma_packages、ENIGMA、mri_plot_packages 和 mri_atlases/ukb_tracts27。可设置 FLT_MRI_PYTHON、FLT_MRI_TOOLS。常规 R 绘图不依赖这些图谱。
