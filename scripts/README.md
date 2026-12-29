# Shared genetic architecture between noncognitive educational attainment and unsweetened coffee and tea preference

## 当前文稿范围

本版包括主图 1–5、附图 S1–S5 和附表 1–28，分别见 `main/flt_edu.docx`、`main/SFigures.docx` 和 `main/STables.xlsx`。以下表号以投稿版 STables 为准。工作版 `analysis/main_table/Supplementary Tables.xlsx` 的表号不同。

**本版未纳入 LAVA 局部遗传相关、MiXeR 多基因重叠、苦味偏好及替代认知指标分析、个体 MRI、共定位或本地 PheWAS 扫描的结果。** 相关脚本和历史输出保留供独立探索。复现本文无需运行这些分析。图 5 的脑组织富集来自 GTEx v8 基因表达数据，与个体 MRI 分析分开。

| 主图及绘图脚本 | 本文报告的内容 | 分析步骤 | 附图 | 附表 |
|---|---|---|---|---|
| Fig. 1 · `fig1.R` | UK Biobank 学位关联、实际加糖、摄入、最高偏好组及行为和人体测量特征 | 13 的 `13_paper` 入口 | — | 1、8–12 |
| Fig. 2 · `fig2.R` | LDSC、HDL、遗传相关差异、条件遗传相关、双向 UVMR。MRlap 仅作敏感性分析 | 01、02、05、06 | S1 跨饮料遗传相关 | 2–7、13–16 |
| Fig. 3 · `fig3.R` | 六组 PLACO+ 曼哈顿图与 PheWAS 词云，正文展示 NonCogEA 和 CogEA | 07–10 | S2 总体 EA | 17–19 |
| Fig. 4 · `fig4.R` | FUMA、MAGMA、SMR/HEIDI、5q14.3 区域及 rs6452792 的八表型效应 | 07–09、11、16 | S3 总体 EA | 20–24 |
| Fig. 5 · `fig5.R` | MAGMA 基因集、Metascape、30 类一般组织和 13 类脑组织 | 09、11、15 | S4 总体 EA，S5 六组一般组织 | 25–27 |

附表 28 记录 GWAS 来源。代码中的 `ses/edu` 使用 Okbay 等（2022，DOI 10.1038/s41588-022-01016-z）的项目输入，记录的 N 为 765,283。请勿替换为另一个目录 `ses/ea`。CogEA 与 NonCogEA 分别对应 `ses/cog` 和 `ses/noncog`。

## 表型与方向

| 饮料 | 无糖 | 加糖 | 差值（加糖减无糖） |
|---|---|---|---|
| 咖啡 | G741 / p20644 | G740 / p20643 | G738 / p20643 − p20644 |
| 茶 | G858 / p20735 | G857 / p20734 | G855 / p20734 − p20735 |

个体数据与 GWAS 均保留原始方向。差值为正表示更喜欢加糖。图 1a 以标准化偏好为暴露，以是否取得大学学位为结局，调整年龄、性别、族群和地区。遗传相关是对称指标。图 2b 比较加糖和无糖评分各自的 NonCogEA − CogEA 遗传相关差异，图 2c 包括直接估计的差值表型。双向 MR 分别报告偏好到教育和教育到偏好。

## 复现当前文稿

### 本地和服务器路径

保留同一目录结构，根目录下有 projects/flt_edu、data、files 和 software。Windows 本地根目录为 D:/，服务器为 D:/用户/sph-xwy。脚本从当前文件位置自动定位根目录。更新时完整替换 scripts（含 lib），重新 Source 本机的 00_run.R，核对控制台 Project 和 Data。直接 Source 已保存的编号脚本同样适用。若只运行选中行，请先切换到项目根目录。

Windows 由 wsl.exe 切换到对应项目目录，Linux 端按自身工作目录定位数据。WSL 相关步骤仍需安装对应软件、R 包和参考资源。切换机器后建议重跑 02_joint，以刷新中间文件和时间戳。

编号脚本将结果写到 `analysis/<脚本名去掉.R>`。保留 `scripts/lib`、数据、LD 参考及网站下载包。日志位于 `logs/`。UKB 个体级文件仅在授权环境使用。首次在 RStudio 打开 `scripts/00_run.R` 并点击 Source 加载函数，按下面的区块逐步运行。全套 `check` 还会检查可选 MiXeR 环境，当前流程无需启动该检查。

~~~r
# 可从项目根目录加载入口
source("scripts/00_run.R", encoding = "UTF-8")

# 个体数据。跳过 MRI，直接 Source 13_individual.R 会包含 MRI
run_step("13_paper")

# 全局遗传相关与联合模型
run_step("01_rg", "02_joint")

# 以下两个步骤相互独立
run_step("05_uvmr")
run_step("06_mrlap")

# 共享位点及网站输入。07 不依赖 01、02 或 MR
run_step("07_placo", "08_export")
run_step("16_region5q14")  # 07 完成后即可运行

# 完成下文 FUMA 和 SMR 提交并解压后
run_step("09_integrate", "10_phewas", "11_magma")
run_step("15_enrichment")  # 导出 Metascape 输入
# 分别提交六份基因列表并放回原生结果后
run_step("15_enrichment")  # 导入 Metascape 结果
~~~

### 结果核对

- **01、02**　`01_rg/global18.csv` 含 18 对 × 2 种方法，按方法分别做 BH 校正。表 2 最后两列 `gcov_int`、`gcov_int_se` 为 LDSC 双变量截距及标准误，HDL 行留空。`02_joint/joint_contrasts.csv` 保存对比、置信区间及原检验族的 Holm 校正。
- **05、06**　分别读取 `05_uvmr/uvmr36_only.csv`、`uvmr_methods.csv` 和 `06_mrlap/mrlap36.csv`。每个方向按 18 个计划检验校正 IVW。无糖茶作为暴露时没有可用工具变量，茶差值的 MRlap 仅有两个工具变量，未通过校正条件。CogEA 和 NonCogEA 的 MRlap 使用近似样本量。两步均完成后可选 `run_step("mr_compare")` 汇总。
- **07–10**　无糖咖啡、无糖茶各配对 EA、CogEA 和 NonCogEA。FUMA 探索性阈值为 P < 1×10⁻⁵，单独标记 P < 5×10⁻⁸ 的位点。PheWAS 主图从 `10_phewas/plot_phenotypes.tsv` 和 `source_coverage.tsv` 读取覆盖完整的来源。旧文件名 `09_integrate/lead_lava.tsv` 在没有 LAVA 结果时也会生成，10 和图 4 使用其中的位点信息。图 3 直接匹配 FUMA 和 PLACO+，无需该表。07 仍使用 `reference/lava/ref` 下的坐标和分区参考文件，请保留。使用参考文件不涉及局部相关检验。
- **11、15**　图 5 使用 MAGMA 及 Metascape 结果。组织检验的校正范围为全部 30 类一般组织或 54 类特定组织，脑组织展示其中 13 类。第 15 步还会产生 deTS 等探索性结果，本版未报告。
- **13**　`13_paper` 从数据准备开始，跳过影像分析。仅复用基础结果更新饮食及行为可用 `run_step("13_profiles")`。图 1 读取 `13_individual/profiles/`。离校年龄及额外模型未作为正文结果。加糖剂量缺失不记作零，最高偏好组为原始评分 9 分，各组可重叠。需要 diet.fudan、behavioral、lifestyle_36vars 和 rap/diet.tab.gz。
- **16**　依赖 07、八份索引 GWAS、tabix、PLINK 1.9 及 1000 Genomes EUR。图 4c 读取 `16_region5q14/region.csv`，图 4d 读取 `allele_effects.csv` 中 rs6452792-G 的八项效应。附表保留原始 16 项检验。

## 网站提交与下载

1. 先看 08_export/upload.tsv。六个 PLACO+ 上传 SNP2GENE，保持原文件名。统一使用 leadP=1e-5、gwasP=0.05、1000G EUR、独立显著 SNP 和 lead SNP 的 r² 阈值 0.6、0.1，合并距离 250 kb，位置映射 10 kb。建议统一 GTEx v8 全部 13 个脑组织、全血及 eQTLGen，并保持 MHC、染色质互作等设置一致。咖啡 158240、茶 158072 仅为网站占位 N，PLACO+ 无单一真实 N。每个任务开启 MAGMA 和 GTEx v8 组织分析。N 为代理值，记录实际设置并谨慎解释。
2. 六个下载包分别解压到 09_integrate/fuma_result/<job>/。可保留 FUMA_job 编号或使用 EA_Coffee_PLACOplus_1e-5 等名称。09 递归查找 params.config，按原始上传文件名、leadP=1e-5、EUR 和 GRCh37 核对，跳过旧阈值。同一输入只保留一份符合条件的结果。确保 params.config、genes.txt、leadSNPs.txt 等直接位于该层。EA 对应 edu。
3. 直接使用上述六个下载包中的 MAGMA 输出。无需上传 MAGMA_input。确认有 magma.genes.out、magma.gsa.out 和两层 GTEx 组织结果。若未勾选 MAGMA，只需补跑对应 PLACO+ 任务，同一配对只保留一个完整下载包在结果目录中。
4. 五个 SMR 输入在 08_export/SMR_input。Cog 和 NonCog 使用 1000G EUR 代理频率、剔除回文位点并保留缺失 N。统一选择相同脑和血液数据源。下载的合并表放入 09_integrate/smr_result，依次命名为 edu_eSMR.merged.tsv、cog_eSMR.merged.tsv、non-cog_eSMR.merged.tsv、G741_eSMR.merged.tsv、G858_eSMR.merged.tsv。注意 non-cog 有连字符。缺失 HEIDI 不算通过。
5. 文件齐全后运行 run_step("09_integrate","10_phewas") 和 run_step("11_magma")。映射、SMR 及落在同一区域只能支持候选基因或区域，不能据此断言共享因果变异。

### Metascape

Metascape/key.tsv 给出 L1 到 L6 的对应关系。为保留独立的组内结果，分别提交 L1.txt 至 L6.txt，物种均选人，记录网站版本、背景及识别基因数。把每个原生结果包分别解压到 Metascape/L1 至 L6 下，保留 Enrichment_GO/_FINAL_GO.csv，重跑 15 即可读取原生 q 值并选择各簇代表。six_lists.csv 可额外用于网站多列表比较，该模式的合并结果不能当作六个独立结果导入。

## 生成正文及附录图片

从项目根目录运行以下代码，或在 RStudio 分别 Source 对应脚本。每个脚本从已有结果绘图，不会重新拟合模型或自动更新 Word 和 Excel。

~~~r
for (i in 1:5) source(sprintf("scripts/fig%d.R", i), encoding = "UTF-8")
~~~

主图 PDF 和 PNG 在 `analysis/main_plot/`，图注在 `legends/`。本版仅收录 `supplementary/` 下列五张附图，按文件名选择，避免混入历史文件。

| 编号 | 文件名（不含扩展名） |
|---|---|
| S1 | Fig2_Supp_Cross_beverage |
| S2 | Fig3_Supp_EA |
| S3 | Fig4_Supp_EA |
| S4 | Fig5_Supp_EA |
| S5 | Fig5_Supp_general |

## 保留代码，未纳入当前文稿

| 脚本或入口 | 用途及范围 |
|---|---|
| `03_lava.R`、`fig_lava.R` | 局部遗传相关。可选流程为 02 后运行 `run_step("03_lava")`，再单独 Source `scripts/fig_lava.R`。读取 `analysis/03_lava/lava_six.csv`，仅在 `analysis/03_lava/plots/` 输出图和图注。旧版 Fig3_Supp_LAVA 不属于附图 S1–S5。 |
| `04_mixer.R` | MiXeR 单性状和双性状拟合。可选入口为 04_mixer_check、04_mixer_prep、04_mixer_uni、04_mixer_bi。 |
| `12_coloc.R` | 旧候选区域的共定位探索。文中基因映射与 SMR/HEIDI 证据不等同于共定位。 |
| `13_individual.R` 中的 MRI 模块 | 影像关联、热图、森林图及脑图谱。单独入口为 13_mri、13_mri_plots 和 13_anatomy。完整的 13_individual 会自动执行 MRI。 |
| `14_bitter.R` | 苦味偏好与替代认知指标敏感性分析。 |
| `10_local` | 本地 GWAS 扫描，与图 3 的公开数据库 PheWAS 分开。 |
| `fig_manhattan_phewas.R`、`fig_enrichment.R` | 旧版独立绘图脚本。当前图 3–5 已覆盖本文所需展示，无需运行。 |

<details>
<summary>可选 MRI 模块的环境与分析说明（本版未使用）</summary>

服务器保留项目中的 reference/mri/dictionary.csv、scripts/lib/mri_inputs.py。原始 UKB 文件为根目录下 data/phe/ukb/phe/rap/img.tab.gz 和 rap/raw/pheno.tab.gz。首次从大表按列提取需要数分钟，之后按路径、文件大小和修改时间复用缓存。analysis/13_individual/mri/inputs 含个体级数据，只留在授权环境，勿分享。不要同时启动两个 MRI 任务。

- 影像访视 instance 2。扫描年龄 21003、中心 54、日期 53。体积与 WMH 加调颅内容积 26521。每个模型单独使用完整观测，排除负值、零厚度和 FA 大于 1 的值。WMH 沿用原项目直接标准化。
- 分别拟合六项偏好和学位、离校年龄。差值为加糖减无糖。MRI 和连续预测变量按各模型分析样本标准化，学位按有与无比较。离校年龄只分析无学位者。采用 HC1 稳健标准误。饮品模型调整学位，教育模型不调整偏好。共同协变量为扫描年龄及其平方、性别、族群及扫描中心。扩展模型再调 BMI、吸烟、饮酒、身体活动、收入和 TDI。扩展模型样本可能不同，不能把效应变化直接解释为中介。
- 主结果看 mri_results.csv 的 primary 和 q_domain，每套模型分别对 1560 项偏好或 520 项教育关联做 BH 校正。q_all 覆盖该模型的 2080 项。另保留单个预测变量各影像类别的 q_family。热图星号采用 q_domain < 0.05。
- mri_education_overlap.csv 按同一个 MRI 指标匹配两侧，p_both 取两个 P 的较大值，每套模型对 3120 个联合检验做 BH 校正。overlap_counts.csv 中 hits 为 q_both < 0.05 的数量，same 为其中同向数量。只反映共同表型关联，不能证明共享遗传、因果或脑影像中介。图中前 12 项按主模型最小偏好 P 值选择，每个 MRI 指标只保留一个偏好。扫描和问卷先后顺序见 eligibility.csv。

### 可选的个体图和脑影像图

Source 00_run.R 后，run_step("13_plots", "13_mri_plots") 仅用汇总表更新图。profiles/individual_profiles.pdf 为单页 A–D 四联图，单图有 PDF 和 PNG。雷达图按每个摄入类别在四个 9 分组之间做 min-max 缩放，原始克数见 radar.csv。热图方块面积为绝对效应的相对大小，蓝负红正，叉号表示 BH q ≥ 0.05。mri/mri_overview.pdf 为筛选的 12 项，mri/mri_heatmaps.pdf 含全部 260 项，mri/mri_forest.pdf 比较两套调整模型。

run_step("13_anatomy") 单独生成 mri/mri_anatomy.pdf 和 PNG，使用当前主模型 q_domain < 0.05 的皮层厚度、FA 和 MD 结果。图谱为 ENIGMA fsa5 与 UKB 群体平均白质束。灰色区域含未测量与未达阈值区域，每行及每类各用独立色标。图谱不代表个体影像。更新回归后需要另运行该步骤。需要兼容的 Python 3.12 及本地共享图谱和绘图依赖，默认从同级 dose/.tools 加载 enigma_packages、ENIGMA、mri_plot_packages 和 mri_atlases/ukb_tracts27。可设置 FLT_MRI_PYTHON、FLT_MRI_TOOLS。常规 R 绘图不依赖这些图谱。

</details>
