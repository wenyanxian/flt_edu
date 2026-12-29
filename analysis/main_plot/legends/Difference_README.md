# Difference 表型与检验方向

原始偏好评分越高表示越喜欢。差值越大表示相对更喜欢加糖版本。咖啡为 p20643 − p20644（G738），茶为 p20734 − p20735（G855）。正负方向保留原始 GWAS 编码。人口学和影像结果的 coffee_diff、tea_diff、coffee_delta、tea_delta 遵循相同约定。图 1b 按正、零、负分别归入 Sweetened、Equal、Unsweetened。

## 图 2

- a 和 d 使用原始差值方向。d 为分别控制 CogEA 或 NonCogEA 的偏遗传相关。
- b 使用 [NonCogEA − CogEA]加糖 − [NonCogEA − CogEA]无糖，比较两项原始评分的相关差异。两组交互及两组饮品间比较共同进行 Holm 校正。
- c 报告 NonCogEA − CogEA。Difference 行直接使用 G738、G855，和 b 的交互检验量纲不同。负值表示 NonCogEA 的相关系数数值更低，可能具有更强的负相关。
- 单纯反向时，相关、回归系数及置信限变号，区间上下限互换，OR 取倒数，双侧名义 P 不变。偏好差值与一般喜好的有符号比较同时涉及未反向的另一项，检验假设发生变化。此类次要结果仅用于探索，不应将新旧 P 值视作同一假设的重复验证，也不能据此宣称无糖特异性。联合检验已按原检验族重算 Holm 校正值。
- MR 及 MRlap 的 sign_multiplier 保留为 1。失败与校正无效的行不能当作零效应。
- 本次复用原始 GWAS、各模型原始估计和联合 LDSC 的 S、V 矩阵。未改动原始 GWAS、UKB 文件或 MiXeR 输入。
