# 血管张力与灌注表型决定感染性休克早期升压药与液体复苏策略：四数据库跨洲目标试验模拟与异质性治疗效应分析

> **论文配套代码、汇总结果与顶刊图表仓库**（*Critical Care* 投稿版 · 5 特征精简生理—灌注模型 · MIT 开源协议）
> *(English documentation: [README.md](README.md))*

![Graphical Abstract](figures/Graphical_Abstract_Illustrated.jpg)

## 核心研究结论（$N = 5,278$，外部零样本验证 $n = 3,200$）

- **四库合并平均治疗效应（ATE）中性**：固定效应 RD **+0.65%**（95% CI −2.27% 至 +3.57%，$P = 0.665$，$I^2 = 55.2\%$）；随机效应 RD **+1.04%**（$P = 0.667$），与 CLOVERS / CLASSIC 大型 RCT 高度一致。
- **5 特征精简生理—灌注模型实现跨洲零样本外部泛化**：仅用 5 项床旁变量（**乳酸、收缩压 SBP、平均动脉压 MAP、年龄、肌酐**）在 MIMIC-IV 3.1（$n = 2,078$）冻结建模，无任何本地重校准直接迁移至三大外部数据库（eICU-CRD、HiRID、SICdb，$n = 3,200$），合并 **BLP 斜率 +0.941**（95% CI +0.178 至 +1.704，$P = 0.0156$，$I^2 = 0.0\%$），合并 **AUTOC +2.69%**（单侧 $P = 0.045$，$I^2 = 0.0\%$）。
- **5 项效应修饰因子呈现 100% 跨洲方向一致（$I^2 = 0.0\%$）**：MAP **−3.98%**（$P = 0.0087$）、DBP **−3.48%**（$P = 0.0166$）、SBP **−3.33%**（$P = 0.0248$）、乳酸 **+3.32%**（$P = 0.0243$）、舒张期休克指数 DSI **+3.74%**（$P = 0.0279$）。

## 快速运行

```bash
pip install -r requirements.txt
cp config/paths.example.env config/paths.env
# 在 config/paths.env 中填写已获 PhysioNet 授权的本地四大数据库路径
set -a; source config/paths.env; set +a
bash run_all.sh

# 若要重新生成补充图 S1-S4，需额外指向投稿补充材料 DOCX
export SUPP_DOCX=/path/to/Additional_File_1_Supplementary_Material.docx
python3 scripts/step6_generate_supp_figures_and_ga.py
```

## 复现状态（2026-12-23 实测）

8 个脚本全部可运行，并已用抽取脚本重跑四个队列与原文对照：

| 数据库 | 原文 N（Arm 1 / Arm 0） | 本次重跑 N | 结论 |
| :--- | :--- | :--- | :--- |
| eICU-CRD 2.0 | 1,757（1,172 / 585） | 1,757（1,172 / 585） | 完全一致 |
| HiRID 1.1.1 | 1,115（697 / 418） | 1,115（697 / 418） | 完全一致 |
| MIMIC-IV 3.1 | 2,078（1,433 / 645） | 3,035（1,694 / 1,341） | 不一致 |
| SICdb 1.0.8 | 328（220 / 108） | 239（48 / 191） | 不一致 |

因此 `step2` 能复现估计流程，但不能复现投稿数值（合并 RD +4.44% vs 原文 +0.65%，外部 BLP +0.612 vs +0.941）。`results/` 与 `figures/` 中的表图是投稿分析的存档；差异的完整说明见 `docs/ANALYSIS_PIPELINE.md` 第 3 节。

> 隐私合规说明：本仓库不包含任何患者个体数据（`data/` 与 `derived/` 已加入 `.gitignore`），只提供队列抽取与估计代码、汇总统计表及发表级图表。
