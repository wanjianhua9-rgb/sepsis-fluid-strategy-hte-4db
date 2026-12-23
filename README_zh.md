# 脓毒症休克早期升压药联合限制性液体策略：四库跨大洲目标试验模拟与疗效异质性

> 配套论著的开源代码与汇总结果仓库：
> **《Vascular Tone and Perfusion Phenotypes Govern Optimal Early Vasopressor Versus Fluid Resuscitation Strategy in Septic Shock: A Four-Database Cross-Continental Target Trial Emulation and Heterogeneous Treatment Effect Analysis》**
> *（STROBE 与 Hernán–Robins 目标试验模拟框架 · 4 个数据库、2 大洲、共 5,278 例 · MIT 许可）*
> *(English documentation: [README.md](README.md))*

## ⚠️ 本快照的范围

本仓库包含**队列抽取与可行性审计代码**（Step 0、1、3a、4a），用于构建四个数据库的分析宽表，并附已发表的**聚合结果表与图件**。
统计建模层——交叉拟合 AIPW 与重叠加权、BLP/AUTOC 校准、DR-/R-Learner 条件效应迁移、IVW 荟萃分析，以及图件与稿件生成脚本——**不在本快照内**。边界与缺失清单见 [docs/ANALYSIS_PIPELINE.md](docs/ANALYSIS_PIPELINE.md)。

## 研究概要

CLOVERS 与 ARISE FLUIDS 的“平均效应中性”提示需要寻找谁真正获益。本研究在四个 ICU 数据库中模拟该随机试验，并检验一小束血管张力与灌注指标能否在两大洲复现相同的效应修饰。

| 数据库（国家） | 角色 | 分析例数 | Arm 1 / Arm 0 |
| :--- | :--- | :---: | :---: |
| MIMIC-IV v3.1（美国，单中心） | 推导 | 2,078 | 1,433 / 645 |
| eICU-CRD v2.0（美国，52 家医院） | 外部验证 | 1,757 | 1,172 / 585 |
| HiRID v1.1.1（瑞士，伯尔尼） | 外部验证 | 1,115 | 697 / 418 |
| SICdb v1.0.8（奥地利，萨尔茨堡） | 外部验证，欧洲版液体阈值 | 328 | 220 / 108 |
| **合计** | **4 库、2 大洲** | **5,278** | **3,522 / 1,756** |

暴露定义（`tte_arm`）：**Arm 1** = 升压药启动 ≤ 2 h **且** 0–6 h 复苏液体 ≤ 1,000 mL；**Arm 0** = 升压药启动 > 2 h **且** 0–6 h 液体 > 1,500 mL。

已发表的核心结果（数值取自本仓库 `results/` 下的聚合表）：平均效应中性（合并 RD +0.65%，95% CI −2.27% 至 +3.57%，P = 0.665）；五特征床旁模型（`lactate`、`sbp`、`map`、`age`、`creatinine`）零重训练迁移至三个外部队列（BLP 斜率 +0.941，95% CI +0.178 至 +1.704，P = 0.0156，I² = 0.0%）；五个血管张力/灌注指标的效应修饰方向完全一致且 I² = 0.0%。

## 仓库结构

```text
├── README.md / README_zh.md      # 英文 / 中文说明
├── LICENSE                       # MIT
├── CITATION.cff                  # 机器可读引用
├── requirements.txt              # 仅需 numpy + pandas
├── run_extraction.sh             # 阶段启动器（audit | extract | all）
├── config/paths.example.env      # 本机路径环境变量模板
├── docs/
│   ├── DATA_DICTIONARY.md        # 队列、暴露、列定义、单位换算
│   └── ANALYSIS_PIPELINE.md      # 已实现 / 未包含的流程组件
├── scripts/
│   ├── _paths.py                 # 统一路径解析（环境变量优先，缺省仓库相对路径）
│   ├── audit_step0_feasibility.py
│   ├── audit_step0_part2.py
│   ├── step1_extract_mimic_tte.py
│   ├── step3a_extract_eicu_sicdb_tte.py
│   └── step4a_extract_hirid_raw_tte.py
├── results/                      # 仅聚合表，无患者级数据
└── figures/                      # 300 dpi 主图、附图与图形摘要
```

## 快速运行

```bash
pip install -r requirements.txt

cp config/paths.example.env config/paths.env
# 填写 5 个数据库路径
set -a; source config/paths.env; set +a

bash run_extraction.sh            # 审计 + 四个库的队列构建
bash run_extraction.sh extract    # 仅队列构建
```

全部路径由 `scripts/_paths.py` 从环境变量解析，未设置时回落到仓库内相对路径，因此**无需修改任何脚本源码**：

| 环境变量 | 默认值 | 使用脚本 | 内容 |
| :--- | :--- | :--- | :--- |
| `MIMIC_IV_DIR` | `data/mimiciv-3.1` | 审计、step1 | MIMIC-IV v3.1 `hosp/` + `icu/` |
| `EICU_CRD_DIR` | `data/eicu-crd-2.0` | 审计、step3a | eICU-CRD v2.0 表 |
| `SICDB_DIR` | `data/sicdb-1.0.8` | 审计、step3a | SICdb v1.0.8 表 |
| `HIRID_DIR` | `data/hirid-1.1.1` | 审计、step4a | HiRID v1.1.1 `reference/` + `raw_stage/` |
| `NWICU_DIR` | `data/nwicu-0.1.0` | 审计 | NWICU v0.1.0（仅可行性审计） |
| `DERIVED_DIR` | `derived` | step1、step3a、step4a | 患者级分析宽表（**已被 git 忽略**） |
| `RESULTS_DIR` | `results` | 审计、step1 | 聚合审计表与汇总 |
| `FIGURE_DIR` | `figures` | — | 图件 |

`derived/` 下每个数据库生成一张宽表（70 / 48 / 43 / 37 列），包含 `stay_id`、`subject_id`、`hadm_id`、`hospital_id` 等标识列，因此按设计不进入版本控制。

## 数据合规

本仓库不包含任何患者级数据。MIMIC-IV v3.1、eICU-CRD v2.0、SICdb v1.0.8、HiRID v1.1.1 与 NWICU v0.1.0 均需通过 PhysioNet 认证与培训后获取；抽取脚本以只读方式访问。仓库内所有表格均为聚合估计。

## 许可

MIT，见 [LICENSE](LICENSE)。
