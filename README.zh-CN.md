<h1 align="center">
  <img src="docs/assets/hero-overview.svg" width="100%"
       alt="EndoTarget Evidence 在 357,832 个异位病灶单细胞与 408 张多位点芯片上评估子宫内膜异位症候选靶点：13/13 个朴素差异表达命中未能通过同患者未受累腹膜宿主对照，宿主去污染与人类遗传学整合评分使跨队列同向率净增 +31.4 个百分点（AUC 0.684），锁定唯一四重门槛靶点 RUNX1。" />
</h1>

<p align="center">
  <a href="https://github.com/NingyuSUN/endotarget-evidence/actions/workflows/ci.yml"><img src="https://img.shields.io/github/actions/workflow/status/NingyuSUN/endotarget-evidence/ci.yml?branch=main&amp;label=CI&amp;labelColor=03522D&amp;style=flat-square" alt="Repository checks" /></a>
  <a href="docs/LOCAL_EXECUTION.md"><img src="https://img.shields.io/badge/Nextflow-25.10.2-197A56?labelColor=03522D&amp;style=flat-square" alt="Nextflow 25.10.2" /></a>
  <a href="v2/receipts/prediction_seal.json"><img src="https://img.shields.io/badge/predictions-SHA--256-03522D?labelColor=03522D&amp;style=flat-square" alt="SHA-256 prediction seal" /></a>
  <a href="receipts/local_primary_container_replay.json"><img src="https://img.shields.io/badge/Docker-primary_replay-197A56?labelColor=03522D&amp;style=flat-square" alt="Docker primary replay" /></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/code-MIT-212427?labelColor=03522D&amp;style=flat-square" alt="MIT code license" /></a>
</p>

<p align="center">
  <a href="README.md">English</a> | <strong>简体中文</strong> · <a href="#核心结论">核心结论</a> · <a href="#30-秒快速验证">30 秒快速验证</a> · <a href="#方法架构">方法架构</a> · <a href="v2/reports/RESULTS.zh-CN.md">病灶完整报告 (`v2`)</a> · <a href="docs/LIMITATIONS.md">局限性</a>
</p>

在跨越 **357,832** 个质控后病灶单细胞（发现队列 `GSE179640` `115,402` + 外部队列 `GSE213216` `242,430`）与 **408** 张多亚型及腹膜对照芯片（`GSE141549` 共 `162` 名受试者）的评估中，朴素“病灶对在位内膜”差异表达（`B0`）会制造严重的宿主组织复现假象：**13/13（`100%`）** 芯片阳性基因与 **8/9（`88.9%`）** 外部单细胞阳性基因在对比**同一患者未受累腹膜**时失败或符号反转。在读取外部数据前密码学封存双对比宿主去污染（`M1`）及血管/髓系配体–受体 + 人类遗传学整合评分（`M2`）后，宿主受控同向率净增 **+31.4 个百分点**（配对 `PeL vs PP` 达 `72.2%`，`DIE vs PP` 达 `88.9%`，全腹膜程序迁移 `AUC = 0.684`，`p = 0.00449`），锁定唯一同时通过四道预设门槛的靶点 **`RUNX1`（`ENSG00000159216`，L2G `0.653`）**。

## 核心结论

| 核心问题与预封存模型（`K = 20`） | 核验结果 | 队列设计与对照契约 |
|---|---|---|
| **宿主腹膜背景复现假象（`B0`）** | **13/13（`100%`）** 芯片 `PE` 命中未过宿主对照（联合复现 `0/20`；`10/13` 反转） | `GSE179640`（`569` 个 `EcP vs EuE` 显著基因）表面在 `GSE141549` `PeL vs PE`（`n = 41`）复现 `13/20`、在 `GSE213216` 复现 `9/20`，但 **8/9（`88.9%`）** 在 `PeL vs PP` 方向为负（实为常驻腹膜/间皮基因 `SFRP2`、`GPC3`、`S100A10`） |
| **宿主受控跨队列迁移（`M2` 对 `B0` / `G1`）** | **+31.4 pp** `[+8.2, +46.5]`（`PeL vs PP` **72.2%** `13/18`；`DIE vs PP` **88.9%** `16/18`） | 在 `10,972` 个共有表达基因上预先封存（`GSE141549` `n = 20` 组配对受试者）；`M1` 达 `63.2%` / `68.4%`，全图 STRING 随机游走 `G1` 跌至 `38.9%`（`90%` 宿主假阳性） |
| **腹膜病灶程序判别力（`M2`）** | **AUC 0.684**，`p = 0.00449`（`M1` `0.651`，`B0` `0.430`，`G1` `0.437`） | `GSE141549` 全部腹膜病灶（`n = 54`）对患者及对照未受累腹膜（`n = 61`）；内异症人类遗传学基因在宿主受控病灶显著富集（`p = 2.9e-5`） |
| **四重预设门槛多模态靶点（`Tier 1`）** | **`RUNX1`**（`ENSG00000159216`），Open Targets L2G **0.653** | `10,972` 个基因中唯一同时满足遗传学支持、发现双对比同向（`+2.51 / +0.45`）、外部单细胞（`+1.61`，`q = 0.00824`）与宿主受控芯片（`+0.84`，`q = 0.0492`）的小分子可成药靶点 |
| **非宿主受控单细胞用药混杂（`GSE213216`）** | 非受控 `EcP vs EuE` 中 `M1`/`M2` `BH q < 0.05` 为 **0/20**（`EcO vs EuE` 同向率恢复 `63.2%`） | 发现队列 `GSE179640` 中 `7/8` 对供者接受炔诺酮/雌二醇抑制，而外部 `GSE213216` 为未用药自然周期在位内膜（基线高表达 `CXCL8`/`IL1B`/`SPHK1`） |
| **在位内膜基质零结果与周期阳性对照（`v1`）** | 疾病对比 **0 个基因** `BH q < 0.05`（中位可检出效应 `< 1.5–1.8` 倍）对周期阳性对照 **20/20** | 增殖期在位基质合并分析（`22 + 22` 名供者，`203,532` 细胞/核）；同一供者级流程检出 `7,367` 与 `3,986` 个周期分期基因，且 `G1` 较 `B0` 低 `−38.4` pp |

上述结果均为面向实验随访的观察性关联证据，不构成因果或临床疗效结论；详见 [v2/reports/RESULTS.zh-CN.md](v2/reports/RESULTS.zh-CN.md)、[reports/results_summary_en.md](reports/results_summary_en.md) 与 [docs/LIMITATIONS.md](docs/LIMITATIONS.md)。

<details>
<summary>展开查看 K = 20 预封存四模型对比表（B0、G1、M1、M2）与 GSE141549 宿主双差分 / 遗传学富集图</summary>

| 封存方法（`K = 20`） | 发现队列双对比同向 / 间皮污染 | `GSE213216` 单细胞 `EcP vs EuE` `BH q < 0.05`（同向率） | `GSE141549` 配对 `PeL vs PE`（`n = 41`）`BH q < 0.05` | `GSE141549` 宿主受控 `PeL vs PP`（`n = 20`）同向率（宿主假阳性率） | `GSE141549` 配对 `DIE vs PP`（`n = 20`）同向率 | `GSE141549` 全腹膜病灶对宿主腹膜程序 `AUC`（`p`） |
|---|---:|---:|---:|---:|---:|---:|
| **`B0`（朴素 `EcP vs EuE`）** | `8/20` / `6/20`（`30%`） | **`9/20`（`68.4%`）** | **`13/20`** | `8/19`（`42.1%`，**`100%` 假阳性**） | `7/19`（`36.8%`） | `0.430`（`0.115`） |
| **`G1`（全图 STRING RWR）** | `13/20` / `0/20`（`0%`） | `4/20`（`47.4%`） | `10/20` | `7/18`（`38.9%`，**`90%` 假阳性**） | `10/18`（`55.6%`） | `0.437`（`0.127`） |
| **`M1`（双对比宿主去污染）** | **`20/20` / `0/20`** | `0/20`（`36.8%`） | `6/20` | **`12/19`（`63.2%`）** | **`13/19`（`68.4%`）** | **`0.651`（`0.0348`）** |
| **`M2`（遗传学 + 微环境 L–R）** | **`20/20` / `0/20`** | `0/20`（`31.6%`） | `3/20` | **`13/18`（`72.2%`）** | **`16/18`（`88.9%`）** | **`0.684`（`0.00449`）** |

![GSE141549 宿主腹膜受控双差分验证在腹膜型、深部浸润型与卵巢巧囊亚型中反转方法排序](v2/reports/figures/fig3_bulk_double_difference_and_subtypes_GSE141549.png)
![区室解析的人类遗传学富集检验与分级多模态靶点档案](v2/reports/figures/fig4_genetics_enrichment_and_target_dossiers.png)

</details>

## 30 秒快速验证

一键校验全仓跟踪 Markdown 相对链接、`v2` 四阶段 SHA-256 预测封存哈希链、精确整数 UMI 守恒、供者去重配对与合成估计量单测：

```bash
git clone https://github.com/NingyuSUN/endotarget-evidence.git && cd endotarget-evidence
python -m pip install numpy pandas scipy pyyaml pytest
python3 scripts/check_markdown_links.py
OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 pytest v2/tests -q
```

预期输出：

```text
checked 665 relative links; broken: 0
8 passed
```

<details>
<summary>完整 Nextflow + Docker 主流程容器复现（<code>v1</code>）与原始队列从头重跑（<code>v2</code>）</summary>

单细胞原始计数矩阵与大型芯片工作簿已通过 `.gitignore` 排除，并由 `receipts/` 与 `v2/receipts/` 下的 SHA-256 回执锁定：
- **在位内膜 Nextflow `25.10.2` + Docker 容器复现**（34 张科学结果表连续数值最大差 `1.10e-13`）：参见 [docs/LOCAL_EXECUTION.md](docs/LOCAL_EXECUTION.md) 与 [receipts/local_primary_container_replay.json](receipts/local_primary_container_replay.json)。
- **异位病灶与人类遗传学四阶段完整流程（`v2/scripts/`）**：参见 [v2/docs/PROTOCOL.md](v2/docs/PROTOCOL.md) 与 [v2/README.zh-CN.md](v2/README.zh-CN.md)。

</details>

## 方法架构

| 阶段 | 脚本与配置文件 | 零泄漏与统计建模契约 |
|---|---|---|
| **1. 供者级伪体块与从头谱系划分** | [`v2/scripts/run_discovery_v2.py`](v2/scripts/run_discovery_v2.py)、[`docs/INPUT_PROVENANCE.md`](docs/INPUT_PROVENANCE.md) | 按 `供者 × 解剖取材位点` 精确汇总整数 UMI（从头划分 7 大经典细胞谱系，零使用 HECA 迁移注释），拟合患者内配对（`~ donor + site`）或供者分块 GLS（`limma-voom`）模型。 |
| **2. 预锁定 `B0 / G1 / M1 / M2` 四模型** | [`v2/configs/protocol_v2.yaml`](v2/configs/protocol_v2.yaml)、[`v2/scripts/endotarget_lib.py`](v2/scripts/endotarget_lib.py) | 系统比较朴素 `EcP vs EuE`（`B0`）、全图 STRING v12.5 随机游走（`G1`，`97,462` 条边）、双对比宿主去污染（`M1`：`EcP vs EuE` 与 `EcP vs AdjP` 合取同向 + 间皮游离背景降权）及血管/髓系配体–受体（`168` 对）+ 人类遗传学（`404` 个基因）整合评分（`M2`）。 |
| **3. 外部读取前密码学封存** | [`v2/receipts/protocol_freeze.json`](v2/receipts/protocol_freeze.json)、[`v2/receipts/prediction_seal.json`](v2/receipts/prediction_seal.json) | 在下载或读取任何 `GSE213216` 或 `GSE141549` 外部表达矩阵之前，以 SHA-256 冻结候选短名单（[`v2/manifests/frozen_candidates_v2.tsv`](v2/manifests/frozen_candidates_v2.tsv)）、效应方向、权重与门槛规则。 |
| **4. 多亚型与容器级复现审计** | [`v2/scripts/evaluate_locked.py`](v2/scripts/evaluate_locked.py)、[`main.nf`](main.nf)、[`scripts/verify_local_delivery.py`](scripts/verify_local_delivery.py) | 执行 2,000 次受试者配对自举重采样、四重门槛靶点档案核查（[`v2/reports/target_dossiers.md`](v2/reports/target_dossiers.md)）及 Nextflow + Docker 容器复现校验。 |

**双区室综合结论（`v1` 在位内膜对 `v2` 异位病灶）：** 非配对增殖期**在位子宫内膜**（`v1`）既无统计显著基质疾病基因也无 GWAS 富集，从而将靶点发现聚焦于胚系风险富集（`p = 2.9e-5`）的宿主受控**异位病灶**（`v2`）——其中 **`RUNX1`** 唯一通过全部四道 Tier-1 门槛，`CXCR4`、`ESR1`、`PDLIM5` 与 `F5` 构成次级微环境与 GWAS 背景候选。

## 文档与数据制品导航

| 资源类别 | 入口链接 |
|---|---|
| 异位病灶与遗传学报告（`v2`） | [v2 中文导览](v2/README.zh-CN.md) · [中文完整报告](v2/reports/RESULTS.zh-CN.md) · [English Results](v2/reports/RESULTS.md) · [锁定评估 JSON](v2/reports/locked_evaluation_summary_v2.json) |
| 在位内膜基质与边界分析（`v1`） | [在位英文摘要](reports/results_summary_en.md) · [两页英文简报 (PDF)](reports/executive_brief_en.pdf) · [中文生物学报告](reports/biology_report_zh.md) · [周期阳性对照](reports/phase_positive_control_results.md) |
| 靶点档案与封存候选名单 | [多模态靶点档案](v2/reports/target_dossiers.md) · [扩展候选面板 TSV](v2/reports/target_dossiers_extended_panel.tsv) · [封存候选表 TSV](v2/manifests/frozen_candidates_v2.tsv) |
| 方法卡、协议与容器复现 | [病灶方法卡](v2/docs/METHOD_CARD.md) · [在位方法卡](docs/METHOD_CARD.md) · [v2 研究协议](v2/docs/PROTOCOL.md) · [本地 Nextflow/Docker 指南](docs/LOCAL_EXECUTION.md) |
| 局限性、数据条款与引用 | [方法局限性](docs/LIMITATIONS.md) · [数据来源条款](docs/DATA_SOURCES.md) · [English README](README.md) · [发布历史](docs/PUBLICATION_HISTORY.md) · [CITATION.cff](CITATION.cff) |

项目代码采用 [MIT 许可证](LICENSE)；原创文档、报告与图表采用 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/deed.zh-hans)；上游公共队列与数据库（GEO、ArrayExpress、Open Targets、GTEx v10、STRING）保留其原始条款（[docs/DATA_SOURCES.md](docs/DATA_SOURCES.md)）。维护者：Ningyu Sun（开发与审查包含 AI 辅助；追溯见 [docs/PUBLICATION_HISTORY.md](docs/PUBLICATION_HISTORY.md)）。
