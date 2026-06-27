# Deployment Guide / 部署说明

## *Acinetobacter baumannii* AMR Prediction Tool Version 1.1

This guide describes how to deploy, verify, and operate Version 1.1 of the *Acinetobacter baumannii* antimicrobial resistance prediction and database monitoring tool.

本说明用于部署、验证和运行 *Acinetobacter baumannii* 抗菌药物耐药性预测工具 Version 1.1，包括基础预测、Bio-ab 增强预测、新药风险评分、公共数据库监测和模型更新审核流程。

## 1. System Requirements / 系统要求

- Python 3.9 or later / Python 3.9 及以上版本
- Windows, Linux, or macOS / 支持 Windows、Linux 或 macOS
- Internet access is required for online database monitoring / 在线数据库监测需要网络连接
- At least 4 GB RAM for prediction and monitoring / 预测与监测建议至少 4 GB 内存
- More memory and storage are recommended for future genome download, AMRFinderPlus annotation, and model retraining / 后续如进行基因组下载、AMRFinderPlus 注释或模型重训，建议准备更多内存和存储空间

Install Python dependencies from:

```bash
prediction_tool/requirements.txt
```

## 2. Download and Unpack / 下载与解压

Download the Version 1.1 release archive:

```text
abaumannii_amr_prediction_tool_bioab_v1_1_cadence_monitor.zip
```

Windows PowerShell:

```powershell
Expand-Archive .\abaumannii_amr_prediction_tool_bioab_v1_1_cadence_monitor.zip -DestinationPath .\abaumannii_amr_prediction_tool_v1_1
cd .\abaumannii_amr_prediction_tool_v1_1\prediction_tool
```

Linux or macOS:

```bash
unzip abaumannii_amr_prediction_tool_bioab_v1_1_cadence_monitor.zip -d abaumannii_amr_prediction_tool_v1_1
cd abaumannii_amr_prediction_tool_v1_1/prediction_tool
```

## 3. Create Environment / 创建运行环境

Windows PowerShell:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
pip install -r requirements.txt
```

Linux or macOS:

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## 4. Verify Installation / 验证安装

Run:

```bash
python verify_install.py
```

Expected result:

```text
PASS: required model, reference, and package files are available.
```

If verification fails, check that the `models/`, `reference/`, and dependency files are present and that all Python packages in `requirements.txt` have been installed.

如果验证失败，请检查 `models/`、`reference/` 和依赖文件是否完整，并确认 `requirements.txt` 中的软件包已经安装。

## 5. Basic AMR Prediction / 基础耐药性预测

Run:

```bash
python predict_amr.py --input sample_input.csv --output predictions.csv
```

The tool predicts resistance probability and R/S interpretation for the supported antimicrobial panel. The current package supports 10 commonly used antimicrobial agents for *A. baumannii* AMR prediction.

程序会输出各抗菌药物的耐药概率和 R/S 辅助判定结果。当前版本支持 10 种常用抗菌药物的 *A. baumannii* 耐药性预测。

## 6. Bio-ab Enhanced Prediction / Bio-ab 增强预测

For inputs containing optional genomic or phenotype context, run:

```bash
python predict_amr.py --input sample_with_genomics.csv --output predictions_bioab.csv --bioab-context
```

Optional context columns include:

- `carbapenemase_genotype`
- `bioab_gene_state`
- `bioab_state`
- `blaOXA_23`
- `blaNDM`
- `blaOXA_24`
- `blaOXA_58`

Bio-ab context can adjust interpretation for selected agents, including imipenem, meropenem, amikacin, ceftazidime, and ciprofloxacin.

Bio-ab 上下文信息可用于辅助修正部分药物的解释结果，包括 imipenem、meropenem、amikacin、ceftazidime 和 ciprofloxacin。

## 7. New-Agent Risk Scoring / 新药风险评分

Run:

```bash
python predict_amr.py --input sample_new_agents.csv --output predictions_new_agents.csv --bioab-context --new-agents
```

Exploratory rule-based risk scores are provided for:

- cefiderocol
- sulbactam-durlobactam
- tigecycline
- minocycline
- colistin
- cefepime
- eravacycline
- plazomicin

These scores are exploratory decision-support indicators and are not independent XGBoost model predictions.

这些评分属于探索性、规则驱动的风险提示，不等同于独立训练的 XGBoost 模型预测结果。

## 8. Public Database Monitoring / 公共数据库监测

Version 1.1 adds database monitoring for public resources such as NCBI Pathogen Detection / NDARO, BV-BRC, CARD, PubMLST, AMRFinderPlus, and BacWGSTdb.

Version 1.1 新增公共数据库监测功能，可跟踪 NCBI Pathogen Detection / NDARO、BV-BRC、CARD、PubMLST、AMRFinderPlus 和 BacWGSTdb 等资源状态。

Daily monitoring:

```bash
python monitor_databases.py --mode daily
```

Weekly summary:

```bash
python monitor_databases.py --mode weekly
```

Monthly or trigger-based model update review:

```bash
python monitor_databases.py --mode monthly
```

Automatic mode for scheduled jobs:

```bash
python monitor_databases.py --mode auto
```

## 9. Offline Test Mode / 离线测试模式

Use `--no-network` to test report generation without accessing online databases:

```bash
python monitor_databases.py --mode daily --no-network
python monitor_databases.py --mode weekly --no-network
python monitor_databases.py --mode monthly --no-network
```

该模式适用于安装验证、教学演示和无网络环境下的流程测试。

## 10. Scheduled Deployment / 定时部署

Windows Task Scheduler can call PowerShell scripts that run:

```powershell
python monitor_databases.py --mode auto
```

Linux or macOS cron example:

```cron
0 6 * * * cd /path/to/prediction_tool && /path/to/.venv/bin/python monitor_databases.py --mode auto
```

Recommended schedule:

- Daily: database accessibility and version checks
- Weekly: database change summary
- Monthly: model update review queue

推荐策略：

- 每日：检查数据库可访问性和版本变化
- 每周：汇总数据库变化
- 每月：生成模型更新审核队列

## 11. GitHub Actions Deployment / GitHub Actions 部署

The repository includes:

```text
.github/workflows/database-monitor.yml
```

This workflow can run scheduled monitoring with:

```bash
python monitor_databases.py --mode auto
```

The workflow is designed for monitoring and reporting only. It should not automatically retrain models or replace formal model files.

该工作流仅用于监测和报告，不应自动重训模型或替换正式模型文件。

## 12. Output Files / 输出文件

Prediction outputs:

```text
predictions.csv
predictions_bioab.csv
predictions_new_agents.csv
```

Monitoring outputs:

```text
reports/latest_database_update_report.json
reports/latest_database_update_report.md
update_queue/latest_update_queue.json
update_queue/latest_model_update_review_queue.json
```

The model update review queue is a prompt for manual review before any model update.

模型更新审核队列用于提示研究者在模型更新前进行人工审核。

## 13. Safety Policy / 安全策略

Version 1.1 does not automatically:

- download all newly detected genomes into the training set;
- modify training data;
- retrain XGBoost models;
- replace existing model binaries;
- publish new model results.

Version 1.1 不会自动执行以下操作：

- 将所有新检测到的基因组直接加入训练集；
- 修改正式训练数据；
- 自动重训 XGBoost 模型；
- 替换已有模型文件；
- 发布新的模型结果。

The intended workflow is:

```text
monitor databases -> summarize changes -> review update queue -> clean data -> re-annotate AMR genes -> retrain candidate models -> externally validate -> release manually
```

推荐流程为：

```text
监测数据库 -> 汇总变化 -> 审核更新队列 -> 数据清洗 -> AMR 重新注释 -> 候选模型重训 -> 外部验证 -> 人工发布
```

## 14. Clinical and Research Use Notice / 临床与科研使用声明

This software is intended for research and decision-support exploration only. It should not replace phenotypic antimicrobial susceptibility testing, local antibiograms, antimicrobial stewardship guidance, or professional clinical judgment.

本软件仅用于科研和临床决策支持探索，不能替代标准表型药敏试验、本地耐药监测数据、抗菌药物管理策略或临床医生的专业判断。
