# Acinetobacter baumannii AMR Prediction and Drug-Sensitivity Interpretation

## Version 1.1 / 版本 1.1

**Database Monitoring and Model Update Review Edition**  
**数据库监测与模型更新审核版**

Version 1.1 upgrades this *Acinetobacter baumannii* antimicrobial resistance prediction project from a standalone prediction package into a database-aware model maintenance framework. In addition to CSV-based AMR prediction, this version adds public database monitoring, weekly update summaries, trigger-based model update review, and a safety workflow that requires manual confirmation before retraining or replacing model files.

1.1 版将本项目从单一的鲍曼不动杆菌耐药性预测工具，扩展为具备公共数据库监测和模型维护能力的研究框架。除原有 CSV 批量预测功能外，本版本新增公共数据库监测、每周变化汇总、触发式模型更新审核，以及人工确认后再重训或替换模型的安全流程。

Core principle / 核心原则：

```text
Databases can be monitored daily, but models should not be modified automatically every day.
数据库可以每天监测，模型不应每天自动修改。
```

## 中文介绍

本项目提供一个面向**鲍曼不动杆菌 Acinetobacter baumannii** 的抗菌药物耐药性预测与药敏结果辅助解读系统。系统基于公开微生物基因组与流行病学数据构建，整合预训练机器学习模型、批量预测工具、科研复现材料和结果报告，可根据分离株的国家、采样年份、分离来源、宿主信息及可选基因组装指标，预测其对常用抗菌药物的耐药概率，并输出 R/S 判定及 MDR/XDR/PDR 分类。

Version 1.1 新增数据库监测与模型更新审核能力，可持续追踪 NCBI Pathogen Detection / NDARO、BV-BRC、CARD、PubMLST、AMRFinderPlus 和 BacWGSTdb 等公共资源的状态变化。当新增数据量或关键数据库版本变化达到阈值时，系统会生成模型更新审核队列，提醒研究者进行数据清洗、去重、表型标准化、AMR 重新注释、模型重训评估和外部验证。

该工具定位为科研和临床决策支持工具，不能替代标准药敏试验、当地耐药监测数据、抗菌药物管理策略或临床医生判断。

## English Introduction

This project provides an antimicrobial resistance prediction and drug-susceptibility interpretation support system for **Acinetobacter baumannii**. Built from public microbial genomics and epidemiological data, it integrates pretrained machine-learning models, a batch prediction tool, research reproducibility materials, generated figures, and reports. Using isolate metadata such as country, collection year, isolation source, host, and optional genome assembly statistics, it predicts resistance probabilities and reports R/S classifications as well as MDR/XDR/PDR categories.

Version 1.1 adds database monitoring and model update review capabilities. It can track status changes in public resources such as NCBI Pathogen Detection / NDARO, BV-BRC, CARD, PubMLST, AMRFinderPlus, and BacWGSTdb. When new data volume or key reference database changes reach configured thresholds, the system generates a model update review queue to guide manual data cleaning, deduplication, phenotype harmonization, AMR re-annotation, retraining assessment, and external validation.

This tool is intended for research and clinical decision-support exploration only. It should not replace standard antimicrobial susceptibility testing, local antibiograms, antimicrobial stewardship guidance, or professional clinical judgment.

## Repository Structure

- `prediction_tool/`: Version 1.1 prediction and database monitoring package.
- `prediction_tool/monitor_databases.py`: daily, weekly, monthly, and automatic database monitoring entrypoint.
- `prediction_tool/configs/database_monitor_config.json`: monitored sources and trigger thresholds.
- `prediction_tool/docs/DATABASE_MONITORING.md`: database monitoring and model update review policy.
- `.github/workflows/database-monitor.yml`: scheduled GitHub Actions workflow for monitoring reports.
- `research_reproducibility/`: research code, model artifacts, generated reports, figures, and reproducibility notes.
- `release_archives/`: packaged release ZIP files for direct download.
- `DEPLOYMENT_GUIDE.md`: bilingual deployment, verification, scheduling, and safety guide for Version 1.1.
- `VERSION_1_1_RELEASE_NOTES.md`: bilingual Version 1.1 release notes.
- `ABOUT.md`: bilingual project About page and suggested GitHub metadata.

## Quick Start: Prediction

```bash
cd prediction_tool
pip install -r requirements.txt
python verify_install.py
python predict_amr.py --input sample_input.csv --output sample_predictions.csv
```

Detailed deployment and scheduling instructions are available in [`DEPLOYMENT_GUIDE.md`](DEPLOYMENT_GUIDE.md).

Input CSV files must include:

- `country`
- `collection_year`
- `isolation_source`
- `host`

Optional columns include `sample_id`, `genome_quality`, `gc_content`, `genome_length`, `contigs`, and optional genotype/context columns documented in `prediction_tool/README.md`.

## Version 1.1 Monitoring Commands

Daily monitoring:

```bash
cd prediction_tool
python monitor_databases.py --mode daily
```

Weekly summary:

```bash
cd prediction_tool
python monitor_databases.py --mode weekly
```

Monthly or trigger-based model update review:

```bash
cd prediction_tool
python monitor_databases.py --mode monthly
```

Automatic mode for scheduled jobs:

```bash
cd prediction_tool
python monitor_databases.py --mode auto
```

The model update review queue is written to:

```text
prediction_tool/update_queue/latest_model_update_review_queue.json
```

## Safety Design

Version 1.1 does **not** automatically:

- download all newly detected genomes into the training set;
- retrain XGBoost models;
- replace existing model binaries;
- publish new model results;
- add unreviewed public data to the formal model.

This staged workflow is intentional because public databases may contain duplicate isolates, incomplete metadata, inconsistent AST interpretation standards, MIC censoring, geographic sampling bias, lineage-driven shortcuts, and AMR annotation version differences.

## Release Archives

Packaged release files are available in `release_archives/`, including:

- `abaumannii_amr_prediction_tool_bioab_v1_1_cadence_monitor.zip`
- `abaumannii_amr_prediction_tool_optimized.zip`
- `abaumannii_amr_research_reproducibility.zip`

## Clinical Caution

This system is for research and decision support. It should not replace phenotypic antimicrobial susceptibility testing, local antibiograms, antimicrobial stewardship guidance, or professional clinical judgment.
