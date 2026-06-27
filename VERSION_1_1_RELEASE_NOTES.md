# Version 1.1 Release Notes

## Database Monitoring and Model Update Review Edition

Version 1.1 upgrades the *Acinetobacter baumannii* antimicrobial resistance prediction tool into a database-aware model maintenance framework. In addition to the original AMR prediction function, this version introduces daily public database monitoring, weekly update summaries, threshold-based model update review, and a safety mechanism that requires manual approval before any model retraining or replacement.

## Version Scope

The main goal of Version 1.1 is to help the tool continuously track updates from major public databases relevant to *A. baumannii* AMR prediction. When new data reach a predefined threshold, or when key reference databases are updated, the program generates a model update review queue.

The central principle of this version is:

```text
Databases can be monitored daily, but models should not be modified automatically every day.
```

This design prevents unreviewed public data from directly changing the prediction model.

## New Features

### 1. Daily Database Monitoring

Version 1.1 adds a daily monitoring function for the following public databases and tools:

- NCBI Pathogen Detection / NDARO
- BV-BRC
- CARD latest
- PubMLST profiles
- AMRFinderPlus version/database
- BacWGSTdb webpage or interface status

The daily monitoring process checks:

- whether each database is accessible;
- whether version information has changed;
- whether file or webpage hashes have changed;
- whether new data may be available;
- whether the database should be included in a later weekly summary or model update review.

Run daily monitoring with:

```bash
python monitor_databases.py --mode daily
```

### 2. Weekly Update Summary

Version 1.1 adds a weekly summary mode to aggregate database changes over the previous monitoring period.

The weekly summary focuses on:

- the number of newly detected *A. baumannii* genomes;
- the number of newly detected AST phenotype records;
- newly detected PubMLST ST/profile updates;
- whether CARD has changed;
- whether AMRFinderPlus has changed;
- whether new AMR genes, lineages, or phenotype-related records may require downstream analysis.

Run weekly summary with:

```bash
python monitor_databases.py --mode weekly
```

### 3. Monthly or Trigger-Based Model Update Review

Version 1.1 introduces a threshold-based model update review mechanism. A model update review queue is generated only when one or more of the following conditions are met:

- newly detected *A. baumannii* genomes >= 100;
- newly detected AST phenotype records >= 30;
- CARD latest data have changed;
- AMRFinderPlus version or database has changed;
- monthly review is manually triggered.

Run monthly review with:

```bash
python monitor_databases.py --mode monthly
```

The review queue is saved as:

```text
update_queue/latest_model_update_review_queue.json
```

This file is designed to guide downstream manual review, including data cleaning, deduplication, phenotype harmonization, AMR re-annotation, model retraining, and external validation.

### 4. Automatic Mode Selection

Version 1.1 also supports automatic mode selection:

```bash
python monitor_databases.py --mode auto
```

This mode can be used in GitHub Actions or scheduled server tasks. The program automatically selects daily, weekly, or monthly behavior according to the calendar schedule.

## Safety Design

Version 1.1 does not automatically perform the following actions:

- it does not automatically add all newly detected genomes into the training set;
- it does not automatically retrain the XGBoost models;
- it does not automatically replace existing model files;
- it does not automatically publish new model results;
- it does not write unreviewed public data into the formal model.

This safety design is necessary because public databases may contain:

- duplicate isolates;
- incomplete or inconsistent metadata;
- heterogeneous AST interpretation standards;
- censored or truncated MIC values;
- geographic sampling bias;
- lineage-driven prediction shortcuts;
- version-dependent AMR gene annotation differences.

Therefore, Version 1.1 follows a staged workflow:

```text
monitor -> summarize -> review -> re-annotate -> retrain -> validate -> release
```

## Recommended Maintenance Schedule

Daily monitoring:

```bash
python monitor_databases.py --mode daily
```

Weekly summary:

```bash
python monitor_databases.py --mode weekly
```

Monthly model update review:

```bash
python monitor_databases.py --mode monthly
```

## Intended Use

Version 1.1 is intended for:

- public database monitoring for *A. baumannii* AMR research;
- continuous tracking of public genome and phenotype updates;
- maintenance of AMR prediction models;
- GitHub-based automated update reporting;
- pre-retraining data review;
- future model versioning and external validation workflows.

## Version Summary

Version 1.1 expands the original *A. baumannii* AMR prediction tool from a standalone prediction script into a database-aware research framework. Its main contribution is the addition of a safe monitoring and model update review system that tracks public data changes while preventing unreviewed data from directly modifying the prediction model.

The key principle of this version is:

```text
Monitor databases daily, summarize changes weekly, review model updates monthly or when thresholds are reached, and retrain only after manual confirmation.
```

---

# Version 1.1 更新说明

## 数据库监测与模型更新审核版

本次更新将 *Acinetobacter baumannii* 抗菌药物耐药性预测工具升级为 **Version 1.1：数据库监测与模型更新审核版**。该版本在原有 AMR 预测功能基础上，新增了公共数据库持续监测、每周数据变化汇总、触发式模型更新审核和人工确认后再重训的安全机制。

## 一、版本定位

Version 1.1 的核心目标是让程序能够持续追踪与 *A. baumannii* 耐药预测相关的公共数据库更新，并在数据达到一定规模或关键数据库版本发生变化时，提示研究者进入模型更新审核流程。

该版本强调：

```text
数据库可以每天监测，模型不应每天自动修改。
```

因此，程序不会因为数据库发生变化就自动重训或替换模型，而是先生成更新报告和审核队列，由研究者确认数据质量、表型标准化、基因注释一致性和模型性能后，再决定是否更新模型。

## 二、新增核心功能

### 1. 每日数据库监测

Version 1.1 新增每日监测功能，可跟踪以下数据库或工具的状态变化：

- NCBI Pathogen Detection / NDARO
- BV-BRC
- CARD latest
- PubMLST profile
- AMRFinderPlus version/database
- BacWGSTdb 页面或接口状态

每日监测内容包括：

- 数据库是否可访问；
- 版本号是否变化；
- 文件或网页哈希是否变化；
- 是否出现潜在新增数据；
- 是否需要进入后续汇总或审核流程。

运行命令：

```bash
python monitor_databases.py --mode daily
```

### 2. 每周数据变化汇总

新增每周汇总模式，用于统计一周内数据库变化情况。程序重点汇总：

- 新增多少 *A. baumannii* genome；
- 新增多少带 AST phenotype 的记录；
- 新增多少 PubMLST ST/profile；
- CARD 是否发生变化；
- AMRFinderPlus 是否发生版本或数据库变化；
- 是否出现新的 AMR gene、lineage 或 phenotype 信息。

运行命令：

```bash
python monitor_databases.py --mode weekly
```

### 3. 每月或触发式模型更新审核

Version 1.1 新增模型更新审核机制。只有满足以下条件之一时，程序才会生成模型更新审核队列：

- 新增 *A. baumannii* genome >= 100；
- 新增带 AST phenotype 的记录 >= 30；
- CARD latest data 发生变化；
- AMRFinderPlus version/database 发生变化；
- 手动运行 monthly review。

运行命令：

```bash
python monitor_databases.py --mode monthly
```

生成的审核队列文件为：

```text
update_queue/latest_model_update_review_queue.json
```

该文件用于提示后续是否需要进行数据清洗、去重、表型标准化、AMR 重新注释、模型重训和外部验证。

### 4. 自动判断运行模式

新增 `--mode auto`，可根据日期自动判断运行每日、每周或每月任务。

运行命令：

```bash
python monitor_databases.py --mode auto
```

推荐用于 GitHub Actions 或服务器定时任务。

## 三、安全设计

Version 1.1 不会自动执行以下操作：

- 不会自动下载所有新基因组并直接加入训练集；
- 不会自动替换现有模型；
- 不会自动重训 XGBoost 模型；
- 不会自动发布新模型结果；
- 不会将未经清洗和审核的数据写入正式模型。

这是因为公共数据库可能存在：

- 重复菌株；
- 缺失或错误元数据；
- AST 判读标准不一致；
- MIC 数据截断；
- 地理采样偏倚；
- 克隆传播造成的模型捷径；
- AMR gene annotation 版本差异。

因此，本版本采用“监测—汇总—审核—重训”的分层流程，而不是直接自动更新模型。

## 四、推荐运行频率

每天运行：

```bash
python monitor_databases.py --mode daily
```

每周运行：

```bash
python monitor_databases.py --mode weekly
```

每月运行：

```bash
python monitor_databases.py --mode monthly
```

## 五、适用场景

Version 1.1 适用于：

- *A. baumannii* AMR 公共数据库监测；
- 公共基因组和表型数据持续更新；
- AMR 预测模型维护；
- GitHub 项目自动化更新报告；
- 研究型模型重训前的数据审核；
- 后续构建外部验证和版本化模型发布流程。

## 六、版本总结

Version 1.1 将原有 *A. baumannii* AMR 预测工具从单一预测程序扩展为具备数据库监测和模型维护能力的研究框架。该版本的核心价值在于：能够持续追踪关键公共数据库变化，并在满足阈值时提醒研究者进行模型更新审核，同时避免未经验证的数据直接影响正式模型。

本版本的核心原则是：

```text
每日监测数据库，每周汇总变化，每月或触发式审核模型更新；模型更新必须经过人工确认。
```
