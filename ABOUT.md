# About / 项目简介

## 中文

本仓库是面向 **鲍曼不动杆菌 Acinetobacter baumannii** 的抗菌药物耐药性预测、药敏结果辅助解读、微生物报告解读与公共数据库监测项目。Version 1.5.1 是 Split Word Reports Edition，在既有 AMR 预测、Bio-ab 上下文增强、新型抗生素探索性评分、联合药敏探索性排序和数据库监测基础上，新增报告解读后的中文 Word 与英文 Word 独立输出。

本版本支持从文本报告或可选 OCR 流程中提取 AST 信息，进行 Bio-ab 表型到基因型推断，生成模型输入、模型预测、候选单药排序、候选联合用药排序、体外验证浓度提示，并输出 Markdown、CSV、中文 Word 和英文 Word 报告。新增 `--docx-mode` 参数，可选择 `split`、`bilingual`、`all` 或 `none`。

本项目适用于科研分析、教学演示、微生物报告解读、病例讨论、GitHub 项目展示和英文汇报材料准备。所有候选抗生素、联合方案和体外浓度提示均仅用于科研分析与体外实验设计参考，不能替代临床药敏试验、MIC 复核、PK/PD 评估、感染科或临床药学判断。

## English

This repository provides an antimicrobial resistance prediction, drug-susceptibility interpretation, microbiology-report interpretation, and public database monitoring system for **Acinetobacter baumannii**. Version 1.5.1 is the Split Word Reports Edition. It adds separate Chinese and English Word report outputs after report interpretation while preserving AMR prediction, Bio-ab contextual enhancement, exploratory new-agent scoring, exploratory combination-therapy ranking, and database monitoring.

The report interpreter can extract AST information from text reports or optional OCR workflows, infer Bio-ab phenotype-to-genotype context, generate model inputs and predictions, rank candidate single agents and combinations, provide in-vitro validation concentration hints, and output Markdown, CSV, Chinese Word, and English Word reports. The new `--docx-mode` option supports `split`, `bilingual`, `all`, and `none`.

This project is intended for research analysis, teaching, microbiology-report interpretation, case discussion, GitHub demonstration, and English presentation material preparation. Candidate antibiotics, combinations, and concentration hints are research-only and must not replace clinical AST, MIC confirmation, PK/PD assessment, infectious disease consultation, clinical pharmacy review, or clinician judgment.

## Suggested GitHub About

**Description:**

Version 1.5.1 AMR prediction and microbiology-report interpretation tool for Acinetobacter baumannii, with separate Chinese/English Word reports, Bio-ab inference, candidate therapy ranking, and database monitoring.

**Topics:**

- `acinetobacter-baumannii`
- `antimicrobial-resistance`
- `amr`
- `drug-sensitivity`
- `microbiology`
- `word-report`
- `docx`
- `database-monitoring`
- `github-actions`
- `pytest`
- `machine-learning`
- `xgboost`
- `bioinformatics`
