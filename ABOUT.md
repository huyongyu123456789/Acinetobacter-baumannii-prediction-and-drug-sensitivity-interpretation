# About / 项目简介

## 中文

本仓库是一个面向**鲍曼不动杆菌 Acinetobacter baumannii** 的抗菌药物耐药性预测、药敏结果辅助解读与公共数据库监测项目。项目提供预训练机器学习模型、命令行批量预测工具、Bio-ab 上下文校准参考表、公共数据库监测脚本、科研复现代码、分析结果、图表和报告，可帮助研究人员或临床微生物相关人员快速评估分离株对常用抗菌药物的潜在耐药风险。

Version 1.1 是“数据库监测与模型更新审核版”。该版本新增每日数据库监测、每周数据变化汇总、每月或触发式模型更新审核和人工确认后再重训的安全机制。系统可以追踪 NCBI Pathogen Detection / NDARO、BV-BRC、CARD、PubMLST、AMRFinderPlus 和 BacWGSTdb 等公共资源的变化，并在满足阈值时生成模型更新审核队列。

本项目适用于科研分析、教学演示、模型验证、公共数据库持续监测和临床决策支持探索。预测结果和监测报告不能替代标准药敏试验、当地耐药监测数据、医院抗菌药物管理策略或临床医生判断。

## English

This repository provides an antimicrobial resistance prediction, drug-susceptibility interpretation, and public database monitoring system for **Acinetobacter baumannii**. It includes pretrained machine-learning models, a command-line batch prediction tool, Bio-ab contextual calibration references, public database monitoring scripts, research reproducibility code, analysis outputs, figures, and reports. The project is designed to help researchers and clinical microbiology users rapidly assess potential resistance risks for common antibiotics.

Version 1.1 is the Database Monitoring and Model Update Review Edition. It adds daily database monitoring, weekly update summaries, monthly or trigger-based model update review, and a safety mechanism requiring manual confirmation before retraining or replacing models. The system can track changes in NCBI Pathogen Detection / NDARO, BV-BRC, CARD, PubMLST, AMRFinderPlus, and BacWGSTdb, then generate a model update review queue when configured thresholds are met.

This project is intended for research analysis, teaching, model validation, continuous public database monitoring, and exploratory clinical decision support. Predictions and monitoring reports should not replace standard antimicrobial susceptibility testing, local antibiograms, antimicrobial stewardship policies, or professional clinical judgment.

## Suggested GitHub About

**Description:**

Version 1.1 AMR prediction, drug-sensitivity interpretation, and database monitoring framework for Acinetobacter baumannii | 鲍曼不动杆菌耐药性预测、药敏辅助解读与数据库监测框架

**Topics:**

- `acinetobacter-baumannii`
- `antimicrobial-resistance`
- `amr`
- `drug-sensitivity`
- `database-monitoring`
- `model-maintenance`
- `machine-learning`
- `xgboost`
- `bioinformatics`
- `clinical-microbiology`
