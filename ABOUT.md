# About / 项目简介

## 中文

本仓库是面向 **鲍曼不动杆菌 Acinetobacter baumannii** 的抗菌药物耐药性预测、药敏结果辅助解读与公共数据库监测项目。Version 1.2.0 是 GitHub 可测试发布版，支持基础 AMR 预测、Bio-ab 上下文增强、新型抗生素探索性风险评分、联合药敏探索性预测、公共数据库监测和 GitHub Actions 自动测试。

本版本将 `predict_amr.py`、`monitor_databases.py`、README、MODEL_CARD、QUICKSTART 和 CHANGELOG 中的版本信息统一为 Version 1.2.0，并新增 `pytest.ini`、`requirements-dev.txt`、`.github/workflows/ci.yml`、`.github/workflows/database-monitor.yml` 等 GitHub 测试与持续集成文件。默认 CI 运行快速测试，慢速完整模型测试保留为手动运行。

本项目适用于科研分析、教学演示、模型验证、公共数据库持续监测和临床决策支持探索。预测结果、新型抗生素评分、联合药敏评分和数据库监测报告不能替代标准药敏试验、当地耐药监测数据、医院抗菌药物管理策略或临床医生判断。

## English

This repository provides an antimicrobial resistance prediction, drug-susceptibility interpretation, and public database monitoring system for **Acinetobacter baumannii**. Version 1.2.0 is a GitHub-testable release that supports baseline AMR prediction, Bio-ab contextual enhancement, exploratory new-agent risk scoring, exploratory combination-therapy scoring, public database monitoring, and GitHub Actions CI.

This release standardizes version metadata across `predict_amr.py`, `monitor_databases.py`, README, MODEL_CARD, QUICKSTART, and CHANGELOG. It also adds GitHub-ready testing files including `pytest.ini`, `requirements-dev.txt`, `.github/workflows/ci.yml`, and `.github/workflows/database-monitor.yml`. Fast tests run by default in CI, while slow full-model integration tests remain available for manual release checks.

This project is intended for research analysis, teaching, model validation, continuous public database monitoring, and exploratory clinical decision support. Predictions, new-agent scores, combination-therapy scores, and monitoring reports should not replace standard antimicrobial susceptibility testing, local antibiograms, antimicrobial stewardship policies, or professional clinical judgment.

## Suggested GitHub About

**Description:**

Version 1.2.0 GitHub-testable AMR prediction, drug-sensitivity interpretation, Bio-ab contextual scoring, combination-therapy exploration, and database monitoring tool for Acinetobacter baumannii.

**Topics:**

- `acinetobacter-baumannii`
- `antimicrobial-resistance`
- `amr`
- `drug-sensitivity`
- `database-monitoring`
- `github-actions`
- `pytest`
- `machine-learning`
- `xgboost`
- `bioinformatics`
- `clinical-microbiology`
