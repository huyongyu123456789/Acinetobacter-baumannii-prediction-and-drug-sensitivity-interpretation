# Acinetobacter baumannii AMR Prediction and Drug-Sensitivity Interpretation

## 中文介绍

本项目提供一个面向**鲍曼不动杆菌 Acinetobacter baumannii** 的抗菌药物耐药性预测与药敏结果辅助解读系统。系统基于公开微生物基因组与流行病学数据构建，整合预训练机器学习模型、批量预测工具、科研复现材料和结果报告，可根据分离株的国家、采样年份、分离来源、宿主信息及可选基因组装指标，预测其对 10 种常用抗菌药物的耐药概率，并输出 R/S 判定及 MDR/XDR/PDR 分类。

本仓库包含两个主要部分：`prediction_tool` 用于日常 CSV 批量预测，`research_reproducibility` 用于保存模型、分析脚本、图表、报告和复现说明。该工具定位为科研和临床决策支持工具，不能替代标准药敏试验、当地耐药监测数据或临床医生判断。

## English Introduction

This project provides an antimicrobial resistance prediction and drug-susceptibility interpretation support system for **Acinetobacter baumannii**. Built from public microbial genomics and epidemiological data, the system integrates pretrained machine-learning models, a batch prediction tool, research reproducibility materials, and generated reports. Using isolate metadata such as country, collection year, isolation source, host, and optional genome assembly statistics, it predicts resistance probabilities for 10 commonly used antibiotics and reports R/S classifications as well as MDR/XDR/PDR categories.

The repository contains two main components: `prediction_tool` for routine CSV-based batch prediction, and `research_reproducibility` for model artifacts, analysis scripts, figures, reports, and reproducibility notes. This tool is intended for research and clinical decision-support purposes only, and should not replace standard antimicrobial susceptibility testing, local antibiograms, or professional clinical judgment.

## Repository Structure

- `prediction_tool/`: compact user-facing CSV prediction tool.
- `research_reproducibility/`: research code, models, generated reports, figures, and reproducibility notes.
- `release_archives/`: packaged release ZIP files for direct download.
- `provenance/`: source and verification notes for this optimized release.
- `ABOUT.md`: bilingual project About page and suggested GitHub repository metadata.

## Quick Start

Use the prediction package for routine CSV-based prediction:

```bash
cd prediction_tool
pip install -r requirements.txt
python verify_install.py
python predict_amr.py --input sample_input.csv --output sample_predictions.csv
```

Input CSV files must include:

- `country`
- `collection_year`
- `isolation_source`
- `host`

Optional columns include `sample_id`, `genome_quality`, `gc_content`, `genome_length`, and `contigs`.

## Supported Antibiotics

The prediction tool reports resistance probabilities and R/S classes for:

- ciprofloxacin
- ceftazidime
- amikacin
- imipenem
- tobramycin
- levofloxacin
- tetracycline
- meropenem
- gentamicin
- ampicillin_sulbactam

## Release Archives

Packaged release files are available in `release_archives/`:

- `abaumannii_amr_prediction_tool_optimized.zip`
- `abaumannii_amr_research_reproducibility.zip`

## Clinical Caution

This system is for research and decision support. It should not replace phenotypic antimicrobial susceptibility testing, local antibiograms, antimicrobial stewardship guidance, or professional clinical judgment.
