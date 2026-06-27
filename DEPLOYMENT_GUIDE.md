# Deployment Guide / 部署说明

## *Acinetobacter baumannii* AMR Prediction Tool Version 1.5.1

This guide describes how to deploy, verify, test, and run the Split Word Reports Edition.

本说明用于部署、验证、测试和运行 Version 1.5.1 中文/英文独立 Word 报告输出版。

## 1. Install / 安装

Use Python 3.8 or newer.

```bash
python -m venv .venv
```

Windows PowerShell:

```powershell
.\.venv\Scripts\Activate.ps1
pip install -r requirements-dev.txt
```

Linux or macOS:

```bash
source .venv/bin/activate
pip install -r requirements-dev.txt
```

For optional OCR/photo report workflows:

```bash
pip install -r requirements-ocr.txt
```

## 2. Verify / 验证安装

```bash
python verify_install.py
```

Expected result:

```text
Verification result: PASS
```

## 3. Run Fast Tests / 运行快速测试

```bash
python -m pytest
```

Expected release result:

```text
41 passed, 42 deselected
```

## 4. Basic AMR Prediction / 基础 AMR 预测

```bash
python predict_amr.py --input sample_input.csv --output predictions.csv
```

## 5. Report Interpretation / 微生物报告解读

```bash
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo
```

Default outputs:

```text
report_demo_chinese_report.docx
report_demo_english_report.docx
report_demo_bilingual_report.md
report_demo_agent_recommendations.csv
report_demo_combo_recommendations.csv
report_demo_predictions.csv
report_demo_genotype_inference.csv
report_demo_extracted_ast.csv
```

## 6. Word Output Modes / Word 输出模式

Default split mode:

```bash
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo --docx-mode split
```

Bilingual Word mode:

```bash
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo --docx-mode bilingual
```

All Word outputs:

```bash
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo --docx-mode all
```

No Word output:

```bash
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo --docx-mode none
```

## 7. Database Monitoring / 公共数据库监测

```bash
python monitor_databases.py --mode daily
python monitor_databases.py --mode weekly
python monitor_databases.py --mode monthly
python monitor_databases.py --mode auto
```

CI-friendly no-network test:

```bash
python monitor_databases.py --mode daily --no-network
```

## 8. GitHub Actions / GitHub 自动测试

Version 1.5.1 includes:

```text
.github/workflows/ci.yml
.github/workflows/database-monitor.yml
```

On push, GitHub Actions runs installation verification, fast pytest tests, and no-network database monitoring smoke tests.

推送到 GitHub 后，Actions 会运行安装验证、快速 pytest 测试和数据库无网络监测测试。

## 9. Safety Notice / 安全说明

The report interpreter ranks candidate antibiotics and combinations for research and in-vitro validation planning only. Concentration hints are not patient dosing advice. Outputs must not replace clinical AST, MIC confirmation, PK/PD assessment, infectious disease consultation, clinical pharmacy review, local guidelines, or clinician judgment.

报告解读模块输出的候选抗生素、联合方案和体外浓度提示仅用于科研分析与体外实验设计参考，不是患者给药剂量，也不能替代临床药敏试验、MIC 复核、PK/PD 评估、感染科或临床药学判断。
