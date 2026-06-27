# Deployment Guide / 部署说明

## *Acinetobacter baumannii* AMR Prediction Tool Version 1.2.0

This guide describes how to deploy, verify, test, and run the GitHub-testable Version 1.2.0 release.

本说明用于部署、验证、测试和运行 *Acinetobacter baumannii* AMR 预测工具 Version 1.2.0 GitHub 可测试发布版。

## 1. System Requirements / 系统要求

- Python 3.8 or later / Python 3.8 及以上版本
- Windows, Linux, or macOS / 支持 Windows、Linux 或 macOS
- Internet access for real public database monitoring / 真实公共数据库监测需要网络连接
- 4 GB RAM or more for routine prediction and fast tests / 常规预测和快速测试建议至少 4 GB 内存

## 2. Install / 安装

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

For runtime-only use, install:

```bash
pip install -r requirements.txt
```

## 3. Verify / 验证安装

```bash
python verify_install.py
```

Expected result:

```text
Verification result: PASS
```

## 4. Run Fast Tests / 运行快速测试

```bash
python -m pytest
```

Expected local release result:

```text
36 passed, 42 deselected
```

Slow model integration tests are available before formal release:

```bash
python -m pytest -m "slow or integration"
```

## 5. Basic Prediction / 基础 AMR 预测

```bash
python predict_amr.py --input sample_input.csv --output predictions.csv
```

## 6. Bio-ab Context / Bio-ab 上下文增强

```bash
python predict_amr.py --input sample_with_genomics.csv --output predictions_bioab.csv --bioab-context
```

## 7. New-Agent Risk Scoring / 新型抗生素风险评分

```bash
python predict_amr.py --input sample_new_agents.csv --output predictions_new_agents.csv --bioab-context --new-agents
```

The new-agent outputs are exploratory rule-based risk scores, not independently trained machine-learning predictions.

新型抗生素结果属于探索性规则评分，不是独立训练的机器学习模型预测。

## 8. Combination-Therapy Exploration / 联合药敏探索性预测

```bash
python predict_amr.py --input sample_combination_therapy.csv --output combo_predictions.csv --bioab-context --new-agents --combination-therapy
```

The `combo_*` columns are exploratory joint-susceptibility indicators. They are not checkerboard/FICI, time-kill, PK/PD, or clinical efficacy conclusions.

`combo_*` 列仅用于研究性评估潜在联合用药敏感性，不能解释为真实 checkerboard/FICI、time-kill、PK/PD 或临床疗效结论。

## 9. Database Monitoring / 公共数据库监测

```bash
python monitor_databases.py --mode daily
python monitor_databases.py --mode weekly
python monitor_databases.py --mode monthly
python monitor_databases.py --mode auto
```

Offline CI-friendly smoke test:

```bash
python monitor_databases.py --mode daily --no-network
```

## 10. GitHub Actions / GitHub 自动测试

Version 1.2.0 includes:

```text
.github/workflows/ci.yml
.github/workflows/database-monitor.yml
```

After pushing to GitHub, the default CI runs syntax checks, installation verification, fast pytest tests, and no-network database monitoring tests. Slow model integration tests can be triggered manually from the GitHub Actions page.

推送到 GitHub 后，默认 CI 会运行语法检查、安装验证、快速 pytest 测试和数据库无网络监测测试。慢速完整模型测试可在 GitHub Actions 页面手动触发。

## 11. Safety Notice / 安全说明

Version 1.2.0 does not automatically retrain models, replace model binaries, or turn public database changes into formal training data. Database monitoring remains a review trigger, and model updates require manual data cleaning, phenotype standardization, AMR re-annotation, retraining assessment, and external validation.

Version 1.2.0 不会自动重训模型、替换模型文件，也不会将公共数据库变化直接写入正式训练集。数据库监测只作为审核触发器，模型更新必须经过人工数据清洗、表型标准化、AMR 重新注释、重训评估和外部验证。

## 12. Clinical and Research Use Notice / 临床与科研使用声明

This software is intended for research and decision-support exploration only. It should not replace phenotypic antimicrobial susceptibility testing, local antibiograms, antimicrobial stewardship guidance, or professional clinical judgment.

本软件仅用于科研和临床决策支持探索，不能替代标准表型药敏试验、本地耐药监测数据、抗菌药物管理策略或临床医生的专业判断。
