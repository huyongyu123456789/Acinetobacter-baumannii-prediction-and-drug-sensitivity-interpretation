# Version 1.2.0 Release Notes / 更新说明

## GitHub-Testable Release / GitHub 可测试发布版

Version 1.2.0 is the GitHub-testable release of the *Acinetobacter baumannii* AMR prediction tool. Building on AMR prediction, Bio-ab contextual enhancement, new-agent risk scoring, exploratory combination-therapy prediction, and database monitoring, this release focuses on GitHub Actions testing, cleaner project structure, and a cleaner release package.

Version 1.2.0 是 *Acinetobacter baumannii* AMR 预测工具的 GitHub 可测试发布版。本版本在原有耐药预测、Bio-ab 上下文增强、新型抗生素风险评分、联合药敏探索性预测和数据库监测功能基础上，重点优化了 GitHub Actions 测试流程、项目结构和发布包清洁度，使工具可以直接上传到 GitHub 并自动运行 CI 测试。

## Major Updates / 主要更新

### 1. Unified Versioning / 版本统一

The project version is standardized as:

```text
Version 1.2.0
```

Version metadata has been aligned across `predict_amr.py`, `monitor_databases.py`, README, MODEL_CARD, QUICKSTART, and CHANGELOG.

项目版本已统一为 Version 1.2.0，避免不同模块中出现版本号不一致。

### 2. GitHub Actions Test Support / GitHub Actions 测试支持

This release includes:

```text
.github/workflows/ci.yml
.github/workflows/database-monitor.yml
```

On push or pull request, GitHub Actions runs fast tests covering Python syntax checks, installation verification, pytest, input/output schema checks, Bio-ab rules, new-agent rules, combination-therapy rules, and no-network database monitoring.

上传到 GitHub 后，push 或 pull request 会自动运行快速测试，包括语法检查、安装验证、pytest、输入输出格式检查、Bio-ab 规则、新型抗生素规则、联合药敏规则和数据库无网络监测测试。

### 3. pytest and CI Speed Optimization / pytest 与 CI 速度优化

New files:

```text
pytest.ini
requirements-dev.txt
```

Default fast tests:

```bash
python -m pytest
```

Slow model integration tests can be run manually before formal release:

```bash
python -m pytest -m "slow or integration"
```

默认 CI 运行快速测试，慢速完整模型测试保留为正式发布前手动运行，避免默认 CI 因反复加载 XGBoost/joblib 模型而运行过久。

### 4. Core Prediction Features / 核心预测功能

Basic AMR prediction remains available:

```bash
python predict_amr.py --input sample_input.csv --output predictions.csv
```

The tool outputs resistance probabilities, binary predictions, and R/S classes.

### 5. Bio-ab Contextual Enhancement / Bio-ab 上下文增强

```bash
python predict_amr.py --input sample_with_genomics.csv --output predictions_bioab.csv --bioab-context
```

This mode uses Bio-ab gene state, state stratification, and carbapenemase genotype context to enhance interpretation for selected antibiotics.

### 6. New-Agent Risk Scoring / 新型抗生素风险评分

```bash
python predict_amr.py --input sample_new_agents.csv --output predictions_new_agents.csv --bioab-context --new-agents
```

Supported exploratory agents include cefiderocol, sulbactam-durlobactam, tigecycline, minocycline, colistin, cefepime, eravacycline, and plazomicin.

These are rule-based exploratory risk scores, not independently trained machine-learning predictions.

### 7. Combination-Therapy Exploration / 联合药敏探索性预测

```bash
python predict_amr.py --input sample_combination_therapy.csv --output combo_predictions.csv --bioab-context --new-agents --combination-therapy
```

The module outputs `combo_*` columns for research-oriented assessment of potential joint susceptibility. These outputs are not checkerboard/FICI, time-kill, PK/PD, or clinical efficacy conclusions.

### 8. Public Database Monitoring / 公共数据库监测

```bash
python monitor_databases.py --mode daily
python monitor_databases.py --mode weekly
python monitor_databases.py --mode monthly
python monitor_databases.py --mode auto
```

Monitored resources include NCBI Pathogen Detection / NDARO, BV-BRC, CARD, PubMLST, AMRFinderPlus, and BacWGSTdb.

No-network test mode:

```bash
python monitor_databases.py --mode daily --no-network
```

### 9. Release Package Cleanup / 发布包清理

Temporary files were removed from the release package, including `__pycache__`, `.pytest_cache`, local prediction CSV outputs, local monitoring reports, and local update queues.

The package keeps:

```text
reports/.gitkeep
update_queue/.gitkeep
```

### 10. Testing and CI Documentation / 测试与 CI 文档

New or updated documents:

```text
docs/GITHUB_TESTING.md
docs/TESTING_AND_CI.md
```

These documents explain how to run fast tests, manual full tests, and the database monitoring workflow on GitHub.

## Local Verification / 本地检测结果

The release package reports the following local fast-test result:

```bash
python verify_install.py
python -m pytest
```

```text
Verification result: PASS
36 passed, 42 deselected
```

The tested functions include baseline AMR prediction, Bio-ab enhanced prediction, new-agent scoring, exploratory combination-therapy prediction, database daily/weekly/monthly/auto no-network monitoring, Python syntax checks, and GitHub Actions YAML checks.

## Notes / 注意事项

1. Slow full-model tests are intentionally excluded from default CI because repeated XGBoost/joblib model loading can take longer.
2. Real database monitoring requires local or GitHub Actions network access.
3. New-agent and combination-therapy modules are exploratory rule-scoring layers and should not replace laboratory AST, clinical breakpoint interpretation, or clinician judgment.
4. Version 1.2.0 is not a newly retrained model generation. A future Version 2.0 can be used for a fully retrained, externally validated, and calibrated model release.

## Summary / 总结

Version 1.2.0 upgrades the project into a GitHub-ready, continuously testable release while preserving AMR prediction, Bio-ab enhancement, new-agent scoring, combination-therapy exploration, and public database monitoring.

Version 1.2.0 将该工具升级为更适合 GitHub 发布和持续测试的版本，同时保留 AMR 预测、Bio-ab 增强、新型抗生素评分、联合药敏探索性预测和公共数据库监测能力。
