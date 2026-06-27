# Version 1.5.1 Release Notes / 更新说明

## Split Word Reports Edition

## 中文/英文独立 Word 报告输出版

Version 1.5.1 is a report-output enhancement release for the *Acinetobacter baumannii* AMR prediction and report interpretation tool. Building on v1.5.0, this version improves Word report generation so that one report interpretation run can automatically produce separate Chinese and English Word files.

Version 1.5.1 是 *Acinetobacter baumannii* AMR 预测与报告解读工具的报告输出增强版本。本版本在 v1.5.0 的基础上进一步优化 Word 报告生成逻辑，使系统能够在一次报告解读后自动输出**中文 Word 报告**和**英文 Word 报告**两个独立文件，便于临床科研记录、病例讨论、英文汇报和 GitHub 示例展示。

## Major Updates / 主要更新

### 1. Separate Chinese and English Word Reports / 中文与英文独立 Word 报告

Report interpretation now generates two separate Word files by default:

```text
*_chinese_report.docx
*_english_report.docx
```

中文报告用于中文科研记录、病例讨论和本地沟通；英文报告用于英文项目展示、国际合作、GitHub Release 或论文相关材料准备。

### 2. New `--docx-mode` Parameter / 新增 `--docx-mode` 参数

```bash
--docx-mode split
```

Default mode. Outputs Chinese Word plus English Word.

默认模式，输出中文 Word + 英文 Word。

```bash
--docx-mode bilingual
```

Outputs the legacy bilingual Word report.

输出旧版中英文混合 Word 报告。

```bash
--docx-mode all
```

Outputs Chinese Word, English Word, and bilingual Word.

同时输出中文 Word、英文 Word 和中英文混合 Word。

```bash
--docx-mode none
```

Disables Word generation and keeps Markdown, CSV, and model result files only.

不输出 Word，仅生成 Markdown、CSV 和模型结果文件。

### 3. Improved Report Structure / 优化报告内容结构

Chinese and English reports include:

- specimen and organism information;
- AST summary;
- Bio-ab phenotype-to-genotype inference;
- AMR model prediction results;
- candidate single-agent ranking;
- candidate combination-therapy ranking;
- in-vitro validation concentration hints;
- recommended additional tests;
- limitations and safety statements.

### 4. Candidate Single-Agent and Combination Outputs / 保留候选单药与联合方案输出

The release continues to output:

```text
*_agent_recommendations.csv
*_combo_recommendations.csv
```

These files include candidate antibiotics, model risk, report evidence, MIC information, in-vitro concentration hints, combination failure risk, and combination priority.

### 5. Stronger Research-Use Statement / 强化科研用途声明

Reports now make clearer that:

- recommendations are research candidate rankings;
- in-vitro concentrations are references for checkerboard, time-kill, or related experiment design;
- they are not patient dosing recommendations;
- outputs cannot replace clinical AST, MIC confirmation, PK/PD assessment, infectious disease consultation, clinical pharmacy review, or clinician judgment.

## Examples / 运行示例

Text report interpretation:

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

All Word output mode:

```bash
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo --docx-mode all
```

## Test Results / 测试结果

This version has passed the release fast checks:

```bash
python verify_install.py
python -m pytest
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo
```

Expected result:

```text
Verification result: PASS
41 passed, 42 deselected
```

Chinese and English Word reports were rendered and checked without obvious table overlap, page-break failure, or severe layout issues.

中文 Word 和英文 Word 均已完成渲染检查，未发现明显表格遮挡、页面断裂或严重排版问题。

## Version Positioning / 版本定位

Version 1.5.1 is a report output and interpretation enhancement release. It does not retrain model weights. It improves report generation on top of existing AMR prediction, Bio-ab genotype inference, candidate single-agent ranking, and candidate combination ranking.

Version 1.5.1 主要是报告输出和解释模块增强版本。该版本没有重新训练模型权重，而是在现有 AMR 预测、Bio-ab 基因型推断、候选单药排序和候选联合方案排序基础上，增强了报告生成能力。

This release is suitable for microbiology-report interpretation, AMR model demonstration, research case organization, bilingual report output, GitHub project presentation, and later manuscript or project material preparation.

## Safety Notes / 注意事项

Candidate antibiotics and combinations are for research analysis and in-vitro experiment design only. They must not be used as clinical prescriptions or patient dosing advice. Real treatment decisions require clinical context, infection site, AST confirmation, MIC, PK/PD, renal function, local guidelines, infectious disease input, and clinical pharmacy judgment.

本系统输出的候选抗生素和联合方案仅用于科研分析与体外实验设计参考，不可作为临床处方或患者给药建议。实际治疗需结合临床情况、感染部位、药敏复核、MIC、PK/PD、肾功能、当地指南、感染科和临床药学意见综合判断。
