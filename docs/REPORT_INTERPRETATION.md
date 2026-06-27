# Microbiology Report Interpretation / 微生物报告解读模块

Version 1.3 adds `interpret_microbiology_report.py`, a research-use module for:

- optional OCR from microbiology report screenshots/photos;
- AST table extraction from text or CSV;
- Bio-ab phenotype-to-genotype inference from S/I/R patterns;
- bilingual Chinese/English Markdown interpretation reports;
- automatic model-input generation and optional prediction through `predict_amr.py`.

## Quick use / 快速使用

From pasted or manually corrected OCR text:

```bash
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo
```

From an image/photo:

```bash
python interpret_microbiology_report.py --image report.jpg --output-prefix report_photo
```

Image OCR requires optional dependencies:

```bash
pip install -r requirements-ocr.txt
```

A system Tesseract OCR installation and Chinese language data are also required. If OCR is poor, run OCR externally or manually correct the text and pass it with `--text-file`.

## Outputs / 输出文件

For `--output-prefix report_demo`, the module writes:

- `report_demo_extracted_ast.csv`
- `report_demo_genotype_inference.csv`
- `report_demo_model_input.csv`
- `report_demo_predictions.csv`
- `report_demo_bilingual_report.md`
- `report_demo_ocr_or_input_text.txt`

## Genotype inference / 基因型推断

The phenotype-to-genotype layer uses the shipped Bio-ab table:

```text
reference/bioab_gene_state_rs_rates.tsv
```

It computes a simple posterior over Bio-ab gene states from extracted IPM, MEM, AMK, CAZ, and CIP S/I/R calls. The inferred gene states are:

- `G0`: no acquired carbapenemase pattern
- `G1`: OXA-23-like pattern
- `G2`: NDM/MBL-like pattern
- `G3`: OXA-23 + NDM combined pattern
- `G4`: OXA-24/40-like pattern
- `G5`: OXA-58-like pattern

This is **not** molecular confirmation. It is a phenotype-based research inference intended to prioritize follow-up gene testing.

## Caution / 注意事项

The module is not a clinical decision tool. OCR recognition errors, breakpoint differences, manual report formatting, and phenotype-genotype discordance can affect the output. Always manually verify drug names, MIC values, and S/I/R labels before interpretation.
