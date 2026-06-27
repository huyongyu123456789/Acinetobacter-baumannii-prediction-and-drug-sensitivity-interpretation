# Quickstart

## 1. Install Dependencies

```bash
pip install -r requirements.txt
```

## 2. Verify The Package

```bash
python verify_install.py
```

`PASS` means the package has all required files and Python dependencies.

## 3. Run Metadata-Only Sample

```bash
python predict_amr.py --input sample_input.csv --output sample_predictions.csv
```

## 4. Run Bio-ab Contextual Sample

```bash
python predict_amr.py --input sample_with_genomics.csv --output sample_predictions_bioab.csv --bioab-context
```

## 5. Run New/Secondary Agent Sample

```bash
python predict_amr.py --input sample_new_agents.csv --output sample_predictions_new_agents.csv --bioab-context --new-agents
```

## 6. Run Combination-Therapy Sample

```bash
python predict_amr.py --input sample_combination_therapy.csv --output sample_predictions_combination_therapy.csv --bioab-context --combination-therapy
```

## 7. Run All Layers Together

```bash
python predict_amr.py --input sample_new_agents.csv --output sample_predictions_all.csv --bioab-context --new-agents --combination-therapy
```

## 8. Run Your Own CSV

```bash
python predict_amr.py --input your_input.csv --output your_predictions.csv
```

Your CSV must include `country`, `collection_year`, `isolation_source`, and `host`.

## 9. Switch Model

```bash
python predict_amr.py --input sample_input.csv --output predictions_meta.csv --model v2_meta
```

## 10. Change Resistance Threshold

```bash
python predict_amr.py --input sample_input.csv --output predictions_t060.csv --threshold 0.6
```

## 11. Change Bio-ab Weight

```bash
python predict_amr.py --input sample_with_genomics.csv --output predictions_bioab_w035.csv --bioab-context --bioab-weight 0.35
```

## Database Monitor

```bash
python monitor_databases.py --mode daily
python monitor_databases.py --mode weekly
python monitor_databases.py --mode monthly
python monitor_databases.py --mode daily --no-network
```

## Test Suite

```bash
python -m pytest tests/ -v
```

## Explanation Fields

Every prediction output includes:

- `confidence_level`: high / medium / low
- `top_driver`: bioab_state / imputation / geography / metadata
- `interpretation_note`: per-sample summary
- `bias_flag`: none / geography_dominant / temporal_dominant

These are informative heuristics, not SHAP values.


## Report interpretation demo

```bash
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo
```

Default report outputs:

```text
report_demo_bilingual_report.md
report_demo_chinese_report.docx
report_demo_english_report.docx
```

For image OCR, install optional OCR dependencies and system Tesseract first:

```bash
pip install -r requirements-ocr.txt
python interpret_microbiology_report.py --image report.jpg --output-prefix report_photo
```
