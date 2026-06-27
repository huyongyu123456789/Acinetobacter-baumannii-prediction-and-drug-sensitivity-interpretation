# Word Report Output / Word 报告输出

Version 1.5.1 adds automatic separate Chinese and English Word report generation to `interpret_microbiology_report.py`.

## Run

```bash
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo
```

The command generates a bilingual Markdown report plus two standalone Word reports by default:

```text
report_demo_bilingual_report.md
report_demo_chinese_report.docx
report_demo_english_report.docx
```

Optional DOCX modes:

```bash
# default: separate Chinese and English Word reports
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo --docx-mode split

# legacy single bilingual Word report
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo --docx-mode bilingual

# write all three Word reports
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo --docx-mode all

# disable Word output
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo --docx-mode none
```

## What the Word report includes

- extracted AST summary;
- Bio-ab phenotype-to-genotype inference;
- AMR model prediction summary;
- most suitable single-agent candidates for review;
- most suitable combination candidates for in-vitro validation;
- research-only concentration guidance based on MIC when available;
- explicit safety limitations.

## Safety statement

The Word report does not provide clinical prescriptions or patient-specific dosing. Candidate agents and combinations require clinician review, reliable MIC confirmation, breakpoint interpretation, PK/PD assessment, and infectious-disease/pharmacy input.
