# Changelog

## v1.5.1 — Split Chinese/English Word Report Edition (2026-06-27)

- Updated `interpret_microbiology_report.py` to generate two standalone Word reports by default: `*_chinese_report.docx` and `*_english_report.docx`.
- Added `--docx-mode {split,bilingual,all,none}`. The default is `split`; `all` writes Chinese, English, and legacy bilingual DOCX reports; `none` disables DOCX generation.
- Kept the bilingual Markdown report and all CSV outputs unchanged.
- Refined Word-report wording so candidate antimicrobial agents and combinations are presented as research/clinical-review candidates, not prescriptions or patient-specific dosing.
- Added language-specific executive summaries for the best report-supported single agent, best model-suggested candidate requiring MIC confirmation, and best combination candidate for in-vitro validation.
- Model binaries were not retrained or replaced in this update.

## v1.5.0 — Word Report and Best Candidate Therapy Review Edition (2026-06-27)

- Added automatic bilingual Word report output (`*_bilingual_report.docx`) from microbiology report interpretation.
- Added a most-suitable-candidate summary that separates report-supported single-agent candidates from model-suggested candidates requiring MIC confirmation.
- Added best-supported combination selection for in-vitro validation using an adjusted recommendation score that penalizes missing MICs and I/R components.
- Expanded therapy-candidate outputs to include concise single-agent and combination ranking tables suitable for Word reports.
- Kept all therapy outputs explicitly research/clinical-review only: no patient-specific dosing, no prescription recommendation, and no claim of true checkerboard/FICI, time-kill, PK/PD, or clinical efficacy.

## v1.4.0 — Report Interpretation and Research Therapy-Candidate Edition (2026-06-27)

Adds a Bio-ab microbiology-report interpretation layer plus research-only candidate-agent and combination-concentration guidance. This version is intended for AST interpretation, candidate prioritization, and in-vitro validation planning; it does not provide patient dosing or clinical treatment recommendations.

### New features

- Added `interpret_microbiology_report.py` for AST text/CSV parsing and optional report-image OCR.
- Added phenotype-to-genotype inference using `reference/bioab_gene_state_rs_rates.tsv`.
- Added automatic model-input generation from extracted AST reports.
- Added bilingual Chinese/English Markdown report generation.
- Added research-only single-agent candidate ranking with MIC-based in-vitro concentration guidance.
- Added research-only combination candidate ranking with component-level in-vitro concentration guidance.
- New outputs: `*_agent_recommendations.csv` and `*_combo_recommendations.csv`.
- Added `sample_report_text.txt`, `docs/REPORT_INTERPRETATION.md`, `requirements-ocr.txt`, `run_report_interpretation.sh`, and `run_report_interpretation.ps1`.
- Updated `verify_install.py` to check the report-interpretation module.

### Notes

- OCR is optional and requires additional dependencies plus a system Tesseract installation with Chinese language data.
- Phenotype-to-genotype inference is a Bio-ab prior-based research estimate, not molecular confirmation.
- The module does not replace phenotypic AST, carbapenemase testing, breakpoint interpretation, or clinical judgment.


### Test/CI speed optimization

- Added `pytest.ini` with a default fast test profile that excludes model-heavy `slow` tests.
- Added `slow` and `integration` markers for tests that deserialize XGBoost joblib models or run end-to-end prediction workflows.
- Updated `tests/conftest.py` so prediction tests can run in-process with cached model and imputation-table loading.
- Added lightweight runtime caches in `predict_amr.py` for repeated in-process calls.
- Updated GitHub Actions so push/PR CI runs fast tests by default, while full model integration tests can be triggered manually through `workflow_dispatch`.
- Added `docs/TESTING_AND_CI.md` explaining how to run fast and full release tests.


## v1.2.0 — Public release (2026-06-27)

Enhanced public release of the *A. baumannii* AMR prediction tool. Retains the
v2_imputed and v2_meta XGBoost model binaries from v1.1 without retraining.

### New features

- **Standardized explanation fields**: `confidence_level`, `top_driver`,
  `interpretation_note`, and `bias_flag` columns added to every prediction
  output. These are informative heuristics, not SHAP values.
- **Combination-therapy exploratory layer**: 8 guideline-based CRAB
  combinations (IDSA 2024, ESCMID 2022) with Bliss-independence-inspired,
  marker-adjusted scoring. Activated with `--combination-therapy`. Outputs are
  exploratory and are NOT synergy/FICI/time-kill/PK-PD estimates or clinical
  recommendations.
- **New/secondary agent rule layer**: 8 agents with marker-adjusted scoring
  (`--new-agents` flag).
- **Bio-ab contextual calibration layer** (`--bioab-context` flag).
- **Cadence-aware public database monitoring**: daily/weekly/monthly/auto
  modes for BV-BRC, NCBI, PubMLST, CARD, AMRFinderPlus, and BacWGSTdb.

### Improvements

- **Reference tables reorganized**: required runtime tables in `reference/`,
  optional research-context tables (forecast, phase5, SHAP) moved to
  `reference/research_context/`.
- **Comprehensive test suite**: 78 tests covering input validation, output
  schema, model loading, Bio-ab context, new-agent rules, combination-therapy
  rules, no-network monitoring, and verify_install integration.
- **GitHub Actions CI**: test suite and compile checks run on push/PR.
- **Input validation hardened**: NaN/empty country warnings, duplicate
  sample_id detection, all-NaN row skipping, threshold range validation with
  exit code 2 for invalid CLI arguments.
- **Version strings unified** to 1.2.0 across all files.

### What did NOT change

- Model binaries (v2_imputed, v2_meta) — retained unchanged from v1.1.
- `imputation_dicts.pkl` — retained unchanged.
- Bio-ab reference table contents — only file locations changed for 3 tables.

### Clinical caution

This is a research prediction tool. Combination-therapy and new-agent outputs
are exploratory risk estimates, not clinical AST predictions or treatment
recommendations. Database-monitor outputs are update triggers, not automatic
model replacements. The tool does not replace local susceptibility testing,
clinician judgment, stewardship guidance, or hospital antibiograms.

## v1.1.0 — Previous stable baseline

- Original metadata-only XGBoost prediction for 10 antibiotics.
- Bio-ab contextual calibration layer.
- Pretrained v2_imputed and v2_meta model binaries.
