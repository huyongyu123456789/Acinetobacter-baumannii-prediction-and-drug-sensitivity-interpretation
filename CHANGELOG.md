# Changelog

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
