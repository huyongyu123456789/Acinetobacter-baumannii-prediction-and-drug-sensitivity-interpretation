# *Acinetobacter baumannii* AMR Prediction Tool

**Version 1.5.1** — Report Interpretation and Research Therapy-Candidate Edition

A command-line machine-learning tool for predicting antimicrobial resistance in *Acinetobacter baumannii* isolates using isolate metadata and pretrained XGBoost models, with optional Bio-ab contextual calibration, new-agent exploratory scoring, combination-therapy exploratory scoring, cadence-aware public database monitoring, and bilingual microbiology-report interpretation from AST text/optional OCR, and research-only candidate agent/combination concentration guidance.

See also: [`VERSION_1_5_1_RELEASE_NOTES.md`](VERSION_1_5_1_RELEASE_NOTES.md), [`DEPLOYMENT_GUIDE.md`](DEPLOYMENT_GUIDE.md), and [`docs/WORD_REPORT_OUTPUT.md`](docs/WORD_REPORT_OUTPUT.md).

## Version History

- **v1.5.1** (current): Adds microbiology report/photo interpretation, AST extraction, phenotype-to-genotype inference, bilingual Markdown plus separate Chinese/English Word report generation, model-input generation, and research-only single-agent/combination candidate concentration guidance.
- **v1.2.0**: Enhanced GitHub-testable release with explanation fields, combination-therapy layer, new-agent rules, database monitoring, tests, and CI.
- **v1.1.0** (previous baseline): Metadata-only XGBoost prediction with Bio-ab context layer.

**v2.0** is reserved for a future release with fully retrained genomic-feature models and external validation.

## What Is Included

- `predict_amr.py`: command-line prediction entrypoint (v1.5.1).
- `monitor_databases.py`: cadence-aware public-database monitor (v1.5.1).
- `verify_install.py`: installation and package-integrity check.
- `interpret_microbiology_report.py`: AST report/photo interpreter with Bio-ab phenotype-to-genotype inference, separate Chinese/English Word output, bilingual Markdown output, and research-only therapy-candidate/concentration guidance.
- `models/v2_imputed/`: recommended pretrained models using metadata plus OXA/NDM probability imputation.
- `models/v2_meta/`: metadata-only pretrained models.
- `reference/`: required runtime reference tables (Bio-ab R/S rates, genotype risk, new-agent priors, combination-therapy priors).
- `reference/research_context/`: optional research-context tables (phase5 classification, SHAP top features, 2030 forecast).
- `tests/`: comprehensive test suite (78 tests).
- `.github/workflows/ci.yml`: CI workflow (tests + compile checks).
- `.github/workflows/database-monitor.yml`: daily database monitor workflow.
- Sample inputs: `sample_input.csv`, `sample_with_genomics.csv`, `sample_new_agents.csv`, `sample_combination_therapy.csv`, `sample_report_text.txt`.
- Documentation: `docs/BIOAB_IMPROVEMENT.md`, `docs/NEW_AGENT_EXTENSION.md`, `docs/COMBINATION_THERAPY_EXTENSION.md`, `docs/DATABASE_MONITORING.md`, `docs/REPORT_INTERPRETATION.md`, `docs/THERAPY_CANDIDATE_GUIDANCE.md`.

## Install

Use Python 3.8 or newer.

```bash
pip install -r requirements.txt
```

## Verify

```bash
python verify_install.py
```


## GitHub Testing

This release is prepared for GitHub Actions. After unzipping, upload the contents of the project folder so that `.github/workflows/ci.yml` is located at the repository root.

Default CI runs on push and pull request:

```bash
python verify_install.py
python -m pytest
python monitor_databases.py --mode daily --no-network
```

Slow model integration tests can be run manually from GitHub Actions by selecting **CI → Run workflow → run_integration = true**. See `docs/GITHUB_TESTING.md` for details.

## Basic Metadata-Only Prediction

```bash
python predict_amr.py --input sample_input.csv --output sample_predictions.csv
```

## Bio-ab Contextual Prediction

```bash
python predict_amr.py \
  --input sample_with_genomics.csv \
  --output sample_predictions_bioab.csv \
  --bioab-context
```

## New/Secondary Agent Demo

```bash
python predict_amr.py \
  --input sample_new_agents.csv \
  --output sample_predictions_new_agents.csv \
  --bioab-context --new-agents
```

## Combination-Therapy Demo

```bash
python predict_amr.py \
  --input sample_combination_therapy.csv \
  --output sample_predictions_combination_therapy.csv \
  --bioab-context --combination-therapy
```

## Report Interpretation + Candidate Guidance Demo

```bash
python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo
```

Default report outputs:

```text
report_demo_bilingual_report.md
report_demo_chinese_report.docx
report_demo_english_report.docx
```

This generates extracted AST, phenotype-to-genotype inference, model input, model predictions, bilingual report, single-agent candidate ranking, and combination candidate ranking. The candidate and concentration outputs are for research/in-vitro validation planning only and are not clinical dosing recommendations.

## All Layers Together

```bash
python predict_amr.py \
  --input sample_new_agents.csv \
  --output sample_predictions_all.csv \
  --bioab-context --new-agents --combination-therapy
```

## Required Input Columns

The input CSV must include:

- `country`
- `collection_year`
- `isolation_source`
- `host`

Optional metadata columns:

- `sample_id`
- `genome_quality`
- `gc_content`
- `genome_length`
- `contigs`

Optional Bio-ab contextual columns:

- `carbapenemase_genotype`, for example `OXA-23`, `OXA-23+NDM`, `OXA-24`, `OXA-58`, `No_acquired_CP`
- `bioab_gene_state`, for example `G0` to `G5`
- `bioab_state`, for example `S0`, `S1`, `S2`, `S4`, `S5`, `S6`, `S8`, `OXA24_only`, `OXA58_only`
- gene presence/absence columns such as `blaOXA_23`, `blaNDM`, `blaOXA_24`, `blaOXA_58`

Optional new-agent and combination-therapy marker columns:

- `tetB`, `tet39`, `tetX`, `adeB`, `adeJ`, `adeH`, `armA`, `rmtB`, `pmrA_mut`, `pmrB_mut`, `lpxA`, `lpxC`, `lpxD`, `blaPER`, `blaADC`

## Output

The output CSV includes probability, binary prediction, and R/S class columns for 10 antibiotics:

- ciprofloxacin, ceftazidime, amikacin, imipenem, tobramycin, levofloxacin, tetracycline, meropenem, gentamicin, ampicillin_sulbactam

**Standardized explanation fields** (added to every output):

- `confidence_level`: high / medium / low (based on mean probability distance from threshold)
- `top_driver`: coarse category label (bioab_state / imputation / geography / metadata)
- `interpretation_note`: per-sample summary of the prediction pattern
- `bias_flag`: none / geography_dominant / temporal_dominant (flags potential sampling bias)

These are informative heuristics, not SHAP values.

When Bio-ab context is enabled, the output additionally includes Bio-ab profile columns and per-antibiotic base/prior probabilities.

When `--new-agents` is enabled, the output appends rule-based exploratory columns for 8 new/secondary agents.

When `--combination-therapy` is enabled, the output appends exploratory combination-therapy columns for 8 guideline-based CRAB combinations.

When MDR classification is enabled (default), the output also includes `n_resistant` and `mdr_class`.

## Model Choice

`v2_imputed` is the default and recommended model for metadata-only use. Use `v2_meta` when you want predictions without OXA/NDM imputation features.

## Database Monitoring

```bash
python monitor_databases.py --mode daily
python monitor_databases.py --mode weekly
python monitor_databases.py --mode monthly
python monitor_databases.py --mode daily --no-network
```

The monitor does not automatically retrain or replace model binaries. It detects changed sources, records signatures, and prepares an update queue for manual review.

## Reference Tables

**Required runtime tables** (in `reference/`):

- `bioab_gene_state_rs_rates.tsv` — R/S rates by gene state
- `bioab_state_stratified_rs_rates.tsv` — R/S rates by Bio-ab state
- `bioab_genotype_risk_summary.tsv` — genotype risk scores
- `new_agent_rule_priors.tsv` — new-agent baseline priors
- `combination_therapy_priors.tsv` — combination-therapy scoring rules

**Optional research-context tables** (in `reference/research_context/`):

- `bioab_phase5_classification_results.tsv` — model comparison results
- `bioab_shap_top_features.tsv` — SHAP top features per antibiotic
- `bioab_state_conditioned_forecast_2030.tsv` — 2030 phenotype forecast

These optional tables are not required for prediction and are included for research context only.

## Clinical Caution

This is a research prediction tool trained and contextualized using public surveillance and research data.

- New-agent outputs are rule-based exploratory risk estimates, not clinical AST predictions.
- Combination-therapy outputs are guideline-based marker-adjusted exploratory estimates. They are NOT synergy predictions, NOT checkerboard/FICI results, NOT time-kill results, NOT PK/PD efficacy estimates, and NOT clinical treatment recommendations.
- Database-monitor outputs are update triggers and do not automatically retrain or replace model binaries.
- Explanation fields (confidence_level, top_driver, interpretation_note, bias_flag) are informative heuristics, not SHAP-based interpretability.

The tool does not replace local susceptibility testing, clinician judgment, stewardship guidance, or hospital antibiograms.

## Testing

```bash
python -m pytest tests/ -v
```

The test suite covers input validation, output schema, model loading, Bio-ab context, new-agent rules, combination-therapy rules, no-network monitoring, and verify_install integration.
