# New/Secondary Agent Rule Extension

## Purpose

Version 1.2.0 adds optional outputs for newer or commonly discussed secondary treatment options in carbapenem-resistant *Acinetobacter baumannii* research. This extension was added because the original package contains pretrained XGBoost models for 10 antibiotics only, while public-health and clinical-microbiology users often want to see reserve-agent context for additional drugs.

## Supported Agents

The `--new-agents` flag appends exploratory rule-based outputs for:

| Agent | Abbreviation | Output type |
|---|---:|---|
| cefiderocol | FDC | rule-only exploratory risk estimate |
| sulbactam-durlobactam | SUL_DUR | rule-only exploratory risk estimate |
| tigecycline | TGC | Bio-ab secondary AST prior + marker adjustment |
| minocycline | MIN | Bio-ab secondary AST prior + marker adjustment |
| colistin | COL | Bio-ab secondary AST prior + marker adjustment |
| cefepime | FEP | Bio-ab secondary AST prior + marker adjustment |
| eravacycline | ERV | rule-only exploratory risk estimate |
| plazomicin | PLZ | rule-only exploratory risk estimate |

## Why These Are Not Trained Models

The current model package includes joblib model files only for the original 10 antibiotics. For the additional agents, the package does not include a sufficiently large, harmonized, antibiotic-specific AST training table or validated model binaries. Therefore, the new outputs are deliberately labelled as rule-based columns:

- `*_rule_prob`
- `*_rule_pred`
- `*_rule_class`
- `*_rule_evidence`
- `*_rule_reason`

These columns should not be renamed as standard model predictions unless future versions add true labelled training data and external validation.

## Baseline Priors

The following Bio-ab secondary AST priors are included from the local Bio-ab analysis:

| Agent | Bio-ab coverage | Resistance prior |
|---|---:|---:|
| tigecycline | n=353 | 4.5% |
| minocycline | n=174 | 59.2% |
| colistin | n=180 | 15.0% |
| cefepime | n=247 | 84.6% |

For cefiderocol, sulbactam-durlobactam, eravacycline, and plazomicin, the current package uses conservative rule-only priors because local Bio-ab AST labels were not available in the released package.

## Optional Marker Columns

The rule layer can use optional gene or mutation columns when supplied by the user:

### Carbapenemase markers

- `blaOXA_23`, `blaOXA-23`, `OXA23`
- `blaOXA_24`, `blaOXA-24`, `OXA24`
- `blaOXA_58`, `blaOXA-58`, `OXA58`
- `blaNDM`, `NDM`
- `blaVIM`, `VIM`
- `blaIMP`, `IMP`

### Tetracycline / glycylcycline / fluorocycline markers

- `tetB`
- `tet39`
- `tetA`
- `tetM`
- `tetX`
- `adeB`
- `adeJ`
- `adeH`
- `adeABC`
- `adeIJK`
- `adeFGH`

### Colistin markers

- `pmrA`
- `pmrB`
- `pmrA_mut`
- `pmrB_mut`
- `lpxA`
- `lpxC`
- `lpxD`
- `mcr`

### Aminoglycoside markers

- `armA`
- `rmtA`, `rmtB`, `rmtC`, `rmtD`, `rmtF`
- `AAC6_Ib`
- `APH3`
- `APH6`
- `ANT3`

### Beta-lactamase markers

- `blaPER`
- `blaADC`
- `blaTEM`
- `blaCARB`
- `ESBL`

## Example Command

```bash
python predict_amr.py \
  --input sample_new_agents.csv \
  --output sample_predictions_new_agents.csv \
  --bioab-context \
  --new-agents
```

## Interpretation

A high `*_rule_prob` or `elevated_Risk` output should be interpreted as a research flag indicating that the isolate contains features associated with reduced confidence in the agent. It is not a validated MIC prediction or a clinical susceptibility result.

## Recommended Future Upgrade

A future version should replace the rule-only estimates with true trained models after collecting adequate labelled AST data for cefiderocol, sulbactam-durlobactam, eravacycline, plazomicin, tigecycline, minocycline, colistin, and cefepime. At minimum, this would require:

1. public database download and phenotype harmonization;
2. breakpoint-standardized AST labels;
3. drug-specific gene/mutation annotation;
4. train/validation/test splitting with temporal and geographic separation;
5. external validation by database, country, and lineage;
6. calibration analysis and model-card reporting.
