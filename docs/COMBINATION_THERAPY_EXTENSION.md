# Combination-Therapy Exploratory Extension

## Purpose

Version 1.2.0 adds an optional `--combination-therapy` layer for 8 guideline-based combination regimens commonly discussed in carbapenem-resistant *Acinetobacter baumannii* (CRAB) management. This extension was added because clinicians and researchers often want to see combination-therapy context alongside single-agent predictions.

## Important Limitations — Read Before Use

**These outputs are NOT:**

- Synergy predictions
- Checkerboard / FICI (fractional inhibitory concentration index) results
- Time-kill assay results
- PK/PD efficacy estimates
- Clinical treatment recommendations

The combination-therapy layer uses a **Bliss-independence-inspired mathematical convenience** to combine two per-component resistance estimates into a combination resistance probability. This is not a validated drug-interaction model. The per-component resistance estimates are themselves either exploratory (new-agent rule layer) or metadata-based (core XGBoost models), and carry their own limitations.

## Supported Combinations

The `--combination-therapy` flag appends exploratory outputs for 8 combinations drawn from IDSA 2024 and ESCMID 2022 CRAB guidance:

| Combination | ID | Guideline Source |
|---|---|---|
| sulbactam + colistin | `sul_col` | IDSA 2024 / ESCMID 2022 |
| cefiderocol + colistin | `fdc_col` | IDSA 2024 |
| tigecycline + colistin | `tgc_col` | ESCMID 2022 |
| sulbactam + tigecycline | `sul_tgc` | ESCMID 2022 |
| cefiderocol + sulbactam | `fdc_sul` | IDSA 2024 |
| meropenem + sulbactam | `mem_sul` | ESCMID 2022 |
| cefiderocol + tigecycline | `fdc_tgc` | IDSA 2024 |
| sulbactam-durlobactam + colistin | `suldur_col` | IDSA 2024 |

## Scoring Logic

For each combination C = (drug_A, drug_B):

1. **Per-component resistance estimates:**
   - sulbactam: ampicillin_sulbactam core model probability (proxy)
   - meropenem: meropenem core model probability
   - colistin, cefiderocol, tigecycline, sulbactam-durlobactam: new-agent rule layer estimates

2. **Base combination resistance (Bliss-independence-inspired):**
   `r_combo = r_A × r_B` (probability that BOTH components fail simultaneously)

3. **Marker adjustments** (applied as multipliers):
   - MBL present (NDM/VIM/IMP): cefiderocol-containing combos ×1.15; sulbactam-durlobactam-containing combos ×2.0
   - OXA-23/OXA-24/OXA-58 present: sulbactam-containing combos ×1.2; meropenem-containing combos ×1.15; sulbactam-durlobactam-containing combos ×0.5 (durlobactam restores sulbactam vs OXA)
   - Colistin resistance markers (lpxA/C/D, pmrA/B_mut, mcr): colistin-containing combos ×2.5
   - tetX present: tigecycline-containing combos ×2.0
   - Tetracycline efflux (tetB/tet39/adeB/adeJ): tigecycline-containing combos ×1.3
   - No acquired carbapenemase: sulbactam-containing combos ×0.6; meropenem-containing combos ×0.5

4. **Clamp:** r_combo clamped to [0.01, 0.99]

## Output Columns

Each combination produces 5 columns:

- `{combo}_combo_prob` — combination resistance probability (higher = more likely to fail)
- `{combo}_combo_pred` — binary (1 = likely fails, 0 = likely works)
- `{combo}_combo_class` — `elevated_Failure_Risk` / `lower_Failure_Risk`
- `{combo}_combo_evidence` — `guideline_based_marker_adjusted_exploratory` (+ marker details if adjusted)
- `{combo}_combo_reason` — short reason string listing applied adjustments

## Example Command

```bash
python predict_amr.py \
  --input sample_combination_therapy.csv \
  --output sample_predictions_combination_therapy.csv \
  --bioab-context \
  --combination-therapy
```

The `--combination-therapy` flag can be used independently or together with `--bioab-context` and `--new-agents`.

## Optional Marker Columns

The combination-therapy layer uses the same optional marker columns as the new-agent layer:

- Carbapenemase markers: `blaOXA_23`, `blaOXA_24`, `blaOXA_58`, `blaNDM`, `blaVIM`, `blaIMP`
- Tetracycline markers: `tetB`, `tet39`, `tetX`, `adeB`, `adeJ`, `adeH`
- Colistin markers: `pmrA_mut`, `pmrB_mut`, `lpxA`, `lpxC`, `lpxD`, `mcr`
- Aminoglycoside markers: `armA`, `rmtB`, `rmtC`, `rmtD`, `rmtF`
- Beta-lactamase markers: `blaPER`, `blaADC`, `blaTEM`, `blaCARB`

## Interpretation

A high `*_combo_prob` or `elevated_Failure_Risk` output should be interpreted as a research flag indicating that the isolate contains features associated with reduced confidence in the combination. It is not a validated combination efficacy prediction or a clinical treatment recommendation.

## Recommended Future Upgrade

A future version should replace the Bliss-independence-inspired estimates with true combination efficacy data from:
1. Checkerboard assays with FICI determination
2. Time-kill synergy assays
3. Clinical outcome data from combination therapy trials
4. PK/PD modeling of combination regimens

Until such data are available, these outputs remain exploratory and should not be used for clinical decision-making.
