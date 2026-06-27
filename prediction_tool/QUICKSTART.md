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

Windows PowerShell:

```powershell
.\run_example.ps1
```

macOS or Linux:

```bash
bash ./run_example.sh
```

Direct command:

```bash
python predict_amr.py --input sample_input.csv --output sample_predictions.csv
```

## 4. Run Bio-ab Contextual Sample

```bash
python predict_amr.py --input sample_with_genomics.csv --output sample_predictions_bioab.csv --bioab-context
```

## 5. Run Your Own CSV

```bash
python predict_amr.py --input your_input.csv --output your_predictions.csv
```

Your CSV must include `country`, `collection_year`, `isolation_source`, and `host`.

For Bio-ab contextual prediction, add any of these optional columns:

```text
carbapenemase_genotype
bioab_gene_state
bioab_state
blaOXA_23
blaNDM
blaOXA_24
blaOXA_58
```

## 6. Switch Model

```bash
python predict_amr.py --input sample_input.csv --output predictions_meta.csv --model v2_meta
```

## 7. Change Resistance Threshold

```bash
python predict_amr.py --input sample_input.csv --output predictions_t060.csv --threshold 0.6
```

## 8. Change Bio-ab Weight

```bash
python predict_amr.py --input sample_with_genomics.csv --output predictions_bioab_w035.csv --bioab-context --bioab-weight 0.35
```

## 9. Add New/Secondary Agent Rule Outputs

Use this optional mode when you want exploratory outputs for cefiderocol, sulbactam-durlobactam, tigecycline, minocycline, colistin, cefepime, eravacycline, and plazomicin.

```bash
python predict_amr.py --input sample_new_agents.csv --output sample_predictions_new_agents.csv --bioab-context --new-agents
```

Optional marker columns include:

```text
tetB
tet39
tetX
adeB
adeJ
adeH
armA
rmtB
pmrA_mut
pmrB_mut
lpxA
lpxC
lpxD
blaPER
blaADC
```

The new-agent columns are rule-based exploratory risk estimates. They are not retrained XGBoost models and are not included in MDR/XDR/PDR classification.

## Daily database monitor

Run a one-time public-database check:

```bash
python monitor_databases.py --config configs/database_monitor_config.json --output-dir reports --queue-dir update_queue
```

Check installation without web access:

```bash
python monitor_databases.py --no-network
```

Schedule daily monitoring with `run_daily_monitor.sh`, `run_daily_monitor.ps1`, or `.github/workflows/database-monitor.yml`.

## Cadence-Aware Database Monitor

Daily monitor:

```bash
python monitor_databases.py --mode daily
```

Weekly summary:

```bash
python monitor_databases.py --mode weekly
```

Monthly / triggered model-update review:

```bash
python monitor_databases.py --mode monthly
```

No-network test:

```bash
python monitor_databases.py --mode daily --no-network
```

