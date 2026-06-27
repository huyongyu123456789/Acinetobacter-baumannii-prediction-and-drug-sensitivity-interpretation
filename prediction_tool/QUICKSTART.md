# Quickstart

## 1. Install Dependencies

```bash
pip install -r requirements.txt
```

## 2. Verify The Package

```bash
python verify_install.py
```

`PASS` means the package has all required files and Python dependencies. `INCOMPLETE` means at least one dependency or file check failed; read the printed lines and install missing packages with `pip install -r requirements.txt`.

## 3. Run The Sample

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

## 4. Run Your Own CSV

```bash
python predict_amr.py --input your_input.csv --output your_predictions.csv
```

Your CSV must include `country`, `collection_year`, `isolation_source`, and `host`.

## 5. Switch Model

```bash
python predict_amr.py --input sample_input.csv --output predictions_meta.csv --model v2_meta
```

## 6. Change Resistance Threshold

```bash
python predict_amr.py --input sample_input.csv --output predictions_t060.csv --threshold 0.6
```
