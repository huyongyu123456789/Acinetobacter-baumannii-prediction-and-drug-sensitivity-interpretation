$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath $PSScriptRoot
python .\predict_amr.py --input .\sample_input.csv --output .\sample_predictions.csv
Write-Host "Wrote sample_predictions.csv"
