# Reproducibility Notes

## What Was Preserved

The optimized research package preserves the supplied analysis scripts, model artifacts, generated results, figures, reports, and model performance metadata from the complete v2 source package.

## What Was Not Changed

No model retraining, threshold tuning, scientific claim editing, or report reinterpretation was performed during packaging.

## Raw Data Requirement

The complete pipeline references an SQLite database named `abaumannii_comprehensive.db`. This file was not present in the extracted source tree used for optimization. Scripts that load raw BV-BRC or PubMLST records may require that database before they can run end to end.

## Reproducible From Included Files

The included generated CSV files, figures, model files, and reports can be inspected directly. Scripts that operate only on included generated CSVs may run after dependencies are installed.

## Not Reproducible Without External Data

End-to-end regeneration from raw isolate records is not reproducible from this package alone unless the original database is supplied.
