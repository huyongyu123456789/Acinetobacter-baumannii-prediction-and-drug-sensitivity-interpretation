# Testing and CI Notes

Version 1.2.0 separates the test suite into fast tests and slow model integration tests so that GitHub Actions can run reliably on every push.

## Fast tests

Run locally:

```bash
python -m pytest
```

The default `pytest.ini` excludes tests marked `slow`. These tests cover input validation, lightweight rule logic, output-independent functions, and no-network database monitor behavior.

## Slow/integration tests

Run before a formal release:

```bash
python -m pytest -m "slow or integration"
```

These tests load legacy XGBoost/joblib model files and run full prediction-output checks. They are intentionally separated because model deserialization is slower in CI.

## GitHub Actions

Two workflows are included:

```text
.github/workflows/ci.yml
.github/workflows/database-monitor.yml
```

`ci.yml` runs fast tests automatically on push and pull request. The slow integration job is available through manual `workflow_dispatch` by setting `run_integration=true`.

`database-monitor.yml` runs the public database monitor on a schedule or manually. Reports are uploaded as artifacts rather than committed to the repository, which keeps the Git history clean and avoids failures caused by ignored generated files.

## Local equivalent of default CI

```bash
python -m pip install -r requirements-dev.txt
python -m py_compile predict_amr.py monitor_databases.py verify_install.py
python verify_install.py
python -m pytest
python monitor_databases.py --mode daily --no-network
python monitor_databases.py --mode weekly --no-network
python monitor_databases.py --mode monthly --no-network
```

## Notes on model artifacts

The supplied XGBoost models are legacy joblib/pickle artifacts. They currently load and predict successfully, but a future major release should re-save or retrain models using XGBoost's recommended stable formats.
