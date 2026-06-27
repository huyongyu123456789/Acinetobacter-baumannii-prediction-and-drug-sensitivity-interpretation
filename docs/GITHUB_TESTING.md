# GitHub Testing Guide

This package is prepared for GitHub Actions testing. The repository root must contain `predict_amr.py`, `requirements-dev.txt`, `tests/`, and `.github/workflows/`.

## 1. Upload to GitHub correctly

After unzipping the release package, upload the **contents of the project folder** to your GitHub repository root. The file below must appear at the repository root:

```text
.github/workflows/ci.yml
```

If the repository contains `prediction_tool/.github/workflows/ci.yml` instead, GitHub Actions will not start. Move the contents of `prediction_tool/` up one level.

## 2. Automatic CI on push or pull request

The default CI workflow runs when code is pushed to `main`/`master` or when a pull request is opened. It runs:

```bash
python -m py_compile predict_amr.py monitor_databases.py verify_install.py
python verify_install.py
python -m pytest
python monitor_databases.py --mode daily --no-network
python monitor_databases.py --mode weekly --no-network
python monitor_databases.py --mode monthly --no-network
```

The default pytest suite excludes tests marked `slow`, so routine CI remains fast.

## 3. Manual full integration test

For a release candidate, open the GitHub repository and go to:

```text
Actions → CI → Run workflow
```

Enable:

```text
run_integration = true
```

This runs slow model integration tests and CLI prediction smoke tests. Prediction outputs are uploaded as GitHub Actions artifacts.

## 4. Database monitor workflow

The `Public database monitor` workflow can run on schedule or manually. Its reports are uploaded as workflow artifacts. It does not commit generated reports back to the repository by default.

For a safe dry run:

```text
Actions → Public database monitor → Run workflow → no_network = true
```

## 5. Local commands equivalent to GitHub CI

```bash
python -m pip install -r requirements-dev.txt
python verify_install.py
python -m pytest
python monitor_databases.py --mode daily --no-network
```

For full tests:

```bash
python -m pytest -m "slow or integration"
```

## 6. Expected result

A healthy GitHub CI run should show a green check mark. In local testing, the fast test suite should report a result similar to:

```text
36 passed, 42 deselected
```
