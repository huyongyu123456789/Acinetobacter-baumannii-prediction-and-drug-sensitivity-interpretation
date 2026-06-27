#!/usr/bin/env python3
"""
predict_amr_cli.py — A. baumannii AMR Prediction Command-Line Tool
鲍曼不动杆菌耐药性预测命令行工具

Usage / 用法:
    python predict_amr_cli.py --input sample_input.csv --output predictions.csv
    python predict_amr_cli.py --input data.csv --model v2_meta --threshold 0.6 --no-mdr

Required input columns / 必需输入列:
    country, collection_year, isolation_source, host

Optional input columns / 可选输入列:
    sample_id, genome_quality, gc_content, genome_length, contigs

Author: Biomni / Phylo
Version: 1.0.0
"""

import argparse
import sys
import os
import pickle
import warnings
from datetime import datetime

import pandas as pd
import numpy as np
import joblib

warnings.filterwarnings('ignore')

# ── Constants ──────────────────────────────────────────────────────────────────
VERSION = "1.0.0"

ANTIBIOTICS = [
    'ciprofloxacin', 'ceftazidime', 'amikacin', 'imipenem', 'tobramycin',
    'levofloxacin', 'tetracycline', 'meropenem', 'gentamicin', 'ampicillin_sulbactam'
]
AB_DISPLAY = ['CIP', 'CAZ', 'AMK', 'IPM', 'TOB', 'LVX', 'TET', 'MEM', 'GEN', 'SAM']
AB_CLASS = {
    'ciprofloxacin': 'Fluoroquinolone', 'levofloxacin': 'Fluoroquinolone',
    'ceftazidime': 'Cephalosporin',
    'amikacin': 'Aminoglycoside', 'tobramycin': 'Aminoglycoside', 'gentamicin': 'Aminoglycoside',
    'imipenem': 'Carbapenem', 'meropenem': 'Carbapenem',
    'tetracycline': 'Tetracycline',
    'ampicillin_sulbactam': 'BL_inhibitor'
}
TOP_COUNTRIES = [
    'China', 'USA', 'Thailand', 'India', 'France', 'Mexico', 'Brazil',
    'Germany', 'South Africa', 'Sudan', 'South Korea', 'Australia',
    'Vietnam', 'Russia', 'Saudi Arabia', 'Pakistan', 'Switzerland',
    'Malaysia', 'Belgium', 'Chile'
]
SOURCE_CATS = ['blood', 'csf', 'environment', 'other', 'respiratory', 'swab', 'urine', 'wound']
HOST_CATS = ['environment', 'human', 'other']

# Feature lists per model version
FEAT_COLS_V2_IMPUTED = (
    [f'country_{c}' for c in TOP_COUNTRIES] +
    [f'source_{s}'  for s in SOURCE_CATS] +
    [f'host_{h}'    for h in HOST_CATS] +
    ['year_norm', 'quality_enc', 'gc_content', 'genome_length', 'contigs'] +
    ['OXA23_prob', 'OXA58_prob', 'NDM_prob']
)
FEAT_COLS_V2_META = (
    [f'country_{c}' for c in TOP_COUNTRIES] +
    [f'source_{s}'  for s in SOURCE_CATS] +
    [f'host_{h}'    for h in HOST_CATS] +
    ['year_norm', 'quality_enc', 'gc_content', 'genome_length', 'contigs']
)

# ── Helper functions ───────────────────────────────────────────────────────────

def year_bin(y):
    if pd.isna(y):
        return 'unknown'
    y = int(y)
    if y < 2010: return 'pre2010'
    if y < 2015: return '2010-2014'
    if y < 2020: return '2015-2019'
    return '2020+'


def encode_source(s):
    if pd.isna(s):
        return 'other'
    s = str(s).lower()
    if any(k in s for k in ['blood', 'bacter', 'septic']): return 'blood'
    if any(k in s for k in ['sputum', 'bronch', 'trachea', 'lung', 'respir', 'balf', 'throat']): return 'respiratory'
    if any(k in s for k in ['urine', 'urin', 'bladder']): return 'urine'
    if any(k in s for k in ['wound', 'skin', 'soft', 'abscess']): return 'wound'
    if any(k in s for k in ['csf', 'cerebro', 'spinal']): return 'csf'
    if any(k in s for k in ['swab', 'nasal', 'rectal', 'screen']): return 'swab'
    if any(k in s for k in ['environ', 'water', 'soil']): return 'environment'
    return 'other'


def load_imputation_dicts(models_dir):
    """Load OXA imputation lookup tables from models/v2_imputed/imputation_dicts.pkl"""
    pkl_path = os.path.join(models_dir, 'imputation_dicts.pkl')
    if not os.path.exists(pkl_path):
        raise FileNotFoundError(
            f"Imputation dictionary not found: {pkl_path}\n"
            f"Expected at: models/v2_imputed/imputation_dicts.pkl"
        )
    with open(pkl_path, 'rb') as f:
        imp = pickle.load(f)
    return imp['cy'], imp['c'], imp['cont'], imp['global'], imp['continent_map']


def get_oxa_prob(country, year, gene, cy_dict, c_dict, cont_dict, global_means, continent_map):
    yb = year_bin(year)
    key = (country, yb)
    if key in cy_dict and gene in cy_dict[key]:
        return float(cy_dict[key][gene])
    if country in c_dict and gene in c_dict[country]:
        return float(c_dict[country][gene])
    continent = continent_map.get(country, 'Unknown')
    if continent in cont_dict and gene in cont_dict[continent]:
        return float(cont_dict[continent][gene])
    return float(global_means.get(gene, 0.35))


def build_features(df, model_version, cy_dict=None, c_dict=None,
                   cont_dict=None, global_means=None, continent_map=None):
    """Build feature matrix from input dataframe."""
    d = df.copy()

    # Country dummies
    for c in TOP_COUNTRIES:
        d[f'country_{c}'] = (d['country'] == c).astype(int)

    # Source encoding
    d['source_enc'] = d['isolation_source'].apply(encode_source)
    for s in SOURCE_CATS:
        d[f'source_{s}'] = (d['source_enc'] == s).astype(int)

    # Host encoding
    host_raw = d['host'].fillna('other').str.lower().str.strip()
    d['host_enc'] = host_raw.apply(
        lambda x: 'human' if ('human' in x or 'homo' in x)
        else ('environment' if 'environ' in x else 'other')
    )
    for h in HOST_CATS:
        d[f'host_{h}'] = (d['host_enc'] == h).astype(int)

    # Numeric features
    d['year_norm']   = ((d['collection_year'] - 1990) / 36).clip(0, 1).fillna(0.5)
    d['quality_enc'] = (d.get('genome_quality', pd.Series(['Good'] * len(d), index=d.index)) == 'Good').astype(int)

    # Genomic assembly stats (use medians if not provided)
    for col, default in [('gc_content', 39.0), ('genome_length', 4000000.0), ('contigs', 100.0)]:
        if col in d.columns:
            d[col] = pd.to_numeric(d[col], errors='coerce').fillna(default)
        else:
            d[col] = default

    # OXA imputation (v2_imputed only)
    if model_version == 'v2_imputed':
        d['OXA23_prob'] = d.apply(
            lambda r: get_oxa_prob(r['country'], r['collection_year'], 'OXA-23',
                                   cy_dict, c_dict, cont_dict, global_means, continent_map), axis=1)
        d['OXA58_prob'] = d.apply(
            lambda r: get_oxa_prob(r['country'], r['collection_year'], 'OXA-58',
                                   cy_dict, c_dict, cont_dict, global_means, continent_map), axis=1)
        d['NDM_prob']   = d.apply(
            lambda r: get_oxa_prob(r['country'], r['collection_year'], 'NDM',
                                   cy_dict, c_dict, cont_dict, global_means, continent_map), axis=1)
        feat_cols = FEAT_COLS_V2_IMPUTED
    else:
        feat_cols = FEAT_COLS_V2_META

    return d[feat_cols].fillna(0)


def mdr_classify(row, threshold=0.5):
    """
    MDR/XDR classification per ECDC/CDC 2012 criteria for A. baumannii.
    MDR: resistant to ≥3 antibiotic classes
    XDR: resistant to ≥8/10 antibiotics (≤2 susceptible)
    PDR: resistant to all 10 antibiotics
    """
    resistant_classes = set()
    n_resistant = 0
    for ab in ANTIBIOTICS:
        if row.get(f'{ab}_pred', 0) == 1:
            n_resistant += 1
            resistant_classes.add(AB_CLASS[ab])
    n_classes = len(resistant_classes)
    if n_resistant == 10:   return 'PDR'
    elif n_resistant >= 8:  return 'XDR'
    elif n_classes >= 3:    return 'MDR'
    else:                   return 'Non-MDR'


def validate_input(df):
    """Validate required columns and warn about missing optional ones."""
    required = ['country', 'collection_year', 'isolation_source', 'host']
    missing_required = [c for c in required if c not in df.columns]
    if missing_required:
        print(f"[ERROR] Missing required columns: {missing_required}", file=sys.stderr)
        print(f"        Required: {required}", file=sys.stderr)
        sys.exit(1)

    optional = ['sample_id', 'genome_quality', 'gc_content', 'genome_length', 'contigs']
    missing_optional = [c for c in optional if c not in df.columns]
    if missing_optional:
        print(f"[WARN]  Optional columns not found (using defaults): {missing_optional}")

    # Check for unknown countries
    known_countries = set(TOP_COUNTRIES)
    unknown = df['country'].dropna().unique()
    unknown = [c for c in unknown if c not in known_countries]
    if unknown:
        print(f"[WARN]  Unknown countries (will use global mean for OXA imputation): {unknown}")

    # Check year range
    years = pd.to_numeric(df['collection_year'], errors='coerce')
    if years.isna().any():
        print(f"[WARN]  {years.isna().sum()} rows have missing/invalid collection_year (will use median)")
    if (years < 1990).any() or (years > 2030).any():
        print(f"[WARN]  Some collection_year values outside expected range 1990-2030")

    return df


# ── Main prediction function ───────────────────────────────────────────────────

def run_prediction(input_path, output_path, models_dir, model_version, threshold, add_mdr, verbose):
    """Main prediction pipeline."""

    # 1. Load input
    print(f"[INFO]  Loading input: {input_path}")
    try:
        df = pd.read_csv(input_path)
    except Exception as e:
        print(f"[ERROR] Cannot read input file: {e}", file=sys.stderr)
        sys.exit(1)

    if len(df) == 0:
        print("[ERROR] Input file is empty.", file=sys.stderr)
        sys.exit(1)

    print(f"[INFO]  Input: {len(df)} isolates, {len(df.columns)} columns")

    # 2. Validate
    df = validate_input(df)

    # Add sample_id if missing
    if 'sample_id' not in df.columns:
        df.insert(0, 'sample_id', [f'ISOLATE_{i+1:04d}' for i in range(len(df))])
        print(f"[INFO]  Auto-generated sample_id (ISOLATE_0001 ... ISOLATE_{len(df):04d})")

    # Coerce types
    df['collection_year'] = pd.to_numeric(df['collection_year'], errors='coerce')
    year_median = df['collection_year'].median()
    df['collection_year'] = df['collection_year'].fillna(year_median)

    # 3. Load imputation dicts (v2_imputed only)
    cy_dict = c_dict = cont_dict = global_means = continent_map = None
    if model_version == 'v2_imputed':
        imp_dir = os.path.join(models_dir, 'v2_imputed')
        print(f"[INFO]  Loading OXA imputation tables from: {imp_dir}")
        cy_dict, c_dict, cont_dict, global_means, continent_map = load_imputation_dicts(imp_dir)

    # 4. Build features
    print(f"[INFO]  Building features (model: {model_version})...")
    X = build_features(df, model_version, cy_dict, c_dict, cont_dict, global_means, continent_map)
    if verbose:
        print(f"[DEBUG] Feature matrix: {X.shape}")

    # 5. Load models and predict
    model_subdir = os.path.join(models_dir, model_version)
    print(f"[INFO]  Loading models from: {model_subdir}")
    print(f"[INFO]  Predicting {len(ANTIBIOTICS)} antibiotics (threshold={threshold})...")

    results = df[['sample_id', 'country', 'collection_year', 'isolation_source', 'host']].copy()

    for ab in ANTIBIOTICS:
        model_path = os.path.join(model_subdir, f'{model_version}_{ab}.joblib')
        if not os.path.exists(model_path):
            print(f"[ERROR] Model not found: {model_path}", file=sys.stderr)
            sys.exit(1)
        model = joblib.load(model_path)
        proba = model.predict_proba(X)[:, 1]
        results[f'{ab}_prob'] = np.round(proba, 4)
        results[f'{ab}_pred'] = (proba > threshold).astype(int)
        results[f'{ab}_class'] = results[f'{ab}_pred'].map({1: 'R', 0: 'S'})
        if verbose:
            r_rate = (proba > threshold).mean() * 100
            print(f"[DEBUG]   {ab:25s}: {r_rate:.1f}% resistant")

    # 6. MDR/XDR classification
    if add_mdr:
        results['n_resistant'] = results[[f'{ab}_pred' for ab in ANTIBIOTICS]].sum(axis=1)
        results['mdr_class'] = results.apply(lambda r: mdr_classify(r, threshold), axis=1)

    # 7. Save output
    results.to_csv(output_path, index=False)
    print(f"[INFO]  Saved predictions: {output_path} ({len(results)} rows, {len(results.columns)} columns)")

    # 8. Summary
    print("\n" + "="*60)
    print(f"  PREDICTION SUMMARY  |  Model: {model_version}  |  n={len(results)}")
    print("="*60)
    print(f"  {'Antibiotic':<28} {'Abbr':<6} {'R%':>6}")
    print("  " + "-"*42)
    for ab, abbr in zip(ANTIBIOTICS, AB_DISPLAY):
        r_rate = results[f'{ab}_pred'].mean() * 100
        bar = '█' * int(r_rate / 5)
        print(f"  {ab:<28} {abbr:<6} {r_rate:>5.1f}%  {bar}")

    if add_mdr:
        print("\n  MDR/XDR Classification (ECDC/CDC 2012):")
        for cat in ['Non-MDR', 'MDR', 'XDR', 'PDR']:
            n = (results['mdr_class'] == cat).sum()
            pct = n / len(results) * 100
            print(f"    {cat:<10}: {n:>4} ({pct:.1f}%)")
    print("="*60)

    return results


# ── CLI entry point ────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description='A. baumannii AMR Prediction Tool v{} | 鲍曼不动杆菌耐药性预测工具'.format(VERSION),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples / 示例:
  # Basic prediction with v2_imputed (recommended)
  python predict_amr_cli.py --input sample_input.csv --output predictions.csv

  # Use v2_meta model with custom threshold
  python predict_amr_cli.py --input data.csv --model v2_meta --threshold 0.6

  # Specify custom models directory
  python predict_amr_cli.py --input data.csv --models-dir /path/to/models

  # Verbose output without MDR classification
  python predict_amr_cli.py --input data.csv --no-mdr --verbose

Required input CSV columns / 必需列:
  country           : Country name (e.g., China, USA, Thailand)
  collection_year   : Year of isolation (e.g., 2022)
  isolation_source  : Clinical source (e.g., blood, respiratory, urine)
  host              : Host type (e.g., human, environment)

Optional input CSV columns / 可选列:
  sample_id         : Sample identifier (auto-generated if absent)
  genome_quality    : 'Good' or other (default: Good)
  gc_content        : GC content % (default: 39.0)
  genome_length     : Assembly length in bp (default: 4000000)
  contigs           : Number of contigs (default: 100)

MDR/XDR Definitions (ECDC/CDC 2012) / 耐药分类定义:
  Non-MDR : Resistant to <3 antibiotic classes
  MDR     : Resistant to ≥3 antibiotic classes
  XDR     : Resistant to ≥8/10 antibiotics (≤2 susceptible)
  PDR     : Resistant to all 10 antibiotics
        """
    )
    parser.add_argument('--input',  '-i', required=True,
                        help='Input CSV file path / 输入CSV文件路径')
    parser.add_argument('--output', '-o', default=None,
                        help='Output CSV file path / 输出CSV文件路径 (default: predictions_<timestamp>.csv)')
    parser.add_argument('--model',  '-m', default='v2_imputed',
                        choices=['v2_imputed', 'v2_meta'],
                        help='Model version / 模型版本 (default: v2_imputed)')
    parser.add_argument('--models-dir', default='./models',
                        help='Directory containing model files / 模型目录 (default: ./models)')
    parser.add_argument('--threshold', '-t', type=float, default=0.5,
                        help='Resistance probability threshold / 耐药判定阈值 (default: 0.5)')
    parser.add_argument('--no-mdr', action='store_true',
                        help='Skip MDR/XDR classification / 不输出MDR/XDR分类')
    parser.add_argument('--verbose', '-v', action='store_true',
                        help='Verbose output / 详细输出')
    parser.add_argument('--version', action='version', version=f'%(prog)s {VERSION}')

    args = parser.parse_args()

    # Set default output path
    if args.output is None:
        ts = datetime.now().strftime('%Y%m%d_%H%M%S')
        args.output = f'predictions_{ts}.csv'

    print(f"\n{'='*60}")
    print(f"  A. baumannii AMR Prediction Tool v{VERSION}")
    print(f"  鲍曼不动杆菌耐药性预测工具")
    print(f"{'='*60}")
    print(f"  Input:      {args.input}")
    print(f"  Output:     {args.output}")
    print(f"  Model:      {args.model}")
    print(f"  Models dir: {args.models_dir}")
    print(f"  Threshold:  {args.threshold}")
    print(f"  MDR class:  {'Yes' if not args.no_mdr else 'No'}")
    print(f"{'='*60}\n")

    run_prediction(
        input_path=args.input,
        output_path=args.output,
        models_dir=args.models_dir,
        model_version=args.model,
        threshold=args.threshold,
        add_mdr=not args.no_mdr,
        verbose=args.verbose
    )


if __name__ == '__main__':
    main()
