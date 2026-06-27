#!/usr/bin/env python3
"""
06_predict_amr.py
批量AMR预测脚本 / Batch AMR Prediction Script

功能：使用训练好的v2_imputed模型对新基因组进行批量AMR预测
Purpose: Batch AMR prediction for new genomes using trained v2_imputed models

用法/Usage:
  python 06_predict_amr.py --input genomes.csv --output predictions.csv

输入格式/Input format (CSV):
  genome_id, country, collection_year, isolation_source, host_name,
  genome_quality, gc_content, genome_length, contigs,
  OXA_23 (可选/optional), OXA_58 (可选), NDM (可选)
"""

import pandas as pd
import numpy as np
import joblib
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from feature_engineering import build_features_imputed

CORE_ABS = [
    'ciprofloxacin', 'ceftazidime', 'amikacin', 'imipenem', 'tobramycin',
    'levofloxacin', 'tetracycline', 'meropenem', 'gentamicin', 'ampicillin/sulbactam'
]

MODEL_DIR = '/workspace/models_v2'

def load_models():
    """加载所有v2_imputed模型 / Load all v2_imputed models"""
    models = {}
    for ab in CORE_ABS:
        fname = f'{MODEL_DIR}/v2_imputed_{ab.replace("/", "_")}.joblib'
        if os.path.exists(fname):
            models[ab] = joblib.load(fname)
        else:
            print(f"Warning: Model not found for {ab}")
    return models

def predict_batch(input_df, models):
    """
    批量预测AMR表型
    Batch predict AMR phenotypes
    
    Args:
        input_df: 输入数据框 / Input DataFrame
        models: 模型字典 / Model dictionary
    
    Returns:
        predictions: 预测结果 / Prediction results
    """
    # 构建特征矩阵 / Build feature matrix
    X = build_features_imputed(input_df)
    
    predictions = pd.DataFrame(index=input_df.index)
    predictions['genome_id'] = input_df['genome_id'].values
    
    for ab, model in models.items():
        # 确保特征顺序与训练时一致 / Ensure feature order matches training
        feat_names = model.get_booster().feature_names
        X_ord = X.reindex(columns=feat_names, fill_value=0)
        
        # 预测概率 / Predict probabilities
        prob = model.predict_proba(X_ord)[:, 1]
        predictions[f'{ab}_prob'] = prob
        predictions[f'{ab}_pred'] = (prob > 0.5).astype(int)
    
    # MDR/XDR分类 / MDR/XDR classification
    pred_cols = [f'{ab}_pred' for ab in CORE_ABS if f'{ab}_pred' in predictions.columns]
    predictions['n_resistant'] = predictions[pred_cols].sum(axis=1)
    predictions['MDR'] = (predictions['n_resistant'] >= 3).astype(int)
    predictions['XDR'] = (predictions['n_resistant'] >= 8).astype(int)
    
    return predictions

def main():
    parser = argparse.ArgumentParser(description='Batch AMR prediction for A. baumannii')
    parser.add_argument('--input', required=True, help='Input CSV file')
    parser.add_argument('--output', default='predictions.csv', help='Output CSV file')
    args = parser.parse_args()
    
    # 加载数据 / Load data
    print(f"Loading input data: {args.input}")
    input_df = pd.read_csv(args.input)
    print(f"  {len(input_df)} genomes loaded")
    
    # 加载模型 / Load models
    print("Loading models...")
    models = load_models()
    print(f"  {len(models)} models loaded")
    
    # 批量预测 / Batch prediction
    print("Running predictions...")
    predictions = predict_batch(input_df, models)
    
    # 保存结果 / Save results
    predictions.to_csv(args.output, index=False)
    print(f"\nPredictions saved to: {args.output}")
    print(f"XDR rate: {predictions['XDR'].mean():.1%}")
    print(f"MDR rate: {(predictions['MDR'] & ~predictions['XDR'].astype(bool)).mean():.1%}")

if __name__ == '__main__':
    main()
