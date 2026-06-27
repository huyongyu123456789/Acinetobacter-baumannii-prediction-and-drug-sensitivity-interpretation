#!/usr/bin/env python3
"""
05_train_models.py
模型训练脚本 / Model Training Script

功能：训练XGBoost AMR预测模型（v2_meta和v2_imputed）
Purpose: Train XGBoost AMR prediction models (v2_meta and v2_imputed)

输出/Output:
  - models_v2/v2_meta_{antibiotic}.joblib
  - models_v2/v2_imputed_{antibiotic}.joblib
  - model_performance.csv (5折交叉验证AUC)
"""

import pandas as pd
import numpy as np
import joblib
import json
import os
from xgboost import XGBClassifier
from sklearn.model_selection import StratifiedKFold, cross_val_score

# 导入特征工程函数 / Import feature engineering functions
import sys
sys.path.insert(0, '/workspace/output/code')
from feature_engineering import build_features_meta, build_features_imputed

# 配置 / Configuration
CORE_ABS = [
    'ciprofloxacin', 'ceftazidime', 'amikacin', 'imipenem', 'tobramycin',
    'levofloxacin', 'tetracycline', 'meropenem', 'gentamicin', 'ampicillin/sulbactam'
]

# XGBoost超参数 / XGBoost hyperparameters
XGB_PARAMS = dict(
    n_estimators=300,
    max_depth=6,
    learning_rate=0.05,
    subsample=0.8,
    colsample_bytree=0.8,
    eval_metric='logloss',
    random_state=42,
    n_jobs=8,
    verbosity=0
)

MODEL_DIR = '/workspace/models_v2'
os.makedirs(MODEL_DIR, exist_ok=True)

def train_models(merged_df, model_type='imputed'):
    """
    训练所有抗生素的XGBoost模型
    Train XGBoost models for all antibiotics
    
    Args:
        merged_df: 合并数据集 / Merged dataset
        model_type: 'meta' 或 'imputed' / 'meta' or 'imputed'
    
    Returns:
        results: 性能结果列表 / Performance results list
    """
    # 构建特征矩阵 / Build feature matrix
    if model_type == 'meta':
        X_all = build_features_meta(merged_df)
    else:
        X_all = build_features_imputed(merged_df)
    
    cv = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    results = []
    
    print(f"\nTraining v2_{model_type} models ({len(merged_df)} genomes, {X_all.shape[1]} features)...")
    
    for ab in CORE_ABS:
        y = merged_df[ab].dropna()
        X = X_all.loc[y.index]
        
        # 5折交叉验证 / 5-fold cross-validation
        model = XGBClassifier(**XGB_PARAMS)
        scores = cross_val_score(model, X, y, cv=cv, scoring='roc_auc', n_jobs=4)
        auc = scores.mean()
        
        # 全量训练并保存 / Train on full data and save
        model.fit(X, y)
        fname = f'{MODEL_DIR}/v2_{model_type}_{ab.replace("/", "_")}.joblib'
        joblib.dump(model, fname)
        
        results.append({
            'antibiotic': ab, 'model': f'v2_{model_type}',
            'auc': auc, 'auc_std': scores.std(), 'n': len(y)
        })
        print(f"  {ab:25s}: AUC={auc:.4f} ± {scores.std():.4f} (n={len(y)})")
    
    return results

if __name__ == '__main__':
    # 加载数据 / Load data
    merged_g = pd.read_csv('/workspace/output/data/merged_imputed.csv')
    print(f"Loaded dataset: {merged_g.shape}")
    
    # 训练v2_meta模型 / Train v2_meta models
    results_meta = train_models(merged_g, model_type='meta')
    
    # 训练v2_imputed模型 / Train v2_imputed models
    results_imputed = train_models(merged_g, model_type='imputed')
    
    # 保存性能结果 / Save performance results
    all_results = results_meta + results_imputed
    results_df = pd.DataFrame(all_results)
    results_df.to_csv('/workspace/output/data/model_performance.csv', index=False)
    
    print(f"\nv2_meta mean AUC: {np.mean([r['auc'] for r in results_meta]):.4f}")
    print(f"v2_imputed mean AUC: {np.mean([r['auc'] for r in results_imputed]):.4f}")
    print("All models saved.")
