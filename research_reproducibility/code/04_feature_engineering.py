#!/usr/bin/env python3
"""
04_feature_engineering.py
特征工程脚本 / Feature Engineering Script

功能：构建XGBoost模型所需的特征矩阵
Purpose: Build feature matrices for XGBoost models

特征说明/Feature Description:
  - 国家哑变量 (20): 前20个最常见国家
  - 分离来源哑变量 (8): 血液/脑脊液/环境/其他/呼吸道/拭子/尿液/伤口
  - 宿主哑变量 (3): 环境/人类/其他
  - 数值特征 (5): 年份归一化/基因组质量/GC含量/基因组长度/contig数
  - OXA/NDM概率特征 (3): OXA-23/OXA-58/NDM概率 [仅v2_imputed]
"""

import pandas as pd
import numpy as np

# 前20个国家 / Top 20 countries
TOP_COUNTRIES = [
    'China', 'USA', 'Thailand', 'India', 'France', 'Mexico', 'Brazil',
    'Germany', 'South Africa', 'Sudan', 'South Korea', 'Australia',
    'Vietnam', 'Russia', 'Saudi Arabia', 'Pakistan', 'Switzerland',
    'Malaysia', 'Belgium', 'Chile'
]

# 分离来源类别 / Isolation source categories
SOURCE_CATS = ["blood", "csf", "environment", "other", "respiratory", "swab", "urine", "wound"]

# 宿主类别 / Host categories
HOST_CATS = ["environment", "human", "other"]

def encode_source(s):
    """编码分离来源 / Encode isolation source"""
    if pd.isna(s): return 'other'
    s = str(s).lower()
    if any(k in s for k in ['blood', 'bacter', 'septic']): return 'blood'
    if any(k in s for k in ['sputum', 'bronch', 'trachea', 'lung', 'respir', 'balf', 'throat']): return 'respiratory'
    if any(k in s for k in ['urine', 'urin', 'bladder']): return 'urine'
    if any(k in s for k in ['wound', 'skin', 'soft', 'abscess']): return 'wound'
    if any(k in s for k in ['csf', 'cerebro', 'spinal']): return 'csf'
    if any(k in s for k in ['swab', 'nasal', 'rectal', 'screen']): return 'swab'
    if any(k in s for k in ['environ', 'water', 'soil']): return 'environment'
    return 'other'

def encode_host(s):
    """编码宿主类型 / Encode host type"""
    if pd.isna(s): return 'human'
    s = str(s).lower()
    if any(k in s for k in ['environ', 'water', 'soil', 'plant']): return 'environment'
    if any(k in s for k in ['homo', 'human', 'patient', 'person']): return 'human'
    return 'other'

def build_features_meta(df):
    """
    构建元数据特征矩阵 (36个特征)
    Build metadata feature matrix (36 features)
    """
    df = df.copy()
    df['source_cat'] = df['isolation_source'].apply(encode_source)
    df['host_cat'] = df['host_name'].apply(encode_host)
    df['year_norm'] = ((pd.to_numeric(df['collection_year'], errors='coerce') - 1990) / 36).clip(0, 1).fillna(0.5)
    df['quality_enc'] = (df['genome_quality'] == 'Good').astype(int)
    df['gc_content'] = pd.to_numeric(df['gc_content'], errors='coerce').fillna(0)
    df['genome_length'] = pd.to_numeric(df['genome_length'], errors='coerce').fillna(0)
    df['contigs'] = pd.to_numeric(df['contigs'], errors='coerce').fillna(0)
    
    feats = pd.DataFrame(index=df.index)
    
    # 国家哑变量 / Country dummies
    for c in TOP_COUNTRIES:
        feats[f'country_{c}'] = (df['country'] == c).astype(int)
    
    # 分离来源哑变量 / Source dummies
    for s in SOURCE_CATS:
        feats[f'source_{s}'] = (df['source_cat'] == s).astype(int)
    
    # 宿主哑变量 / Host dummies
    for h in HOST_CATS:
        feats[f'host_{h}'] = (df['host_cat'] == h).astype(int)
    
    # 数值特征 / Numeric features
    feats['year_norm'] = df['year_norm']
    feats['quality_enc'] = df['quality_enc']
    feats['gc_content'] = df['gc_content']
    feats['genome_length'] = df['genome_length']
    feats['contigs'] = df['contigs']
    
    return feats

def build_features_imputed(df):
    """
    构建插补特征矩阵 (39个特征 = 36元数据 + 3 OXA/NDM概率)
    Build imputed feature matrix (39 features = 36 metadata + 3 OXA/NDM probs)
    """
    feats = build_features_meta(df)
    
    # OXA/NDM概率特征 / OXA/NDM probability features
    feats['OXA23_prob'] = df['OXA_23'].fillna(0)
    feats['OXA58_prob'] = df['OXA_58'].fillna(0)
    feats['NDM_prob'] = df['NDM'].fillna(0)
    
    return feats

if __name__ == '__main__':
    # 测试特征工程 / Test feature engineering
    merged_g = pd.read_csv('/workspace/output/data/merged_imputed.csv')
    
    X_meta = build_features_meta(merged_g)
    X_imputed = build_features_imputed(merged_g)
    
    print(f"Metadata features: {X_meta.shape}")
    print(f"Imputed features: {X_imputed.shape}")
    print(f"Any NaN in meta: {X_meta.isna().any().any()}")
    print(f"Any NaN in imputed: {X_imputed.isna().any().any()}")
    print(f"\nFeature names (imputed):")
    for i, col in enumerate(X_imputed.columns):
        print(f"  {i+1:3d}. {col}")
