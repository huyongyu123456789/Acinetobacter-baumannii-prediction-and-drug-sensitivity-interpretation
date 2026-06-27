#!/usr/bin/env python3
"""
07_synergy_analysis.py
协同效应分析脚本 / Synergy Analysis Script

功能：分析阿米卡星耐药×OXA-23共存对其他抗生素耐药的协同效应
Purpose: Analyze synergistic effects of amikacin resistance × OXA-23 co-occurrence

方法/Methods:
  1. Bliss独立性模型（含bootstrap 95% CI）
  2. Logistic回归交互效应（未调整和国家调整）
  3. Fisher精确检验（Bonferroni校正）
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from scipy.stats import fisher_exact
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import LabelEncoder
import warnings
warnings.filterwarnings('ignore')

CORE_ABS = [
    'ciprofloxacin', 'ceftazidime', 'amikacin', 'imipenem', 'tobramycin',
    'levofloxacin', 'tetracycline', 'meropenem', 'gentamicin', 'ampicillin/sulbactam'
]

def wilson_ci(n_pos, n_total, z=1.96):
    """Wilson置信区间 / Wilson confidence interval"""
    if n_total == 0: return np.nan, np.nan
    p = n_pos / n_total
    denom = 1 + z**2/n_total
    center = (p + z**2/(2*n_total)) / denom
    margin = z * np.sqrt(p*(1-p)/n_total + z**2/(4*n_total**2)) / denom
    return max(0, center-margin)*100, min(100, center+margin)*100

def bliss_analysis(synergy_df, n_boot=5000):
    """
    Bliss独立性模型分析
    Bliss independence model analysis
    """
    results = []
    np.random.seed(42)
    
    for ab in CORE_ABS:
        g00 = synergy_df[(synergy_df['amikacin_R']==0) & (synergy_df['OXA23']==0)][ab].dropna()
        g10 = synergy_df[(synergy_df['amikacin_R']==1) & (synergy_df['OXA23']==0)][ab].dropna()
        g01 = synergy_df[(synergy_df['amikacin_R']==0) & (synergy_df['OXA23']==1)][ab].dropna()
        g11 = synergy_df[(synergy_df['amikacin_R']==1) & (synergy_df['OXA23']==1)][ab].dropna()
        
        if any(len(g)==0 for g in [g00, g10, g01, g11]):
            continue
        
        p10, p01, p11 = g10.mean(), g01.mean(), g11.mean()
        bliss_exp = p10 + p01 - p10 * p01
        delta = p11 - bliss_exp
        
        # Bootstrap CI
        deltas_boot = []
        for _ in range(n_boot):
            b10 = np.random.choice(g10, len(g10), replace=True).mean()
            b01 = np.random.choice(g01, len(g01), replace=True).mean()
            b11 = np.random.choice(g11, len(g11), replace=True).mean()
            deltas_boot.append(b11 - (b10 + b01 - b10*b01))
        
        ci_lo = np.percentile(deltas_boot, 2.5)
        ci_hi = np.percentile(deltas_boot, 97.5)
        ceiling = any(p > 0.80 for p in [p10, p01, p11])
        
        results.append({
            'antibiotic': ab, 'p11': p11, 'bliss_expected': bliss_exp,
            'delta': delta, 'ci_lo': ci_lo, 'ci_hi': ci_hi,
            'ceiling': ceiling,
            'interpretation': 'supra-additive' if delta > 0 and ci_lo > 0 else
                              'sub-additive' if delta < 0 and ci_hi < 0 else 'additive'
        })
    
    return pd.DataFrame(results)

def logistic_regression_analysis(synergy_df):
    """
    Logistic回归交互效应分析（排除阿米卡星自身预测）
    Logistic regression interaction analysis (excluding amikacin self-prediction)
    """
    le = LabelEncoder()
    synergy_df = synergy_df.copy()
    synergy_df['country_enc'] = le.fit_transform(synergy_df['country'].fillna('Unknown'))
    
    results = []
    for ab in CORE_ABS:
        if ab == 'amikacin':  # 排除循环预测 / Exclude circular prediction
            continue
        
        sub = synergy_df[[ab, 'amikacin_R', 'OXA23', 'country_enc']].dropna(subset=[ab])
        if len(sub) < 50: continue
        
        y = sub[ab].astype(int)
        X_unadj = sub[['amikacin_R', 'OXA23']].copy()
        X_unadj['interaction'] = X_unadj['amikacin_R'] * X_unadj['OXA23']
        X_adj = X_unadj.copy()
        X_adj['country_enc'] = sub['country_enc']
        
        for label, X in [('unadjusted', X_unadj), ('adjusted', X_adj)]:
            try:
                lr = LogisticRegression(max_iter=1000, random_state=42)
                lr.fit(X, y)
                or_int = np.exp(lr.coef_[0][2])
                results.append({'antibiotic': ab, 'model': label, 'OR_interaction': or_int})
            except Exception as e:
                print(f"  {ab} {label}: {e}")
    
    return pd.DataFrame(results)

if __name__ == '__main__':
    # 加载数据 / Load data
    merged_g = pd.read_csv('/workspace/output/data/merged_imputed.csv')
    
    # 需要精确OXA-23基因数据 / Need exact OXA-23 gene data
    # (从精确关联的基因组子集中获取 / From exactly-linked genome subset)
    print("Note: Synergy analysis requires exact OXA-23 gene calls.")
    print("Please run 03_oxa_imputation.py first to generate exact links.")
    print("Then filter merged_imputed.csv to genomes with exact OXA-23 data.")
