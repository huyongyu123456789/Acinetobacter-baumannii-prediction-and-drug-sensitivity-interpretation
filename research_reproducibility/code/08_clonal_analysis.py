#!/usr/bin/env python3
"""
08_clonal_analysis.py
克隆群分析脚本 / Clonal Group Analysis Script

功能：基于OXA基因型定义克隆群代理，分析各克隆群的耐药特征
Purpose: Define OXA-proxy clonal groups and analyze resistance profiles

克隆群定义/Clonal Group Definitions:
  IC2-like: OXA-23+, OXA-58- (主要国际克隆群2 / Major IC2)
  IC4-like: OXA-58+ (国际克隆群4 / IC4)
  IC1-like: OXA-51+, OXA-23-, OXA-58- (无获得性OXA / No acquired OXA)
  OXA-24组: OXA-24+, OXA-23- (OXA-24/40型 / OXA-24/40 type)

注意/Note: OXA-51是鲍曼不动杆菌固有基因，所有菌株均携带
           OXA-51 is intrinsic to all A. baumannii
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import chi2_contingency
from statsmodels.stats.multitest import multipletests
import warnings
warnings.filterwarnings('ignore')

CORE_ABS = [
    'ciprofloxacin', 'ceftazidime', 'amikacin', 'imipenem', 'tobramycin',
    'levofloxacin', 'tetracycline', 'meropenem', 'gentamicin', 'ampicillin/sulbactam'
]

def define_clonal_groups(df):
    """
    定义OXA代理克隆群
    Define OXA-proxy clonal groups
    """
    df = df.copy()
    
    # 需要精确OXA基因数据 / Requires exact OXA gene data
    oxa23 = df['OXA-23'] if 'OXA-23' in df.columns else df.get('OXA_23', pd.Series(0, index=df.index))
    oxa58 = df['OXA-58'] if 'OXA-58' in df.columns else df.get('OXA_58', pd.Series(0, index=df.index))
    oxa51 = df['OXA-51'] if 'OXA-51' in df.columns else df.get('OXA_51', pd.Series(1, index=df.index))
    oxa24 = df['OXA-24'] if 'OXA-24' in df.columns else df.get('OXA_24', pd.Series(0, index=df.index))
    
    df['clonal_group'] = 'Unclassified'
    df.loc[(oxa23==1) & (oxa58==0), 'clonal_group'] = 'IC2-like (OXA-23+)'
    df.loc[oxa58==1, 'clonal_group'] = 'IC4-like (OXA-58+)'
    df.loc[(oxa51==1) & (oxa23==0) & (oxa58==0), 'clonal_group'] = 'IC1-like (OXA-51 only)'
    df.loc[(oxa24==1) & (oxa23==0), 'clonal_group'] = 'OXA-24 group'
    
    return df

def wilson_ci(n_pos, n_total, z=1.96):
    """Wilson置信区间 / Wilson confidence interval"""
    if n_total == 0: return np.nan, np.nan
    p = n_pos / n_total
    denom = 1 + z**2/n_total
    center = (p + z**2/(2*n_total)) / denom
    margin = z * np.sqrt(p*(1-p)/n_total + z**2/(4*n_total**2)) / denom
    return max(0, center-margin)*100, min(100, center+margin)*100

def compute_resistance_rates(df, groups_order):
    """计算各克隆群耐药率 / Compute resistance rates per clonal group"""
    rate_data = []
    for grp in groups_order:
        gdf = df[df['clonal_group']==grp]
        for ab in CORE_ABS:
            sub = gdf[ab].dropna()
            if len(sub) > 0:
                rate = sub.mean() * 100
                lo, hi = wilson_ci(int(sub.sum()), len(sub))
                rate_data.append({'group': grp, 'antibiotic': ab,
                                   'rate': rate, 'lo': lo, 'hi': hi, 'n': len(sub)})
    return pd.DataFrame(rate_data)

def chi_square_tests(df, groups_order):
    """卡方检验（BH-FDR校正）/ Chi-square tests (BH-FDR correction)"""
    results = []
    for ab in CORE_ABS:
        contingency = []
        for grp in groups_order:
            gdf = df[df['clonal_group']==grp][ab].dropna()
            if len(gdf) > 0:
                contingency.append([int(gdf.sum()), int((1-gdf).sum())])
        if len(contingency) >= 2:
            try:
                chi2, p, dof, _ = chi2_contingency(contingency)
                results.append({'antibiotic': ab, 'chi2': chi2, 'p': p, 'dof': dof})
            except:
                pass
    
    chi2_df = pd.DataFrame(results)
    if len(chi2_df) > 0:
        _, chi2_df['p_adj'], _, _ = multipletests(chi2_df['p'], method='fdr_bh')
        chi2_df['sig'] = chi2_df['p_adj'] < 0.05
    return chi2_df

if __name__ == '__main__':
    print("Clonal group analysis requires exact OXA gene calls.")
    print("Load the exactly-linked genome subset from 03_oxa_imputation.py output.")
    print("Example usage:")
    print("  df = pd.read_csv('merged_with_exact_genes.csv')")
    print("  df = define_clonal_groups(df)")
    print("  rates = compute_resistance_rates(df, groups_order)")
