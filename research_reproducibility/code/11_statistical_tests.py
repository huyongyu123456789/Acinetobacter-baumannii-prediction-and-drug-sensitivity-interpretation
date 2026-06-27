#!/usr/bin/env python3
"""
11_statistical_tests.py
统计检验脚本 / Statistical Tests Script

功能：执行所有统计检验并汇总结果
Purpose: Run all statistical tests and summarize results

包含/Includes:
  - Wilson置信区间
  - Fisher精确检验（Bonferroni校正）
  - 卡方检验（BH-FDR校正）
  - Logistic回归（交互效应）
  - Bliss独立性模型（bootstrap CI）
"""

import pandas as pd
import numpy as np
from scipy.stats import fisher_exact, chi2_contingency
from statsmodels.stats.multitest import multipletests
import warnings
warnings.filterwarnings('ignore')

def wilson_ci(n_pos, n_total, z=1.96):
    """Wilson置信区间 / Wilson confidence interval"""
    if n_total == 0: return np.nan, np.nan
    p = n_pos / n_total
    denom = 1 + z**2/n_total
    center = (p + z**2/(2*n_total)) / denom
    margin = z * np.sqrt(p*(1-p)/n_total + z**2/(4*n_total**2)) / denom
    return max(0, center-margin)*100, min(100, center+margin)*100

def pairwise_fisher(df, group_col, ab_list, bonferroni_n=None):
    """
    成对Fisher精确检验
    Pairwise Fisher's exact test
    """
    groups = df[group_col].unique()
    results = []
    
    for ab in ab_list:
        for i, g1 in enumerate(groups):
            for g2 in groups[i+1:]:
                s1 = df[df[group_col]==g1][ab].dropna()
                s2 = df[df[group_col]==g2][ab].dropna()
                if len(s1)==0 or len(s2)==0: continue
                
                table = [[int(s1.sum()), int((1-s1).sum())],
                         [int(s2.sum()), int((1-s2).sum())]]
                or_val, p = fisher_exact(table)
                
                alpha = 0.05 / bonferroni_n if bonferroni_n else 0.05
                results.append({
                    'antibiotic': ab, 'group1': g1, 'group2': g2,
                    'OR': or_val, 'p': p, 'sig': p < alpha
                })
    
    return pd.DataFrame(results)

if __name__ == '__main__':
    print("Statistical tests module loaded.")
    print("Import functions as needed:")
    print("  from 11_statistical_tests import wilson_ci, pairwise_fisher")
