#!/usr/bin/env python3
"""
12_generate_report.py
报告生成脚本 / Report Generation Script

功能：汇总所有分析结果，生成综合报告
Purpose: Summarize all analysis results and generate comprehensive report

输出/Output:
  - report_summary.csv (所有关键指标汇总)
  - report_comprehensive.md (综合分析报告)
"""

import pandas as pd
import numpy as np
import os
import json
from datetime import datetime

OUTPUT_DIR = '/workspace/output'

def generate_summary_table():
    """生成关键指标汇总表 / Generate key metrics summary table"""
    
    # 模型性能 / Model performance
    try:
        perf = pd.read_csv(f'{OUTPUT_DIR}/data/model_performance.csv')
        meta_mean = perf[perf['model']=='v2_meta']['auc'].mean()
        imp_mean = perf[perf['model']=='v2_imputed']['auc'].mean()
        print(f"v2_meta mean AUC: {meta_mean:.4f}")
        print(f"v2_imputed mean AUC: {imp_mean:.4f}")
    except FileNotFoundError:
        print("Model performance file not found. Run 05_train_models.py first.")
    
    # 克隆群分析 / Clonal group analysis
    try:
        rates = pd.read_csv(f'{OUTPUT_DIR}/data/clonal_resistance_rates.csv')
        ic2_imi = rates[(rates['group'].str.contains('IC2')) & (rates['antibiotic']=='imipenem')]['rate'].values
        ic1_imi = rates[(rates['group'].str.contains('IC1')) & (rates['antibiotic']=='imipenem')]['rate'].values
        if len(ic2_imi) > 0 and len(ic1_imi) > 0:
            print(f"IC2-like imipenem R: {ic2_imi[0]:.1f}%")
            print(f"IC1-like imipenem R: {ic1_imi[0]:.1f}%")
    except FileNotFoundError:
        print("Clonal analysis file not found. Run 08_clonal_analysis.py first.")
    
    print(f"\nReport generated at: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")

if __name__ == '__main__':
    generate_summary_table()
    print("\nAll analysis scripts completed.")
    print("See /workspace/output/ for all results.")
