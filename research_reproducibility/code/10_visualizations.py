#!/usr/bin/env python3
"""
10_visualizations.py
可视化脚本 / Visualization Script

功能：生成所有分析图表
Purpose: Generate all analysis figures

输出图表/Output Figures:
  1. synergy_heatmap.png - 协同效应热图
  2. synergy_logistic_OR.png - Logistic回归OR森林图
  3. clonal_resistance_heatmap.png - 克隆群耐药热图
  4. clonal_temporal_trends.png - 克隆群时间趋势
  5. mlst_distribution.png - MLST分布图
  6. batch_prediction.png - 批量预测结果
  7. model_comparison_auc.png - 模型性能比较
"""

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import seaborn as sns
import os
import warnings
warnings.filterwarnings('ignore')

OUTPUT_DIR = '/workspace/output/figures'
os.makedirs(OUTPUT_DIR, exist_ok=True)

# 颜色方案 / Color scheme
COLORS = {
    'v1_full': '#2166ac',
    'v2_meta': '#74add1',
    'v2_imputed': '#d73027',
    'IC2': '#d73027',
    'IC4': '#fc8d59',
    'IC1': '#4575b4',
    'OXA24': '#74add1',
}

def plot_model_comparison(results_df, output_dir=OUTPUT_DIR):
    """模型性能比较图 / Model performance comparison figure"""
    CORE_ABS = ['ciprofloxacin','ceftazidime','amikacin','imipenem','tobramycin',
                'levofloxacin','tetracycline','meropenem','gentamicin','ampicillin/sulbactam']
    AB_LABELS = ['Cipro','Ceftaz','Amikacin','Imipenem','Tobra','Levo','Tetra','Mero','Genta','Amp/Sul']
    
    fig, ax = plt.subplots(figsize=(14, 7))
    x = np.arange(len(CORE_ABS))
    width = 0.25
    
    for i, (model, color, label) in enumerate([
        ('v2_meta', COLORS['v2_meta'], 'v2_meta (metadata only)'),
        ('v2_imputed', COLORS['v2_imputed'], 'v2_imputed (metadata + OXA/NDM probs)'),
    ]):
        sub = results_df[results_df['model']==model].set_index('antibiotic')
        aucs = [sub.loc[ab, 'auc'] if ab in sub.index else np.nan for ab in CORE_ABS]
        ax.bar(x + (i-0.5)*width, aucs, width, label=label, color=color, alpha=0.8)
    
    ax.set_xlabel('Antibiotic', fontsize=12)
    ax.set_ylabel('5-fold CV AUC', fontsize=12)
    ax.set_title('XGBoost Model Performance Comparison\nA. baumannii AMR Prediction', fontsize=13, fontweight='bold')
    ax.set_xticks(x)
    ax.set_xticklabels(AB_LABELS, rotation=30, ha='right', fontsize=10)
    ax.set_ylim(0.80, 1.02)
    ax.legend(fontsize=10)
    ax.grid(True, alpha=0.3, axis='y')
    
    plt.tight_layout()
    plt.savefig(f'{output_dir}/model_comparison_auc.png', dpi=150, bbox_inches='tight')
    plt.close()
    print(f"Saved: model_comparison_auc.png")

if __name__ == '__main__':
    # 加载性能数据 / Load performance data
    results_df = pd.read_csv('/workspace/output/data/model_performance.csv')
    plot_model_comparison(results_df)
    print("Visualization complete.")
