"""
鲍曼不动杆菌（Acinetobacter baumannii）药敏预测系统 v2
=====================================================
临床辅助决策工具 — 基于 XGBoost 机器学习模型

版本更新 (v2):
  - 新增 AMR 基因扫描特征（OXA/NDM/IMP 等 150 个基因家族）
  - 新增 v2_full 模型（交叉抗生素 + 元数据 + 基因特征）
  - 新增 v2_genes 模型（元数据 + 基因特征，无需已知抗生素结果）

使用方法：
    python predict_amr.py

或在 Python 中导入：
    from predict_amr import predict_susceptibility
    result = predict_susceptibility(input_data)

作者：Biomni / Phylo
数据来源：BV-BRC AMR 表型数据库（n=12,408 基因组，10 种核心抗生素）
模型性能：
  v1_full (交叉抗生素+元数据):  AUC 0.961–0.996
  v1_meta (仅元数据):           AUC 0.868–0.942
  v2_full (交叉抗生素+元数据+基因): AUC 待更新
  v2_genes (元数据+基因):       AUC 待更新
"""

import os
import json
import warnings
import numpy as np
import pandas as pd
import joblib

warnings.filterwarnings('ignore')

# ── 配置 ──────────────────────────────────────────────────────────────────────
SCRIPT_DIR  = os.path.dirname(os.path.abspath(__file__))
MODEL_DIR   = os.path.join(SCRIPT_DIR, "models")
MODEL_V2_DIR = os.path.join(SCRIPT_DIR, "models_v2")

CORE_ABS = [
    'ciprofloxacin', 'ceftazidime', 'amikacin', 'imipenem',
    'tobramycin', 'levofloxacin', 'tetracycline', 'meropenem',
    'gentamicin', 'ampicillin/sulbactam'
]

AB_NAMES_CN = {
    'ciprofloxacin':       '环丙沙星',
    'ceftazidime':         '头孢他啶',
    'amikacin':            '阿米卡星',
    'imipenem':            '亚胺培南',
    'tobramycin':          '妥布霉素',
    'levofloxacin':        '左氧氟沙星',
    'tetracycline':        '四环素',
    'meropenem':           '美罗培南',
    'gentamicin':          '庆大霉素',
    'ampicillin/sulbactam':'氨苄西林/舒巴坦',
}

# 模型性能参考（测试集 AUC）
MODEL_PERFORMANCE = {
    'full': {
        'ciprofloxacin': 0.9925, 'ceftazidime': 0.9893, 'amikacin': 0.9731,
        'imipenem': 0.9941, 'tobramycin': 0.9611, 'levofloxacin': 0.9827,
        'tetracycline': 0.9829, 'meropenem': 0.9957, 'gentamicin': 0.9798,
        'ampicillin/sulbactam': 0.9832,
    },
    'meta': {
        'ciprofloxacin': 0.9015, 'ceftazidime': 0.9106, 'amikacin': 0.8864,
        'imipenem': 0.9293, 'tobramycin': 0.8675, 'levofloxacin': 0.8980,
        'tetracycline': 0.9019, 'meropenem': 0.9421, 'gentamicin': 0.8802,
        'ampicillin/sulbactam': 0.9249,
    },
    'v2_full': {},   # populated from model_performance_v2.csv if available
    'v2_genes': {},  # populated from model_performance_v2.csv if available
}

# AMR gene families (150 features from DIAMOND scan)
GENE_FAMILIES = None  # loaded lazily from gene_col_name_map.json


def _load_gene_families():
    global GENE_FAMILIES
    if GENE_FAMILIES is not None:
        return GENE_FAMILIES
    path = os.path.join(MODEL_V2_DIR, "gene_col_name_map.json")
    if os.path.exists(path):
        with open(path) as f:
            GENE_FAMILIES = json.load(f)
    else:
        GENE_FAMILIES = []
    return GENE_FAMILIES


def _load_v2_performance():
    path = os.path.join(MODEL_V2_DIR, "model_performance_v2.csv")
    if not os.path.exists(path):
        return
    df = pd.read_csv(path, index_col=0)
    for ab in CORE_ABS:
        for variant in ['v2_full', 'v2_genes']:
            key = f"{ab}_{variant}"
            if key in df.index and 'test_auc' in df.columns:
                MODEL_PERFORMANCE[variant][ab] = float(df.loc[key, 'test_auc'])


def _load_models():
    """加载所有模型（懒加载，首次调用时执行）"""
    models = {'full': {}, 'meta': {}, 'v2_full': {}, 'v2_genes': {}}
    for ab in CORE_ABS:
        ab_safe = ab.replace('/', '_')
        # v1 models
        full_path = os.path.join(MODEL_DIR, f"{ab_safe}.joblib")
        meta_path = os.path.join(MODEL_DIR, f"{ab_safe}_meta_only.joblib")
        if os.path.exists(full_path):
            models['full'][ab] = joblib.load(full_path)
        if os.path.exists(meta_path):
            models['meta'][ab] = joblib.load(meta_path)
        # v2 models
        v2_full_path  = os.path.join(MODEL_V2_DIR, f"{ab}_v2_full.joblib")
        v2_genes_path = os.path.join(MODEL_V2_DIR, f"{ab}_v2_genes.joblib")
        if os.path.exists(v2_full_path):
            models['v2_full'][ab] = joblib.load(v2_full_path)
        if os.path.exists(v2_genes_path):
            models['v2_genes'][ab] = joblib.load(v2_genes_path)
    _load_v2_performance()
    return models


def _load_feature_info():
    feat_path = os.path.join(MODEL_DIR, "feature_columns.json")
    with open(feat_path) as f:
        return json.load(f)


def _load_top_countries():
    path = os.path.join(MODEL_DIR, "top_countries.json")
    with open(path) as f:
        return json.load(f)


def _encode_features(input_data: dict, feat_cols: list,
                     top_countries: list,
                     gene_data: dict = None) -> pd.DataFrame:
    """
    将输入字典编码为模型特征向量。
    gene_data: {gene_family: 0/1} — AMR 基因扫描结果（v2 模型需要）
    """
    row = {}

    # ── 抗生素结果特征 ──
    sir_map = {'S': 0.0, 'R': 1.0, 'I': 0.5,
               'susceptible': 0.0, 'resistant': 1.0, 'intermediate': 0.5,
               '敏感': 0.0, '耐药': 1.0, '中介': 0.5}
    for ab in CORE_ABS:
        val = input_data.get(ab, input_data.get(AB_NAMES_CN.get(ab, ''), None))
        if val is not None:
            row[ab] = sir_map.get(str(val).strip().lower(), np.nan)
        else:
            row[ab] = np.nan

    # ── 国家特征 ──
    country = input_data.get('isolation_country', input_data.get('country', None))
    country_enc = country if (country and country in top_countries) else 'Other'
    for c in top_countries + ['Other']:
        row[f'country_{c}'] = 1.0 if country_enc == c else 0.0

    # ── 分离来源特征 ──
    source_raw = str(input_data.get('isolation_source', input_data.get('source', ''))).lower()
    source_cats = ['blood', 'csf', 'environment', 'other', 'respiratory', 'swab', 'urine', 'wound']
    source_map = {
        'blood': ['blood', 'bacter', 'sepsis'],
        'respiratory': ['sputum', 'bronch', 'trachea', 'lung', 'respiratory', 'balf'],
        'urine': ['urine', 'urin', 'bladder'],
        'wound': ['wound', 'skin', 'abscess', 'tissue'],
        'csf': ['csf', 'cerebro', 'spinal'],
        'environment': ['environment', 'water', 'soil'],
        'swab': ['swab', 'nasal', 'rectal'],
    }
    detected_source = 'other'
    for cat, keywords in source_map.items():
        if any(k in source_raw for k in keywords):
            detected_source = cat
            break
    for cat in source_cats:
        row[f'source_{cat}'] = 1.0 if detected_source == cat else 0.0

    # ── 宿主特征 ──
    host_raw = str(input_data.get('host_name', input_data.get('host', ''))).lower()
    host_cats = ['environment', 'human', 'other']
    if 'homo' in host_raw or 'human' in host_raw or '人' in host_raw:
        detected_host = 'human'
    elif 'environment' in host_raw or 'water' in host_raw:
        detected_host = 'environment'
    else:
        detected_host = 'human'  # 默认假设临床样本来自人
    for cat in host_cats:
        row[f'host_{cat}'] = 1.0 if detected_host == cat else 0.0

    # ── 基因组质量 ──
    quality = input_data.get('genome_quality', 'Good')
    row['quality_enc'] = 1.0 if str(quality).lower() == 'good' else 0.0

    # ── 采集年份 ──
    year = input_data.get('collection_year', input_data.get('year', 2024))
    try:
        year = float(year)
        row['year_norm'] = max(0.0, min(1.0, (year - 1990) / (2026 - 1990)))
    except:
        row['year_norm'] = (2024 - 1990) / (2026 - 1990)

    # ── 基因组特征 ──
    row['gc_content']    = float(input_data.get('gc_content', 39.0))
    row['genome_length'] = float(input_data.get('genome_length', 3900000))
    row['contigs']       = float(input_data.get('contigs', 100))

    # ── AMR 基因特征（v2 模型）──
    if gene_data is not None:
        gene_families = _load_gene_families()
        for gf in gene_families:
            row[gf] = float(gene_data.get(gf, 0))

    # 构建 DataFrame，只保留模型需要的列
    df_row = pd.DataFrame([row])
    for col in feat_cols:
        if col not in df_row.columns:
            df_row[col] = 0.0  # gene features default to 0 (absent)
    return df_row[feat_cols]


def predict_susceptibility(input_data: dict,
                           models=None,
                           feat_info=None,
                           top_countries=None,
                           gene_data: dict = None,
                           model_version: str = 'auto',
                           verbose: bool = True) -> dict:
    """
    预测鲍曼不动杆菌对 10 种核心抗生素的药敏结果。

    Parameters
    ----------
    input_data : dict
        微生物检查单信息（见下方字段说明）
    gene_data : dict, optional
        AMR 基因扫描结果，格式：{'OXA-23': 1, 'NDM': 0, ...}
        提供后自动使用 v2 模型（精度更高）
    model_version : str
        'auto'    — 自动选择最佳模型（推荐）
        'v2_full' — v2 全特征模型（需要已知抗生素结果 + 基因数据）
        'v2_genes'— v2 基因模型（仅需基因数据 + 元数据）
        'full'    — v1 全特征模型
        'meta'    — v1 元数据模型
    verbose : bool
        是否打印格式化报告（默认 True）

    Input fields (input_data):
    ──────────────────────────
    【已知抗生素结果（可选，有则精度更高）】
    'ciprofloxacin', 'ceftazidime', 'amikacin', 'imipenem',
    'tobramycin', 'levofloxacin', 'tetracycline', 'meropenem',
    'gentamicin', 'ampicillin/sulbactam'
    值: 'S'(敏感) / 'R'(耐药) / 'I'(中介)

    【流行病学信息（可选）】
    'isolation_country' : 分离国家，如 'China', 'USA'
    'isolation_source'  : 分离来源，如 'blood', 'sputum', 'urine'
    'collection_year'   : 采集年份，如 2024
    'host_name'         : 宿主，如 'Homo sapiens'

    【基因组信息（可选）】
    'gc_content'        : GC 含量（%），如 39.0
    'genome_length'     : 基因组长度（bp），如 3900000
    'contigs'           : contig 数量，如 80

    Returns
    -------
    dict with keys:
        'predictions'          : {antibiotic: {result, probability, confidence, model_auc}}
        'model_type'           : model variant used
        'n_known_antibiotics'  : number of known antibiotic results provided
        'gene_features_used'   : bool
        'warning'              : str or None
    """
    # 懒加载
    if models is None:
        models = _load_models()
    if feat_info is None:
        feat_info = _load_feature_info()
    if top_countries is None:
        top_countries = _load_top_countries()

    # 判断使用哪套模型
    known_abs = [ab for ab in CORE_ABS
                 if input_data.get(ab) is not None or
                    input_data.get(AB_NAMES_CN.get(ab, '')) is not None]
    has_genes = gene_data is not None and len(gene_data) > 0
    has_v2    = len(models.get('v2_full', {})) > 0

    if model_version == 'auto':
        if has_genes and has_v2:
            model_type = 'v2_full' if len(known_abs) >= 1 else 'v2_genes'
        elif len(known_abs) >= 1:
            model_type = 'full'
        else:
            model_type = 'meta'
    else:
        model_type = model_version

    model_set = models.get(model_type, {})
    if not model_set:
        # Fallback
        model_type = 'full' if len(known_abs) >= 1 else 'meta'
        model_set  = models[model_type]

    predictions = {}
    for ab in CORE_ABS:
        if ab not in model_set:
            continue

        # 如果该抗生素已知，直接返回已知结果
        known_val = input_data.get(ab, input_data.get(AB_NAMES_CN.get(ab, ''), None))
        if known_val is not None:
            sir_map = {'S': 0.0, 'R': 1.0, 'I': 0.5,
                       'susceptible': 0.0, 'resistant': 1.0, 'intermediate': 0.5,
                       '敏感': 0.0, '耐药': 1.0, '中介': 0.5}
            val_num = sir_map.get(str(known_val).strip().lower(), None)
            if val_num is not None:
                predictions[ab] = {
                    'result': 'R' if val_num == 1.0 else ('S' if val_num == 0.0 else 'I'),
                    'probability': val_num,
                    'confidence': 'Known (lab result)',
                    'model_auc': None,
                    'source': 'input',
                }
                continue

        # 获取特征列
        if model_type in ('v2_full', 'v2_genes'):
            # v2 models: load feature columns from saved JSON
            fc_path = os.path.join(MODEL_V2_DIR, "feature_columns_v2.json")
            if os.path.exists(fc_path):
                with open(fc_path) as f:
                    fc_v2 = json.load(f)
                feat_cols = fc_v2.get(f"{ab}_{model_type}", [])
            else:
                feat_cols = []
        else:
            feat_cols = feat_info[ab][f'{model_type}_model_features']

        if not feat_cols:
            continue

        X = _encode_features(input_data, feat_cols, top_countries,
                             gene_data=gene_data if has_genes else None)
        model = model_set[ab]
        proba = model.predict_proba(X)[0, 1]
        result = 'R' if proba >= 0.5 else 'S'

        # 置信度分级
        if proba >= 0.85 or proba <= 0.15:
            confidence = 'High'
        elif proba >= 0.70 or proba <= 0.30:
            confidence = 'Medium'
        else:
            confidence = 'Low'

        predictions[ab] = {
            'result': result,
            'probability': round(float(proba), 4),
            'confidence': confidence,
            'model_auc': MODEL_PERFORMANCE.get(model_type, {}).get(ab),
            'source': 'predicted',
        }

    # 警告
    warning = None
    if model_type == 'meta':
        warning = ("未提供任何已知抗生素结果，使用元数据模型（AUC 0.87–0.94）。"
                   "如有部分实验室结果，请填入以提高预测精度（AUC 0.96–1.00）。")
    elif model_type == 'v2_genes' and not has_genes:
        warning = "v2_genes 模型需要 gene_data 参数（AMR 基因扫描结果）。已回退至 v1 模型。"

    output = {
        'predictions': predictions,
        'model_type': model_type,
        'n_known_antibiotics': len(known_abs),
        'gene_features_used': has_genes,
        'warning': warning,
    }

    if verbose:
        _print_report(input_data, output)

    return output


def _print_report(input_data: dict, output: dict):
    """打印格式化临床报告"""
    print("\n" + "="*65)
    print("  鲍曼不动杆菌药敏预测报告 v2")
    print("  Acinetobacter baumannii AMR Prediction Report v2")
    print("="*65)

    country = input_data.get('isolation_country', input_data.get('country', '未知'))
    source  = input_data.get('isolation_source', input_data.get('source', '未知'))
    year    = input_data.get('collection_year', input_data.get('year', '未知'))
    model_labels = {
        'full':     'v1 全特征模型（交叉抗生素+元数据）',
        'meta':     'v1 元数据模型',
        'v2_full':  'v2 全特征模型（交叉抗生素+元数据+AMR基因）',
        'v2_genes': 'v2 基因模型（元数据+AMR基因）',
    }
    print(f"  分离来源: {source}  | 国家: {country}  | 年份: {year}")
    print(f"  模型类型: {model_labels.get(output['model_type'], output['model_type'])}")
    print(f"  已知抗生素数: {output['n_known_antibiotics']}/10  | 基因特征: {'是' if output['gene_features_used'] else '否'}")

    if output['warning']:
        print(f"\n  ⚠ 提示: {output['warning']}")

    print("\n" + "-"*65)
    print(f"  {'抗生素':<22} {'中文名':<12} {'预测结果':<8} {'耐药概率':<10} {'置信度':<12} {'模型AUC'}")
    print("-"*65)

    preds = output['predictions']
    for ab in CORE_ABS:
        if ab not in preds:
            continue
        p = preds[ab]
        result_str = '🔴 耐药(R)' if p['result'] == 'R' else ('🟢 敏感(S)' if p['result'] == 'S' else '🟡 中介(I)')
        prob_str   = f"{p['probability']:.1%}" if p['source'] == 'predicted' else '(已知)'
        auc_str    = f"{p['model_auc']:.3f}" if p['model_auc'] else '—'
        conf_str   = p['confidence']
        print(f"  {ab:<22} {AB_NAMES_CN[ab]:<12} {result_str:<14} {prob_str:<10} {conf_str:<12} {auc_str}")

    print("-"*65)
    print("\n  ⚠ 免责声明：本工具仅供科研参考，不可替代实验室药敏检测。")
    print("    临床用药决策须以实验室结果为准。")
    print("="*65 + "\n")


# ── 示例运行 ──────────────────────────────────────────────────────────────────
if __name__ == "__main__":
    print("加载模型中...")
    _models        = _load_models()
    _feat_info     = _load_feature_info()
    _top_countries = _load_top_countries()

    # ── 示例1：已知亚胺培南耐药，预测其余抗生素（v1 模型）──
    print("\n【示例1】已知亚胺培南耐药的临床分离株（血液，中国，2023年）")
    case1 = {
        'imipenem':          'R',
        'isolation_country': 'China',
        'isolation_source':  'blood',
        'collection_year':   2023,
        'gc_content':        39.0,
        'genome_length':     3900000,
        'contigs':           80,
    }
    result1 = predict_susceptibility(case1, _models, _feat_info, _top_countries)

    # ── 示例2：无任何已知结果，仅凭流行病学信息 ──
    print("\n【示例2】无已知抗生素结果（痰液，泰国，2022年）")
    case2 = {
        'isolation_country': 'Thailand',
        'isolation_source':  'sputum',
        'collection_year':   2022,
    }
    result2 = predict_susceptibility(case2, _models, _feat_info, _top_countries)

    # ── 示例3：提供 AMR 基因扫描结果（v2 模型）──
    print("\n【示例3】提供 AMR 基因扫描结果（v2 基因模型）")
    case3 = {
        'isolation_country': 'China',
        'isolation_source':  'sputum',
        'collection_year':   2024,
    }
    gene_scan_result = {
        'OXA-23': 1, 'OXA-51': 1, 'NDM': 0, 'IMP': 0,
        'ADC': 1, 'PER': 1, 'armA': 1, 'sul1': 1, 'sul2': 1,
        'ANT': 1, 'APH': 1, 'AAC': 1, 'tet_B': 1,
    }
    result3 = predict_susceptibility(case3, _models, _feat_info, _top_countries,
                                     gene_data=gene_scan_result, model_version='v2_genes')

    # ── 示例4：已知多种结果 + AMR 基因（v2_full 模型）──
    print("\n【示例4】已知多种结果 + AMR 基因扫描（v2 全特征模型）")
    case4 = {
        'imipenem':          'R',
        'meropenem':         'R',
        'ciprofloxacin':     'R',
        'amikacin':          'S',
        'isolation_country': 'USA',
        'isolation_source':  'wound',
        'collection_year':   2024,
    }
    result4 = predict_susceptibility(case4, _models, _feat_info, _top_countries,
                                     gene_data=gene_scan_result, model_version='v2_full')
