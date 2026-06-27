#!/usr/bin/env python3
"""
03_oxa_imputation.py
OXA基因概率插补脚本 / OXA Gene Probability Imputation Script

功能：从PubMLST数据构建OXA基因流行率插补表，
      为BV-BRC基因组赋予OXA/NDM概率特征
Purpose: Build OXA gene prevalence imputation table from PubMLST data
         and assign OXA/NDM probability features to BV-BRC genomes

方法/Method:
  1. 精确关联：通过BioSample登录号关联PubMLST和BV-BRC
  2. 概率插补：按国家×年份分层计算OXA流行率
  3. 层级回退：国家×年份 → 国家 → 大洲 → 全球均值
"""

import pandas as pd
import numpy as np
import re
import pickle
import os

OUTPUT_DIR = '/workspace/output/data'
os.makedirs(OUTPUT_DIR, exist_ok=True)

# 大洲映射 / Continent mapping
CONTINENT_MAP = {
    'China': 'Asia', 'Thailand': 'Asia', 'India': 'Asia', 'South Korea': 'Asia',
    'Japan': 'Asia', 'Vietnam': 'Asia', 'Pakistan': 'Asia', 'Malaysia': 'Asia',
    'Singapore': 'Asia', 'Taiwan': 'Asia', 'Philippines': 'Asia', 'Indonesia': 'Asia',
    'Bangladesh': 'Asia', 'Iraq': 'Asia', 'Iran': 'Asia', 'Saudi Arabia': 'Asia',
    'Turkey': 'Asia', 'Israel': 'Asia', 'UAE': 'Asia', 'Afghanistan': 'Asia',
    'USA': 'Americas', 'Brazil': 'Americas', 'Mexico': 'Americas', 'Canada': 'Americas',
    'Argentina': 'Americas', 'Colombia': 'Americas', 'Chile': 'Americas',
    'Germany': 'Europe', 'France': 'Europe', 'UK': 'Europe', 'Italy': 'Europe',
    'Spain': 'Europe', 'Netherlands': 'Europe', 'Belgium': 'Europe', 'Switzerland': 'Europe',
    'Sweden': 'Europe', 'Norway': 'Europe', 'Denmark': 'Europe', 'Poland': 'Europe',
    'Russia': 'Europe', 'Greece': 'Europe', 'Portugal': 'Europe',
    'South Africa': 'Africa', 'Sudan': 'Africa', 'Egypt': 'Africa', 'Nigeria': 'Africa',
    'Kenya': 'Africa', 'Ethiopia': 'Africa', 'Morocco': 'Africa',
    'Australia': 'Oceania', 'New Zealand': 'Oceania',
}

TARGET_GENES = ['OXA-23', 'OXA-58', 'NDM']
MIN_N = 10  # 最小样本量阈值 / Minimum sample size threshold

def clean_accession(s):
    """清理登录号格式 / Clean accession number format"""
    if pd.isna(s): return None
    s = re.sub(r"[\[\]'\"]", '', str(s)).strip()
    return s.split(',')[0].strip() or None

def parse_oxa_family(s):
    """解析OXA基因家族 / Parse OXA gene family"""
    result = {'OXA-23': 0, 'OXA-24': 0, 'OXA-51': 0, 'OXA-58': 0}
    if pd.isna(s): return result
    for key in result:
        if key in str(s): result[key] = 1
    return result

def parse_mbl_family(s):
    """解析MBL基因家族 / Parse MBL gene family"""
    result = {'NDM': 0}
    if pd.isna(s): return result
    if 'NDM' in str(s).upper(): result['NDM'] = 1
    return result

def year_bin(y):
    """年份分层 / Year binning"""
    if pd.isna(y): return 'unknown'
    y = int(y)
    if y < 2010: return 'pre2010'
    if y < 2015: return '2010-2014'
    if y < 2020: return '2015-2019'
    return '2020+'

def build_imputation_table(pubmlst_df):
    """
    构建插补查找表 / Build imputation lookup tables
    
    Returns:
        dict with keys: 'cy' (country×year), 'c' (country), 
                        'cont' (continent), 'global', 'continent_map'
    """
    # 解析基因 / Parse genes
    oxa_p = pubmlst_df['OXA_family'].apply(parse_oxa_family).apply(pd.Series)
    mbl_p = pubmlst_df['MBL_family'].apply(parse_mbl_family).apply(pd.Series)
    pg = pd.concat([pubmlst_df[['country', 'year']], oxa_p, mbl_p], axis=1)
    
    pg['country_norm'] = pg['country'].str.strip()
    pg.loc[pg['country_norm'] == 'United States', 'country_norm'] = 'USA'
    pg['year_bin'] = pg['year'].apply(year_bin)
    pg['continent'] = pg['country_norm'].map(CONTINENT_MAP).fillna('Other')
    
    # 层级1：国家×年份 / Level 1: country × year_bin
    cy_grp = pg.groupby(['country_norm', 'year_bin'])[TARGET_GENES].agg(['mean', 'count'])
    cy_dict = {}
    for (country, yb), row in cy_grp.iterrows():
        n = row[('OXA-23', 'count')]
        if n >= MIN_N:
            cy_dict[(country, yb)] = {g: row[(g, 'mean')] for g in TARGET_GENES}
    
    # 层级2：国家 / Level 2: country
    c_grp = pg.groupby('country_norm')[TARGET_GENES].agg(['mean', 'count'])
    c_dict = {}
    for country, row in c_grp.iterrows():
        n = row[('OXA-23', 'count')]
        if n >= MIN_N:
            c_dict[country] = {g: row[(g, 'mean')] for g in TARGET_GENES}
    
    # 层级3：大洲 / Level 3: continent
    cont_grp = pg.groupby('continent')[TARGET_GENES].mean()
    cont_dict = {cont: {g: row[g] for g in TARGET_GENES} for cont, row in cont_grp.iterrows()}
    
    # 层级4：全球均值 / Level 4: global mean
    global_means = {g: pg[g].mean() for g in TARGET_GENES}
    
    return {
        'cy': cy_dict, 'c': c_dict, 'cont': cont_dict,
        'global': global_means, 'continent_map': CONTINENT_MAP
    }

def get_imputed_value(country, year, gene, imp_tables):
    """
    获取插补值（层级回退）/ Get imputed value with hierarchical fallback
    """
    yb = year_bin(year)
    # 层级1 / Level 1
    v = imp_tables['cy'].get((country, yb))
    if v: return v[gene]
    # 层级2 / Level 2
    v = imp_tables['c'].get(country)
    if v: return v[gene]
    # 层级3 / Level 3
    cont = imp_tables['continent_map'].get(country, 'Other')
    v = imp_tables['cont'].get(cont)
    if v: return v[gene]
    # 层级4 / Level 4
    return imp_tables['global'][gene]

def link_pubmlst_to_bvbrc(pubmlst_df, merged_df):
    """
    通过BioSample登录号关联PubMLST和BV-BRC
    Link PubMLST to BV-BRC via BioSample accession
    """
    pubmlst_df = pubmlst_df.copy()
    pubmlst_df['biosample_clean'] = pubmlst_df['biosample_accession'].apply(clean_accession)
    pubmlst_df['assembly_clean'] = pubmlst_df['NCBI_assembly_accession'].apply(clean_accession)
    
    # 解析基因 / Parse genes
    oxa_p = pubmlst_df['OXA_family'].apply(parse_oxa_family).apply(pd.Series)
    mbl_p = pubmlst_df['MBL_family'].apply(parse_mbl_family).apply(pd.Series)
    gene_cols = list(oxa_p.columns) + list(mbl_p.columns)
    pubmlst_genes = pd.concat([pubmlst_df[['id', 'biosample_clean', 'assembly_clean',
                                            'ST_Pasteur', 'ST_Oxford']], oxa_p, mbl_p], axis=1)
    
    # 精确关联 / Exact linking
    bvbrc_bs = merged_df[['genome_id', 'biosample_accession']].dropna(subset=['biosample_accession'])
    bvbrc_bs['biosample_accession'] = bvbrc_bs['biosample_accession'].str.strip()
    
    exact_bs = pubmlst_genes[pubmlst_genes['biosample_clean'].notna()].merge(
        bvbrc_bs.rename(columns={'biosample_accession': 'biosample_clean'}),
        on='biosample_clean', how='inner')
    
    bvbrc_asm = merged_df[['genome_id', 'assembly_accession']].dropna(subset=['assembly_accession'])
    exact_asm = pubmlst_genes[pubmlst_genes['assembly_clean'].notna()].merge(
        bvbrc_asm.rename(columns={'assembly_accession': 'assembly_clean'}),
        on='assembly_clean', how='inner')
    
    exact_all = pd.concat([
        exact_bs[['genome_id'] + gene_cols + ['ST_Pasteur']],
        exact_asm[['genome_id'] + gene_cols + ['ST_Pasteur']]
    ]).drop_duplicates('genome_id')
    
    print(f"Exact links: {len(exact_all)} genomes ({len(exact_all)/len(merged_df):.1%})")
    return exact_all

if __name__ == '__main__':
    # 加载数据 / Load data
    pubmlst = pd.read_csv(f'{OUTPUT_DIR}/pubmlst_key.csv')
    merged = pd.read_csv(f'{OUTPUT_DIR}/merged_dataset.csv')
    
    # 构建插补表 / Build imputation tables
    print("Building OXA imputation tables...")
    imp_tables = build_imputation_table(pubmlst)
    print(f"  Country×year strata: {len(imp_tables['cy'])}")
    print(f"  Country strata: {len(imp_tables['c'])}")
    
    # 精确关联 / Exact linking
    print("\nLinking PubMLST to BV-BRC...")
    exact_links = link_pubmlst_to_bvbrc(pubmlst, merged)
    
    # 合并精确关联数据 / Merge exact links
    gene_cols = ['OXA-23', 'OXA-24', 'OXA-51', 'OXA-58', 'NDM', 'ST_Pasteur']
    merged_g = merged.merge(
        exact_links[['genome_id'] + gene_cols].rename(
            columns={c: c.replace('-', '_') for c in gene_cols}),
        on='genome_id', how='left')
    
    # 插补未关联基因组 / Impute unlinked genomes
    print("\nImputing OXA features for unlinked genomes...")
    unlinked = merged_g['OXA_23'].isna()
    print(f"  Unlinked genomes: {unlinked.sum()}")
    
    for gene, col in [('OXA-23', 'OXA_23'), ('OXA-58', 'OXA_58'), ('NDM', 'NDM')]:
        merged_g.loc[unlinked, col] = merged_g[unlinked].apply(
            lambda row: get_imputed_value(row['country'], row['collection_year'], gene, imp_tables),
            axis=1)
    
    # 保存结果 / Save results
    merged_g.to_csv(f'{OUTPUT_DIR}/merged_imputed.csv', index=False)
    with open(f'{OUTPUT_DIR}/imputation_tables.pkl', 'wb') as f:
        pickle.dump(imp_tables, f)
    
    print(f"\nSaved merged_imputed.csv ({len(merged_g)} genomes)")
    print(f"OXA_23 mean (all): {merged_g['OXA_23'].mean():.3f}")
    print(f"OXA_23 mean (exact): {merged_g.loc[~unlinked, 'OXA_23'].mean():.3f}")
    print(f"OXA_23 mean (imputed): {merged_g.loc[unlinked, 'OXA_23'].mean():.3f}")
