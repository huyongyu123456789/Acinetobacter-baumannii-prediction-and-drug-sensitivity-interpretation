#!/usr/bin/env python3
"""
02_load_data.py
数据加载脚本 / Data Loading Script

功能：从BV-BRC数据库加载AMR表型和基因组元数据
Purpose: Load AMR phenotypes and genome metadata from BV-BRC database

输入/Input:
  - abaumannii_comprehensive.db (SQLite数据库)
输出/Output:
  - bvbrc_meta.csv (基因组元数据)
  - bvbrc_amr.csv (AMR表型数据)
  - pubmlst_key.csv (PubMLST关键字段)
"""

import sqlite3
import pandas as pd
import os

# 配置 / Configuration
DB_PATH = '/workspace/abaumannii_comprehensive.db'
OUTPUT_DIR = '/workspace/output/data'
os.makedirs(OUTPUT_DIR, exist_ok=True)

# 目标抗生素列表 / Target antibiotics
CORE_ABS = [
    'ciprofloxacin', 'ceftazidime', 'amikacin', 'imipenem', 'tobramycin',
    'levofloxacin', 'tetracycline', 'meropenem', 'gentamicin', 'ampicillin/sulbactam'
]

def load_bvbrc_data(db_path):
    """
    从SQLite数据库加载BV-BRC数据
    Load BV-BRC data from SQLite database
    """
    conn = sqlite3.connect(db_path)
    
    # 加载基因组元数据 / Load genome metadata
    print("Loading BV-BRC genome metadata...")
    meta = pd.read_sql("""
        SELECT genome_id, isolation_country, collection_year, genome_quality,
               isolation_source, gc_content, genome_length, contigs, host_name,
               biosample_accession, assembly_accession
        FROM bvbrc_genomes
    """, conn)
    meta['genome_id'] = meta['genome_id'].astype(str)
    print(f"  Loaded {len(meta)} genome records")
    
    # 加载AMR表型数据 / Load AMR phenotype data
    print("Loading BV-BRC AMR phenotypes...")
    ab_list = "','".join(CORE_ABS)
    amr = pd.read_sql(f"""
        SELECT genome_id, antibiotic, resistant_phenotype
        FROM bvbrc_amr
        WHERE antibiotic IN ('{ab_list}')
        AND resistant_phenotype IN ('Resistant', 'Susceptible')
    """, conn)
    amr['genome_id'] = amr['genome_id'].astype(str)
    print(f"  Loaded {len(amr)} AMR records")
    
    # 加载PubMLST数据 / Load PubMLST data
    print("Loading PubMLST isolate data...")
    pubmlst = pd.read_sql("""
        SELECT id, biosample_accession, NCBI_assembly_accession,
               ST_Pasteur, ST_Oxford, country, year, OXA_family, MBL_family
        FROM pubmlst_isolates
    """, conn)
    print(f"  Loaded {len(pubmlst)} PubMLST records")
    
    conn.close()
    return meta, amr, pubmlst

def preprocess_amr(amr_raw):
    """
    AMR数据预处理：去重，转换为宽格式
    Preprocess AMR data: deduplicate and pivot to wide format
    """
    # 去重：每个基因组×抗生素取众数 / Deduplicate: majority vote per genome×antibiotic
    amr_dedup = (amr_raw
        .groupby(['genome_id', 'antibiotic'])['resistant_phenotype']
        .agg(lambda x: x.mode()[0])
        .reset_index())
    amr_dedup['resistance'] = (amr_dedup['resistant_phenotype'] == 'Resistant').astype(int)
    
    # 转换为宽格式 / Pivot to wide format
    amr_wide = amr_dedup.pivot_table(
        index='genome_id', columns='antibiotic',
        values='resistance', aggfunc='first'
    ).reset_index()
    amr_wide.columns.name = None
    
    return amr_wide

if __name__ == '__main__':
    # 加载数据 / Load data
    meta, amr_raw, pubmlst = load_bvbrc_data(DB_PATH)
    
    # 预处理AMR数据 / Preprocess AMR data
    amr_wide = preprocess_amr(amr_raw)
    
    # 合并数据集 / Merge datasets
    merged = amr_wide.merge(meta, on='genome_id', how='left')
    merged['country'] = merged['isolation_country'].str.strip()
    merged.loc[merged['country'] == 'United States', 'country'] = 'USA'
    merged['collection_year'] = pd.to_numeric(merged['collection_year'], errors='coerce')
    
    print(f"\nFinal merged dataset: {merged.shape}")
    print(f"Countries: {merged['country'].nunique()}")
    print(f"Year range: {merged['collection_year'].min():.0f}-{merged['collection_year'].max():.0f}")
    
    # 保存数据 / Save data
    meta.to_csv(f'{OUTPUT_DIR}/bvbrc_meta.csv', index=False)
    amr_raw.to_csv(f'{OUTPUT_DIR}/bvbrc_amr.csv', index=False)
    pubmlst.to_csv(f'{OUTPUT_DIR}/pubmlst_key.csv', index=False)
    merged.to_csv(f'{OUTPUT_DIR}/merged_dataset.csv', index=False)
    print("Data saved successfully.")
