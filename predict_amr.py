#!/usr/bin/env python3
"""
predict_amr.py — A. baumannii AMR Prediction Command-Line Tool

Version 1.4.0 adds report interpretation support while retaining optional exploratory new/secondary antibiotic outputs.
The original pretrained XGBoost models are retained without modification. New-agent
outputs are clearly labelled as rule-based risk estimates, not retrained models.
"""

from __future__ import annotations

import argparse
import os
import pickle
import sys
import warnings
from datetime import datetime
from pathlib import Path
from typing import Any

import joblib
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

VERSION = "1.4.0"

# Runtime caches make repeated in-process predictions and tests much faster.
# CLI behavior is unchanged because each command starts a new Python process.
_MODEL_CACHE: dict[str, Any] = {}
_IMPUTATION_CACHE: dict[str, tuple[Any, Any, Any, Any, Any]] = {}


ANTIBIOTICS = [
    "ciprofloxacin", "ceftazidime", "amikacin", "imipenem", "tobramycin",
    "levofloxacin", "tetracycline", "meropenem", "gentamicin", "ampicillin_sulbactam",
]
AB_DISPLAY = ["CIP", "CAZ", "AMK", "IPM", "TOB", "LVX", "TET", "MEM", "GEN", "SAM"]
AB_TO_DISPLAY = dict(zip(ANTIBIOTICS, AB_DISPLAY))
DISPLAY_TO_AB = {v: k for k, v in AB_TO_DISPLAY.items()}

AB_CLASS = {
    "ciprofloxacin": "Fluoroquinolone", "levofloxacin": "Fluoroquinolone",
    "ceftazidime": "Cephalosporin",
    "amikacin": "Aminoglycoside", "tobramycin": "Aminoglycoside", "gentamicin": "Aminoglycoside",
    "imipenem": "Carbapenem", "meropenem": "Carbapenem",
    "tetracycline": "Tetracycline",
    "ampicillin_sulbactam": "BL_inhibitor",
}
TOP_COUNTRIES = [
    "China", "USA", "Thailand", "India", "France", "Mexico", "Brazil",
    "Germany", "South Africa", "Sudan", "South Korea", "Australia",
    "Vietnam", "Russia", "Saudi Arabia", "Pakistan", "Switzerland",
    "Malaysia", "Belgium", "Chile",
]
SOURCE_CATS = ["blood", "csf", "environment", "other", "respiratory", "swab", "urine", "wound"]
HOST_CATS = ["environment", "human", "other"]

FEAT_COLS_V2_IMPUTED = (
    [f"country_{c}" for c in TOP_COUNTRIES]
    + [f"source_{s}" for s in SOURCE_CATS]
    + [f"host_{h}" for h in HOST_CATS]
    + ["year_norm", "quality_enc", "gc_content", "genome_length", "contigs"]
    + ["OXA23_prob", "OXA58_prob", "NDM_prob"]
)
FEAT_COLS_V2_META = (
    [f"country_{c}" for c in TOP_COUNTRIES]
    + [f"source_{s}" for s in SOURCE_CATS]
    + [f"host_{h}" for h in HOST_CATS]
    + ["year_norm", "quality_enc", "gc_content", "genome_length", "contigs"]
)

BIOAB_SUPPORTED_CONTEXT_AB = {"ciprofloxacin", "ceftazidime", "amikacin", "imipenem", "meropenem"}
BIOAB_GENE_COL_ALIASES = {
    "OXA-23": ["blaOXA-23", "blaOXA_23", "OXA23", "OXA_23", "oxa23"],
    "OXA-24": ["blaOXA-24", "blaOXA_24", "OXA24", "OXA_24", "oxa24"],
    "OXA-58": ["blaOXA-58", "blaOXA_58", "OXA58", "OXA_58", "oxa58"],
    "NDM": ["blaNDM", "blaNDM_1", "NDM", "ndm"],
}

# Exploratory new/secondary agents. These are not backed by supplied joblib models.
# Bio-ab-derived baselines use secondary AST coverage where available; other agents use
# conservative literature/clinical-context priors and gene-marker rules.
NEW_AGENT_META = {
    "cefiderocol": {
        "abbr": "FDC",
        "class": "Siderophore cephalosporin",
        "baseline_risk": 0.22,
        "source": "rule_only_no_training_label",
        "notes": "Exploratory CRAB reserve-agent risk estimate; no local Bio-ab AST label in this package.",
    },
    "sulbactam_durlobactam": {
        "abbr": "SUL_DUR",
        "class": "Sulbactam + diazabicyclooctane beta-lactamase inhibitor",
        "baseline_risk": 0.05,
        "source": "rule_only_no_training_label",
        "notes": "Exploratory estimate; MBL markers strongly increase resistance-risk flag.",
    },
    "tigecycline": {
        "abbr": "TGC",
        "class": "Glycylcycline",
        "baseline_risk": 0.045,
        "source": "Bio-ab secondary AST prior: n=353, R=4.5%",
        "notes": "Secondary Bio-ab coverage; not a trained model.",
    },
    "minocycline": {
        "abbr": "MIN",
        "class": "Tetracycline",
        "baseline_risk": 0.592,
        "source": "Bio-ab secondary AST prior: n=174, R=59.2%",
        "notes": "Secondary Bio-ab coverage; not a trained model.",
    },
    "colistin": {
        "abbr": "COL",
        "class": "Polymyxin",
        "baseline_risk": 0.150,
        "source": "Bio-ab secondary AST prior: n=180, R=15.0%",
        "notes": "Secondary Bio-ab coverage; lpx/pmr markers override upward when present.",
    },
    "cefepime": {
        "abbr": "FEP",
        "class": "Fourth-generation cephalosporin",
        "baseline_risk": 0.846,
        "source": "Bio-ab secondary AST prior: n=247, R=84.6%",
        "notes": "Secondary Bio-ab coverage; not a trained model.",
    },
    "eravacycline": {
        "abbr": "ERV",
        "class": "Fluorocycline",
        "baseline_risk": 0.15,
        "source": "rule_only_no_training_label",
        "notes": "Exploratory tetracycline-class risk estimate; no local Bio-ab AST label in this package.",
    },
    "plazomicin": {
        "abbr": "PLZ",
        "class": "Next-generation aminoglycoside",
        "baseline_risk": 0.30,
        "source": "rule_only_no_training_label",
        "notes": "Exploratory aminoglycoside-class risk estimate; armA/rmt markers override upward when present.",
    },
}
NEW_AGENT_ORDER = [
    "cefiderocol", "sulbactam_durlobactam", "tigecycline", "minocycline",
    "colistin", "cefepime", "eravacycline", "plazomicin",
]
NEW_AGENT_MARKER_ALIASES = {
    "MBL": ["blaNDM", "NDM", "ndm", "blaVIM", "VIM", "blaIMP", "IMP"],
    "OXA23": ["blaOXA-23", "blaOXA_23", "OXA23", "OXA_23", "oxa23"],
    "OXA24": ["blaOXA-24", "blaOXA_24", "OXA24", "OXA_24", "oxa24"],
    "OXA58": ["blaOXA-58", "blaOXA_58", "OXA58", "OXA_58", "oxa58"],
    "TET_EFFLUX": ["tetB", "TetB", "tet39", "Tet39", "tetA", "TetA", "tetM", "TetM", "tetR", "TetR_regulator", "adeB", "adeJ", "adeH", "adeABC", "adeIJK", "adeFGH"],
    "TETX": ["tetX", "TetX", "tetX3", "tetX4", "tetX5"],
    "COLISTIN": ["mcr", "mcr1", "mcr_1", "pmrA", "pmrB", "pmrA_mut", "pmrB_mut", "lpxA", "lpxC", "lpxD", "colistin_resistance_marker"],
    "AMINOGLYCOSIDE_HIGH": ["armA", "ArmA", "rmtA", "rmtB", "rmtC", "rmtD", "rmtF", "16S_methyltransferase"],
    "AMINOGLYCOSIDE_OTHER": ["aac", "aac3", "AAC3", "aac6", "AAC6_Ib", "aph", "APH3", "APH6", "aad", "ANT3"],
    "BETA_LACTAMASE": ["blaTEM", "TEM", "blaPER", "PER", "blaADC", "ADC", "blaCARB", "CARB", "ESBL"],
    "CEFIDEROCOL_RISK": ["blaPER", "PER", "cirA", "piuA", "pirA", "tonB", "PBP3", "pbp3_mut"],
}

# ---------------------------------------------------------------------------
# Combination-therapy exploratory layer
# ---------------------------------------------------------------------------
# 8 guideline-based CRAB combinations (IDSA 2024, ESCMID 2022).
# Scoring uses a Bliss-independence-inspired combination resistance probability
# r_combo = r_A * r_B (probability BOTH components fail), adjusted by markers.
# This is a mathematical convenience, NOT a validated drug-interaction model.
# Outputs are exploratory and are NOT synergy/FICI/time-kill/PK-PD/clinical
# recommendations.
COMBINATION_THERAPY_ORDER = [
    "sul_col", "fdc_col", "tgc_col", "sul_tgc",
    "fdc_sul", "mem_sul", "fdc_tgc", "suldur_col",
]
COMBINATION_THERAPY_META = {
    "sul_col": {
        "label": "sulbactam + colistin",
        "components": ("sulbactam", "colistin"),
        "guideline": "IDSA 2024 / ESCMID 2022 — backbone for CRAB when sulbactam susceptibility uncertain",
    },
    "fdc_col": {
        "label": "cefiderocol + colistin",
        "components": ("cefiderocol", "colistin"),
        "guideline": "IDSA 2024 — for difficult CRAB; cefiderocol backbone + polymyxin",
    },
    "tgc_col": {
        "label": "tigecycline + colistin",
        "components": ("tigecycline", "colistin"),
        "guideline": "ESCMID 2022 — alternative polymyxin-based backbone",
    },
    "sul_tgc": {
        "label": "sulbactam + tigecycline",
        "components": ("sulbactam", "tigecycline"),
        "guideline": "ESCMID 2022 — polymyxin-sparing option",
    },
    "fdc_sul": {
        "label": "cefiderocol + sulbactam",
        "components": ("cefiderocol", "sulbactam"),
        "guideline": "IDSA 2024 — cefiderocol + sulbactam backbone",
    },
    "mem_sul": {
        "label": "meropenem + sulbactam",
        "components": ("meropenem", "sulbactam"),
        "guideline": "ESCMID 2022 — high-dose sulbactam + carbapenem when carbapenem may retain activity",
    },
    "fdc_tgc": {
        "label": "cefiderocol + tigecycline",
        "components": ("cefiderocol", "tigecycline"),
        "guideline": "IDSA 2024 — for MBL-producing CRAB where colistin is not an option",
    },
    "suldur_col": {
        "label": "sulbactam-durlobactam + colistin",
        "components": ("sulbactam_durlobactam", "colistin"),
        "guideline": "IDSA 2024 — SUL-DUR backbone + colistin for MBL-positive CRAB",
    },
}


def get_component_resistance(row, component, core_probs, new_agent_probs):
    """Get per-component resistance estimate for a combination component.

    sulbactam: uses ampicillin_sulbactam core model probability as proxy.
    meropenem: uses meropenem core model probability.
    colistin, cefiderocol, tigecycline, sulbactam_durlobactam: from new-agent rule layer.
    """
    if component == "sulbactam":
        return core_probs.get("ampicillin_sulbactam", 0.5)
    if component == "meropenem":
        return core_probs.get("meropenem", 0.5)
    # New-agent components
    if component in new_agent_probs:
        return new_agent_probs[component]
    # Fallback
    return 0.5


def assess_combination_therapy(row, combo_id, core_probs, new_agent_probs, threshold):
    """Exploratory combination-therapy resistance probability.

    Returns (probability, evidence, reason). Higher probability = more likely
    the combination fails. This is NOT a synergy/FICI/time-kill/PK-PD estimate
    or clinical recommendation.
    """
    meta = COMBINATION_THERAPY_META[combo_id]
    comp_a, comp_b = meta["components"]

    r_a = get_component_resistance(row, comp_a, core_probs, new_agent_probs)
    r_b = get_component_resistance(row, comp_b, core_probs, new_agent_probs)

    # Bliss-independence-inspired base: probability BOTH components fail
    r_combo = r_a * r_b
    reasons = [f"base: {comp_a} r={r_a:.3f} x {comp_b} r={r_b:.3f} = {r_combo:.3f}"]

    # Marker adjustments
    has_mbl = genotype_has(row, ["NDM", "VIM", "IMP"]) or find_any_marker(row, "MBL")
    has_oxa23 = genotype_has(row, ["OXA-23"]) or find_any_marker(row, "OXA23")
    has_oxa24 = genotype_has(row, ["OXA-24"]) or find_any_marker(row, "OXA24")
    has_oxa58 = genotype_has(row, ["OXA-58"]) or find_any_marker(row, "OXA58")
    has_any_oxa = has_oxa23 or has_oxa24 or has_oxa58
    has_col_marker = find_any_marker(row, "COLISTIN")
    has_tetx = find_any_marker(row, "TETX")
    has_tet_efflux = find_any_marker(row, "TET_EFFLUX")
    has_no_cp = str(infer_genotype(row) or "").upper() in {"NO_ACQUIRED_CP", ""} and not has_any_oxa and not has_mbl

    contains_cefiderocol = "cefiderocol" in (comp_a, comp_b)
    contains_colistin = "colistin" in (comp_a, comp_b)
    contains_tigecycline = "tigecycline" in (comp_a, comp_b)
    contains_sulbactam = "sulbactam" in (comp_a, comp_b) and "sulbactam_durlobactam" not in (comp_a, comp_b)
    contains_suldur = "sulbactam_durlobactam" in (comp_a, comp_b)
    contains_meropenem = "meropenem" in (comp_a, comp_b)

    if has_mbl:
        if contains_cefiderocol:
            r_combo *= 1.15
            reasons.append("MBL marker: cefiderocol activity reduced (x1.15)")
        if contains_suldur:
            r_combo *= 2.0
            reasons.append("MBL marker: durlobactam does not restore MBL activity (x2.0)")

    if has_any_oxa:
        if contains_sulbactam and not contains_suldur:
            r_combo *= 1.2
            reasons.append("OXA carbapenemase: sulbactam activity reduced (x1.2)")
        if contains_meropenem:
            r_combo *= 1.15
            reasons.append("OXA carbapenemase: meropenem activity reduced (x1.15)")
        if contains_suldur:
            r_combo *= 0.5
            reasons.append("OXA carbapenemase: durlobactam restores sulbactam vs OXA (x0.5)")

    if has_col_marker and contains_colistin:
        r_combo *= 2.5
        reasons.append("colistin resistance marker: colistin component likely fails (x2.5)")

    if has_tetx and contains_tigecycline:
        r_combo *= 2.0
        reasons.append("tetX marker: tigecycline component likely fails (x2.0)")
    elif has_tet_efflux and contains_tigecycline:
        r_combo *= 1.3
        reasons.append("tetracycline efflux marker: tigecycline activity reduced (x1.3)")

    if has_no_cp:
        if contains_sulbactam and not contains_suldur:
            r_combo *= 0.6
            reasons.append("no acquired carbapenemase: sulbactam more likely active (x0.6)")
        if contains_meropenem:
            r_combo *= 0.5
            reasons.append("no acquired carbapenemase: meropenem more likely active (x0.5)")

    r_combo = clamp_prob(r_combo)
    evidence = "guideline_based_marker_adjusted_exploratory"
    if len(reasons) > 1:
        evidence += "+marker_adjusted"
    return r_combo, evidence, "; ".join(reasons)


def add_combination_therapy_columns(df, results, core_probs_by_row, threshold):
    """Append exploratory combination-therapy outputs for 8 CRAB combinations."""
    for combo_id in COMBINATION_THERAPY_ORDER:
        probs = []
        evidence_levels = []
        reasons = []
        for i, (_, row) in enumerate(df.iterrows()):
            core_probs = core_probs_by_row[i]
            # Compute new-agent probs internally if needed
            new_agent_probs = {}
            for agent in NEW_AGENT_ORDER:
                agent_prob, _, _ = assess_new_agent(row, agent)
                new_agent_probs[agent] = agent_prob
            prob, evidence, reason = assess_combination_therapy(row, combo_id, core_probs, new_agent_probs, threshold)
            probs.append(prob)
            evidence_levels.append(evidence)
            reasons.append(reason)
        results[f"{combo_id}_combo_prob"] = np.round(probs, 4)
        results[f"{combo_id}_combo_pred"] = (np.array(probs) > threshold).astype(int)
        results[f"{combo_id}_combo_class"] = results[f"{combo_id}_combo_pred"].map({1: "elevated_Failure_Risk", 0: "lower_Failure_Risk"})
        results[f"{combo_id}_combo_evidence"] = evidence_levels
        results[f"{combo_id}_combo_reason"] = reasons
    return results


def year_bin(y: Any) -> str:
    if pd.isna(y):
        return "unknown"
    y = int(y)
    if y < 2010:
        return "pre2010"
    if y < 2015:
        return "2010-2014"
    if y < 2020:
        return "2015-2019"
    return "2020+"


def encode_source(s: Any) -> str:
    if pd.isna(s):
        return "other"
    s = str(s).lower()
    if any(k in s for k in ["blood", "bacter", "septic"]):
        return "blood"
    if any(k in s for k in ["sputum", "bronch", "trachea", "lung", "respir", "balf", "throat"]):
        return "respiratory"
    if any(k in s for k in ["urine", "urin", "bladder"]):
        return "urine"
    if any(k in s for k in ["wound", "skin", "soft", "abscess"]):
        return "wound"
    if any(k in s for k in ["csf", "cerebro", "spinal"]):
        return "csf"
    if any(k in s for k in ["swab", "nasal", "rectal", "screen"]):
        return "swab"
    if any(k in s for k in ["environ", "water", "soil"]):
        return "environment"
    return "other"


def load_imputation_dicts(models_dir: str):
    """Load OXA/NDM imputation dictionaries with a small in-process cache."""
    pkl_path = os.path.abspath(os.path.join(models_dir, "imputation_dicts.pkl"))
    if pkl_path in _IMPUTATION_CACHE:
        return _IMPUTATION_CACHE[pkl_path]
    if not os.path.exists(pkl_path):
        raise FileNotFoundError(
            f"Imputation dictionary not found: {pkl_path}\n"
            "Expected at: models/v2_imputed/imputation_dicts.pkl"
        )
    with open(pkl_path, "rb") as f:
        imp = pickle.load(f)
    value = (imp["cy"], imp["c"], imp["cont"], imp["global"], imp["continent_map"])
    _IMPUTATION_CACHE[pkl_path] = value
    return value


def load_model_cached(model_path: str):
    """Load a joblib model once per Python process.

    This keeps the public CLI unchanged while avoiding repeated XGBoost/joblib
    deserialization during pytest and notebook-style batch use.
    """
    model_path = os.path.abspath(model_path)
    if model_path not in _MODEL_CACHE:
        _MODEL_CACHE[model_path] = joblib.load(model_path)
    return _MODEL_CACHE[model_path]


def get_oxa_prob(country, year, gene, cy_dict, c_dict, cont_dict, global_means, continent_map):
    yb = year_bin(year)
    key = (country, yb)
    if key in cy_dict and gene in cy_dict[key]:
        return float(cy_dict[key][gene])
    if country in c_dict and gene in c_dict[country]:
        return float(c_dict[country][gene])
    continent = continent_map.get(country, "Unknown")
    if continent in cont_dict and gene in cont_dict[continent]:
        return float(cont_dict[continent][gene])
    return float(global_means.get(gene, 0.35))


def build_features(df, model_version, cy_dict=None, c_dict=None, cont_dict=None, global_means=None, continent_map=None):
    d = df.copy()
    for c in TOP_COUNTRIES:
        d[f"country_{c}"] = (d["country"] == c).astype(int)

    d["source_enc"] = d["isolation_source"].apply(encode_source)
    for s in SOURCE_CATS:
        d[f"source_{s}"] = (d["source_enc"] == s).astype(int)

    host_raw = d["host"].fillna("other").astype(str).str.lower().str.strip()
    d["host_enc"] = host_raw.apply(
        lambda x: "human" if ("human" in x or "homo" in x)
        else ("environment" if "environ" in x else "other")
    )
    for h in HOST_CATS:
        d[f"host_{h}"] = (d["host_enc"] == h).astype(int)

    d["year_norm"] = ((d["collection_year"] - 1990) / 36).clip(0, 1).fillna(0.5)
    quality = d.get("genome_quality", pd.Series(["Good"] * len(d), index=d.index))
    d["quality_enc"] = quality.fillna("Good").astype(str).str.lower().eq("good").astype(int)

    for col, default in [("gc_content", 39.0), ("genome_length", 4000000.0), ("contigs", 100.0)]:
        if col in d.columns:
            d[col] = pd.to_numeric(d[col], errors="coerce").fillna(default)
        else:
            d[col] = default

    if model_version == "v2_imputed":
        d["OXA23_prob"] = d.apply(
            lambda r: get_oxa_prob(r["country"], r["collection_year"], "OXA-23", cy_dict, c_dict, cont_dict, global_means, continent_map), axis=1
        )
        d["OXA58_prob"] = d.apply(
            lambda r: get_oxa_prob(r["country"], r["collection_year"], "OXA-58", cy_dict, c_dict, cont_dict, global_means, continent_map), axis=1
        )
        d["NDM_prob"] = d.apply(
            lambda r: get_oxa_prob(r["country"], r["collection_year"], "NDM", cy_dict, c_dict, cont_dict, global_means, continent_map), axis=1
        )
        feat_cols = FEAT_COLS_V2_IMPUTED
    else:
        feat_cols = FEAT_COLS_V2_META

    return d[feat_cols].fillna(0)


def truthy(value: Any) -> bool:
    if pd.isna(value):
        return False
    if isinstance(value, (int, float, np.integer, np.floating)):
        return float(value) > 0
    return str(value).strip().lower() in {"1", "true", "yes", "y", "present", "positive", "+"}


def find_gene_present(row: pd.Series, gene_key: str) -> bool:
    for col in BIOAB_GENE_COL_ALIASES[gene_key]:
        if col in row.index and truthy(row[col]):
            return True
    return False


def find_any_marker(row: pd.Series, marker_key: str) -> bool:
    """Return True when any configured marker column is present/positive.

    The function intentionally supports broad aliases because public AMR callers and
    manually curated CSV files often use slightly different gene names.
    """
    for col in NEW_AGENT_MARKER_ALIASES.get(marker_key, []):
        if col in row.index and truthy(row[col]):
            return True
    return False


def genotype_has(row: pd.Series, tokens: list[str]) -> bool:
    gt = infer_genotype(row)
    if not gt:
        return False
    gt_upper = gt.upper()
    return any(token.upper() in gt_upper for token in tokens)


def clamp_prob(value: float, low: float = 0.01, high: float = 0.99) -> float:
    return float(max(low, min(high, value)))


def assess_new_agent(row: pd.Series, agent: str) -> tuple[float, str, str]:
    """Exploratory resistance-risk estimate for secondary/new agents.

    Returns (probability-like risk, evidence level, short reason). These outputs
    are not XGBoost predictions and must not be interpreted as clinical AST calls.
    """
    meta = NEW_AGENT_META[agent]
    score = float(meta["baseline_risk"])
    reasons = [meta["source"]]

    has_mbl = genotype_has(row, ["NDM", "VIM", "IMP"]) or find_any_marker(row, "MBL")
    has_oxa23 = genotype_has(row, ["OXA-23"]) or find_any_marker(row, "OXA23")
    has_oxa24 = genotype_has(row, ["OXA-24"]) or find_any_marker(row, "OXA24")
    has_oxa58 = genotype_has(row, ["OXA-58"]) or find_any_marker(row, "OXA58")
    has_any_cp = has_mbl or has_oxa23 or has_oxa24 or has_oxa58
    has_tet_efflux = find_any_marker(row, "TET_EFFLUX")
    has_tetx = find_any_marker(row, "TETX")
    has_col_marker = find_any_marker(row, "COLISTIN")
    has_aminogly_high = find_any_marker(row, "AMINOGLYCOSIDE_HIGH")
    has_aminogly_other = find_any_marker(row, "AMINOGLYCOSIDE_OTHER")
    has_betalactamase = find_any_marker(row, "BETA_LACTAMASE")
    has_fdc_marker = find_any_marker(row, "CEFIDEROCOL_RISK")

    if agent == "sulbactam_durlobactam":
        if has_mbl:
            score = max(score, 0.92)
            reasons.append("MBL marker present: durlobactam does not restore activity against metallo-beta-lactamases")
        elif has_oxa23 or has_oxa24 or has_oxa58:
            score = max(score, 0.08)
            reasons.append("OXA carbapenemase context; kept as low-to-moderate rule risk")
        else:
            score = min(score, 0.04)
            reasons.append("no acquired carbapenemase marker supplied")

    elif agent == "cefiderocol":
        if has_mbl:
            score += 0.18
            reasons.append("MBL marker present")
        if has_oxa23 or has_oxa24 or has_oxa58:
            score += 0.08
            reasons.append("OXA carbapenemase marker present")
        if has_fdc_marker:
            score += 0.18
            reasons.append("cefiderocol-associated risk marker supplied")
        if has_mbl and (has_oxa23 or has_oxa24 or has_oxa58):
            score += 0.07
            reasons.append("multiple carbapenemase-marker context")

    elif agent == "tigecycline":
        if has_tetx:
            score = max(score, 0.85)
            reasons.append("tetX marker supplied")
        elif has_tet_efflux:
            score = max(score, 0.28)
            reasons.append("tetracycline/efflux marker supplied")

    elif agent == "minocycline":
        if has_tetx:
            score = max(score, 0.90)
            reasons.append("tetX marker supplied")
        elif has_tet_efflux:
            score = max(score, 0.76)
            reasons.append("tetracycline/efflux marker supplied")

    elif agent == "eravacycline":
        if has_tetx:
            score = max(score, 0.80)
            reasons.append("tetX marker supplied")
        elif has_tet_efflux:
            score = max(score, 0.38)
            reasons.append("tetracycline/efflux marker supplied")

    elif agent == "colistin":
        if has_col_marker:
            score = max(score, 0.82)
            reasons.append("colistin-associated lpx/pmr/mcr marker supplied")

    elif agent == "cefepime":
        if has_mbl or has_oxa23 or has_oxa24 or has_oxa58 or has_betalactamase:
            score = max(score, 0.88)
            reasons.append("beta-lactamase/carbapenemase marker supplied")
        elif not has_any_cp:
            score = min(score, 0.72)
            reasons.append("no acquired carbapenemase marker supplied; baseline reduced")

    elif agent == "plazomicin":
        if has_aminogly_high:
            score = max(score, 0.88)
            reasons.append("16S methyltransferase/armA/rmt marker supplied")
        elif has_aminogly_other:
            score = max(score, 0.58)
            reasons.append("aminoglycoside-modifying enzyme marker supplied")

    evidence = "Bio-ab_secondary_prior" if str(meta["source"]).startswith("Bio-ab") else "rule_only_no_training_label"
    if any(x in reasons[-1] for x in ["marker", "MBL", "tetX", "lpx", "pmr", "mcr", "beta-lactamase"]):
        evidence += "+marker_adjusted"
    return clamp_prob(score), evidence, "; ".join(reasons)


def add_new_agent_columns(df: pd.DataFrame, results: pd.DataFrame, threshold: float) -> pd.DataFrame:
    """Append rule-based exploratory outputs for selected new/secondary agents."""
    for agent in NEW_AGENT_ORDER:
        probs = []
        evidence_levels = []
        reasons = []
        for _, row in df.iterrows():
            prob, evidence, reason = assess_new_agent(row, agent)
            probs.append(prob)
            evidence_levels.append(evidence)
            reasons.append(reason)
        results[f"{agent}_rule_prob"] = np.round(probs, 4)
        results[f"{agent}_rule_pred"] = (np.array(probs) > threshold).astype(int)
        results[f"{agent}_rule_class"] = results[f"{agent}_rule_pred"].map({1: "elevated_Risk", 0: "lower_Risk"})
        results[f"{agent}_rule_evidence"] = evidence_levels
        results[f"{agent}_rule_reason"] = reasons
    return results


def normalize_genotype(value: Any) -> str | None:
    if value is None or pd.isna(value):
        return None
    text = str(value).strip()
    if not text or text.lower() in {"nan", "none", "unknown", "na"}:
        return None
    normalized_key = text.lower().replace("-", "_").replace(" ", "_")
    if normalized_key in {"no_acquired_cp", "no_cp", "none_acquired_cp", "carbapenemase_negative"}:
        return "No_acquired_CP"
    text = text.replace("bla", "").replace("OXA23", "OXA-23").replace("OXA24", "OXA-24").replace("OXA58", "OXA-58")
    text = text.replace("_", "-")
    return text


def infer_genotype(row: pd.Series) -> str | None:
    for col in ["carbapenemase_genotype", "genotype", "bioab_genotype"]:
        if col in row.index:
            gt = normalize_genotype(row[col])
            if gt:
                return gt
    parts = []
    for gene in ["OXA-23", "OXA-24", "OXA-58", "NDM"]:
        if find_gene_present(row, gene):
            parts.append(gene)
    if not parts:
        # Only call this explicit absence if at least one recognized gene column was provided.
        if any(alias in row.index for aliases in BIOAB_GENE_COL_ALIASES.values() for alias in aliases):
            return "No_acquired_CP"
        return None
    return "+".join(parts)


def infer_gene_state(row: pd.Series) -> str | None:
    for col in ["bioab_gene_state", "gene_state", "g_state"]:
        if col in row.index and not pd.isna(row[col]):
            val = str(row[col]).strip()
            if val:
                return val
    gt = infer_genotype(row)
    if not gt:
        return None
    gt_up = gt.upper()
    has_oxa23 = "OXA-23" in gt_up
    has_oxa24 = "OXA-24" in gt_up
    has_oxa58 = "OXA-58" in gt_up
    has_ndm = "NDM" in gt_up
    if gt == "No_acquired_CP" or "NO_ACQUIRED" in gt_up:
        return "G0"
    if has_oxa23 and has_ndm:
        return "G3"
    if has_oxa23:
        return "G1"
    if has_ndm:
        return "G2"
    if has_oxa24:
        return "G4"
    if has_oxa58:
        return "G5"
    return None


def infer_bioab_state(row: pd.Series) -> str | None:
    for col in ["bioab_state", "state", "s_state"]:
        if col in row.index and not pd.isna(row[col]):
            val = str(row[col]).strip()
            if val:
                return val
    return None


def load_bioab_context(reference_dir: str | Path) -> dict[str, pd.DataFrame]:
    ref = Path(reference_dir)
    context = {}
    files = {
        "gene_state": "bioab_gene_state_rs_rates.tsv",
        "state": "bioab_state_stratified_rs_rates.tsv",
        "genotype": "bioab_genotype_risk_summary.tsv",
    }
    for key, name in files.items():
        path = ref / name
        if path.exists():
            context[key] = pd.read_csv(path, sep="\t")
    return context


def get_bioab_prior(row: pd.Series, ab: str, context: dict[str, pd.DataFrame]) -> float | None:
    abbr = AB_TO_DISPLAY.get(ab)
    if abbr is None:
        return None
    state = infer_bioab_state(row)
    if state and "state" in context:
        table = context["state"]
        hit = table[(table["antibiotic"] == abbr) & (table["state"].astype(str) == state)]
        if not hit.empty:
            return float(hit.iloc[0]["rate_R"])
    gene_state = infer_gene_state(row)
    if gene_state and "gene_state" in context:
        table = context["gene_state"]
        hit = table[(table["antibiotic"] == abbr) & (table["gene_state"].astype(str) == gene_state)]
        if not hit.empty:
            return float(hit.iloc[0]["rate_R"])
    return None


def add_bioab_profile_columns(df: pd.DataFrame, results: pd.DataFrame, reference_dir: str | Path) -> pd.DataFrame:
    geno_path = Path(reference_dir) / "bioab_genotype_risk_summary.tsv"
    genotype_table = pd.read_csv(geno_path, sep="\t") if geno_path.exists() else pd.DataFrame()
    genotype_lookup = {}
    if not genotype_table.empty:
        genotype_lookup = {str(r["genotype"]): r for _, r in genotype_table.iterrows()}

    genotypes = []
    gene_states = []
    states = []
    risk_scores = []
    risk_categories = []
    for _, row in df.iterrows():
        gt = infer_genotype(row)
        gs = infer_gene_state(row)
        st = infer_bioab_state(row)
        genotypes.append(gt if gt else "NA")
        gene_states.append(gs if gs else "NA")
        states.append(st if st else "NA")
        rec = genotype_lookup.get(gt) if gt else None
        if rec is not None:
            risk_scores.append(float(rec["mean_total_score"]))
            risk_categories.append(str(rec["dominant_risk_category"]))
        else:
            risk_scores.append(np.nan)
            risk_categories.append("NA")
    results["bioab_genotype"] = genotypes
    results["bioab_gene_state"] = gene_states
    results["bioab_state"] = states
    results["bioab_mean_total_score"] = np.round(risk_scores, 3)
    results["bioab_risk_category"] = risk_categories
    return results


def mdr_classify(row, threshold=0.5):
    resistant_classes = set()
    n_resistant = 0
    for ab in ANTIBIOTICS:
        if row.get(f"{ab}_pred", 0) == 1:
            n_resistant += 1
            resistant_classes.add(AB_CLASS[ab])
    n_classes = len(resistant_classes)
    if n_resistant == 10:
        return "PDR"
    if n_resistant >= 8:
        return "XDR"
    if n_classes >= 3:
        return "MDR"
    return "Non-MDR"


# Top-5 represented countries for bias-flag heuristic
TOP5_COUNTRIES = {"China", "USA", "Thailand", "India", "France"}
TOP3_COUNTRIES = {"China", "USA", "Thailand"}


def compute_explanation_fields(df, results, threshold, bioab_context, model_version, X):
    """Add confidence_level, top_driver, interpretation_note, bias_flag columns.

    These are informative heuristics, NOT SHAP values. The shipped models are
    metadata-only XGBoost without built-in SHAP. These fields summarize the
    prediction pattern and flag potential sampling bias.
    """
    prob_cols = [f"{ab}_prob" for ab in ANTIBIOTICS]
    prob_matrix = results[prob_cols].values.astype(float)

    # confidence_level: based on mean distance of probabilities from threshold
    mean_dist = np.mean(np.abs(prob_matrix - threshold), axis=1)
    confidence = np.where(mean_dist >= 0.25, "high",
                          np.where(mean_dist >= 0.10, "medium", "low"))

    # bias_flag: geography_dominant or temporal_dominant
    n_resistant = results[[f"{ab}_pred" for ab in ANTIBIOTICS]].sum(axis=1).values
    countries = df["country"].fillna("").astype(str).str.strip().values
    years = pd.to_numeric(df["collection_year"], errors="coerce").fillna(0).values

    bias_flags = []
    for i in range(len(df)):
        if countries[i] in TOP3_COUNTRIES and n_resistant[i] >= 8:
            bias_flags.append("geography_dominant")
        elif years[i] >= 2020 and n_resistant[i] >= 8 and countries[i] not in TOP3_COUNTRIES:
            bias_flags.append("temporal_dominant")
        else:
            bias_flags.append("none")

    # top_driver: coarse category label
    top_drivers = []
    for i in range(len(df)):
        if bioab_context:
            # Check if Bio-ab priors were applied to >=3 of 5 supported antibiotics
            prior_cols = [f"{ab}_bioab_prior" for ab in BIOAB_SUPPORTED_CONTEXT_AB
                          if f"{ab}_bioab_prior" in results.columns]
            if prior_cols:
                priors_row = results.loc[i, prior_cols]
                applied = priors_row.notna().sum()
                if applied >= 3:
                    top_drivers.append("bioab_state")
                    continue
        if model_version == "v2_imputed" and "OXA23_prob" in X.columns:
            oxa23 = X.iloc[i].get("OXA23_prob", 0.5)
            oxa58 = X.iloc[i].get("OXA58_prob", 0.5)
            ndm = X.iloc[i].get("NDM_prob", 0.5)
            if any(p > 0.8 or p < 0.2 for p in [oxa23, oxa58, ndm]):
                top_drivers.append("imputation")
                continue
        if countries[i] in TOP5_COUNTRIES:
            top_drivers.append("geography")
        else:
            top_drivers.append("metadata")

    # interpretation_note: per-sample summary
    notes = []
    for i in range(len(df)):
        n_r = int(n_resistant[i])
        # Determine dominant resistance pattern
        carbapenem_r = int(results.loc[i, "imipenem_pred"]) + int(results.loc[i, "meropenem_pred"])
        fq_r = int(results.loc[i, "ciprofloxacin_pred"]) + int(results.loc[i, "levofloxacin_pred"])
        amino_r = int(results.loc[i, "amikacin_pred"]) + int(results.loc[i, "tobramycin_pred"]) + int(results.loc[i, "gentamicin_pred"])

        if bioab_context:
            state = results.loc[i, "bioab_state"] if "bioab_state" in results.columns else "NA"
            genotype = results.loc[i, "bioab_genotype"] if "bioab_genotype" in results.columns else "NA"
            oxa23_present = "OXA-23" in str(genotype).upper()
            note = f"Bio-ab state {state} informed carbapenem predictions; OXA-23 genotype {'present' if oxa23_present else 'absent'}."
        else:
            if n_r >= 8:
                pattern = "broad-R"
            elif carbapenem_r >= 2:
                pattern = "carbapenem-R"
            elif fq_r >= 2:
                pattern = "fluoroquinolone-R"
            elif amino_r >= 2:
                pattern = "aminoglycoside-R"
            else:
                pattern = "mixed"
            note = f"Metadata-based prediction; {n_r}/10 antibiotics predicted resistant; dominant pattern: {pattern}."

        if bias_flags[i] != "none":
            note += " Geographic/temporal features may reflect sampling bias."
        notes.append(note)

    results["confidence_level"] = confidence
    results["top_driver"] = top_drivers
    results["interpretation_note"] = notes
    results["bias_flag"] = bias_flags
    return results


def validate_input(df):
    required = ["country", "collection_year", "isolation_source", "host"]
    missing_required = [c for c in required if c not in df.columns]
    if missing_required:
        print(f"[ERROR] Missing required columns: {missing_required}", file=sys.stderr)
        print(f"        Required: {required}", file=sys.stderr)
        sys.exit(1)

    optional = ["sample_id", "genome_quality", "gc_content", "genome_length", "contigs"]
    missing_optional = [c for c in optional if c not in df.columns]
    if missing_optional:
        print(f"[WARN]  Optional columns not found (using defaults): {missing_optional}")

    # Detect missing/empty countries (NaN or empty string) — these were silently dropped before.
    country_series = df["country"].astype(str).str.strip()
    missing_country_mask = df["country"].isna() | (country_series == "") | (country_series.str.lower() == "nan")
    n_missing_country = int(missing_country_mask.sum())
    if n_missing_country > 0:
        print(f"[WARN]  {n_missing_country} rows have missing/empty country (will use global mean for OXA/NDM imputation)")

    unknown = [c for c in df["country"].dropna().astype(str).str.strip().unique()
               if c and c.lower() != "nan" and c not in set(TOP_COUNTRIES)]
    if unknown:
        print(f"[WARN]  Unknown countries (use global mean for OXA/NDM imputation): {unknown}")

    years = pd.to_numeric(df["collection_year"], errors="coerce")
    if years.isna().any():
        print(f"[WARN]  {years.isna().sum()} rows have missing/invalid collection_year (will use median)")
    if (years < 1990).any() or (years > 2030).any():
        print("[WARN]  Some collection_year values outside expected range 1990-2030 (predictions are extrapolation)")

    # Duplicate sample_id warning
    if "sample_id" in df.columns:
        dup_ids = df["sample_id"].duplicated(keep=False).sum()
        if dup_ids > 0:
            print(f"[WARN]  {dup_ids} rows have duplicate sample_id values")

    # All-NaN row detection: if country, year, source, AND host are all missing/NaN, flag for skip
    all_nan_mask = (
        (df["country"].isna() | (df["country"].astype(str).str.strip() == ""))
        & df["collection_year"].isna()
        & (df["isolation_source"].isna() | (df["isolation_source"].astype(str).str.strip() == ""))
        & (df["host"].isna() | (df["host"].astype(str).str.strip() == ""))
    )
    n_all_nan = int(all_nan_mask.sum())
    if n_all_nan > 0:
        print(f"[WARN]  {n_all_nan} rows have all required fields missing/empty (will be skipped)")
    df = df[~all_nan_mask].reset_index(drop=True)
    if len(df) == 0:
        print("[ERROR] No valid rows remain after removing all-NaN rows.", file=sys.stderr)
        sys.exit(1)

    return df


def run_prediction(input_path, output_path, models_dir, model_version, threshold, add_mdr, verbose,
                   bioab_context=False, bioab_weight=0.25, reference_dir="./reference",
                   new_agents=False, new_agent_threshold=None,
                   combination_therapy=False, combination_therapy_threshold=None):
    print(f"[INFO]  Loading input: {input_path}")
    try:
        df = pd.read_csv(input_path)
    except Exception as e:
        print(f"[ERROR] Cannot read input file: {e}", file=sys.stderr)
        sys.exit(1)
    if len(df) == 0:
        print("[ERROR] Input file is empty.", file=sys.stderr)
        sys.exit(1)

    print(f"[INFO]  Input: {len(df)} isolates, {len(df.columns)} columns")
    df = validate_input(df)

    if "sample_id" not in df.columns:
        df.insert(0, "sample_id", [f"ISOLATE_{i+1:04d}" for i in range(len(df))])
        print(f"[INFO]  Auto-generated sample_id (ISOLATE_0001 ... ISOLATE_{len(df):04d})")

    df["collection_year"] = pd.to_numeric(df["collection_year"], errors="coerce")
    year_median = df["collection_year"].median()
    if pd.isna(year_median):
        year_median = 2020
    df["collection_year"] = df["collection_year"].fillna(year_median)

    cy_dict = c_dict = cont_dict = global_means = continent_map = None
    if model_version == "v2_imputed":
        imp_dir = os.path.join(models_dir, "v2_imputed")
        print(f"[INFO]  Loading OXA/NDM imputation tables from: {imp_dir}")
        cy_dict, c_dict, cont_dict, global_means, continent_map = load_imputation_dicts(imp_dir)

    print(f"[INFO]  Building features (model: {model_version})...")
    X = build_features(df, model_version, cy_dict, c_dict, cont_dict, global_means, continent_map)
    if verbose:
        print(f"[DEBUG] Feature matrix: {X.shape}")

    context = {}
    if bioab_context:
        reference_dir = Path(reference_dir)
        print(f"[INFO]  Enabling Bio-ab contextual calibration from: {reference_dir}")
        context = load_bioab_context(reference_dir)
        if not context:
            print("[WARN]  No Bio-ab reference tables were found; base probabilities will be used.")
        if not 0 <= bioab_weight <= 1:
            print("[ERROR] --bioab-weight must be between 0 and 1", file=sys.stderr)
            sys.exit(2)

    if new_agents and new_agent_threshold is not None and not 0 <= new_agent_threshold <= 1:
        print("[ERROR] --new-agent-threshold must be between 0 and 1", file=sys.stderr)
        sys.exit(2)

    if combination_therapy and combination_therapy_threshold is not None and not 0 <= combination_therapy_threshold <= 1:
        print("[ERROR] --combination-therapy-threshold must be between 0 and 1", file=sys.stderr)
        sys.exit(2)

    model_subdir = os.path.join(models_dir, model_version)
    print(f"[INFO]  Loading models from: {model_subdir}")
    print(f"[INFO]  Predicting {len(ANTIBIOTICS)} antibiotics (threshold={threshold})...")

    results = df[["sample_id", "country", "collection_year", "isolation_source", "host"]].copy()
    if bioab_context:
        results = add_bioab_profile_columns(df, results, reference_dir)

    # Collect core model probabilities per row for combination-therapy layer
    core_probs_by_row = [{} for _ in range(len(df))]

    for ab in ANTIBIOTICS:
        model_path = os.path.join(model_subdir, f"{model_version}_{ab}.joblib")
        if not os.path.exists(model_path):
            print(f"[ERROR] Model not found: {model_path}", file=sys.stderr)
            sys.exit(1)
        model = load_model_cached(model_path)
        base_proba = model.predict_proba(X)[:, 1]
        final_proba = base_proba.copy()
        priors = np.full(len(df), np.nan)

        if bioab_context and ab in BIOAB_SUPPORTED_CONTEXT_AB:
            for i, (_, row) in enumerate(df.iterrows()):
                prior = get_bioab_prior(row, ab, context)
                if prior is not None and not np.isnan(prior):
                    priors[i] = prior
                    final_proba[i] = (1 - bioab_weight) * base_proba[i] + bioab_weight * prior

        if bioab_context:
            results[f"{ab}_base_prob"] = np.round(base_proba, 4)
            results[f"{ab}_bioab_prior"] = np.round(priors, 4)
        results[f"{ab}_prob"] = np.round(final_proba, 4)
        results[f"{ab}_pred"] = (final_proba > threshold).astype(int)
        results[f"{ab}_class"] = results[f"{ab}_pred"].map({1: "R", 0: "S"})
        # Store for combination-therapy layer
        for i in range(len(df)):
            core_probs_by_row[i][ab] = float(final_proba[i])
        if verbose:
            r_rate = (final_proba > threshold).mean() * 100
            context_note = " + Bio-ab" if bioab_context and ab in BIOAB_SUPPORTED_CONTEXT_AB else ""
            print(f"[DEBUG]   {ab:25s}: {r_rate:.1f}% resistant{context_note}")

    if new_agents:
        nat = threshold if new_agent_threshold is None else new_agent_threshold
        print(f"[INFO]  Adding exploratory new/secondary agent rule outputs (threshold={nat})...")
        results = add_new_agent_columns(df, results, nat)

    if combination_therapy:
        ctt = threshold if combination_therapy_threshold is None else combination_therapy_threshold
        print(f"[INFO]  Adding exploratory combination-therapy outputs (threshold={ctt})...")
        results = add_combination_therapy_columns(df, results, core_probs_by_row, ctt)

    if add_mdr:
        results["n_resistant"] = results[[f"{ab}_pred" for ab in ANTIBIOTICS]].sum(axis=1)
        results["mdr_class"] = results.apply(lambda r: mdr_classify(r, threshold), axis=1)

    # Standardized explanation fields (heuristic, not SHAP)
    results = compute_explanation_fields(df, results, threshold, bioab_context, model_version, X)

    results.to_csv(output_path, index=False)
    print(f"[INFO]  Saved predictions: {output_path} ({len(results)} rows, {len(results.columns)} columns)")

    print("\n" + "=" * 60)
    print(f"  PREDICTION SUMMARY  |  Model: {model_version}  |  n={len(results)}")
    if bioab_context:
        print(f"  Bio-ab context: ON | weight={bioab_weight}")
    print("=" * 60)
    print(f"  {'Antibiotic':<28} {'Abbr':<6} {'R%':>6}")
    print("  " + "-" * 42)
    for ab, abbr in zip(ANTIBIOTICS, AB_DISPLAY):
        r_rate = results[f"{ab}_pred"].mean() * 100
        bar = "█" * int(r_rate / 5)
        print(f"  {ab:<28} {abbr:<6} {r_rate:>5.1f}%  {bar}")

    if new_agents:
        print("\n  Exploratory New/Secondary Agents (rule-based, not trained models):")
        for agent in NEW_AGENT_ORDER:
            meta = NEW_AGENT_META[agent]
            col = f"{agent}_rule_pred"
            r_rate = results[col].mean() * 100
            print(f"    {agent:<25} {meta['abbr']:<8} elevated-risk {r_rate:>5.1f}%")

    if combination_therapy:
        print("\n  Exploratory Combination Therapy (guideline-based, not synergy/clinical recommendation):")
        for combo_id in COMBINATION_THERAPY_ORDER:
            meta = COMBINATION_THERAPY_META[combo_id]
            col = f"{combo_id}_combo_pred"
            r_rate = results[col].mean() * 100
            print(f"    {meta['label']:<35} failure-risk {r_rate:>5.1f}%")

    if add_mdr:
        print("\n  MDR/XDR Classification (ECDC/CDC 2012):")
        for cat in ["Non-MDR", "MDR", "XDR", "PDR"]:
            n = (results["mdr_class"] == cat).sum()
            pct = n / len(results) * 100
            print(f"    {cat:<10}: {n:>4} ({pct:.1f}%)")
    print("=" * 60)
    return results


def main():
    parser = argparse.ArgumentParser(
        description=f"A. baumannii AMR Prediction Tool v{VERSION} | 鲍曼不动杆菌耐药性预测工具",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python predict_amr.py --input sample_input.csv --output predictions.csv
  python predict_amr.py --input sample_with_genomics.csv --output predictions_bioab.csv --bioab-context
  python predict_amr.py --input sample_new_agents.csv --output predictions_new_agents.csv --bioab-context --new-agents
  python predict_amr.py --input data.csv --model v2_meta --threshold 0.6

Required input CSV columns:
  country, collection_year, isolation_source, host

Optional Bio-ab contextual columns:
  carbapenemase_genotype  e.g. OXA-23, OXA-23+NDM, OXA-24, OXA-58, No_acquired_CP
  bioab_gene_state        e.g. G0-G5; if absent, inferred from genotype/gene columns
  bioab_state             e.g. S0, S1, S2, S4, S5, S6, S8, OXA24_only, OXA58_only
  gene columns            e.g. blaOXA_23, blaNDM, blaOXA_24, blaOXA_58, with 0/1 values

Optional new/secondary-agent marker columns:
  tetB, tet39, tetX, adeB, adeJ, adeH, armA, rmtB, pmrA_mut, pmrB_mut, lpxA, lpxC, lpxD, blaPER, blaADC

Optional combination-therapy marker columns (same as new-agents):
  tetB, tet39, tetX, adeB, adeJ, adeH, armA, rmtB, pmrA_mut, pmrB_mut, lpxA, lpxC, lpxD, blaPER, blaADC

Bio-ab context is an optional post-model calibration layer. New-agent and
combination-therapy outputs are rule-based/exploratory risk estimates and do not
retrain or replace the supplied XGBoost models. Combination-therapy outputs are
NOT synergy/FICI/time-kill/PK-PD estimates or clinical recommendations.
        """,
    )
    parser.add_argument("--input", "-i", required=True, help="Input CSV file path")
    parser.add_argument("--output", "-o", default=None, help="Output CSV file path")
    parser.add_argument("--model", "-m", default="v2_imputed", choices=["v2_imputed", "v2_meta"], help="Model version")
    parser.add_argument("--models-dir", default="./models", help="Directory containing model files")
    parser.add_argument("--threshold", "-t", type=float, default=0.5, help="Resistance probability threshold")
    parser.add_argument("--no-mdr", action="store_true", help="Skip MDR/XDR classification")
    parser.add_argument("--bioab-context", action="store_true", help="Apply optional Bio-ab contextual calibration for supported antibiotics")
    parser.add_argument("--bioab-weight", type=float, default=0.25, help="Weight for Bio-ab contextual prior, 0-1; default 0.25")
    parser.add_argument("--new-agents", action="store_true", help="Append exploratory rule-based outputs for newer/secondary agents")
    parser.add_argument("--new-agent-threshold", type=float, default=None, help="Threshold for new-agent elevated-risk flags; default uses --threshold")
    parser.add_argument("--combination-therapy", action="store_true", help="Append exploratory combination-therapy outputs for 8 guideline-based CRAB combinations")
    parser.add_argument("--combination-therapy-threshold", type=float, default=None, help="Threshold for combination-therapy failure-risk flags; default uses --threshold")
    parser.add_argument("--reference-dir", default="./reference", help="Bio-ab reference table directory")
    parser.add_argument("--verbose", "-v", action="store_true", help="Verbose output")
    parser.add_argument("--version", action="version", version=f"%(prog)s {VERSION}")
    args = parser.parse_args()

    # Validate threshold ranges — exit code 2 for invalid CLI arguments
    if not 0 <= args.threshold <= 1:
        print(f"[ERROR] --threshold must be between 0 and 1, got {args.threshold}", file=sys.stderr)
        sys.exit(2)
    if not 0 <= args.bioab_weight <= 1:
        print(f"[ERROR] --bioab-weight must be between 0 and 1, got {args.bioab_weight}", file=sys.stderr)
        sys.exit(2)
    if args.new_agent_threshold is not None and not 0 <= args.new_agent_threshold <= 1:
        print(f"[ERROR] --new-agent-threshold must be between 0 and 1, got {args.new_agent_threshold}", file=sys.stderr)
        sys.exit(2)
    if args.combination_therapy_threshold is not None and not 0 <= args.combination_therapy_threshold <= 1:
        print(f"[ERROR] --combination-therapy-threshold must be between 0 and 1, got {args.combination_therapy_threshold}", file=sys.stderr)
        sys.exit(2)

    if args.output is None:
        ts = datetime.now().strftime("%Y%m%d_%H%M%S")
        args.output = f"predictions_{ts}.csv"

    print(f"\n{'=' * 60}")
    print(f"  A. baumannii AMR Prediction Tool v{VERSION}")
    print("  鲍曼不动杆菌耐药性预测工具")
    print(f"{'=' * 60}")
    print(f"  Input:        {args.input}")
    print(f"  Output:       {args.output}")
    print(f"  Model:        {args.model}")
    print(f"  Models dir:   {args.models_dir}")
    print(f"  Threshold:    {args.threshold}")
    print(f"  MDR class:    {'Yes' if not args.no_mdr else 'No'}")
    print(f"  Bio-ab layer: {'Yes' if args.bioab_context else 'No'}")
    print(f"  New agents:   {'Yes' if args.new_agents else 'No'}")
    print(f"  Combo therapy:{'Yes' if args.combination_therapy else 'No'}")
    print(f"{'=' * 60}\n")

    run_prediction(
        input_path=args.input,
        output_path=args.output,
        models_dir=args.models_dir,
        model_version=args.model,
        threshold=args.threshold,
        add_mdr=not args.no_mdr,
        verbose=args.verbose,
        bioab_context=args.bioab_context,
        bioab_weight=args.bioab_weight,
        reference_dir=args.reference_dir,
        new_agents=args.new_agents,
        new_agent_threshold=args.new_agent_threshold,
        combination_therapy=args.combination_therapy,
        combination_therapy_threshold=args.combination_therapy_threshold,
    )


if __name__ == "__main__":
    main()
