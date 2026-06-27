#!/usr/bin/env python3
"""Microbiology report interpreter for the A. baumannii AMR prediction tool.

Version 1.5.1 adds split Chinese/English Word reports plus a therapy-candidate ranking layer:
- optional OCR from report screenshots/photos (requires optional OCR dependencies),
- AST table extraction from text or CSV,
- Bio-ab phenotype-to-genotype inference from observed S/I/R results,
- model input generation and optional prediction via predict_amr.py,
- bilingual Chinese/English Markdown report generation,
- research-only candidate agent and combination concentration guidance based on AST/MIC and Bio-ab rules.

This module is for research and decision-support exploration only. It does not
replace phenotypic AST, breakpoint interpretation, molecular testing, or clinical
judgment.
"""
from __future__ import annotations

import argparse
import math
import os
import re
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

VERSION = "1.5.1"

# Gene-state labels used by the Bio-ab analysis tables.
GENE_STATE_LABELS = {
    "G0": "No acquired carbapenemase detected / 未提示获得性碳青霉烯酶",
    "G1": "OXA-23-like carbapenemase pattern / OXA-23 型模式",
    "G2": "NDM/MBL-like pattern / NDM 或金属β-内酰胺酶模式",
    "G3": "OXA-23 + NDM combined pattern / OXA-23 + NDM 复合模式",
    "G4": "OXA-24/40-like pattern / OXA-24/40 型模式",
    "G5": "OXA-58-like pattern / OXA-58 型模式",
}
GENE_STATE_TO_GENOTYPE = {
    "G0": "No_acquired_CP",
    "G1": "OXA-23",
    "G2": "NDM",
    "G3": "OXA-23+NDM",
    "G4": "OXA-24",
    "G5": "OXA-58",
}
GENE_STATE_TO_BIOAB_STATE = {
    "G0": "S0",
    "G1": "S1",
    "G2": "S5",
    "G3": "S6",
    "G4": "OXA24_only",
    "G5": "OXA58_only",
}

# Canonical antibiotic names used by the model or Bio-ab tables.
ABX_ALIASES = {
    "imipenem": ["IPM", "亚胺培南", "亚胺培南/西司他丁", "imipenem"],
    "meropenem": ["MEM", "美罗培南", "meropenem"],
    "ceftazidime": ["CAZ", "头孢他啶", "ceftazidime"],
    "cefepime": ["FEP", "头孢吡肟", "cefepime"],
    "ciprofloxacin": ["CIP", "环丙沙星", "ciprofloxacin"],
    "levofloxacin": ["LVX", "LEV", "左氧氟沙星", "levofloxacin"],
    "amikacin": ["AMK", "阿米卡星", "amikacin"],
    "gentamicin": ["GEN", "庆大霉素", "gentamicin"],
    "tobramycin": ["TOB", "妥布霉素", "tobramycin"],
    "tetracycline": ["TET", "四环素", "tetracycline"],
    "ampicillin_sulbactam": ["SAM", "氨苄西林/舒巴坦", "氨苄/舒巴坦", "ampicillin/sulbactam", "ampicillin_sulbactam"],
    "cefoperazone_sulbactam": ["SCF", "头孢哌酮/舒巴坦", "cefoperazone/sulbactam"],
    "tigecycline": ["TGC", "替加环素", "tigecycline"],
    "minocycline": ["MIN", "米诺环素", "minocycline"],
    "colistin": ["COL", "多黏菌素", "多粘菌素", "黏菌素", "粘菌素", "colistin", "polymyxin"],
    "trimethoprim_sulfamethoxazole": ["SXT", "复方新诺明", "甲氧苄啶/磺胺甲噁唑", "trimethoprim"],
    "piperacillin_tazobactam": ["TZP", "哌拉西林/他唑巴坦", "piperacillin/tazobactam"],
}

BIOAB_ABX_MAP = {
    "imipenem": "IPM",
    "meropenem": "MEM",
    "amikacin": "AMK",
    "ceftazidime": "CAZ",
    "ciprofloxacin": "CIP",
}

REPORT_ABX_TO_MODEL_ABX = {
    "imipenem": "imipenem",
    "meropenem": "meropenem",
    "ceftazidime": "ceftazidime",
    "ciprofloxacin": "ciprofloxacin",
    "levofloxacin": "levofloxacin",
    "amikacin": "amikacin",
    "gentamicin": "gentamicin",
    "tobramycin": "tobramycin",
    "tetracycline": "tetracycline",
    "ampicillin_sulbactam": "ampicillin_sulbactam",
}


AGENT_DISPLAY = {
    "imipenem": "imipenem / 亚胺培南",
    "meropenem": "meropenem / 美罗培南",
    "ceftazidime": "ceftazidime / 头孢他啶",
    "cefepime": "cefepime / 头孢吡肟",
    "ciprofloxacin": "ciprofloxacin / 环丙沙星",
    "levofloxacin": "levofloxacin / 左氧氟沙星",
    "amikacin": "amikacin / 阿米卡星",
    "gentamicin": "gentamicin / 庆大霉素",
    "tobramycin": "tobramycin / 妥布霉素",
    "ampicillin_sulbactam": "ampicillin-sulbactam / 氨苄西林-舒巴坦",
    "cefoperazone_sulbactam": "cefoperazone-sulbactam / 头孢哌酮-舒巴坦",
    "tigecycline": "tigecycline / 替加环素",
    "minocycline": "minocycline / 米诺环素",
    "colistin": "colistin or polymyxin / 黏菌素或多黏菌素",
    "cefiderocol": "cefiderocol / 头孢地尔",
    "sulbactam_durlobactam": "sulbactam-durlobactam / 舒巴坦-杜洛巴坦",
    "eravacycline": "eravacycline / 依拉环素",
    "plazomicin": "plazomicin / 普拉佐米星",
}

RESEARCH_CANDIDATE_AGENTS = [
    "tigecycline", "colistin", "cefiderocol", "sulbactam_durlobactam", "minocycline",
    "amikacin", "ampicillin_sulbactam", "meropenem", "imipenem", "cefepime",
]

COMBO_COMPONENTS = {
    "sul_col": ("sulbactam", "colistin"),
    "fdc_col": ("cefiderocol", "colistin"),
    "tgc_col": ("tigecycline", "colistin"),
    "sul_tgc": ("sulbactam", "tigecycline"),
    "fdc_sul": ("cefiderocol", "sulbactam"),
    "mem_sul": ("meropenem", "sulbactam"),
    "fdc_tgc": ("cefiderocol", "tigecycline"),
    "suldur_col": ("sulbactam_durlobactam", "colistin"),
}

COMBO_LABELS = {
    "sul_col": "sulbactam + colistin / 舒巴坦 + 黏菌素",
    "fdc_col": "cefiderocol + colistin / 头孢地尔 + 黏菌素",
    "tgc_col": "tigecycline + colistin / 替加环素 + 黏菌素",
    "sul_tgc": "sulbactam + tigecycline / 舒巴坦 + 替加环素",
    "fdc_sul": "cefiderocol + sulbactam / 头孢地尔 + 舒巴坦",
    "mem_sul": "meropenem + sulbactam / 美罗培南 + 舒巴坦",
    "fdc_tgc": "cefiderocol + tigecycline / 头孢地尔 + 替加环素",
    "suldur_col": "sulbactam-durlobactam + colistin / 舒巴坦-杜洛巴坦 + 黏菌素",
}

@dataclass
class ParsedReport:
    organism: str
    specimen: str
    isolation_source: str
    ast: pd.DataFrame
    raw_text: str


def read_text_input(args: argparse.Namespace) -> str:
    parts: list[str] = []
    if args.text:
        parts.append(args.text)
    if args.text_file:
        parts.append(Path(args.text_file).read_text(encoding="utf-8", errors="ignore"))
    if args.image:
        parts.append(ocr_image(Path(args.image)))
    return "\n".join([p for p in parts if p]).strip()


def ocr_image(image_path: Path) -> str:
    """OCR a report screenshot/photo using optional dependencies.

    Requires pytesseract plus a system Tesseract installation. Chinese OCR needs
    the chi_sim language data. The function deliberately fails with a clear
    message instead of silently returning unreliable text.
    """
    try:
        from PIL import Image, ImageOps, ImageFilter
        import pytesseract
    except Exception as exc:  # pragma: no cover - optional dependency path
        raise RuntimeError(
            "Image OCR requires optional dependencies. Install with:\n"
            "  pip install -r requirements-ocr.txt\n"
            "and install the Tesseract OCR binary with Chinese language data.\n"
            "Alternatively paste OCR text using --text-file."
        ) from exc

    if not image_path.exists():
        raise FileNotFoundError(f"Image not found: {image_path}")

    img = Image.open(image_path)
    # Conservative preprocessing for screenshots of lab systems.
    img = ImageOps.exif_transpose(img).convert("L")
    img = ImageOps.autocontrast(img)
    w, h = img.size
    if max(w, h) < 2200:
        img = img.resize((w * 2, h * 2))
    img = img.filter(ImageFilter.SHARPEN)
    try:
        return pytesseract.image_to_string(img, lang="chi_sim+eng", config="--psm 6")
    except Exception:
        return pytesseract.image_to_string(img, lang="eng", config="--psm 6")


def infer_specimen_and_source(text: str) -> tuple[str, str]:
    low = text.lower()
    if any(k in text for k in ["气管吸取", "痰", "支气管", "肺泡灌洗"] ) or any(k in low for k in ["sputum", "trache", "bronch", "respir"]):
        return "respiratory / 呼吸道标本", "respiratory"
    if any(k in text for k in ["尿", "中段尿"] ) or "urine" in low:
        return "urine / 尿液", "urine"
    if any(k in text for k in ["血", "血培养"] ) or "blood" in low:
        return "blood / 血液", "blood"
    if any(k in text for k in ["伤口", "分泌物", "脓"] ) or any(k in low for k in ["wound", "abscess"]):
        return "wound / 创面或分泌物", "wound"
    return "unknown / 未识别", "other"


def infer_organism(text: str, default: str = "Acinetobacter baumannii") -> str:
    low = text.lower()
    if "鲍曼" in text or "baumannii" in low:
        return "Acinetobacter baumannii / 鲍曼不动杆菌"
    if "肺炎克雷伯" in text or "klebsiella pneumoniae" in low:
        return "Klebsiella pneumoniae / 肺炎克雷伯菌"
    if "铜绿假单胞" in text or "pseudomonas" in low:
        return "Pseudomonas aeruginosa / 铜绿假单胞菌"
    return default


def normalize_sir(value: Any) -> str | None:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return None
    v = str(value).strip().upper()
    if not v:
        return None
    if v in {"R", "RESISTANT", "耐药"} or "耐药" in v:
        return "R"
    if v in {"S", "SUSCEPTIBLE", "SENSITIVE", "敏感"} or "敏感" in v:
        return "S"
    if v in {"I", "INTERMEDIATE", "中介", "中敏"} or "中介" in v or "中敏" in v:
        return "I"
    return None


def canonical_antibiotic_from_text(line: str) -> str | None:
    low = line.lower()
    for canonical, aliases in ABX_ALIASES.items():
        for alias in aliases:
            if alias in line or alias.lower() in low:
                return canonical
    return None


def parse_mic_from_line(line: str) -> str:
    # Prefer explicit inequality + number patterns commonly used in AST tables.
    patterns = [
        r"(?:MIC|KB)?\s*(>=|≤|<=|>|<|=)?\s*(\d+(?:\.\d+)?)",
        r"(>=|≤|<=|>|<|=)\s*(\d+(?:\.\d+)?)",
    ]
    # Remove common dates and table-range noise after S/I/R when possible.
    candidates: list[str] = []
    for pat in patterns:
        for m in re.finditer(pat, line, flags=re.IGNORECASE):
            sign = m.group(1) or ""
            num = m.group(2)
            if num and num not in {"0"}:
                candidates.append(f"{sign}{num}".replace("≤", "<="))
    return candidates[0] if candidates else ""


def parse_ast_from_text(text: str) -> pd.DataFrame:
    rows: dict[str, dict[str, Any]] = {}
    for raw_line in text.splitlines():
        line = " ".join(raw_line.replace("，", ",").replace("：", ":").split())
        if not line:
            continue
        abx = canonical_antibiotic_from_text(line)
        if not abx:
            continue
        sir = None
        # Isolated S/I/R letter between whitespace/table boundaries, or Chinese words.
        m = re.search(r"(?:^|\s|\|)([SIR])(?:\s|\||$)", line.upper())
        if m:
            sir = m.group(1)
        if sir is None:
            sir = normalize_sir(line)
        mic = parse_mic_from_line(line)
        rows[abx] = {"antibiotic": abx, "mic": mic, "sir": sir or "", "source_line": line}
    if not rows:
        return pd.DataFrame(columns=["antibiotic", "mic", "sir", "source_line"])
    return pd.DataFrame(rows.values()).sort_values("antibiotic").reset_index(drop=True)


def load_ast_csv(path: str | Path) -> pd.DataFrame:
    df = pd.read_csv(path)
    lower = {c.lower(): c for c in df.columns}
    ab_col = lower.get("antibiotic") or lower.get("drug") or lower.get("code") or lower.get("抗生素")
    sir_col = lower.get("sir") or lower.get("result") or lower.get("susceptibility") or lower.get("敏感性")
    mic_col = lower.get("mic") or lower.get("结果") or lower.get("value")
    if not ab_col or not sir_col:
        raise ValueError("AST CSV must contain antibiotic and sir/result columns.")
    rows = []
    for _, row in df.iterrows():
        abx = canonical_antibiotic_from_text(str(row[ab_col])) or str(row[ab_col]).strip()
        rows.append({
            "antibiotic": abx,
            "mic": str(row[mic_col]) if mic_col else "",
            "sir": normalize_sir(row[sir_col]) or str(row[sir_col]).strip().upper(),
            "source_line": "; ".join([f"{c}={row[c]}" for c in df.columns]),
        })
    return pd.DataFrame(rows)


def parse_report(args: argparse.Namespace) -> ParsedReport:
    if args.ast_csv:
        ast = load_ast_csv(args.ast_csv)
        text = read_text_input(args)
    else:
        text = read_text_input(args)
        ast = parse_ast_from_text(text)
    if len(ast) == 0:
        raise RuntimeError("No AST rows were detected. Provide --ast-csv or paste OCR text with --text-file.")
    specimen, source = infer_specimen_and_source(text)
    organism = infer_organism(text, default=args.organism)
    return ParsedReport(organism=organism, specimen=specimen, isolation_source=source, ast=ast, raw_text=text)


def load_gene_state_rates(reference_dir: Path) -> pd.DataFrame:
    path = reference_dir / "bioab_gene_state_rs_rates.tsv"
    if not path.exists():
        raise FileNotFoundError(f"Bio-ab gene-state table not found: {path}")
    return pd.read_csv(path, sep="\t")


def infer_gene_state_from_ast(ast: pd.DataFrame, reference_dir: Path, intermediate_as: str = "resistant") -> pd.DataFrame:
    rates = load_gene_state_rates(reference_dir)
    states = sorted(rates["gene_state"].unique())
    # Priors from median n_total per state across antibiotics, normalized.
    prior_counts = rates.groupby("gene_state")["n_total"].median().reindex(states).fillna(1.0)
    logp = np.log((prior_counts / prior_counts.sum()).values + 1e-12)
    evidence_used: list[str] = []

    ast_map = {r["antibiotic"]: normalize_sir(r["sir"]) for _, r in ast.iterrows()}
    for abx, bioab_ab in BIOAB_ABX_MAP.items():
        sir = ast_map.get(abx)
        if sir is None or sir == "":
            continue
        if sir == "I":
            if intermediate_as == "resistant":
                sir_eff = "R"
            elif intermediate_as == "susceptible":
                sir_eff = "S"
            else:
                continue
        else:
            sir_eff = sir
        sub = rates[rates["antibiotic"] == bioab_ab].set_index("gene_state").reindex(states)
        if sub["rate_R"].isna().all():
            continue
        rprob = sub["rate_R"].astype(float).fillna(0.5).clip(0.01, 0.99).values
        likelihood = rprob if sir_eff == "R" else (1 - rprob)
        logp += np.log(likelihood + 1e-12)
        evidence_used.append(f"{bioab_ab}={sir_eff}")

    probs = np.exp(logp - logp.max())
    probs = probs / probs.sum()
    out = pd.DataFrame({
        "gene_state": states,
        "probability": np.round(probs, 4),
        "predicted_genotype": [GENE_STATE_TO_GENOTYPE.get(s, s) for s in states],
        "bioab_state_proxy": [GENE_STATE_TO_BIOAB_STATE.get(s, "") for s in states],
        "description": [GENE_STATE_LABELS.get(s, s) for s in states],
        "evidence_used": ",".join(evidence_used) if evidence_used else "none",
    }).sort_values("probability", ascending=False).reset_index(drop=True)
    return out


def phenotype_marker_inference(ast: pd.DataFrame) -> dict[str, Any]:
    ast_map = {r["antibiotic"]: normalize_sir(r["sir"]) for _, r in ast.iterrows()}
    def is_r(abx: str) -> bool:
        return ast_map.get(abx) == "R"
    def is_ri(abx: str) -> bool:
        return ast_map.get(abx) in {"R", "I"}

    carb_r = is_r("imipenem") or is_r("meropenem")
    both_carb_r = is_r("imipenem") and is_r("meropenem")
    fq_r = is_r("ciprofloxacin") or is_r("levofloxacin")
    amino_r_count = sum([is_r("amikacin"), is_r("gentamicin"), is_r("tobramycin")])
    tet_signal = is_ri("minocycline") or is_r("tetracycline") or is_ri("tigecycline")
    col_signal = is_ri("colistin")

    return {
        "carbapenemase_likely": bool(carb_r),
        "high_crab_likelihood": bool(both_carb_r),
        "gyrA_parC_likely": bool(fq_r),
        "aminoglycoside_resistance_marker_likely": bool(amino_r_count >= 2),
        "armA_or_AME_possible": bool(amino_r_count >= 2),
        "tet_efflux_or_tetX_possible": bool(tet_signal),
        "colistin_pmr_lpx_possible": bool(col_signal),
    }


def build_model_input(parsed: ParsedReport, genotype_df: pd.DataFrame, marker_flags: dict[str, Any], args: argparse.Namespace) -> pd.DataFrame:
    top = genotype_df.iloc[0]
    gt = str(top["predicted_genotype"])
    gene_state = str(top["gene_state"])
    bioab_state = str(top["bioab_state_proxy"])
    row = {
        "sample_id": args.sample_id,
        "country": args.country,
        "collection_year": args.collection_year,
        "isolation_source": parsed.isolation_source,
        "host": args.host,
        "carbapenemase_genotype": gt,
        "bioab_gene_state": gene_state,
        "bioab_state": bioab_state,
        "blaOXA_23": 1 if "OXA-23" in gt else 0,
        "blaNDM": 1 if "NDM" in gt else 0,
        "blaOXA_24": 1 if "OXA-24" in gt else 0,
        "blaOXA_58": 1 if "OXA-58" in gt else 0,
        "gyrA": 1 if marker_flags.get("gyrA_parC_likely") else 0,
        "parC": 1 if marker_flags.get("gyrA_parC_likely") else 0,
        "armA": 1 if marker_flags.get("armA_or_AME_possible") else 0,
        "aph": 1 if marker_flags.get("aminoglycoside_resistance_marker_likely") else 0,
        "aac": 1 if marker_flags.get("aminoglycoside_resistance_marker_likely") else 0,
        "aad": 1 if marker_flags.get("aminoglycoside_resistance_marker_likely") else 0,
        "tetB": 1 if marker_flags.get("tet_efflux_or_tetX_possible") else 0,
        "tetX": 0,
        "pmrA": 1 if marker_flags.get("colistin_pmr_lpx_possible") else 0,
        "pmrB": 1 if marker_flags.get("colistin_pmr_lpx_possible") else 0,
        "lpxA": 0,
        "lpxC": 0,
        "lpxD": 0,
    }
    return pd.DataFrame([row])


def run_amr_model(model_input_csv: Path, predictions_csv: Path, args: argparse.Namespace) -> pd.DataFrame | None:
    try:
        import predict_amr
    except Exception as exc:
        print(f"[WARN] Could not import predict_amr.py: {exc}", file=sys.stderr)
        return None
    result = predict_amr.run_prediction(
        input_path=str(model_input_csv),
        output_path=str(predictions_csv),
        models_dir=args.models_dir,
        model_version=args.model,
        threshold=args.threshold,
        add_mdr=True,
        verbose=False,
        bioab_context=True,
        bioab_weight=args.bioab_weight,
        reference_dir=args.reference_dir,
        new_agents=True,
        new_agent_threshold=None,
        combination_therapy=True,
        combination_therapy_threshold=None,
    )
    return result


def summarize_ast(ast: pd.DataFrame) -> dict[str, Any]:
    sir_counts = ast["sir"].fillna("").replace("", "NA").value_counts().to_dict()
    carbapenem_r = any((ast["antibiotic"].isin(["imipenem", "meropenem"])) & (ast["sir"].map(normalize_sir) == "R"))
    return {"sir_counts": sir_counts, "carbapenem_r": bool(carbapenem_r), "n_ast": int(len(ast))}




def parse_mic_value(mic: Any) -> tuple[str, float | None]:
    """Return inequality sign and numeric MIC value where possible."""
    if mic is None or (isinstance(mic, float) and math.isnan(mic)):
        return "", None
    raw = str(mic).strip().replace("≤", "<=").replace("≥", ">=").replace(" ", "")
    if not raw:
        return "", None
    m = re.search(r"(>=|<=|>|<|=)?(\d+(?:\.\d+)?)", raw)
    if not m:
        return raw, None
    return m.group(1) or "", float(m.group(2))


def ast_lookup(ast: pd.DataFrame) -> dict[str, dict[str, Any]]:
    return {str(r["antibiotic"]): {"sir": normalize_sir(r.get("sir")), "mic": r.get("mic", ""), "source_line": r.get("source_line", "")} for _, r in ast.iterrows()}


def component_to_ast_name(component: str) -> str:
    if component == "sulbactam":
        return "ampicillin_sulbactam"
    if component == "sulbactam_durlobactam":
        return "sulbactam_durlobactam"
    if component == "cefiderocol":
        return "cefiderocol"
    return component


def component_support_penalty(ast_info: dict[str, Any] | None) -> tuple[float, str, str]:
    """Return a penalty used only for candidate-combination prioritization.

    Lower is better. Report-supported S lowers the score, while missing MIC, I,
    R, or disk/K-B-only information adds caution. This does not estimate clinical
    efficacy.
    """
    if not ast_info:
        return 0.15, "NA", "no report MIC"
    sir = normalize_sir(ast_info.get("sir")) or "NA"
    mic = str(ast_info.get("mic", ""))
    source_line = str(ast_info.get("source_line", ""))
    penalty = 0.0
    notes = []
    if sir == "S":
        penalty -= 0.05
        notes.append("reported S")
    elif sir == "I":
        penalty += 0.15
        notes.append("reported I")
    elif sir == "R":
        penalty += 0.35
        notes.append("reported R")
    else:
        penalty += 0.15
        notes.append("no S/I/R")
    sign, value = parse_mic_value(mic)
    if value is None or re.search(r"\bKB\b|K-B|disk|纸片|抑菌圈", source_line, flags=re.IGNORECASE):
        penalty += 0.10
        notes.append("MIC confirmation needed")
    return penalty, sir, "; ".join(notes)


def concentration_guidance(agent: str, ast_info: dict[str, Any] | None) -> str:
    """Research-only concentration guidance derived from reported MIC, not clinical dosing."""
    if not ast_info:
        return "No report MIC available; obtain a validated MIC before designing in-vitro concentration testing. Not a clinical dose. / 未见报告 MIC；需先取得可靠 MIC 后再设计体外浓度。非临床剂量。"
    mic = ast_info.get("mic", "")
    source_line = str(ast_info.get("source_line", ""))
    if re.search(r"\bKB\b|K-B|disk|纸片|抑菌圈", source_line, flags=re.IGNORECASE):
        return f"Reported result appears to be a disk/K-B result (`{mic}`), not a quantitative MIC; obtain broth microdilution or validated MIC before concentration design. Not a clinical dose. / 报告疑似纸片/K-B 结果（`{mic}`），不是定量 MIC；需取得肉汤微量稀释或可靠 MIC 后再设计浓度。非临床剂量。"
    sign, value = parse_mic_value(mic)
    if value is None:
        if str(mic).strip():
            return f"Reported result is `{mic}` without a quantitative MIC; use laboratory MIC confirmation before concentration design. Not a clinical dose. / 报告为 `{mic}`，缺少可换算 MIC；需复核 MIC 后再设计浓度。非临床剂量。"
        return "MIC not available; use broth microdilution or validated AST MIC before concentration design. Not a clinical dose. / 无 MIC；建议先做可靠 MIC。非临床剂量。"
    mic_text = f"{sign}{value:g}" if sign else f"{value:g}"
    return (
        f"Reported MIC: {mic_text} µg/mL. For research-only in-vitro confirmation, treat this as 1×MIC and consider a bracketing panel such as 0.25×, 0.5×, 1×, and 2×MIC under local laboratory SOP. "
        f"Do not interpret as a patient dosing concentration. / 报告 MIC：{mic_text} µg/mL。科研体外验证可将其作为 1×MIC，并在本实验室 SOP 下考虑 0.25×、0.5×、1×、2×MIC 梯度；不可解释为患者给药浓度。"
    )


def build_agent_recommendations(ast: pd.DataFrame, predictions: pd.DataFrame | None) -> pd.DataFrame:
    """Rank candidate agents for research interpretation.

    This does not produce clinical treatment recommendations. It only converts
    observed AST and model/rule outputs into candidate-priority labels.
    """
    lookup = ast_lookup(ast)
    rows: list[dict[str, Any]] = []
    pred = predictions.iloc[0] if predictions is not None and len(predictions) else None
    for agent in RESEARCH_CANDIDATE_AGENTS:
        ast_info = lookup.get(agent)
        sir = ast_info.get("sir") if ast_info else None
        mic = ast_info.get("mic") if ast_info else ""
        model_prob = None
        model_class = ""
        # Prefer rule model for new agents, otherwise formal model probability.
        if pred is not None:
            if f"{agent}_rule_prob" in pred.index:
                model_prob = float(pred[f"{agent}_rule_prob"])
                model_class = str(pred.get(f"{agent}_rule_class", ""))
            elif f"{agent}_prob" in pred.index:
                model_prob = float(pred[f"{agent}_prob"])
                model_class = str(pred.get(f"{agent}_class", ""))
        if sir == "S":
            priority = "candidate_for_review"
            rank_score = 0.1 if model_prob is None else min(0.25, model_prob)
            reason = "reported susceptible"
        elif sir == "I":
            priority = "conditional_verify_MIC"
            rank_score = 0.55 if model_prob is None else max(0.35, model_prob)
            reason = "reported intermediate; verify MIC and exposure assumptions"
        elif sir == "R":
            priority = "not_favored_as_monotherapy"
            rank_score = 0.9 if model_prob is None else max(0.75, model_prob)
            reason = "reported resistant"
        elif model_prob is not None:
            priority = "candidate_for_review" if model_prob < 0.35 else ("conditional_verify_MIC" if model_prob < 0.65 else "not_favored_as_monotherapy")
            rank_score = model_prob
            reason = f"model/rule risk={model_prob:.3f}; no report MIC"
        else:
            priority = "insufficient_data"
            rank_score = 0.99
            reason = "no AST or model estimate"
        rows.append({
            "agent": agent,
            "agent_display": AGENT_DISPLAY.get(agent, agent),
            "observed_SIR": sir or "NA",
            "observed_MIC_or_result": mic,
            "model_or_rule_risk": "" if model_prob is None else round(model_prob, 4),
            "model_or_rule_class": model_class,
            "research_priority": priority,
            "rank_score_lower_is_better": round(float(rank_score), 4),
            "reason": reason,
            "research_concentration_guidance": concentration_guidance(agent, ast_info),
        })
    return pd.DataFrame(rows).sort_values(["rank_score_lower_is_better", "agent"]).reset_index(drop=True)


def build_combo_recommendations(ast: pd.DataFrame, predictions: pd.DataFrame | None) -> pd.DataFrame:
    lookup = ast_lookup(ast)
    pred = predictions.iloc[0] if predictions is not None and len(predictions) else None
    rows: list[dict[str, Any]] = []
    if pred is None:
        return pd.DataFrame(columns=["combination", "failure_risk", "research_priority"])
    for combo_id, components in COMBO_COMPONENTS.items():
        prob_col = f"{combo_id}_combo_prob"
        class_col = f"{combo_id}_combo_class"
        reason_col = f"{combo_id}_combo_reason"
        if prob_col not in pred.index:
            continue
        risk = float(pred[prob_col])
        if risk < 0.35:
            priority = "candidate_for_in_vitro_validation"
        elif risk < 0.65:
            priority = "conditional_or_second_line_candidate"
        else:
            priority = "high_failure_risk_not_prioritized"
        concentration_parts = []
        support_notes = []
        sirs = []
        support_penalty = 0.0
        for comp in components:
            ast_name = component_to_ast_name(comp)
            info = lookup.get(ast_name)
            penalty, sir, note = component_support_penalty(info)
            support_penalty += penalty
            sirs.append(sir)
            support_notes.append(f"{comp}: {note}")
            concentration_parts.append(f"{comp}: {concentration_guidance(ast_name, info)}")
        recommendation_score = min(1.0, max(0.0, risk + support_penalty))
        rows.append({
            "combo_id": combo_id,
            "combination": COMBO_LABELS.get(combo_id, combo_id),
            "component_a": components[0],
            "component_b": components[1],
            "component_a_SIR": sirs[0] if len(sirs) > 0 else "NA",
            "component_b_SIR": sirs[1] if len(sirs) > 1 else "NA",
            "failure_risk": round(risk, 4),
            "recommendation_score_lower_is_better": round(recommendation_score, 4),
            "combo_class": str(pred.get(class_col, "")),
            "research_priority": priority,
            "model_reason": str(pred.get(reason_col, "")),
            "component_support_note": " | ".join(support_notes),
            "research_combination_concentration_guidance": " | ".join(concentration_parts),
            "limitation": "Exploratory rule score only; not a FICI/checkerboard/time-kill/PK-PD or clinical efficacy result. / 仅为探索性规则评分，不等同于 FICI、棋盘法、time-kill、PK/PD 或临床疗效。",
        })
    return pd.DataFrame(rows).sort_values(["recommendation_score_lower_is_better", "failure_risk", "combo_id"]).reset_index(drop=True)



def choose_best_agent_rows(agent_recs: pd.DataFrame | None) -> dict[str, Any]:
    """Select the most relevant single-agent candidates for report wording.

    This is a research/clinical-review prioritization, not a prescription. The
    selection deliberately separates (1) report-supported agents with observed S
    from (2) model-suggested agents that require MIC confirmation.
    """
    out: dict[str, Any] = {"report_supported": None, "model_suggested": None, "overall": None}
    if agent_recs is None or agent_recs.empty:
        return out
    df = agent_recs.copy()
    if "rank_score_lower_is_better" in df.columns:
        df = df.sort_values(["rank_score_lower_is_better", "agent"])
    # Prefer reported susceptible agents with a quantitative MIC for the most actionable lab-supported candidate.
    report_supported = df[df.get("observed_SIR", "") == "S"]
    if not report_supported.empty:
        out["report_supported"] = report_supported.iloc[0].to_dict()
    # Prefer low-risk model/rule candidates even if no MIC is available; these require confirmation.
    model_suggested = df[df.get("research_priority", "") == "candidate_for_review"]
    if not model_suggested.empty:
        out["model_suggested"] = model_suggested.iloc[0].to_dict()
    out["overall"] = df.iloc[0].to_dict()
    return out


def choose_best_combo_row(combo_recs: pd.DataFrame | None) -> dict[str, Any] | None:
    """Select the best-supported combination candidate for in-vitro validation.

    The selection uses the recommendation score when available. This score
    penalizes missing MICs and components reported as I/R so that a very low
    rule-based failure probability does not outrank a better report-supported
    combination without caveats.
    """
    if combo_recs is None or combo_recs.empty:
        return None
    df = combo_recs.copy()
    sort_cols = []
    if "recommendation_score_lower_is_better" in df.columns:
        sort_cols.append("recommendation_score_lower_is_better")
    if "failure_risk" in df.columns:
        sort_cols.append("failure_risk")
    sort_cols.append("combo_id")
    df = df.sort_values(sort_cols)
    non_high = df[df.get("research_priority", "") != "high_failure_risk_not_prioritized"]
    if not non_high.empty:
        return non_high.iloc[0].to_dict()
    return df.iloc[0].to_dict()


def localize_pair_text(value: Any) -> str:
    """Default identity localization used by bilingual Markdown/legacy DOCX."""
    return "" if value is None else str(value)


def localize_guidance_text(value: Any) -> str:
    """Default identity localization used by bilingual Markdown/legacy DOCX."""
    return "" if value is None else str(value)


def safe_cell(value: Any) -> str:
    if value is None:
        return ""
    try:
        if isinstance(value, float) and math.isnan(value):
            return ""
    except Exception:
        pass
    text = str(value)
    return text if len(text) <= 350 else text[:347] + "..."


def add_docx_table(document: Any, df: pd.DataFrame, columns: list[str], max_rows: int = 10) -> None:
    """Add a compact DOCX table from a dataframe."""
    if df is None or df.empty:
        document.add_paragraph("No data available / 无可用数据。")
        return
    cols = [c for c in columns if c in df.columns]
    if not cols:
        document.add_paragraph("No selected columns available / 无选定列。")
        return
    table = document.add_table(rows=1, cols=len(cols))
    table.style = "Table Grid"
    hdr = table.rows[0].cells
    for i, c in enumerate(cols):
        hdr[i].text = c
    for _, row in df.head(max_rows).iterrows():
        cells = table.add_row().cells
        for i, c in enumerate(cols):
            cells[i].text = safe_cell(row.get(c, ""))
    # Compact table font for stable GitHub/LibreOffice rendering.
    try:
        for row in table.rows:
            for cell in row.cells:
                for para in cell.paragraphs:
                    for run in para.runs:
                        run.font.name = "Noto Sans CJK SC"
                        run._element.rPr.rFonts.set(qn("w:eastAsia"), "Noto Sans CJK SC")
                        run.font.size = Pt(8)
    except Exception:
        pass


def write_docx_report(parsed: ParsedReport, genotype_df: pd.DataFrame, marker_flags: dict[str, Any], model_input: pd.DataFrame, predictions: pd.DataFrame | None, agent_recs: pd.DataFrame | None, combo_recs: pd.DataFrame | None, args: argparse.Namespace, output_path: Path) -> None:
    """Write a bilingual Word report.

    The document intentionally frames therapy output as candidate ranking for
    clinician/laboratory review and in-vitro validation. It does not provide
    patient dosing.
    """
    try:
        from docx import Document
        from docx.enum.text import WD_ALIGN_PARAGRAPH
        from docx.enum.section import WD_ORIENT
        from docx.oxml import OxmlElement
        from docx.oxml.ns import qn
        from docx.shared import Pt, Inches
    except Exception as exc:  # pragma: no cover - dependency error path
        raise RuntimeError("DOCX output requires python-docx. Install with: pip install python-docx") from exc

    def set_fonts(paragraph):
        for run in paragraph.runs:
            run.font.name = "Noto Sans CJK SC"
            run._element.rPr.rFonts.set(qn("w:eastAsia"), "Noto Sans CJK SC")
            run.font.size = Pt(10)

    doc = Document()
    section = doc.sections[0]
    section.orientation = WD_ORIENT.LANDSCAPE
    section.page_width = Inches(11.69)
    section.page_height = Inches(8.27)
    section.top_margin = Inches(0.45)
    section.bottom_margin = Inches(0.45)
    section.left_margin = Inches(0.55)
    section.right_margin = Inches(0.55)
    styles = doc.styles
    styles["Normal"].font.name = "Noto Sans CJK SC"
    styles["Normal"]._element.rPr.rFonts.set(qn("w:eastAsia"), "Noto Sans CJK SC")
    styles["Normal"].font.size = Pt(10)

    title = doc.add_heading("Bio-ab Microbiology Report Interpretation", level=0)
    title.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p = doc.add_paragraph("微生物报告 Bio-ab 解读与科研候选用药排序")
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    set_fonts(p)

    doc.add_paragraph(f"Tool version / 工具版本: {VERSION}")
    doc.add_paragraph(f"Sample ID / 样本编号: {args.sample_id}")
    doc.add_paragraph(f"Organism / 菌种: {localize_pair_text(parsed.organism)}")
    doc.add_paragraph(f"Specimen / 标本: {localize_pair_text(parsed.specimen)}")
    doc.add_paragraph(f"Country-Year / 地区-年份: {args.country}-{args.collection_year}")

    # Executive recommendation summary.
    doc.add_heading("Executive summary / 核心结论", level=1)
    ast_summary = summarize_ast(parsed.ast)
    top = genotype_df.iloc[0]
    if ast_summary["carbapenem_r"]:
        doc.add_paragraph("The extracted phenotype is consistent with carbapenem-resistant A. baumannii (CRAB) risk. / 提取药敏表型符合耐碳青霉烯鲍曼不动杆菌（CRAB）风险背景。")
    else:
        doc.add_paragraph("Carbapenem resistance is not clearly established from the extracted AST alone. / 当前提取结果未能明确确认碳青霉烯耐药。")
    doc.add_paragraph(f"Top inferred genotype / 最可能基因型: {top.get('predicted_genotype')} ({top.get('gene_state')}); posterior probability / 后验概率: {top.get('probability')}")

    best_agents = choose_best_agent_rows(agent_recs)
    best_combo = choose_best_combo_row(combo_recs)
    doc.add_heading("Most suitable candidates for review / 最适合进入审核的候选方案", level=1)
    if best_agents.get("report_supported"):
        a = best_agents["report_supported"]
        doc.add_paragraph(f"Best report-supported single agent / 报告证据最支持的单药候选: {localize_pair_text(a.get('agent_display'))} | S/I/R={a.get('observed_SIR')} | result={a.get('observed_MIC_or_result')} | reason={a.get('reason')}")
        doc.add_paragraph(f"Research concentration guidance / 科研体外浓度提示: {localize_guidance_text(a.get('research_concentration_guidance'))}")
    if best_agents.get("model_suggested"):
        a = best_agents["model_suggested"]
        doc.add_paragraph(f"Best model-suggested candidate requiring confirmation / 模型提示但需 MIC 确认的候选: {localize_pair_text(a.get('agent_display'))} | risk={a.get('model_or_rule_risk')} | priority={a.get('research_priority')}")
    if best_combo:
        doc.add_paragraph(f"Best combination candidate for in-vitro validation / 最优先进入体外联合验证的组合: {localize_pair_text(best_combo.get('combination'))} | failure risk={best_combo.get('failure_risk')} | priority={best_combo.get('research_priority')}")
        doc.add_paragraph(f"Combination concentration guidance / 联合方案体外浓度提示: {localize_guidance_text(best_combo.get('research_combination_concentration_guidance'))}")

    doc.add_heading("Extracted AST / 提取药敏结果", level=1)
    add_docx_table(doc, parsed.ast, ["antibiotic", "mic", "sir", "method"], max_rows=30)

    doc.add_heading("Phenotype-to-genotype inference / 表型反推基因型", level=1)
    doc.add_paragraph("This is Bio-ab phenotype-prior inference, not molecular confirmation. / 这是 Bio-ab 表型先验推断，不等同于分子检测确认。")
    add_docx_table(doc, genotype_df, ["gene_state", "predicted_genotype", "probability", "description"], max_rows=8)

    if predictions is not None and len(predictions):
        doc.add_heading("Model prediction / 模型预测", level=1)
        core_abs = ["imipenem", "meropenem", "ceftazidime", "ciprofloxacin", "amikacin", "ampicillin_sulbactam"]
        pred_rows = []
        for ab in core_abs:
            pcol = f"{ab}_prob"
            ccol = f"{ab}_class"
            if pcol in predictions.columns:
                pred_rows.append({"antibiotic": ab, "probability": round(float(predictions.loc[0, pcol]), 4), "class": predictions.loc[0, ccol]})
        if pred_rows:
            add_docx_table(doc, pd.DataFrame(pred_rows), ["antibiotic", "probability", "class"], max_rows=20)
        if "mdr_class" in predictions.columns:
            doc.add_paragraph(f"MDR/XDR/PDR class / 多重耐药分类: {predictions.loc[0, 'mdr_class']}")

    doc.add_heading("Candidate single agents / 候选单药排序", level=1)
    doc.add_paragraph("For research review only; not patient dosing. / 仅用于科研审核，不是患者给药剂量。")
    add_docx_table(doc, agent_recs, ["agent", "observed_SIR", "observed_MIC_or_result", "model_or_rule_risk", "research_priority"], max_rows=12)

    doc.add_heading("Candidate combinations / 候选联合方案排序", level=1)
    doc.add_paragraph("Exploratory ranking only; not checkerboard/FICI, time-kill, PK/PD, or clinical efficacy. / 仅为探索性排序，不等同于棋盘法/FICI、time-kill、PK/PD 或临床疗效。")
    add_docx_table(doc, combo_recs, ["combo_id", "failure_risk", "recommendation_score_lower_is_better", "component_a_SIR", "component_b_SIR", "research_priority"], max_rows=10)

    doc.add_heading("Safety and limitations / 安全与局限", level=1)
    doc.add_paragraph("This report must not be used as a prescription or patient-specific dosing plan. All candidate agents and combinations require clinician review, reliable MIC confirmation, local breakpoint interpretation, PK/PD assessment, and infection-specialist/pharmacy input. / 本报告不得作为处方或患者个体化给药方案。所有候选单药和联合方案均需医生审核、可靠 MIC 复核、本地断点判读、PK/PD 评估以及感染科/药学意见。")
    doc.add_paragraph("Genotype inference from AST is probabilistic and should be confirmed by PCR, WGS, AMRFinderPlus/CARD annotation, or other validated molecular methods. / 根据药敏表型反推基因型属于概率推断，应通过 PCR、WGS、AMRFinderPlus/CARD 注释或其他可靠分子方法确认。")

    # Apply fonts to all paragraphs.
    for paragraph in doc.paragraphs:
        set_fonts(paragraph)
    doc.save(output_path)


def write_language_docx_report(parsed: ParsedReport, genotype_df: pd.DataFrame, marker_flags: dict[str, Any], model_input: pd.DataFrame, predictions: pd.DataFrame | None, agent_recs: pd.DataFrame | None, combo_recs: pd.DataFrame | None, args: argparse.Namespace, output_path: Path, language: str) -> None:
    """Write a single-language Word report.

    language="zh" produces a Chinese report; language="en" produces an English
    report. The wording deliberately frames agent/combination outputs as
    candidates for clinical/laboratory review and in-vitro validation, not as
    prescriptions or patient-specific dosing.
    """
    try:
        from docx import Document
        from docx.enum.text import WD_ALIGN_PARAGRAPH
        from docx.enum.section import WD_ORIENT
        from docx.oxml.ns import qn
        from docx.shared import Pt, Inches
    except Exception as exc:  # pragma: no cover - dependency error path
        raise RuntimeError("DOCX output requires python-docx. Install with: pip install python-docx") from exc

    if language not in {"zh", "en"}:
        raise ValueError("language must be 'zh' or 'en'")

    is_zh = language == "zh"
    font_name = "Noto Sans CJK SC" if is_zh else "Arial"

    def localize_pair_text(value: Any) -> str:
        """Select the English or Chinese side from common 'English / 中文' labels."""
        text = str(value or "").strip()
        if " / " in text:
            left, right = text.split(" / ", 1)
            return right.strip() if is_zh else left.strip()
        return text

    def localize_guidance_text(value: Any) -> str:
        """Localize bilingual guidance while preserving component prefixes."""
        text = str(value or "").strip()
        if not text:
            return ""
        pieces = [p.strip() for p in text.split(" | ")]
        out_pieces: list[str] = []
        for piece in pieces:
            if " / " not in piece:
                out_pieces.append(piece)
                continue
            en, zh = piece.split(" / ", 1)
            if is_zh:
                # Preserve component name if the English segment has a prefix.
                prefix = ""
                if ":" in en:
                    candidate_prefix = en.split(":", 1)[0].strip()
                    # Preserve component prefixes such as "cefiderocol:" but do
                    # not preserve prose prefixes such as "Reported MIC:".
                    if candidate_prefix and " " not in candidate_prefix and len(candidate_prefix) <= 30:
                        prefix = candidate_prefix + ": "
                out_pieces.append((prefix + zh.strip()).strip())
            else:
                out_pieces.append(en.strip())
        return " | ".join(out_pieces)

    def set_fonts(paragraph, size: int = 10):
        for run in paragraph.runs:
            run.font.name = font_name
            try:
                run._element.rPr.rFonts.set(qn("w:eastAsia"), "Noto Sans CJK SC")
            except Exception:
                pass
            run.font.size = Pt(size)

    def add_p(text: str, bold: bool = False):
        para = doc.add_paragraph()
        run = para.add_run(text)
        run.bold = bold
        set_fonts(para)
        return para

    doc = Document()
    section = doc.sections[0]
    section.orientation = WD_ORIENT.LANDSCAPE
    section.page_width = Inches(11.69)
    section.page_height = Inches(8.27)
    section.top_margin = Inches(0.45)
    section.bottom_margin = Inches(0.45)
    section.left_margin = Inches(0.55)
    section.right_margin = Inches(0.55)
    styles = doc.styles
    styles["Normal"].font.name = font_name
    try:
        styles["Normal"]._element.rPr.rFonts.set(qn("w:eastAsia"), "Noto Sans CJK SC")
    except Exception:
        pass
    styles["Normal"].font.size = Pt(10)

    ast_summary = summarize_ast(parsed.ast)
    top = genotype_df.iloc[0]
    best_agents = choose_best_agent_rows(agent_recs)
    best_combo = choose_best_combo_row(combo_recs)

    title_text = "Bio-ab 报告解读与候选治疗审核报告" if is_zh else "Bio-ab Candidate Antimicrobial and Combination Review Report"
    subtitle = "中文独立版：药敏解读、基因型反推、候选抗生素与组合排序" if is_zh else "English standalone version: AST interpretation, genotype inference, candidate agents and combinations"
    title = doc.add_heading(title_text, level=0)
    title.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p_sub = doc.add_paragraph(subtitle)
    p_sub.alignment = WD_ALIGN_PARAGRAPH.CENTER
    set_fonts(p_sub)

    if is_zh:
        doc.add_heading("一、基本信息", level=1)
        add_p(f"工具版本：{VERSION}")
        add_p(f"样本编号：{args.sample_id}")
        add_p(f"菌种：{localize_pair_text(parsed.organism)}")
        add_p(f"标本类型：{localize_pair_text(parsed.specimen)}")
        add_p(f"地区与年份：{args.country}-{args.collection_year}")
        doc.add_heading("二、核心结论", level=1)
        if ast_summary["carbapenem_r"]:
            add_p("药敏表型提示碳青霉烯类耐药，符合 CRAB（耐碳青霉烯鲍曼不动杆菌）风险背景。")
        else:
            add_p("仅根据已提取药敏结果，碳青霉烯类耐药证据尚不充分，需要结合 MIC 和实验室判读复核。")
        add_p(f"Bio-ab 表型反推最可能基因型：{top.get('predicted_genotype')}（{top.get('gene_state')}），后验概率：{top.get('probability')}。")
        add_p("以下候选药物和组合为科研/临床审核候选，不是患者处方或给药剂量。", bold=True)

        doc.add_heading("三、最合适候选抗生素", level=1)
        if best_agents.get("report_supported"):
            a = best_agents["report_supported"]
            add_p(f"报告证据最支持的单药候选：{localize_pair_text(a.get('agent_display'))}；S/I/R={a.get('observed_SIR')}；报告结果={a.get('observed_MIC_or_result')}；理由={a.get('reason')}。")
            add_p(f"体外浓度提示：{localize_guidance_text(a.get('research_concentration_guidance'))}")
        if best_agents.get("model_suggested"):
            a = best_agents["model_suggested"]
            add_p(f"模型提示但需要补 MIC 确认的候选：{localize_pair_text(a.get('agent_display'))}；风险={a.get('model_or_rule_risk')}；优先级={a.get('research_priority')}。")

        doc.add_heading("四、最合适候选联合方案", level=1)
        if best_combo:
            add_p(f"最优先进入体外联合验证的组合：{localize_pair_text(best_combo.get('combination'))}；失败风险={best_combo.get('failure_risk')}；优先级={best_combo.get('research_priority')}。")
            add_p(f"组合体外浓度提示：{localize_guidance_text(best_combo.get('research_combination_concentration_guidance'))}")

        doc.add_heading("五、提取药敏结果", level=1)
        add_docx_table(doc, parsed.ast, ["antibiotic", "mic", "sir", "source_line"], max_rows=30)
        doc.add_heading("六、表型反推基因型", level=1)
        add_p("该结果为基于 Bio-ab 表型先验的概率推断，不等同于 PCR、WGS 或 AMRFinderPlus/CARD 分子确认。")
        add_docx_table(doc, genotype_df, ["gene_state", "predicted_genotype", "probability", "description"], max_rows=8)

        if predictions is not None and len(predictions):
            doc.add_heading("七、模型预测", level=1)
            pred_rows = []
            for ab in ["imipenem", "meropenem", "ceftazidime", "ciprofloxacin", "amikacin", "ampicillin_sulbactam"]:
                pcol = f"{ab}_prob"; ccol = f"{ab}_class"
                if pcol in predictions.columns:
                    pred_rows.append({"抗生素": ab, "耐药概率": round(float(predictions.loc[0, pcol]), 4), "模型判读": predictions.loc[0, ccol]})
            if pred_rows:
                add_docx_table(doc, pd.DataFrame(pred_rows), ["抗生素", "耐药概率", "模型判读"], max_rows=20)
            if "mdr_class" in predictions.columns:
                add_p(f"模型多重耐药分类：{predictions.loc[0, 'mdr_class']}。该分类仅基于模型支持药物集合，不能等同于临床完整 PDR 确认。")

        doc.add_heading("八、候选单药排序", level=1)
        add_docx_table(doc, agent_recs, ["agent_display", "observed_SIR", "observed_MIC_or_result", "model_or_rule_risk", "research_priority", "reason"], max_rows=12)
        doc.add_heading("九、候选联合方案排序", level=1)
        add_docx_table(doc, combo_recs, ["combination", "failure_risk", "recommendation_score_lower_is_better", "component_a_SIR", "component_b_SIR", "research_priority"], max_rows=10)
        doc.add_heading("十、安全声明", level=1)
        add_p("本报告不得作为处方或患者个体化给药方案。所有候选单药和联合方案均需医生审核、可靠 MIC 复核、本地断点判读、PK/PD 评估以及感染科/药学意见。")
        add_p("照片 OCR 可能识别错误；正式使用前必须人工核对药物名称、MIC 和 S/I/R 判读。")
    else:
        doc.add_heading("1. Basic information", level=1)
        add_p(f"Tool version: {VERSION}")
        add_p(f"Sample ID: {args.sample_id}")
        add_p(f"Organism: {localize_pair_text(parsed.organism)}")
        add_p(f"Specimen: {localize_pair_text(parsed.specimen)}")
        add_p(f"Country and year: {args.country}-{args.collection_year}")
        doc.add_heading("2. Executive summary", level=1)
        if ast_summary["carbapenem_r"]:
            add_p("The extracted phenotype is consistent with carbapenem-resistant A. baumannii (CRAB) risk.")
        else:
            add_p("Carbapenem resistance is not clearly established from the extracted AST alone and should be reviewed against validated MIC and laboratory interpretation.")
        add_p(f"Top Bio-ab phenotype-inferred genotype: {top.get('predicted_genotype')} ({top.get('gene_state')}); posterior probability: {top.get('probability')}.")
        add_p("The candidates below are for research/clinical review and in-vitro validation only; they are not prescriptions or patient dosing recommendations.", bold=True)

        doc.add_heading("3. Most suitable candidate antimicrobial agent", level=1)
        if best_agents.get("report_supported"):
            a = best_agents["report_supported"]
            add_p(f"Best report-supported single-agent candidate: {localize_pair_text(a.get('agent_display'))}; S/I/R={a.get('observed_SIR')}; reported result={a.get('observed_MIC_or_result')}; reason={a.get('reason')}.")
            add_p(f"In-vitro concentration guidance: {localize_guidance_text(a.get('research_concentration_guidance'))}")
        if best_agents.get("model_suggested"):
            a = best_agents["model_suggested"]
            add_p(f"Best model-suggested candidate requiring MIC confirmation: {localize_pair_text(a.get('agent_display'))}; risk={a.get('model_or_rule_risk')}; priority={a.get('research_priority')}.")

        doc.add_heading("4. Most suitable candidate combination", level=1)
        if best_combo:
            add_p(f"Best combination candidate for in-vitro validation: {localize_pair_text(best_combo.get('combination'))}; failure risk={best_combo.get('failure_risk')}; priority={best_combo.get('research_priority')}.")
            add_p(f"Combination in-vitro concentration guidance: {localize_guidance_text(best_combo.get('research_combination_concentration_guidance'))}")

        doc.add_heading("5. Extracted AST", level=1)
        add_docx_table(doc, parsed.ast, ["antibiotic", "mic", "sir", "source_line"], max_rows=30)
        doc.add_heading("6. Phenotype-to-genotype inference", level=1)
        add_p("This is Bio-ab phenotype-prior inference, not PCR, WGS, AMRFinderPlus/CARD, or other molecular confirmation.")
        add_docx_table(doc, genotype_df, ["gene_state", "predicted_genotype", "probability", "description"], max_rows=8)

        if predictions is not None and len(predictions):
            doc.add_heading("7. Model prediction", level=1)
            pred_rows = []
            for ab in ["imipenem", "meropenem", "ceftazidime", "ciprofloxacin", "amikacin", "ampicillin_sulbactam"]:
                pcol = f"{ab}_prob"; ccol = f"{ab}_class"
                if pcol in predictions.columns:
                    pred_rows.append({"antibiotic": ab, "resistance_probability": round(float(predictions.loc[0, pcol]), 4), "model_class": predictions.loc[0, ccol]})
            if pred_rows:
                add_docx_table(doc, pd.DataFrame(pred_rows), ["antibiotic", "resistance_probability", "model_class"], max_rows=20)
            if "mdr_class" in predictions.columns:
                add_p(f"Model MDR/XDR/PDR class: {predictions.loc[0, 'mdr_class']}. This classification is based on the model-supported drug set and is not a full clinical PDR confirmation.")

        doc.add_heading("8. Candidate single-agent ranking", level=1)
        add_docx_table(doc, agent_recs, ["agent_display", "observed_SIR", "observed_MIC_or_result", "model_or_rule_risk", "research_priority", "reason"], max_rows=12)
        doc.add_heading("9. Candidate combination ranking", level=1)
        add_docx_table(doc, combo_recs, ["combination", "failure_risk", "recommendation_score_lower_is_better", "component_a_SIR", "component_b_SIR", "research_priority"], max_rows=10)
        doc.add_heading("10. Safety statement", level=1)
        add_p("This report must not be used as a prescription or patient-specific dosing plan. All candidate agents and combinations require clinician review, validated MIC confirmation, local breakpoint interpretation, PK/PD assessment, and infectious-disease/pharmacy input.")
        add_p("Image OCR may introduce recognition errors; drug names, MIC values, and S/I/R calls must be manually checked before use.")

    for paragraph in doc.paragraphs:
        set_fonts(paragraph)
    doc.save(output_path)

def report_markdown(parsed: ParsedReport, genotype_df: pd.DataFrame, marker_flags: dict[str, Any], model_input: pd.DataFrame, predictions: pd.DataFrame | None, agent_recs: pd.DataFrame | None, combo_recs: pd.DataFrame | None, args: argparse.Namespace) -> str:
    ast_summary = summarize_ast(parsed.ast)
    top = genotype_df.iloc[0]
    lines: list[str] = []
    lines.append(f"# Bio-ab Microbiology Report Interpretation / Bio-ab 微生物报告解读")
    lines.append("")
    lines.append(f"**Tool version:** {VERSION}")
    lines.append(f"**Sample ID / 样本编号:** {args.sample_id}")
    lines.append(f"**Organism / 菌种:** {localize_pair_text(parsed.organism)}")
    lines.append(f"**Specimen / 标本:** {localize_pair_text(parsed.specimen)}")
    lines.append(f"**Country / 地区:** {args.country}")
    lines.append(f"**Year / 年份:** {args.collection_year}")
    lines.append("")

    lines.append("## 1. AST extraction / 药敏结果提取")
    lines.append("")
    lines.append(f"Detected AST rows / 识别药敏条目数: **{ast_summary['n_ast']}**")
    lines.append(f"S/I/R counts / 敏感性计数: `{ast_summary['sir_counts']}`")
    if ast_summary["carbapenem_r"]:
        lines.append("- **中文:** 药敏表型提示碳青霉烯类耐药，符合 CRAB 风险背景。")
        lines.append("- **English:** The AST phenotype suggests carbapenem resistance, consistent with a CRAB-risk background.")
    else:
        lines.append("- **中文:** 药敏表型未明确提示双碳青霉烯耐药；仍需结合 MIC 和实验室判读复核。")
        lines.append("- **English:** Carbapenem resistance is not clearly established from the extracted AST alone; MIC and laboratory interpretation should be reviewed.")
    lines.append("")
    lines.append(parsed.ast[["antibiotic", "mic", "sir"]].to_markdown(index=False))
    lines.append("")

    lines.append("## 2. Phenotype-to-genotype inference / 根据药敏表型反推可能基因型")
    lines.append("")
    lines.append("This module uses Bio-ab gene-state R/S rates as phenotype priors. It is not molecular confirmation. / 本模块使用 Bio-ab gene-state 的 R/S 分层比例作为表型先验，不等同于分子检测确认。")
    lines.append("")
    lines.append(f"**Top inferred genotype / 最可能基因型:** `{top['predicted_genotype']}`")
    lines.append(f"**Inferred gene state / 推断 gene state:** `{top['gene_state']}`")
    lines.append(f"**Posterior probability / 后验概率:** `{top['probability']}`")
    lines.append(f"**Evidence used / 使用证据:** `{top['evidence_used']}`")
    lines.append("")
    lines.append(genotype_df.head(6)[["gene_state", "predicted_genotype", "probability", "description"]].to_markdown(index=False))
    lines.append("")

    best_agents = choose_best_agent_rows(agent_recs)
    best_combo = choose_best_combo_row(combo_recs)
    lines.append("## 3. Most suitable candidates for review / 最适合进入审核的候选方案")
    lines.append("")
    lines.append("These are research/clinical-review candidates, not prescriptions or patient dosing. / 以下为科研或临床审核候选，不是处方或患者给药剂量。")
    lines.append("")
    if best_agents.get("report_supported"):
        a = best_agents["report_supported"]
        lines.append(f"- **Best report-supported single agent / 报告证据最支持的单药候选:** {localize_pair_text(a.get('agent_display'))} | S/I/R={a.get('observed_SIR')} | result={a.get('observed_MIC_or_result')} | reason={a.get('reason')}")
        lines.append(f"  - **Research concentration guidance / 科研体外浓度提示:** {localize_guidance_text(a.get('research_concentration_guidance'))}")
    if best_agents.get("model_suggested"):
        a = best_agents["model_suggested"]
        lines.append(f"- **Best model-suggested candidate requiring MIC confirmation / 模型提示但需 MIC 确认的候选:** {localize_pair_text(a.get('agent_display'))} | risk={a.get('model_or_rule_risk')} | priority={a.get('research_priority')}")
    if best_combo:
        lines.append(f"- **Best combination candidate for in-vitro validation / 最优先进入体外联合验证的组合:** {localize_pair_text(best_combo.get('combination'))} | failure risk={best_combo.get('failure_risk')} | priority={best_combo.get('research_priority')}")
        lines.append(f"  - **Combination concentration guidance / 联合方案体外浓度提示:** {localize_guidance_text(best_combo.get('research_combination_concentration_guidance'))}")
    lines.append("")

    lines.append("## 4. Additional phenotype marker inference / 其他耐药机制提示")
    lines.append("")
    marker_table = pd.DataFrame([{"marker": k, "inferred": v} for k, v in marker_flags.items()])
    lines.append(marker_table.to_markdown(index=False))
    lines.append("")

    if predictions is not None:
        lines.append("## 5. Model-based AMR prediction / 模型预测解读")
        lines.append("")
        core_abs = ["imipenem", "meropenem", "ceftazidime", "ciprofloxacin", "amikacin", "ampicillin_sulbactam"]
        pred_rows = []
        for ab in core_abs:
            pcol = f"{ab}_prob"
            ccol = f"{ab}_class"
            if pcol in predictions.columns:
                pred_rows.append({"antibiotic": ab, "probability": float(predictions.loc[0, pcol]), "class": predictions.loc[0, ccol]})
        if pred_rows:
            lines.append(pd.DataFrame(pred_rows).to_markdown(index=False))
        if "mdr_class" in predictions.columns:
            lines.append("")
            lines.append(f"**MDR/XDR/PDR class / 多重耐药分类:** `{predictions.loc[0, 'mdr_class']}`")
        if "interpretation_note" in predictions.columns:
            lines.append(f"**Model note / 模型解释:** {predictions.loc[0, 'interpretation_note']}")
        lines.append("")

        # New-agent concise summary
        new_cols = [c for c in predictions.columns if c.endswith("_rule_class")]
        if new_cols:
            lines.append("## 6. New/secondary agent exploratory scoring / 新型或二线药物探索性评分")
            lines.append("")
            new_rows = []
            for c in new_cols:
                agent = c.replace("_rule_class", "")
                prob_col = f"{agent}_rule_prob"
                new_rows.append({"agent": agent, "risk_probability": predictions.loc[0, prob_col] if prob_col in predictions.columns else "", "risk_class": predictions.loc[0, c]})
            lines.append(pd.DataFrame(new_rows).to_markdown(index=False))
            lines.append("")

        combo_cols = [c for c in predictions.columns if c.endswith("_combo_class")]
        if combo_cols:
            lines.append("## 7. Combination-therapy exploratory scoring / 联合用药探索性评分")
            lines.append("")
            combo_rows = []
            for c in combo_cols:
                combo = c.replace("_combo_class", "")
                prob_col = f"{combo}_combo_prob"
                combo_rows.append({"combination": combo, "failure_risk_probability": predictions.loc[0, prob_col] if prob_col in predictions.columns else "", "risk_class": predictions.loc[0, c]})
            lines.append(pd.DataFrame(combo_rows).to_markdown(index=False))
            lines.append("")

    if agent_recs is not None and len(agent_recs):
        lines.append("## 8. Research candidate agents and concentration guidance / 科研候选用药及体外浓度提示")
        lines.append("")
        lines.append("**Important:** This section ranks candidates for review and in-vitro validation only. It does not provide patient dosing. / **重要：**本节仅用于科研筛选和体外验证排序，不提供患者给药剂量。")
        lines.append("")
        show_cols = ["agent_display", "observed_SIR", "observed_MIC_or_result", "model_or_rule_risk", "research_priority", "reason"]
        lines.append(agent_recs.head(10)[show_cols].to_markdown(index=False))
        lines.append("")
        lines.append("**Concentration rule / 浓度规则:** when a quantitative MIC is available, it is treated as 1×MIC for research-only in-vitro validation; optional bracketing concentrations such as 0.25×, 0.5×, 1×, and 2×MIC may be considered under local laboratory SOP. This must not be interpreted as a clinical dosing recommendation. / 若有定量 MIC，可作为科研体外验证的 1×MIC；可在实验室 SOP 下考虑 0.25×、0.5×、1×、2×MIC 梯度。不得解释为临床剂量。")
        lines.append("")

    if combo_recs is not None and len(combo_recs):
        lines.append("## 9. Research combination candidates and concentration guidance / 科研候选联合方案及体外浓度提示")
        lines.append("")
        lines.append("The combination layer is exploratory and marker-adjusted. It is not a checkerboard/FICI, time-kill, PK/PD, or clinical outcome model. / 联合用药层为探索性标记校正规则模型，不等同于棋盘法/FICI、time-kill、PK/PD 或临床结局模型。")
        lines.append("")
        show_cols = ["combination", "failure_risk", "recommendation_score_lower_is_better", "component_a_SIR", "component_b_SIR", "research_priority", "combo_class"]
        lines.append(combo_recs.head(8)[show_cols].to_markdown(index=False))
        lines.append("")
        lines.append("For in-vitro combination testing, each component should be anchored to its validated MIC where available. If MIC is missing or only a disk/K-B result is available, obtain a quantitative MIC before concentration design. / 体外联合验证应优先以各组分可靠 MIC 为基准；如缺少 MIC 或只有 K-B 结果，应先取得定量 MIC 后再设计浓度。")
        lines.append("")

    lines.append("## 10. Caution / 注意事项")
    lines.append("")
    lines.append("- **中文:** 本报告为研究性解释和候选方案排序，不能替代实验室药敏试验、碳青霉烯酶检测、临床断点判读、感染科/药学会诊或医生判断。")
    lines.append("- **English:** This is a research-use interpretation. It does not replace phenotypic AST, carbapenemase testing, breakpoint interpretation, infectious-disease/pharmacy review, or clinician judgment.")
    lines.append("- **中文:** 照片 OCR 可能识别错误；正式使用前应人工核对药物、MIC 和 S/I/R 结果。")
    lines.append("- **English:** OCR may introduce recognition errors; drug names, MIC values, and S/I/R calls must be manually checked before use.")
    lines.append("")
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser(
        description=f"Bio-ab microbiology report interpreter v{VERSION} | 照片/报告识别 + 中英文解读 + 表型反推基因型",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  python interpret_microbiology_report.py --text-file sample_report_text.txt --output-prefix report_demo
  python interpret_microbiology_report.py --image report.jpg --country China --collection-year 2026 --output-prefix report_photo
  python interpret_microbiology_report.py --ast-csv ast.csv --text-file report_text.txt --output-prefix report_ast

Optional OCR requires: pip install -r requirements-ocr.txt plus a system Tesseract installation.
        """,
    )
    parser.add_argument("--image", help="Path to report screenshot/photo for optional OCR")
    parser.add_argument("--text", help="Paste report text directly")
    parser.add_argument("--text-file", help="Plain-text report/OCR file")
    parser.add_argument("--ast-csv", help="Optional AST CSV with antibiotic and sir/result columns")
    parser.add_argument("--output-prefix", default="microbiology_report_interpretation", help="Output prefix")
    parser.add_argument("--sample-id", default="REPORT_0001", help="Sample ID for generated model input")
    parser.add_argument("--organism", default="Acinetobacter baumannii", help="Default organism if not detected")
    parser.add_argument("--country", default="China", help="Country metadata for prediction model")
    parser.add_argument("--collection-year", type=int, default=2026, help="Collection year metadata")
    parser.add_argument("--host", default="human", help="Host metadata")
    parser.add_argument("--intermediate-as", choices=["resistant", "susceptible", "unknown"], default="resistant", help="How to treat I in phenotype-to-genotype inference")
    parser.add_argument("--reference-dir", default="./reference", help="Bio-ab reference table directory")
    parser.add_argument("--models-dir", default="./models", help="Model directory")
    parser.add_argument("--model", default="v2_imputed", choices=["v2_imputed", "v2_meta"], help="Prediction model version")
    parser.add_argument("--threshold", type=float, default=0.5, help="Resistance threshold")
    parser.add_argument("--bioab-weight", type=float, default=0.25, help="Bio-ab contextual calibration weight")
    parser.add_argument("--no-model", action="store_true", help="Only parse AST and infer genotype; do not run predict_amr")
    parser.add_argument("--docx-mode", choices=["split", "bilingual", "all", "none"], default="split", help="Word report mode: split generates separate Chinese and English DOCX reports; bilingual keeps the legacy single bilingual report; all writes all three; none disables DOCX output")
    parser.add_argument("--no-docx-report", action="store_true", help="Deprecated alias for --docx-mode none")
    parser.add_argument("--version", action="version", version=f"%(prog)s {VERSION}")
    args = parser.parse_args()

    if not args.image and not args.text and not args.text_file and not args.ast_csv:
        parser.error("Provide at least one of --image, --text, --text-file, or --ast-csv")
    out_prefix = Path(args.output_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    parsed = parse_report(args)
    ref_dir = Path(args.reference_dir)
    genotype_df = infer_gene_state_from_ast(parsed.ast, ref_dir, args.intermediate_as)
    marker_flags = phenotype_marker_inference(parsed.ast)
    model_input = build_model_input(parsed, genotype_df, marker_flags, args)

    ast_csv = out_prefix.with_name(out_prefix.name + "_extracted_ast.csv")
    genotype_csv = out_prefix.with_name(out_prefix.name + "_genotype_inference.csv")
    model_input_csv = out_prefix.with_name(out_prefix.name + "_model_input.csv")
    pred_csv = out_prefix.with_name(out_prefix.name + "_predictions.csv")
    agent_rec_csv = out_prefix.with_name(out_prefix.name + "_agent_recommendations.csv")
    combo_rec_csv = out_prefix.with_name(out_prefix.name + "_combo_recommendations.csv")
    report_md = out_prefix.with_name(out_prefix.name + "_bilingual_report.md")
    report_docx = out_prefix.with_name(out_prefix.name + "_bilingual_report.docx")
    report_zh_docx = out_prefix.with_name(out_prefix.name + "_chinese_report.docx")
    report_en_docx = out_prefix.with_name(out_prefix.name + "_english_report.docx")
    raw_txt = out_prefix.with_name(out_prefix.name + "_ocr_or_input_text.txt")

    parsed.ast.to_csv(ast_csv, index=False)
    genotype_df.to_csv(genotype_csv, index=False)
    model_input.to_csv(model_input_csv, index=False)
    raw_txt.write_text(parsed.raw_text, encoding="utf-8")

    predictions = None
    if not args.no_model:
        predictions = run_amr_model(model_input_csv, pred_csv, args)

    agent_recs = build_agent_recommendations(parsed.ast, predictions)
    combo_recs = build_combo_recommendations(parsed.ast, predictions)
    agent_recs.to_csv(agent_rec_csv, index=False)
    combo_recs.to_csv(combo_rec_csv, index=False)

    md = report_markdown(parsed, genotype_df, marker_flags, model_input, predictions, agent_recs, combo_recs, args)
    report_md.write_text(md, encoding="utf-8")
    docx_mode = "none" if args.no_docx_report else args.docx_mode
    if docx_mode in {"split", "all"}:
        write_language_docx_report(parsed, genotype_df, marker_flags, model_input, predictions, agent_recs, combo_recs, args, report_zh_docx, language="zh")
        write_language_docx_report(parsed, genotype_df, marker_flags, model_input, predictions, agent_recs, combo_recs, args, report_en_docx, language="en")
    if docx_mode in {"bilingual", "all"}:
        write_docx_report(parsed, genotype_df, marker_flags, model_input, predictions, agent_recs, combo_recs, args, report_docx)

    print("[INFO] Microbiology report interpretation finished.")
    print(f"[INFO] AST table:          {ast_csv}")
    print(f"[INFO] Genotype inference: {genotype_csv}")
    print(f"[INFO] Model input:        {model_input_csv}")
    if predictions is not None:
        print(f"[INFO] Model predictions:  {pred_csv}")
    print(f"[INFO] Agent candidates:   {agent_rec_csv}")
    print(f"[INFO] Combo candidates:   {combo_rec_csv}")
    print(f"[INFO] Bilingual report:   {report_md}")
    if docx_mode in {"split", "all"}:
        print(f"[INFO] Chinese Word report: {report_zh_docx}")
        print(f"[INFO] English Word report: {report_en_docx}")
    if docx_mode in {"bilingual", "all"}:
        print(f"[INFO] Bilingual Word report: {report_docx}")
    top = genotype_df.iloc[0]
    print(f"[SUMMARY] Top genotype: {top['predicted_genotype']} | gene_state={top['gene_state']} | probability={top['probability']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
