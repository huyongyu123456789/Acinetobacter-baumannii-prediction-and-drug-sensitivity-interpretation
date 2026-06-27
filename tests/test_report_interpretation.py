"""Tests for the microbiology report interpretation layer."""
from __future__ import annotations

import subprocess
from pathlib import Path

import pandas as pd

import interpret_microbiology_report as imr
from conftest import PYTHON_EXE


def test_parse_ast_from_chinese_report_text():
    text = (Path(__file__).resolve().parent.parent / "sample_report_text.txt").read_text(encoding="utf-8")
    ast = imr.parse_ast_from_text(text)
    assert len(ast) >= 8
    ast_map = dict(zip(ast["antibiotic"], ast["sir"]))
    assert ast_map["imipenem"] == "R"
    assert ast_map["meropenem"] == "R"
    assert ast_map["tigecycline"] == "S"
    assert ast_map["minocycline"] == "I"


def test_gene_state_inference_uses_bioab_priors(tool_root):
    text = (tool_root / "sample_report_text.txt").read_text(encoding="utf-8")
    ast = imr.parse_ast_from_text(text)
    posterior = imr.infer_gene_state_from_ast(ast, tool_root / "reference")
    assert {"gene_state", "probability", "predicted_genotype"}.issubset(posterior.columns)
    assert abs(float(posterior["probability"].sum()) - 1.0) < 0.01
    assert posterior.iloc[0]["predicted_genotype"] in {"OXA-23", "OXA-23+NDM", "OXA-24", "NDM", "OXA-58", "No_acquired_CP"}


def test_report_interpreter_cli_no_model(tool_root, tmp_path):
    prefix = tmp_path / "report_demo"
    cmd = [
        PYTHON_EXE,
        str(tool_root / "interpret_microbiology_report.py"),
        "--text-file",
        str(tool_root / "sample_report_text.txt"),
        "--output-prefix",
        str(prefix),
        "--no-model",
    ]
    result = subprocess.run(cmd, cwd=str(tool_root), capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stdout + result.stderr
    assert (tmp_path / "report_demo_extracted_ast.csv").exists()
    assert (tmp_path / "report_demo_genotype_inference.csv").exists()
    assert (tmp_path / "report_demo_model_input.csv").exists()
    assert (tmp_path / "report_demo_bilingual_report.md").exists()
    assert (tmp_path / "report_demo_chinese_report.docx").exists()
    assert (tmp_path / "report_demo_english_report.docx").exists()
    report = (tmp_path / "report_demo_bilingual_report.md").read_text(encoding="utf-8")
    assert "Bio-ab Microbiology Report Interpretation" in report
    assert "根据药敏表型反推可能基因型" in report


def test_research_candidate_recommendations_are_generated(tool_root):
    text = (tool_root / "sample_report_text.txt").read_text(encoding="utf-8")
    ast = imr.parse_ast_from_text(text)
    agent_recs = imr.build_agent_recommendations(ast, None)
    assert "research_concentration_guidance" in agent_recs.columns
    assert "tigecycline" in set(agent_recs["agent"])
    tgc = agent_recs.loc[agent_recs["agent"] == "tigecycline"].iloc[0]
    assert tgc["research_priority"] == "candidate_for_review"
    assert "patient dosing concentration" in tgc["research_concentration_guidance"]


def test_report_interpreter_cli_writes_recommendation_files(tool_root, tmp_path):
    prefix = tmp_path / "report_demo"
    cmd = [
        PYTHON_EXE,
        str(tool_root / "interpret_microbiology_report.py"),
        "--text-file",
        str(tool_root / "sample_report_text.txt"),
        "--output-prefix",
        str(prefix),
        "--no-model",
    ]
    result = subprocess.run(cmd, cwd=str(tool_root), capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stdout + result.stderr
    assert (tmp_path / "report_demo_agent_recommendations.csv").exists()
    assert (tmp_path / "report_demo_combo_recommendations.csv").exists()
    report = (tmp_path / "report_demo_bilingual_report.md").read_text(encoding="utf-8")
    assert "科研候选用药" in report
    assert "不可解释为临床剂量" in report or "不提供患者给药剂量" in report
