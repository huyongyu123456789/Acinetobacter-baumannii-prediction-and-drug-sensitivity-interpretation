# Research Therapy-Candidate and Concentration Guidance

Version 1.5.1 adds a research-only therapy-candidate layer to `interpret_microbiology_report.py`.

## Purpose

The layer converts extracted AST results, Bio-ab phenotype-to-genotype inference, new-agent rule outputs, and combination-therapy exploratory scores into:

- `*_agent_recommendations.csv`
- `*_combo_recommendations.csv`
- bilingual Markdown report sections for candidate agents and candidate combinations

## What it is

This is a research and in-vitro validation planning layer. It can help prioritize:

- which single agents deserve review based on reported S/I/R, MIC, and model/rule risk;
- which combinations deserve in-vitro follow-up;
- which component MIC values are available for designing laboratory concentration panels.

## What it is not

It is not a clinical prescribing system. It does not provide:

- patient dosing;
- dose frequency;
- infusion strategy;
- PK/PD target attainment;
- renal/hepatic dose adjustment;
- clinical efficacy prediction;
- clinical recommendations.

## Concentration logic

When a quantitative MIC is available, the tool reports it as the component's `1x MIC` reference. For research-only in-vitro validation, a local laboratory may consider bracketing concentrations such as:

```text
0.25x MIC, 0.5x MIC, 1x MIC, 2x MIC
```

under the laboratory's own SOP. This concentration guidance must not be interpreted as a patient dose.

If only a disk/K-B result is available, or if a drug has no quantitative MIC in the report, the tool reports that a validated MIC should be obtained before concentration design.

## Combination logic

Combination candidates are ranked using the existing exploratory combination scores from `predict_amr.py`. The outputs are marker-adjusted, rule-based estimates and do not represent:

- checkerboard/FICI synergy;
- time-kill synergy;
- PK/PD efficacy;
- clinical outcome prediction.

The combination concentration text anchors each component to its own validated MIC where available.

## Recommended workflow

```text
AST report/photo -> AST extraction -> phenotype-to-genotype inference -> model prediction -> single-agent candidate ranking -> combination candidate ranking -> in-vitro validation planning
```

Manual review is required before any experimental or clinical use.
