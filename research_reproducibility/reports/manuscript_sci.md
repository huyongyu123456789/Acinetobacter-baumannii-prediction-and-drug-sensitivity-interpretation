# Machine Learning Prediction of Antimicrobial Resistance in *Acinetobacter baumannii* Using Epidemiologically-Informed Gene Features

**Running title**: XGBoost AMR prediction in *A. baumannii*

**Authors**: Yongyu Hu

**Correspondence**: [author email]

**Keywords**: *Acinetobacter baumannii*; antimicrobial resistance; machine learning; XGBoost; OXA carbapenemase; genomic epidemiology

---

## Abstract

**Background**: *Acinetobacter baumannii* is a critical-priority pathogen with rapidly escalating carbapenem resistance rates globally. Machine learning approaches offer potential for rapid resistance phenotype prediction from genomic and epidemiological data.

**Objectives**: To develop and evaluate XGBoost models for predicting resistance to 10 clinically important antibiotics in *A. baumannii*, and to assess the contribution of OXA carbapenemase gene features imputed from epidemiological surveillance data.

**Methods**: We analysed 12,408 *A. baumannii* genomes from the BV-BRC database with linked antimicrobial susceptibility testing (AST) data. Three model variants were compared: v2_meta (metadata features only, n=12,408), v2_genes (metadata + observed OXA/MBL binary features, n=1,877), and v2_imputed (metadata + OXA/NDM probability features imputed from PubMLST surveillance data, n=12,408). Model performance was assessed by 5-fold stratified cross-validation AUC. Advanced analyses included OXA-proxy clonal group characterisation, MLST integration, and synergy analysis of amikacin resistance × OXA-23 co-occurrence.

**Results**: The v2_imputed model achieved a mean AUC of 0.903 across 10 antibiotics, representing a +1.5% improvement over the metadata-only model (0.888). Imipenem and meropenem prediction was most accurate (AUC=0.933 each). OXA-proxy clonal group analysis revealed that IC2-like (OXA-23+) isolates had near-universal carbapenem resistance (imipenem 98.8%), compared with 17.7% in IC1-like (no acquired OXA carbapenemase) isolates (χ²=1,105, p<10⁻²³⁸). ST2 (Pasteur scheme) accounted for 53.1% of MLST-typed isolates with an imipenem resistance rate of 72.9%. Logistic regression interaction analysis showed that amikacin resistance × OXA-23 co-occurrence had modest supra-additive effects on carbapenem resistance (imipenem OR=1.05, meropenem OR=1.24).

**Conclusions**: OXA gene probability imputation from epidemiological surveillance data is an effective feature engineering strategy that improves AMR prediction while preserving geographic representativeness. The approach is applicable to other pathogens where gene-phenotype databases are partially overlapping.

---

## Introduction

*Acinetobacter baumannii* has emerged as one of the most clinically challenging nosocomial pathogens worldwide, designated as a "critical priority" organism by the World Health Organization (WHO) [1]. The global spread of carbapenem-resistant *A. baumannii* (CRAB) is driven predominantly by the dissemination of international clone 2 (IC2), which carries OXA-23-type carbapenemases and has achieved near-pandemic distribution [2,3]. Mortality rates for CRAB bloodstream infections exceed 40% in many settings, and therapeutic options are increasingly limited to polymyxins, tigecycline, and cefiderocol [4].

Whole-genome sequencing (WGS) has transformed our understanding of *A. baumannii* epidemiology, enabling precise characterisation of resistance mechanisms, clonal lineages, and transmission networks [5]. However, translating genomic data into actionable clinical predictions remains challenging. Machine learning (ML) approaches, particularly gradient-boosted decision trees, have demonstrated strong performance for AMR prediction in several bacterial species [6,7], but their application to *A. baumannii* has been limited by the fragmented nature of available genomic databases.

A key challenge is that the two largest publicly available *A. baumannii* databases — BV-BRC (Bacterial and Viral Bioinformatics Resource Center) and PubMLST — are largely non-overlapping collections. BV-BRC contains comprehensive AST phenotype data for >12,000 isolates but lacks per-genome gene annotations for most entries. PubMLST contains curated OXA carbapenemase gene calls for >17,000 isolates but has limited AST data. Direct accession-based linking yields only ~1,737 shared genomes (14%), with severe geographic bias (38.6% USA, 1.3% China in the linked subset).

To address this limitation, we developed an **OXA gene probability imputation** approach, analogous to genotype imputation in GWAS, that assigns population-level OXA gene prevalence estimates to unlinked genomes based on their country and collection year. This approach preserves the full training dataset while incorporating biologically relevant gene information as epidemiological priors.

Here we report the development and evaluation of XGBoost models for predicting resistance to 10 antibiotics in *A. baumannii*, with a focus on the contribution of imputed OXA gene features, clonal group structure, and the interaction between aminoglycoside resistance and OXA-23 carriage.

---

## Materials and Methods

### Data Sources

**BV-BRC database**: Genome metadata and AST phenotype data were retrieved for all *A. baumannii* (taxon ID 470) entries. After deduplication (one record per genome × antibiotic, majority vote for conflicting records) and exclusion of intermediate phenotypes, 12,408 genomes with AST data for ≥1 of 10 target antibiotics were retained.

**PubMLST database**: Isolate data including OXA gene family annotations, MBL gene family annotations, Pasteur and Oxford MLST scheme designations, country, and collection year were downloaded for 17,737 *A. baumannii* isolates.

**Database linkage**: Exact accession-based linking via BioSample accession numbers (SAMN/SAME/SAMD) identified 1,737 genomes shared between BV-BRC and PubMLST (14.0% of the BV-BRC dataset). Country+year probabilistic matching was evaluated but rejected due to extreme ambiguity (median 28 possible pairings per country×year stratum; China 2019: 180 BV-BRC × 678 PubMLST = 122,040 possible pairings).

### OXA Gene Probability Imputation

For the 10,671 BV-BRC genomes without exact PubMLST links, OXA-23, OXA-58, and NDM gene probabilities were imputed using a hierarchical lookup table derived from PubMLST:

1. **Level 1** (country × year bin, n≥10): P(gene | country, year_bin), where year bins were pre-2010, 2010–2014, 2015–2019, and 2020+
2. **Level 2** (country, n≥10): P(gene | country)
3. **Level 3** (continent): P(gene | continent)
4. **Level 4** (global mean): P(gene)

For the 1,737 exactly-linked genomes, observed binary gene values (0/1) were used directly. Imputation calibration was assessed by comparing imputed probabilities against observed gene calls in the linked subset; country-level Pearson correlation for OXA-23 was r=0.694 (p=0.004).

### Feature Engineering

Three feature sets were constructed:

- **v2_meta** (36 features): country dummy variables (top 20 countries), isolation source categories (8), host categories (3), and numeric metadata (year normalised to [0,1], genome quality, GC content, genome length, contig count)
- **v2_genes** (45 features): v2_meta + 9 observed OXA/MBL binary features (OXA-23, OXA-24, OXA-51, OXA-58, OXA-143, OXA-134, NDM, IMP, VIM); restricted to 1,877 genomes with gene data
- **v2_imputed** (39 features): v2_meta + 3 imputed gene probability features (OXA23_prob, OXA58_prob, NDM_prob); applied to all 12,408 genomes

### Model Training and Evaluation

XGBoost classifiers (XGBClassifier, n_estimators=300, max_depth=6, learning_rate=0.05, subsample=0.8, colsample_bytree=0.8) were trained for each of 10 antibiotics. Model performance was assessed by 5-fold stratified cross-validation AUC-ROC. All results are reported as mean ± SD across folds.

### Advanced Analyses

**OXA-proxy clonal group analysis**: Isolates were classified into four groups based on OXA gene carriage: IC2-like (OXA-23+, OXA-58−), IC4-like (OXA-58+), IC1-like (OXA-51+, OXA-23−, OXA-58−; note: OXA-51 is intrinsic to all *A. baumannii*), and OXA-24 group (OXA-24+, OXA-23−). Resistance rates were compared by chi-square test with Benjamini-Hochberg FDR correction.

**MLST integration**: ST assignments (Pasteur scheme) from PubMLST were linked to BV-BRC genomes via BioSample accession. Resistance rates were compared across the five most prevalent STs.

**Synergy analysis**: Amikacin resistance (phenotypic proxy for aminoglycoside resistance) × OXA-23 carriage interaction was assessed using: (i) Bliss independence model with 5,000-bootstrap 95% CI; (ii) logistic regression with interaction term, with and without country adjustment. Amikacin was excluded from its own synergy prediction to avoid circularity.

### Statistical Analysis

Wilson confidence intervals were used for resistance rate estimation. Fisher's exact test with Bonferroni correction (α=0.05/30=0.00167) was applied for pairwise group comparisons. All analyses were performed in Python 3.11 using pandas, scipy, scikit-learn, and XGBoost.

---

## Results

### Dataset Characteristics

The final dataset comprised 12,408 *A. baumannii* genomes from 60 countries, collected between 1984 and 2025 (median year: 2018). The five most represented countries were China (18.9%), USA (15.3%), Thailand (5.3%), India (3.9%), and France (3.6%). Overall resistance rates ranged from 64.9% (tobramycin) to 88.6% (ciprofloxacin), reflecting the high-resistance bias of surveillance databases.

### Model Performance

The v2_imputed model achieved mean 5-fold CV AUC of 0.903 (range: 0.863–0.933), compared with 0.888 for v2_meta (range: 0.849–0.917) and 0.934 for v2_genes (range: 0.897–0.968; n=1,877 genomes). The imputed gene features improved AUC for all 10 antibiotics (mean Δ=+0.015), with the largest gains for imipenem (+0.018) and meropenem (+0.016), consistent with the direct mechanistic link between OXA-23 and carbapenem resistance (Table 1).

**Table 1. Model performance comparison (5-fold CV AUC)**

| Antibiotic | v2_meta | v2_imputed | Δ | v2_genes (n=1,877) |
|------------|---------|------------|---|---------------------|
| Ciprofloxacin | 0.906 | 0.922 | +0.016 | 0.941 |
| Ceftazidime | 0.891 | 0.906 | +0.015 | 0.911 |
| Amikacin | 0.858 | 0.870 | +0.013 | 0.920 |
| Imipenem | 0.915 | 0.933 | +0.018 | 0.968 |
| Tobramycin | 0.849 | 0.863 | +0.014 | 0.906 |
| Levofloxacin | 0.892 | 0.907 | +0.014 | 0.937 |
| Tetracycline | 0.889 | 0.903 | +0.014 | 0.947 |
| Meropenem | 0.917 | 0.933 | +0.016 | 0.963 |
| Gentamicin | 0.869 | 0.883 | +0.015 | 0.897 |
| Amp/Sulbactam | 0.899 | 0.914 | +0.015 | 0.948 |
| **Mean** | **0.888** | **0.903** | **+0.015** | **0.934** |

### Imputation Calibration

Country-level OXA-23 imputation showed moderate calibration (r=0.694, p=0.004) against observed gene calls in the 1,737 linked genomes. Systematic underestimation was observed for Middle Eastern countries (Iraq: observed 100%, predicted 28%; Saudi Arabia: observed 93%, predicted 50%), likely reflecting rapid recent OXA-23 emergence not captured in historical PubMLST data. These calibration limitations are acknowledged as a constraint of the imputation approach.

### OXA-Proxy Clonal Group Analysis

Among 1,838 genomes with exact OXA gene calls, IC2-like (OXA-23+) isolates (n=829, 45.1%) showed near-universal carbapenem resistance (imipenem 98.8%, meropenem 98.7%), compared with IC1-like isolates (n=693, 37.7%; imipenem 17.7%, meropenem 18.3%) (χ²=1,105, p<10⁻²³⁸). The OXA-24 group (n=182, 9.9%) showed intermediate carbapenem resistance (imipenem 74.7%). All 10 antibiotics showed significant resistance rate differences across clonal groups (BH-FDR < 0.05).

### MLST Analysis

Among 1,826 MLST-typed genomes, ST2 (Pasteur scheme) was the most prevalent lineage (n=969, 53.1%), with an imipenem resistance rate of 72.9%. ST1 (n=190, 10.4%) and ST3 (n=122, 6.7%) showed lower carbapenem resistance rates (35.3% and 45.1%, respectively). The higher ST2 prevalence in this dataset (53.1%) compared with the global PubMLST database (37.6%) reflects the geographic composition of the BV-BRC-linked subset (predominantly USA, Thailand, and Australia).

### Synergy Analysis

In 1,778 genomes with both amikacin phenotype and OXA-23 gene data, the Bliss independence model was uninformative due to ceiling effects (all 10 antibiotics had >80% resistance in the double-positive group). Logistic regression interaction analysis (country-adjusted) showed modest supra-additive effects of amikacin resistance × OXA-23 co-occurrence on carbapenem resistance (imipenem OR=1.05, meropenem OR=1.24) and ciprofloxacin resistance (OR=1.41). Sub-additive effects were observed for most other antibiotics (tetracycline OR=0.16, ceftazidime OR=0.32), consistent with ceiling effects rather than true pharmacological antagonism.

---

## Discussion

This study demonstrates that OXA gene probability imputation from epidemiological surveillance data is an effective strategy for improving AMR prediction in *A. baumannii* when direct genotype-phenotype database linkage is incomplete. The approach yielded consistent AUC improvements across all 10 antibiotics (+1.5% mean), with the largest gains for carbapenem prediction, where the mechanistic link between OXA-23 and resistance is most direct.

The imputation approach addresses a fundamental challenge in genomic epidemiology: the fragmentation of bacterial genome databases across multiple repositories with different submission practices. Chinese laboratories predominantly submit to NCBI/BV-BRC, while European and Australian laboratories are better represented in PubMLST, creating systematic geographic biases in any analysis restricted to linked records. By using country×year OXA prevalence as a population-level prior, we preserve geographic representativeness while incorporating gene-level information.

Our clonal group analysis confirms the dominant role of OXA-23 in carbapenem resistance, with IC2-like (OXA-23+) isolates showing 98.8% imipenem resistance compared with 17.7% in isolates lacking acquired OXA carbapenemases. This 81-percentage-point difference underscores the importance of OXA-23 screening for infection control and empirical therapy decisions. The residual 17.7% carbapenem resistance in IC1-like isolates likely reflects NDM and other non-OXA mechanisms, as well as porin loss and efflux pump upregulation.

The synergy analysis revealed important methodological considerations. The Bliss independence model was uninformative in this high-resistance dataset due to ceiling effects — a common limitation when baseline resistance rates exceed 80%. Logistic regression interaction terms provided more interpretable results, showing modest supra-additive effects for carbapenems and ciprofloxacin. These findings suggest that amikacin resistance and OXA-23 carriage co-occur in a genomic background that confers broader resistance, consistent with the co-localisation of resistance genes on mobile genetic elements in IC2 isolates.

Several limitations warrant consideration. First, all model evaluations are internal cross-validation results; external validation in independent clinical cohorts is required before clinical deployment. Second, the imputed gene features represent population-level priors rather than individual genome measurements, and calibration is poor for some countries with sparse PubMLST representation. Third, the BV-BRC database is enriched for surveillance and research isolates, resulting in resistance rates substantially higher than community-level estimates. Fourth, the v2_imputed model (AUC=0.903) falls short of the v1_full model (AUC=0.983) that used 150 gene families from DIAMOND scanning, highlighting the value of comprehensive gene annotation.

Future work should focus on: (i) external validation in prospective clinical cohorts; (ii) integration of complete AMRFinder+ gene annotations for all BV-BRC genomes; (iii) development of a real-time prediction tool for clinical decision support; and (iv) extension to other ESKAPE pathogens where similar database fragmentation challenges exist.

---

## Limitations

This study has several limitations that should be considered when interpreting the findings.

**Data representativeness and geographic bias.** The BV-BRC database is enriched for surveillance and research isolates from hospital settings, resulting in resistance rates substantially higher than community-level estimates (e.g., ciprofloxacin resistance 88.6% in this dataset versus 40–60% in population-based surveys). Geographic representation is uneven: the five most represented countries (China, USA, Thailand, India, France) account for 47% of isolates, while many regions with high CRAB burden — including sub-Saharan Africa, South Asia, and Latin America — are substantially underrepresented. This geographic imbalance limits the generalisability of country-level predictions and may inflate apparent model performance for well-represented countries. Furthermore, the PubMLST database used to derive imputation priors has a different geographic composition (predominantly European and Australian isolates in earlier years), introducing systematic temporal and geographic misalignment between the imputation source and the prediction target.

**Imputation accuracy and calibration.** The OXA gene probability imputation approach assigns population-level priors rather than individual genome measurements, which introduces inherent uncertainty. Calibration was moderate at the country level (r=0.694) but poor for several countries with sparse or temporally skewed PubMLST representation: Iraq (observed OXA-23 prevalence 100%, imputed 28%), Saudi Arabia (93% vs. 50%), and Iran (100% vs. 48%). Critically, a subgroup analysis of Chinese isolates collected in 2020–2024 (n=794) revealed that the v2_imputed model (mean AUC=0.9485) provided no meaningful improvement over the metadata-only v2_meta model (0.9494, ΔAUC=−0.0009). This null result reflects two compounding factors: (i) China is well-represented in the training data (n=2,345, 18.9%), so the `country_China` dummy variable already captures Chinese resistance patterns; and (ii) the China 2020+ OXA-23 imputed probability (0.218) substantially underestimates the actual OXA-23 prevalence in Chinese clinical isolates, causing the imputed feature to introduce noise rather than signal for this subgroup. These findings indicate that the imputation benefit is concentrated in countries with sparse training data, and that imputation accuracy must be validated before deployment in any specific geographic context.

**Absence of external validation.** All model performance metrics reported here are derived from 5-fold stratified cross-validation on the BV-BRC dataset. No independent external validation cohort was available. Cross-validation AUC estimates may be optimistic due to potential data leakage from isolates with shared genomic backgrounds (clonal isolates from the same outbreak may appear in both training and test folds). The v1_full model, which uses other antibiotic resistance phenotypes as input features, is particularly susceptible to this concern, as co-resistance patterns are highly correlated within clonal lineages. All results should therefore be considered discovery-level findings pending prospective validation in independent clinical cohorts. The gap between v2_imputed (AUC=0.903) and v1_full (AUC=0.983) highlights the substantial performance ceiling achievable with complete gene annotation, and underscores the need for comprehensive AMRFinder+ annotation of all BV-BRC genomes as a priority for future work.


## Conclusions

XGBoost models incorporating OXA gene probability features imputed from epidemiological surveillance data achieve mean AUC of 0.903 for AMR prediction in *A. baumannii*, with consistent improvements over metadata-only models across all 10 antibiotics. OXA-23 carriage is the dominant predictor of carbapenem resistance, and IC2-like (OXA-23+) isolates show near-universal carbapenem resistance. The OXA gene imputation approach offers a principled solution to the database fragmentation problem in genomic epidemiology and is applicable to other pathogens.

---

## Funding

[Funding statement]

## Transparency Declarations

**Conflicts of interest**: None declared.

**Data availability**: BV-BRC data are publicly available at https://www.bv-brc.org/. PubMLST data are available at https://pubmlst.org/organisms/acinetobacter-baumannii. Analysis code is available at [repository URL].

---

## References

1. World Health Organization. Global priority list of antibiotic-resistant bacteria to guide research, discovery, and development of new antibiotics. Geneva: WHO; 2017.

2. Diancourt L, Passet V, Nemec A, Dijkshoorn L, Brisse S. The population structure of *Acinetobacter baumannii*: expanding multiresistant clones from an ancestral susceptible genetic pool. *PLoS One*. 2010;5(4):e10034.

3. Hamidian M, Hall RM. Emergence, spread and evolution of *Acinetobacter baumannii* global clone 2. *Infect Genet Evol*. 2018;64:116-128.

4. Bassetti M, Vena A, Croxatto A, Righi E, Guery B. How to manage *Acinetobacter baumannii* infections. *Drugs Context*. 2018;7:212527.

5. Wyres KL, Holt KE. *Klebsiella pneumoniae* as a key trafficker of drug resistance genes from environmental to clinically important bacteria. *Curr Opin Microbiol*. 2018;45:131-139.

6. Moradigaravand D, Palm M, Farewell A, Mustonen V, Warringer J, Parts L. Prediction of antibiotic resistance in *Escherichia coli* from large-scale pan-genome data. *PLoS Comput Biol*. 2018;14(12):e1006258.

7. Nguyen M, Long SW, McDermott PF, et al. Using machine learning to predict antimicrobial MICs and associated genomic features for nontyphoidal *Salmonella*. *J Clin Microbiol*. 2019;57(2):e01260-18.

8. Pesesky MW, Hussain T, Wallace M, et al. Evaluation of machine learning and rules-based approaches for predicting antimicrobial resistance profiles in gram-negative bacilli from whole genome sequence data. *Front Microbiol*. 2016;7:1887.

9. Lees JA, Vehkala M, Välimäki N, et al. Sequence element enrichment analysis to determine the genetic basis of bacterial phenotypes. *Nat Commun*. 2016;7:12797.

10. Karampatakis T, Tsergouli K, Behzadi P. Carbapenem-resistant *Acinetobacter baumannii*: virulence factors, their clinical significance and the challenge of creating effective drugs. *Antibiotics (Basel)*. 2023;12(3):470.

