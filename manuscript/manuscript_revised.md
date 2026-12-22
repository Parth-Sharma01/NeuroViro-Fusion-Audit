# Benchmarking Network Topology, Degree-Matched Null Models, and Sequence-Based Machine Learning for Predicting Recorded Viral Interactions Among Neurodegeneration-Associated Human Proteins

**Authors:** [Author List]  
**Affiliation:** [Institution]

---

## Abstract

Host–pathogen protein–protein interaction (PPI) networks are frequently used to nominate candidate viral-targeted host genes in neurodegenerative diseases, yet apparent centrality enrichment and predictive performance can be confounded by degree bias, incomplete interaction ascertainment, and data leakage. Here, we audited and benchmarked an integrative dataset of 1,070 protein-coding genes associated with Alzheimer's disease (AD), Parkinson's disease (PD), and amyotrophic lateral sclerosis (ALS) from the Open Targets Platform alongside 1,218 recorded human–virus PPIs from EBI IntAct (1,014 SARS-CoV-2, 190 HSV-1, 13 EBV, 1 Zika; 1,015 unique human proteins), identifying **98 genes with recorded viral interactions** (118 intersecting PPIs; prevalence $= 9.16\%$) and 972 unlabeled neurodegeneration genes. Across the 1,070-node, 1,587-edge STRING human PPI network ($\text{score} \ge 0.700$), nominal enrichment for PageRank ($p = 0.011$, BH-FDR $= 0.084$), Open Targets score ($p = 0.032$, FDR $= 0.126$), and degree ($p = 0.050$, FDR $= 0.126$) did not reach $\text{FDR} < 0.05$. Under 1,000-iteration degree-matched null sampling, observed betweenness centrality (`0.000185`) did not exceed degree-matched expectations (`0.000158 ± 0.000036`, $p = 0.227$ [5 bins]; $p = 0.172$ [10 bins]), whereas PageRank showed modest nominal enrichment ($p = 0.041$ [5 bins], $p = 0.032$ [10 bins]). Removing SARS-CoV-2 records left only 204 PPIs and 9 overlapping neurodegeneration genes, demonstrating severe virus-sampling imbalance. Under 5x5 repeated stratified cross-validation with strictly out-of-fold Random Walk with Restart (`RWR_Proximity`) and 24 UniProt sequence descriptors (`1,066/1,070` sequence coverage), `RandomForest_Full` achieved ROC-AUC $= 0.663$ (PR-AUC $= 0.174$ vs. $0.092$ baseline, Brier $= 0.088$), performing comparably to the `NeuroViro_Fusion_2` soft-voting ensemble (ROC-AUC $= 0.652$, PR-AUC $= 0.173$, Nadeau–Bengio paired $p = 0.581$) while outperforming `RF_Network_Only` in ROC-AUC ($0.556$, $p = 0.029$). Collectively, this benchmark shows that sequence composition drives modest above-baseline ranking of recorded viral interactions, while degree-matched null controls and database-ascertainment limits constrain causal or cross-virus claims.

**Keywords:** Neurodegeneration; host–pathogen interaction; degree-matched null model; Random Walk with Restart; positive–unlabeled ranking; benchmark

---

## 1. Introduction

Epidemiological and molecular studies have explored potential links between viral infections (such as SARS-CoV-2, HSV-1, and EBV) and neurodegenerative disorders including Alzheimer's disease (AD), Parkinson's disease (PD), and amyotrophic lateral sclerosis (ALS). Computational network-medicine pipelines often intersect disease-gene lists with viral–host PPI databases to nominate shared host hubs. However, three methodological pitfalls frequently confound such analyses: (i) literature and study-degree bias in PPI networks, (ii) treating unrecorded interactions as confirmed biological negatives, and (iii) label leakage during network diffusion. Here, we present a reconciled, negative-control-audited benchmark separating recorded database evidence from unverified mechanistic hypotheses.

---

## 2. Materials and Methods

### 2.1 Reconciled Data Provenance and Task Definition
We retrieved 1,070 unique protein-coding genes across AD (`MONDO_0004975`), PD (`MONDO_0005180`), and ALS (`MONDO_0004976`) from Open Targets, 1,218 human–virus PPIs across 1,015 human genes from EBI IntAct, 1,587 high-confidence human PPIs ($\ge 0.700$) from STRING, and reviewed sequences for 1,066/1,070 genes from UniProt. The binary target (`is_viral_target = 1`, $n=98$, $9.16\%$) represents **recorded IntAct interaction presence** among the 1,070-gene universe; the remaining 972 genes are treated as **unlabeled** rather than confirmed non-interactors.

### 2.2 Statistical Controls and Evaluation
Centrality differences were tested via two-sided Mann–Whitney U tests with rank-biserial correlation ($r_{rb}$) and Benjamini–Hochberg FDR. Degree-matched null distributions ($B = 1,000$ iterations, stratified across 5 and 10 degree quantile bins) were evaluated using one-sided empirical $p = (1 + \sum \mathbb{I}(\text{null} \ge \text{obs})) / 1001$. Eight model/feature configurations were evaluated under 5x5 repeated stratified CV with strictly out-of-fold `RWR_Proximity` ($r=0.30$) and Nadeau–Bengio corrected paired t-tests.

---

## 3. Results

### 3.1 Centrality Comparisons, 1,000x Degree-Matched Null, and Virus Sensitivity
No centrality metric passed $\text{BH-FDR} < 0.05$ (`PageRank` $p = 0.011$, FDR $= 0.084$; `overall_score` $p = 0.032$, FDR $= 0.126$; `ppi_degree` $p = 0.050$, FDR $= 0.126$). Under 1,000x degree-matched null sampling (**Figure 2A–B**), observed betweenness (`0.000185`) did not exceed degree-matched expectations ($p = 0.227$ [5 bins], $p = 0.172$ [10 bins]), while PageRank showed nominal enrichment ($p = 0.041$ [5 bins], $p = 0.032$ [10 bins]). Removing SARS-CoV-2 left only 204 PPIs and 9 overlapping ND genes, confirming that results are dominated by SARS-CoV-2 records.

![Null Models and Effect Sizes](../figures/png/fig2_null_models_and_fdr.png)
*Figure 2. (A–B) 1,000-iteration degree-matched null distributions for betweenness and PageRank. (C) Rank-biserial effect sizes across network/disease features.*

### 3.2 Benchmark Performance and Paired Comparisons
Across 5x5 repeated CV (**Figure 1**), `RandomForest_Full` achieved ROC-AUC $= 0.663$ (PR-AUC $= 0.174$ vs. $0.092$ prevalence, Brier $= 0.088$). `NeuroViro_Fusion_2` achieved ROC-AUC $= 0.652$ (PR-AUC $= 0.173$, Brier $= 0.089$), which did not differ significantly from `RandomForest_Full` (Nadeau–Bengio $p = 0.581$) or `RF_Sequence_Only` ($0.625$, $p = 0.329$), though it exceeded `RF_Network_Only` in ROC-AUC ($0.556$, $p = 0.029$).

![Model Benchmark and Calibration](../figures/png/fig1_benchmark_and_calibration.png)
*Figure 1. (A) 5x5 CV ROC-AUC with 95% repeat CIs. (B) PR-AUC relative to 0.092 prevalence baseline. (C) Out-of-fold calibration curves.*

### 3.3 Candidate Evidence Separation
Candidates such as `GSK3B`, `RIPK1`, `GRN`, `NDUFB9`, `APP`, and `CDK1` have recorded IntAct interactions and Open Targets disease associations (`CANDIDATE_EVIDENCE_MATRIX.csv`), but their out-of-fold model scores are low (`0.060–0.096`), whereas unlabeled neighbors such as `COPG1` (`0.820`), `LRRK2` (`0.633`), and `FUS` (`0.581`) rank highly due to proximity to training-fold viral targets. Neither recorded interactions nor model ranks establish causal disease mechanisms.
