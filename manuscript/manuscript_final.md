# Benchmarking Network Topology, Degree-Matched Null Models, and Sequence-Based Machine Learning for Predicting Recorded Viral Interactions Among Neurodegeneration-Associated Human Proteins

**Parth Sharma1, Vandana Guleria1***

1School of Bioengineering and Food Technology, Shoolini University, Solan, Himachal Pradesh, India

*Corresponding author: Vandana Guleria (Shoolini University, Solan, Himachal Pradesh, India; e-mail and ORCID submitted via portal)

---

## Abstract

Host-pathogen protein-protein interaction (PPI) networks are frequently used to nominate viral-targeted host genes in neurodegenerative diseases, yet apparent centrality enrichment and predictive performance can be distorted by degree bias, incomplete interaction ascertainment, and cross-validation data leakage. We audited and benchmarked an integrative dataset comprising 1,070 protein-coding genes associated with Alzheimer's disease (AD), Parkinson's disease (PD), and amyotrophic lateral sclerosis (ALS) from the Open Targets Platform alongside 1,218 curated human-virus PPIs from EBI IntAct (1,014 SARS-CoV-2, 190 HSV-1, 13 EBV, and 1 Zika; 1,015 unique human proteins). Intersecting these datasets identified 98 neurodegeneration genes with recorded viral interactions (118 intersecting PPIs; 9.16% positive prevalence) and 972 unlabeled genes. Within the 1,070-node, 1,587-edge STRING human PPI network (score >= 0.700), nominal differences in PageRank (p = 0.011, BH-FDR = 0.089), Open Targets overall score (p = 0.032, BH-FDR = 0.126), and PPI degree (p = 0.050, BH-FDR = 0.126) did not pass an FDR < 0.05 threshold. Under 1,000-iteration degree-matched null sampling, observed betweenness centrality (0.000185) fell within degree-matched expectations (0.000158 +/- 0.000036, p = 0.227 [5 bins]; 0.000155 +/- 0.000033, p = 0.172 [10 bins]), while removing SARS-CoV-2 records left only 204 PPIs and 9 overlapping neurodegeneration genes. Across 5x5 repeated stratified cross-validation using strictly out-of-fold Random Walk with Restart (RWR) and 24 UniProt sequence descriptors (1,066/1,070 gene coverage), Random Forest achieved ROC-AUC = 0.663 (PR-AUC = 0.174 vs. 0.092 prevalence, Brier = 0.088), performing comparably to the NeuroViro-Fusion 2.0 soft-voting ensemble (ROC-AUC = 0.652, PR-AUC = 0.173, Nadeau-Bengio paired p = 0.581) and exceeding Network-Only Random Forest (0.556, p = 0.029). Leucine fraction (BH-FDR = 0.0018, permutation ROC-AUC drop = 0.0518) and serine fraction (BH-FDR = 0.0310) accounted for the primary sequence signal, and predictive performance persisted under 3-mer sequence-similarity-clustered group cross-validation (ROC-AUC = 0.676 at cosine >= 0.80; 0.673 at >= 0.70). In an external held-out virus test retrieving 206 HIV-1 human PPIs (81 human proteins) from EBI IntAct, 3 previously unlabeled neurodegeneration genes (`BICD2`, `GAK`, `HEATR1`) were recovered as HIV-1 targets and ranked above chance by `RF_Sequence_Only` (ROC-AUC = 0.778, PR-AUC = 0.014 vs. 0.003 baseline, one-sided p = 0.048) and `NeuroViro_Fusion_2` (0.735, p = 0.085), whereas `RF_Network_Only` fell below chance (0.369, p = 0.783). Sequence composition drives modest above-baseline ranking of recorded viral targets, whereas degree-matched null controls and SARS-CoV-2 sampling skew constrain causal or pan-viral claims.

Keywords: Neurodegeneration; host-pathogen interaction; degree-matched null model; Random Walk with Restart; positive-unlabeled ranking; homology-aware validation

---

## 1. Introduction

### 1.1 Viral Hypotheses Across Neurodegenerative Disorders

Epidemiological, neuropathological, and molecular studies have examined whether neurotropic and systemic viral infections contribute to the onset or progression of Alzheimer's disease (AD), Parkinson's disease (PD), and amyotrophic lateral sclerosis (ALS) (Katsoulaki et al., 2025; Ghanem, 2018; Zempel & Mandelkow, 2015; Walter & van Echten-Deckert, 2013; Lin et al., 1996; Wang & Tian, 2012). Although these three disorders affect distinct neuronal populations and clinical circuits, they converge on shared cellular vulnerabilities, including protein misfolding and aggregation, chronic microglial and astrocytic activation, mitochondrial bioenergetic failure, endolysosomal dysfunction, and blood-brain barrier breakdown (Zempel & Mandelkow, 2015; Walter & van Echten-Deckert, 2013; Bartsch et al., 2023; Ramanan & Day, 2023; Boyd et al., 2022). Viruses that access or signal across the central nervous system, such as severe acute respiratory syndrome coronavirus 2 (SARS-CoV-2), herpes simplex virus 1 (HSV-1), Epstein-Barr virus (EBV), and Zika virus, have been investigated for potential intersections with these degenerative pathways (Lin et al., 1996; Bartsch et al., 2023; Banks, 2023; Yang et al., 2026; De Vlieger et al., 2026; Su et al., 2026; Boyd et al., 2022; Proust et al., 2023; Douaud et al., 2022; Readhead et al., 2018; Bjornevik et al., 2022; Tang et al., 2016).

Experimental evidence across these pathogens remains uneven. For HSV-1, decades of targeted laboratory work have examined links to amyloid processing, tau hyperphosphorylation, and multiscale network disruption (Lin et al., 1996; Wang & Tian, 2012; Readhead et al., 2018). Longitudinal and neural progenitor studies have likewise examined EBV (Bjornevik et al., 2022) and Zika virus (Tang et al., 2016) in neurological contexts. During the COVID-19 pandemic, high-throughput affinity-purification mass spectrometry (AP-MS) screens (Gordon et al., 2020), neuroimaging cohorts (Douaud et al., 2022), and brain endothelial studies (Banks, 2023; Yang et al., 2026; De Vlieger et al., 2026; Su et al., 2026; Proust et al., 2023) rapidly expanded curated SARS-CoV-2 host interactomes and explored Toll-like receptor 2 (TLR2) neuroinflammation. Because systematic experimental screening of every host-virus protein pair across human neurons, microglia, and astrocytes is resource-intensive, computational network-medicine pipelines have become a common strategy for prioritizing candidate host proteins that bridge viral infection and neurodegenerative genetics (Frew et al., 2020; van Swieten & Heutink, 2008; Takahashi & Strittmatter, 2025; Zhou et al., 2017; Sadegh et al., 2020; Habibi et al., 2021; Barabasi et al., 2011).

### 1.2 Network-Medicine Pipelines and Prior Art

Standard network-medicine workflows intersect disease-associated host gene sets with curated human-virus protein-protein interaction (PPI) databases, embed those genes inside a human interactome, and apply graph diffusion or supervised machine learning to rank additional candidates (Frew et al., 2020; van Swieten & Heutink, 2008; Takahashi & Strittmatter, 2025; Zhou et al., 2017; Sadegh et al., 2020; Habibi et al., 2021; Kohler et al., 2008; Barabasi et al., 2011; Peng et al., 2014; Lu et al., 2017; Lee & Nam, 2018; George et al., 2019; Kaushal & Singh, 2020). Sadegh et al. (2020) developed the CoVex platform to integrate SARS-CoV-2 host interactions with human PPIs and drug-target records for host-directed repurposing. Habibi et al. (2021) evaluated topological hub properties within SARS-CoV-2 host subnetworks to nominate candidate therapeutic targets. Earlier, Kohler et al. (2008) demonstrated that Random Walk with Restart (RWR) across human PPI networks captures global topological proximity more effectively than local neighbor counting when prioritizing disease genes.

While these pipelines generate useful exploratory hypotheses, applying network intersection and RWR-based machine learning to multi-disease neurodegeneration cohorts introduces methodological pitfalls that can distort biological interpretation if left unaudited.

### 1.3 Three Recurring Methodological Hazards

Our audit of host-virus neurodegeneration pipelines identified three recurring hazards that affect both topological inference and predictive modeling.

First, curated human interactomes exhibit pronounced degree and ascertainment bias. Well-studied human proteins accumulate more interaction edges in composite databases such as STRING, and those same proteins are disproportionately represented in viral pull-down screens. Comparing network centralities between viral-targeted disease genes and remaining disease genes without degree-matched null sampling can mistake literature popularity for virus-specific bottleneck targeting. Testing multiple centrality metrics simultaneously without Benjamini-Hochberg false discovery rate (FDR) correction further inflates type I error.

Second, unrecorded host-virus pairs in databases such as EBI IntAct (Orchard et al., 2014) reflect incomplete experimental testing rather than confirmed biological non-interaction. Treating unlabeled neurodegeneration genes as confirmed negatives introduces positive-unlabeled (PU) label noise (Elkan & Noto, 2008), distorts binary classification metrics at fixed probability cutoffs (Saito & Rehmsmeier, 2015), and obscures the distinction between curated database records and model-generated hypotheses. In addition, pandemic-era SARS-CoV-2 screens (Gordon et al., 2020) can dominate pooled multi-virus tables, masking severe data sparsity for HSV-1, EBV, and Zika virus.

Third, computing RWR diffusion across the entire graph prior to cross-validation leaks held-out positive labels into training predictors. When test-fold positive genes act as diffusion seeds before splitting, their network neighbors receive artificially elevated proximity scores, inflating apparent cross-validated ROC-AUC and PR-AUC. Similarly, evaluating sequence-based classifiers under random gene splits without clustering paralogs risks leaking homologous sequence patterns across folds (Park & Marcotte, 2012).

### 1.4 Study Objectives and Explicit Hypotheses

Rather than claiming algorithmic superiority or causal viral hijacking, this study presents a reconciled, negative-control-audited benchmark across 1,070 AD, PD, and ALS genes and 1,218 recorded human-virus PPIs (Figure 1). We test four explicit hypotheses:

1. Topological Null Hypothesis: Apparent centrality differences between recorded viral targets and unlabeled neurodegeneration genes do not survive Benjamini-Hochberg FDR correction or 1,000-iteration degree-matched null sampling.
2. Virus-Composition Sensitivity Hypothesis: Pooled topological and disease-score signals depend heavily on SARS-CoV-2 interaction volume and disappear when SARS-CoV-2 records are removed.
3. Modality Contribution Hypothesis: Under strictly out-of-fold RWR and training-fold scaling, a soft-voting ensemble combining network and sequence predictors (NeuroViro-Fusion 2.0) does not outperform a standard Random Forest classifier, and ranking power is driven primarily by UniProt sequence descriptors rather than network topology.
4. Homology Robustness Hypothesis: Sequence-driven predictive performance persists when paralogous proteins are grouped together using 3-mer sequence-similarity-clustered cross-validation.

![Audited Host-Virus Neurodegeneration Evidence Framework](figures/fig1_evidence_framework.png)
**Fig. 1** Audited study workflow separating provenance-verified inputs (left), degree-matched and cross-validated statistical controls (center), and unverified cellular hypotheses for prioritized candidates (right)

---

## 2. Materials and Methods

### 2.1 Data Acquisition, Version Reconciliation, and Provenance

Disease-gene associations were retrieved from the Open Targets Platform GraphQL API v4 (Kafkas et al., 2017; Ochoa et al., 2023) for AD (`MONDO_0004975`), PD (`MONDO_0005180`), and ALS (`MONDO_0004976`). For each disorder, the top 500 ranked targets were queried and filtered to reviewed human protein-coding genes, yielding 499 genes per disorder (1,497 total disease-gene rows) and 1,070 unique human genes after deduplication (Table 1). For each unique gene, we retained `n_diseases` (1, 2, or 3) as the count of disorders in which the gene appeared and `overall_score` as the maximum Open Targets association score across AD, PD, and ALS.

During our provenance audit, we resolved numerical discrepancies between earlier drafts (93 vs. 98 intersecting genes; 1,028 vs. 1,218 PPIs; and an earlier misstatement of 1,073 viral-targeted human proteins). Recomputing all counts directly from source CSV artifacts showed that Version 1 (`virus_host_ppis_intact.csv`) contained 1,028 EBI IntAct PSICQUIC (Orchard et al., 2014) records covering SARS-CoV-2, EBV, and Zika virus, intersecting 93 of the 1,070 neurodegeneration genes (110 intersecting PPIs). Version 2 (`virus_host_ppis_expanded.csv`) added strain-level PSICQUIC queries for HSV-1 (`taxid:10298`, `10299`, and `10306`) alongside SARS-CoV-2 (`taxid:2697049`), EBV (`taxid:10376`), and Zika virus (`taxid:64320`), yielding 1,218 unique human-virus PPIs across 1,015 unique human proteins. Intersecting this expanded 1,218-PPI dataset with the 1,070-gene Open Targets universe identified 98 positive neurodegeneration genes supported by 118 intersecting PPIs (9.16% positive prevalence) and 972 unlabeled genes.

| Dataset Artifact | Source | Scope | Total Records | Unique ND Genes |
| :--- | :--- | :--- | :---: | :---: |
| `ot_neurodegen_all.csv` | Open Targets GraphQL v4 | AD, PD, ALS (top 500 each) | 1,497 | 1,070 |
| `virus_host_ppis_intact.csv` (v1) | EBI IntAct PSICQUIC | SARS-CoV-2, EBV, Zika | 1,028 | 93 |
| `virus_host_ppis_expanded.csv` (v2) | EBI IntAct PSICQUIC | SARS-CoV-2 (1,014), HSV-1 (190), EBV (13), Zika (1) | 1,218 | 98 |
| `string_nd_network.csv` | STRING API v12 (score >= 0.700) | Human PPIs among 1,070 ND genes | 1,593 raw / 1,587 undirected | 700 connected (1,070 total nodes) |
| `uniprot_sequences.csv` | UniProtKB REST (reviewed, human) | Primary amino acid sequences | 1,094 | 1,066 |

### 2.2 Positive-Unlabeled Task Definition

The prediction task is defined strictly as predicting recorded database interaction presence (`is_viral_target = 1`, n = 98) within the 1,070-gene Open Targets neurodegeneration universe. The remaining 972 genes (`is_viral_target = 0`) form an unlabeled background set whose lack of an IntAct record reflects incomplete experimental testing rather than confirmed biological non-interaction. Framing the problem as positive-unlabeled (PU) candidate ranking (Elkan & Noto, 2008) explains why threshold-free ranking metrics (ROC-AUC and PR-AUC (Saito & Rehmsmeier, 2015)) are more informative than hard binary classification at a 0.50 cutoff.

### 2.3 Human Interactome Construction and Topological Metrics

High-confidence human-human protein interactions among all 1,070 neurodegeneration genes were retrieved from STRING API v12 (Szklarczyk et al., 2023) using a combined confidence threshold >= 0.700. After removing self-loops and deduplicating symmetric undirected pairs from 1,593 raw rows, the resulting undirected graph G = (V, E) comprised 1,070 nodes (700 connected, 370 isolated within the 1,070-gene subgraph) and 1,587 edges. Because `string_nd_network.csv` contains strictly human-human edges, static graph topology carries zero viral label information.

Using NetworkX, we computed six node-level topological descriptors for every gene: PPI degree (`ppi_degree`), betweenness centrality (`betweenness`), closeness centrality (`closeness`), clustering coefficient (`clustering`), PageRank (`pagerank`, damping factor 0.85), and k-core number (`kcore`). Distributions of these six network metrics plus the two Open Targets metrics (`n_diseases` and `overall_score`) were compared between recorded viral targets (n1 = 98) and unlabeled genes (n2 = 972) using two-sided Mann-Whitney U tests. Non-parametric effect sizes were measured via rank-biserial correlation, `r = 1 - (2 * U) / (n1 * n2)`, and multiple testing across all eight metrics was controlled with the Benjamini-Hochberg FDR procedure (`fdr_bh`) (Benjamini & Hochberg, 1995).

### 2.4 Degree-Matched Null Modeling and Virus Sensitivity

To determine whether observed centrality differences exceeded expectations driven by node degree alone, we performed 1,000-iteration degree-matched null sampling at two quantile resolutions: 5 degree bins and 10 degree bins (`pandas.qcut`, duplicate edges dropped). In each iteration i = 1, ..., 1000, 98 genes were sampled without replacement from the 1,070-gene universe while matching the exact degree-bin counts of the 98 observed viral targets. One-sided empirical p-values were computed as `(1 + count(null_mean_i >= observed_mean)) / 1001` for betweenness centrality, PageRank, and clustering coefficient, achieving 0.001 tail resolution.

To quantify virus-composition sensitivity, we removed all 1,014 SARS-CoV-2 records from `virus_host_ppis_expanded.csv`, leaving 204 non-SARS-CoV-2 PPIs (190 HSV-1, 13 EBV, and 1 Zika), and repeated the two-sided Mann-Whitney U tests for `ppi_degree`, `pagerank`, `betweenness`, and `overall_score` on the remaining overlapping neurodegeneration genes.

### 2.5 Sequence Feature Engineering and Strictly Out-of-Fold RWR

Reviewed human primary amino acid sequences (`reviewed:true`, `taxid:9606`) were retrieved from UniProtKB (UniProt Consortium, 2023), covering 1,066 of the 1,070 neurodegeneration genes (99.63%; the 4 unmatched genes were imputed with zero vectors). For each protein, we computed 24 physicochemical descriptors: the 20 standard amino acid frequencies (`AA_A` through `AA_Y`), log sequence length (`log(1 + L)`), Kyte-Doolittle grand average of hydropathy (`gravy`), aromaticity (`F + W + Y` fraction), and neutral-pH net charge (`(K + R + H) - (D + E)`). Univariate differences across all 24 sequence descriptors between viral targets and unlabeled genes were tested with two-sided Mann-Whitney U tests and Benjamini-Hochberg FDR correction.

To prevent graph label leakage, `RWR_Proximity` was computed strictly inside each cross-validation training fold. Let W be the column-normalized transition matrix of the 1,070-node STRING graph (`W_ij = A_ij / deg(j)` for `deg(j) > 0`, and 0 otherwise). Inside fold k with training indices `tr_idx` and test indices `te_idx`, a binary seed mask `s` assigned `s[v] = 1` only when `v in tr_idx` and `y[v] = 1`, explicitly zeroing `s[te_idx] = 0`. Normalizing `p_0 = s / sum(s)` and iterating `p_{t+1} = (1 - c) W p_t + c p_0` with restart probability `c = 0.30` until L1 change `< 1e-6` (maximum 50 iterations) yielded leakage-free `RWR_Proximity` scores. Feature scaling (`StandardScaler`) was likewise fit exclusively on each training fold.

### 2.6 Model Benchmarking, Permutation Importance, and Homology-Clustered CV

Eight models were benchmarked across 5x5 repeated stratified cross-validation (`RepeatedStratifiedKFold`, 5 splits, 5 repeats, seed 42; 25 total folds): two single-modality Random Forest (Breiman, 2001) baselines (`RF_Network_Only` using the 9 network and disease predictors, and `RF_Sequence_Only` using the 24 UniProt descriptors) and six full-feature models using all 33 predictors (`LogisticRegression_Full`, `RandomForest_Full`, `ExtraTrees_Full`, `XGBoost_Full`, `SVM_RBF_Full`, and `NeuroViro_Fusion_2`). `NeuroViro_Fusion_2` combined `RandomForest_Full`, `ExtraTrees_Full`, and `LogisticRegression_Full` via soft probability averaging.

To account for shared training data across repeated folds, we report 5-repeat 95% confidence intervals (`mean +/- t_{0.975,4} * SD_repeats / sqrt(5)`) alongside fold-level SDs, threshold-dependent Precision, Recall, Balanced Accuracy, F1-score, and Matthews Correlation Coefficient (MCC) at cutoff 0.50, Brier scores, and 8-bin calibration curves. Pairwise model differences across the 25 folds were evaluated using the Nadeau-Bengio variance-corrected paired t-test (Nadeau & Bengio, 2003) (`Var_corr = (1/25 + n_te/n_tr) * s_d^2`, `n_te/n_tr = 0.25`). Feature contributions in `RandomForest_Full` were quantified using out-of-fold permutation importance (`scoring = "roc_auc"`, 10 permutations per fold across all 25 folds).

Finally, to test whether sequence paralogs across random folds inflated performance (Park & Marcotte, 2012), we constructed 3-mer amino acid frequency vectors for all 1,066 sequenced proteins, computed pairwise cosine similarities, and clustered proteins into homology groups at two similarity thresholds (cosine >= 0.80 and cosine >= 0.70) via connected components. We then re-evaluated `RF_Network_Only`, `RF_Sequence_Only`, `RandomForest_Full`, and `NeuroViro_Fusion_2` using 5-fold `StratifiedGroupKFold` so that homologous clusters never spanned training and test folds.

### 2.7 External Held-Out Virus Validation (HIV-1)

To evaluate cross-virus generalization on an independent neurotropic pathogen excluded from model training, we queried the EBI IntAct PSICQUIC API for HIV-1 (`taxid:11676`) human interactions (`species:11676 AND species:9606`, MITAB 2.5 format). All models (`RF_Network_Only`, `RF_Sequence_Only`, `RandomForest_Full`, and `NeuroViro_Fusion_2`) were fit on the full 1,070-gene dataset using only the original 98 SARS-CoV-2, HSV-1, EBV, and Zika labels (zero HIV-1 labels entered training or RWR seeds), and then evaluated strictly on the 972 previously unlabeled neurodegeneration genes using recorded HIV-1 interaction status (`is_ext_virus_target`) as the external ground truth. Performance was summarized via external ROC-AUC, PR-AUC against the HIV-1 prevalence baseline, and one-sided Mann-Whitney U tests.

---

## 3. Results

### 3.1 Multi-Disease Overlap and Severe Virus-Sampling Skew

Intersecting the top 500 Open Targets genes across AD, PD, and ALS yielded 1,070 unique protein-coding genes with distinct disease-sharing patterns (Table 2, Figure 2A). Single-disease genes comprised 138 AD-only genes (4 viral targets, 2.90%), 136 PD-only genes (12 viral targets, 8.82%), and 418 ALS-only genes (39 viral targets, 9.33%). Among multi-disease subsets, the AD + PD intersection contained 297 genes with 38 recorded viral targets (12.79%), the AD + ALS intersection contained 15 genes with 2 viral targets (13.33%), the PD + ALS intersection contained 17 genes with 0 viral targets (0.00%), and the three-disease AD + PD + ALS core contained 49 genes with 3 viral targets (6.12%).

Across the 1,218 curated human-virus PPIs in EBI IntAct (Table 3, Figure 2B), SARS-CoV-2 accounted for 1,014 PPIs across 911 unique human proteins (83.25% of all records), yielding 107 intersecting PPIs on 92 neurodegeneration genes. By contrast, HSV-1 contributed 190 PPIs across 171 human proteins (8 PPIs on 7 neurodegeneration genes), EBV contributed 13 PPIs across 11 human proteins (2 PPIs on 1 neurodegeneration gene, `GRN`), and Zika virus contributed 1 PPI (1 neurodegeneration gene). Curated host-virus interaction evidence in IntAct is therefore heavily skewed toward SARS-CoV-2.

| Disease Overlap Category | Total ND Genes | IntAct Viral Targets | Viral Target Percentage |
| :--- | :---: | :---: | :---: |
| AD only | 138 | 4 | 2.90% |
| PD only | 136 | 12 | 8.82% |
| ALS only | 418 | 39 | 9.33% |
| AD + PD | 297 | 38 | 12.79% |
| AD + ALS | 15 | 2 | 13.33% |
| PD + ALS | 17 | 0 | 0.00% |
| AD + PD + ALS | 49 | 3 | 6.12% |

| Virus | Total IntAct PPIs | Unique Human Proteins | Intersecting ND PPIs | Intersecting ND Genes |
| :--- | :---: | :---: | :---: | :---: |
| SARS-CoV-2 | 1,014 | 911 | 107 | 92 |
| HSV-1 | 190 | 171 | 8 | 7 |
| EBV | 13 | 11 | 2 | 1 |
| Zika | 1 | 1 | 1 | 1 |

![Multi-Disease and Virus Distribution](figures/fig2_disease_virus_landscape.png)
**Fig. 2** (A) Distribution of 1,070 Open Targets genes and 98 EBI IntAct viral targets across AD, PD, and ALS intersections. (B) Log-scale comparison of total IntAct PPIs and intersecting neurodegeneration genes across the four viruses

### 3.2 Network Centrality Comparisons and Benjamini-Hochberg FDR Correction

Two-sided Mann-Whitney U tests across the 1,070-node STRING network revealed only modest nominal differences between the 98 recorded viral targets and the 972 unlabeled neurodegeneration genes (Table 4, Figure 3C). Viral-targeted genes showed slightly higher PageRank (mean 0.001109 vs. 0.000917; median 0.001097 vs. 0.000842; rank-biserial r = -0.152; raw p = 0.011), Open Targets overall score (mean 0.391 vs. 0.349; median 0.403 vs. 0.368; r = -0.131; raw p = 0.032), and STRING PPI degree (mean 3.204 vs. 2.942; median 2.0 vs. 1.0; r = -0.117; raw p = 0.050). K-core (p = 0.080), betweenness centrality (p = 0.097), multi-disease count (p = 0.101), closeness centrality (p = 0.110), and clustering coefficient (p = 0.318) were not nominally significant. After Benjamini-Hochberg FDR correction across all eight tested features, zero metrics passed the FDR < 0.05 threshold (minimum BH-FDR = 0.089 for PageRank; 0.126 for Open Targets score, degree, k-core, betweenness, multi-disease count, and closeness; 0.318 for clustering).

| Feature | Viral Mean (Median) [n=98] | Unlabeled Mean (Median) [n=972] | Rank-Biserial r | Raw p-value | BH-FDR |
| :--- | :---: | :---: | :---: | :---: | :---: |
| PageRank | 0.001109 (0.001097) | 0.000917 (0.000842) | -0.152 | 0.011 | 0.089 |
| Open Targets Score | 0.391 (0.403) | 0.349 (0.368) | -0.131 | 0.032 | 0.126 |
| STRING PPI Degree | 3.204 (2.0) | 2.942 (1.0) | -0.117 | 0.050 | 0.126 |
| K-Core | 2.245 (2.0) | 2.239 (1.0) | -0.104 | 0.080 | 0.126 |
| Betweenness | 0.000185 (0.0) | 0.000136 (0.0) | -0.084 | 0.097 | 0.126 |
| Multi-Disease Count | 1.469 (1.0) | 1.392 (1.0) | -0.084 | 0.101 | 0.126 |
| Closeness | 0.013297 (0.016031) | 0.011721 (0.006780) | -0.096 | 0.110 | 0.126 |
| Clustering | 0.287 (0.0) | 0.268 (0.0) | -0.054 | 0.318 | 0.318 |

### 3.3 Degree-Matched Null Models and Non-SARS-CoV-2 Sensitivity

Degree-matched null sampling confirmed that apparent betweenness enrichment was explained by node degree distribution (Table 5, Figure 3A-B). Across 1,000 iterations of 5-bin degree-matched sampling, observed mean betweenness centrality (0.000185) did not exceed null expectations (0.000158 +/- 0.000036; 95th percentile = 0.000221; empirical p = 0.227). Increasing stratification to 10 degree bins produced the same result (null mean 0.000155 +/- 0.000033; 95th percentile = 0.000210; p = 0.172). Clustering coefficient was numerically lower than degree-matched expectations under both 5-bin (0.287 vs. 0.325 +/- 0.030; p = 0.898) and 10-bin (0.287 vs. 0.309 +/- 0.028; p = 0.784) controls. Only PageRank showed modest nominal enrichment above degree-matched nulls (0.001109 vs. 0.001037 +/- 0.000041, p = 0.041 [5 bins]; 0.001038 +/- 0.000038, p = 0.032 [10 bins]).

| Degree Bins | Metric | Observed Mean | Null Mean +/- SD | Null 95th Percentile | Empirical p (One-Sided) |
| :---: | :--- | :---: | :---: | :---: | :---: |
| 5 | Betweenness | 0.000185 | 0.000158 +/- 0.000036 | 0.000221 | 0.227 |
| 5 | PageRank | 0.001109 | 0.001037 +/- 0.000041 | 0.001105 | 0.041 |
| 5 | Clustering | 0.286951 | 0.324683 +/- 0.030063 | 0.375283 | 0.898 |
| 10 | Betweenness | 0.000185 | 0.000155 +/- 0.000033 | 0.000210 | 0.172 |
| 10 | PageRank | 0.001109 | 0.001038 +/- 0.000038 | 0.001101 | 0.032 |
| 10 | Clustering | 0.286951 | 0.309049 +/- 0.028336 | 0.355759 | 0.784 |

Removing all 1,014 SARS-CoV-2 records reduced the positive neurodegeneration set from 98 genes to 9 genes across 204 non-SARS-CoV-2 PPIs (Table 6). In this non-SARS-CoV-2 subset, no network or disease feature differed from the 1,061 background genes: STRING degree was 2.333 vs. 2.972 (p = 0.447), PageRank was 0.001055 vs. 0.000934 (p = 0.297), betweenness was 0.000158 vs. 0.000141 (p = 0.477), and Open Targets overall score was 0.419 vs. 0.352 (p = 0.182).

| Feature | Non-SARS-CoV-2 Mean (n=9) | Background Mean (n=1,061) | Mann-Whitney p-value |
| :--- | :---: | :---: | :---: |
| STRING PPI Degree | 2.333 | 2.972 | 0.447 |
| PageRank | 0.001055 | 0.000934 | 0.297 |
| Betweenness | 0.000158 | 0.000141 | 0.477 |
| Open Targets Overall Score | 0.419 | 0.352 | 0.182 |

![Null Models and Effect Sizes](figures/fig3_null_models_and_fdr.png)
**Fig. 3** (A-B) 1,000-iteration 5-bin degree-matched null distributions for betweenness and PageRank centrality. (C) Rank-biserial effect sizes across network and disease features (none passing BH-FDR < 0.05)

### 3.4 Cross-Validated Predictive Performance and Calibration

Across 5x5 repeated stratified cross-validation with strictly out-of-fold RWR and training-fold feature scaling (Table 7, Figure 4), `RandomForest_Full` achieved ROC-AUC = 0.663 (fold SD = 0.057, 95% repeat CI [0.656, 0.671]) and PR-AUC = 0.174 (fold SD = 0.047, 95% repeat CI [0.159, 0.189]), nearly double the 0.092 baseline prevalence. `NeuroViro_Fusion_2` achieved ROC-AUC = 0.652 ([0.636, 0.667]) and PR-AUC = 0.173 ([0.161, 0.184]), followed by `RF_Sequence_Only` (0.625 / 0.167) and `ExtraTrees_Full` (0.621 / 0.166). `RF_Network_Only` (0.556 / 0.148), `SVM_RBF_Full` (0.571 / 0.156), `LogisticRegression_Full` (0.538 / 0.147), and `XGBoost_Full` (0.488 / 0.124) performed substantially lower.

| Model | ROC-AUC (95% Repeat CI) | PR-AUC (95% Repeat CI) | Balanced Acc (0.50) | Precision / Recall (0.50) | F1 / MCC (0.50) | Brier Score |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `RandomForest_Full` | 0.663 (0.656-0.671) | 0.174 (0.159-0.189) | 0.509 | 0.146 / 0.039 | 0.060 / 0.032 | 0.088 |
| `NeuroViro_Fusion_2` | 0.652 (0.636-0.667) | 0.173 (0.161-0.184) | 0.512 | 0.167 / 0.043 | 0.067 / 0.042 | 0.089 |
| `RF_Sequence_Only` | 0.625 (0.610-0.640) | 0.167 (0.149-0.184) | 0.514 | 0.173 / 0.059 | 0.085 / 0.047 | 0.116 |
| `ExtraTrees_Full` | 0.621 (0.608-0.634) | 0.166 (0.155-0.177) | 0.512 | 0.180 / 0.043 | 0.067 / 0.045 | 0.103 |
| `SVM_RBF_Full` | 0.571 (0.559-0.583) | 0.156 (0.144-0.169) | 0.510 | 0.180 / 0.033 | 0.054 / 0.043 | 0.094 |
| `RF_Network_Only` | 0.556 (0.545-0.566) | 0.148 (0.142-0.154) | 0.534 | 0.128 / 0.219 | 0.161 / 0.054 | 0.159 |
| `LogisticRegression_Full` | 0.538 (0.521-0.556) | 0.147 (0.133-0.162) | 0.513 | 0.181 / 0.049 | 0.075 / 0.047 | 0.098 |
| `XGBoost_Full` | 0.488 (0.469-0.507) | 0.124 (0.114-0.135) | 0.507 | 0.139 / 0.033 | 0.052 / 0.027 | 0.102 |

Nadeau-Bengio variance-corrected paired t-tests across the 25 folds (Table 8) confirmed that `NeuroViro_Fusion_2` did not improve over `RandomForest_Full` (delta ROC-AUC = -0.012, p = 0.581; delta PR-AUC = -0.002, p = 0.898) or `RF_Sequence_Only` (delta ROC-AUC = +0.027, p = 0.329; delta PR-AUC = +0.006, p = 0.787). Relative to `RF_Network_Only`, `NeuroViro_Fusion_2` achieved a significant gain in ROC-AUC (+0.096, p = 0.029), whereas the PR-AUC gain (+0.025, p = 0.499) was not significant.

Out-of-fold Brier scores were lowest for `RandomForest_Full` (0.088) and `NeuroViro_Fusion_2` (0.089), compared with `RF_Sequence_Only` (0.116) and `RF_Network_Only` (0.159). Across 8 quantile bins (Figure 4C), `RandomForest_Full` predicted probabilities rose monotonically across the first seven bins (0.031 [observed positive fraction 0.015] to 0.109 [observed 0.172]) before reaching 0.250 (observed 0.157) in the top bin. Because positive prevalence is 9.16%, hard thresholding at 0.50 yielded low recall (0.033 to 0.049 for full models; F1 = 0.052 to 0.075), confirming that model outputs are suited for rank-ordered candidate prioritization rather than binary decision cutoffs.

| Paired Comparison | Delta ROC-AUC | Nadeau-Bengio p (ROC) | Delta PR-AUC | Nadeau-Bengio p (PR) |
| :--- | :---: | :---: | :---: | :---: |
| `NeuroViro_Fusion_2` vs. `RandomForest_Full` | -0.012 | 0.581 | -0.002 | 0.898 |
| `NeuroViro_Fusion_2` vs. `RF_Sequence_Only` | +0.027 | 0.329 | +0.006 | 0.787 |
| `NeuroViro_Fusion_2` vs. `RF_Network_Only` | +0.096 | 0.029 | +0.025 | 0.499 |

![Model Benchmark and Calibration](figures/fig4_benchmark_and_calibration.png)
**Fig. 4** (A) 5x5 repeated stratified CV ROC-AUC with 95% repeat confidence intervals. (B) PR-AUC relative to the 0.092 prevalence baseline. (C) Out-of-fold probability calibration curves

### 3.5 Sequence Feature Contributions and Homology-Clustered Validation

To identify which predictors drove `RandomForest_Full` performance, we evaluated out-of-fold permutation importance across all 25 CV folds alongside univariate Mann-Whitney U tests across the 24 UniProt descriptors (Table 9, Figure 5A-B). Unlike the eight network and disease metrics (none of which passed BH-FDR < 0.05), two amino acid composition descriptors passed BH-FDR < 0.05: leucine fraction (`AA_L`: viral mean 0.0864 vs. unlabeled mean 0.0993, rank-biserial r = 0.243, raw p = 7.30e-5, BH-FDR = 0.0018) and serine fraction (`AA_S`: 0.0704 vs. 0.0774, r = 0.184, p = 0.0026, BH-FDR = 0.0310). Glutamic acid (`AA_E`, p = 0.011, FDR = 0.072) and neutral-pH net charge (`net_charge`: 4.62 vs. 11.72, p = 0.012, FDR = 0.072) showed nominal trends. Consistent with these distributions, `AA_L` ranked first in 25-fold permutation importance (mean ROC-AUC drop = 0.0518 +/- 0.0297), followed by out-of-fold `RWR_Proximity` (0.0181 +/- 0.0252), `AA_T` (0.0168 +/- 0.0110), `AA_S` (0.0140 +/- 0.0101), and Open Targets `overall_score` (0.0133 +/- 0.0108), whereas `ppi_degree` (-0.0010), `betweenness` (-0.0001), and `closeness` (-0.0026) contributed negligible or negative permutation importance.

| Predictor | Category | Viral Mean vs. Unlabeled Mean | BH-FDR (Univariate) | 5x5 CV Perm. Importance (Mean +/- SD) |
| :--- | :--- | :---: | :---: | :---: |
| `AA_L` | Sequence | 0.0864 vs. 0.0993 | 0.0018 | 0.0518 +/- 0.0297 |
| `RWR_Proximity` | Network (OOF) | Out-of-fold diffusion | N/A (Fold-specific) | 0.0181 +/- 0.0252 |
| `AA_T` | Sequence | 0.0500 vs. 0.0522 | 0.1346 | 0.0168 +/- 0.0110 |
| `AA_S` | Sequence | 0.0704 vs. 0.0774 | 0.0310 | 0.0140 +/- 0.0101 |
| `overall_score` | Disease | 0.391 vs. 0.349 | 0.1259 | 0.0133 +/- 0.0108 |
| `AA_E` | Sequence | 0.0759 vs. 0.0681 | 0.0720 | 0.0130 +/- 0.0151 |
| `net_charge` | Sequence | 4.622 vs. 11.719 | 0.0720 | 0.0026 +/- 0.0066 |
| `ppi_degree` | Network | 3.204 vs. 2.942 | 0.1259 | -0.0010 +/- 0.0045 |

To verify that paralog sharing across random stratified folds did not inflate sequence-based accuracy, we clustered the 1,070 genes by 3-mer cosine similarity at thresholds of >= 0.80 (1,066 clusters, 3 multi-gene paralog clusters) and >= 0.70 (1,059 clusters, 9 multi-gene paralog clusters) and ran 5-fold `StratifiedGroupKFold` (Table 10, Figure 5C). Predictive performance remained intact under both homology-clustered splits: `RandomForest_Full` achieved ROC-AUC = 0.676 (PR-AUC = 0.180, Brier = 0.088) at cosine >= 0.80 and ROC-AUC = 0.673 (PR-AUC = 0.172, Brier = 0.089) at cosine >= 0.70, while `NeuroViro_Fusion_2` achieved 0.670 / 0.179 and 0.663 / 0.175, respectively.

| 3-mer Cosine Threshold | Clusters (Multi-Gene) | Model | Group CV ROC-AUC (Mean +/- SD) | Group CV PR-AUC (Mean +/- SD) | Brier Score |
| :---: | :---: | :--- | :---: | :---: | :---: |
| 0.80 | 1,066 (3) | `RandomForest_Full` | 0.676 +/- 0.073 | 0.180 +/- 0.059 | 0.088 |
| 0.80 | 1,066 (3) | `NeuroViro_Fusion_2` | 0.670 +/- 0.041 | 0.179 +/- 0.040 | 0.089 |
| 0.80 | 1,066 (3) | `RF_Sequence_Only` | 0.638 +/- 0.087 | 0.150 +/- 0.034 | 0.129 |
| 0.80 | 1,066 (3) | `RF_Network_Only` | 0.568 +/- 0.059 | 0.137 +/- 0.030 | 0.096 |
| 0.70 | 1,059 (9) | `RandomForest_Full` | 0.673 +/- 0.071 | 0.172 +/- 0.055 | 0.089 |
| 0.70 | 1,059 (9) | `NeuroViro_Fusion_2` | 0.663 +/- 0.073 | 0.175 +/- 0.040 | 0.089 |
| 0.70 | 1,059 (9) | `RF_Sequence_Only` | 0.649 +/- 0.066 | 0.161 +/- 0.038 | 0.129 |
| 0.70 | 1,059 (9) | `RF_Network_Only` | 0.546 +/- 0.059 | 0.138 +/- 0.030 | 0.096 |

![Feature Importance and Homology CV](figures/fig5_features_and_homology.png)
**Fig. 5** (A) Top 12 predictors ranked by 5x5 CV permutation importance in RandomForest_Full. (B) -log10(BH-FDR) significance across top UniProt sequence descriptors (red bars pass FDR < 0.05). (C) 5-fold homology-clustered StratifiedGroupKFold ROC-AUC at 3-mer cosine thresholds >= 0.80 and >= 0.70

### 3.6 External Held-Out Virus Validation (HIV-1)

Querying EBI IntAct for HIV-1 (`taxid:11676`) yielded 206 human-mapped PPIs spanning 81 unique human proteins. Intersecting those 81 proteins with the 972 previously unlabeled neurodegeneration genes identified 3 genes (`BICD2`, `GAK`, and `HEATR1`; 0.31% prevalence) with recorded HIV-1 interactions (Table 11). Evaluating models trained exclusively on the original 98 positives showed a clear modality separation: `RF_Sequence_Only` ranked the 3 held-out HIV-1 targets above unlabeled background (ROC-AUC = 0.778, PR-AUC = 0.014 vs. 0.003 baseline, one-sided Mann-Whitney p = 0.048), followed by `NeuroViro_Fusion_2` (ROC-AUC = 0.735, PR-AUC = 0.008, p = 0.085) and `RandomForest_Full` (ROC-AUC = 0.667, PR-AUC = 0.006, p = 0.167), whereas `RF_Network_Only` fell below chance (ROC-AUC = 0.369, PR-AUC = 0.003, p = 0.783). Although the small number of held-out positives (n = 3) limits statistical power, this external test independently corroborates that sequence composition carries transferable signal while static network descriptors fail to generalize to an unseen virus.

| Model (Trained on 98 Original Positives) | Unlabeled Test N | Held-Out HIV-1 Positives | External ROC-AUC | External PR-AUC (vs. 0.003) | One-Sided Mann-Whitney p |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `RF_Sequence_Only` | 972 | 3 (`BICD2`, `GAK`, `HEATR1`) | 0.778 | 0.014 | 0.048 |
| `NeuroViro_Fusion_2` | 972 | 3 (`BICD2`, `GAK`, `HEATR1`) | 0.735 | 0.008 | 0.085 |
| `RandomForest_Full` | 972 | 3 (`BICD2`, `GAK`, `HEATR1`) | 0.667 | 0.006 | 0.167 |
| `RF_Network_Only` | 972 | 3 (`BICD2`, `GAK`, `HEATR1`) | 0.369 | 0.003 | 0.783 |

### 3.7 Candidate Evidence Separation and Subcellular Context

To prevent conflating curated viral interactions with model rankings, Table 12 and Figure 6 distinguish six IntAct-recorded genes (`GSK3B`, `RIPK1`, `GRN`, `NDUFB9`, `APP`, `CDK1`) from three top-ranked unlabeled candidates (`COPG1`, `LRRK2`, `FUS`). When held out during cross-validation, all six IntAct-recorded genes received low out-of-fold `RandomForest_Full` scores (0.060 to 0.096; ranks 296 to 662), whereas unlabeled genes sharing sequence composition and local STRING proximity with training-fold positives ranked at the top (`COPG1` score = 0.820, rank 1; `LRRK2` = 0.633, rank 9; `FUS` = 0.581, rank 13).

Across subcellular compartments (Figure 6), `APP` (Selkoe & Hardy, 2016), `GSK3B` (Hooper et al., 2008), `CDK1`, `LRRK2` (Alessi & Sammler, 2018), and `FUS` (Vance et al., 2009) map to neuronal signaling and proteostasis axes; `RIPK1` (Yuan et al., 2019; Andrews, 2025) and `COPG1` map to neuroinflammatory and vesicle-trafficking pathways; `GRN` (IntAct EBV `Q69114`, `BN-LF2B`; STRING degree = 1) (Frew et al., 2020; van Swieten & Heutink, 2008; Takahashi & Strittmatter, 2025; Zhou et al., 2017; Wallings et al., 2025) maps to endolysosomal clearance; and `NDUFB9` (IntAct SARS-CoV-2 `P0DTD3`; STRING degree = 25) maps to mitochondrial Complex I bioenergetics. Neither IntAct curation nor out-of-fold model rank establishes causal viral roles in tauopathy, necroptosis, or disease progression.

| Gene | In IntAct | Recorded Viral Partner(s) | Open Targets Disease Scores | STRING Degree | OOF RF Score (Rank) |
| :--- | :---: | :--- | :--- | :---: | :---: |
| `GSK3B` | Yes | SARS-CoV-2 (`N`) | AD=0.554; PD=0.544; ALS=0.192 | 12 | 0.076 (463) |
| `RIPK1` | Yes | SARS-CoV-2 (`REP`) | AD=0.442; PD=0.440; ALS=0.088 | 8 | 0.060 (662) |
| `GRN` | Yes | EBV (`Q69114`, `BN-LF2B`) | AD=0.637; ALS=0.474; PD=0.365 | 1 | 0.078 (452) |
| `NDUFB9` | Yes | SARS-CoV-2 (`P0DTD3`) | PD=0.546; AD=0.473 | 25 | 0.063 (621) |
| `APP` | Yes | SARS-CoV-2 (`S`) | AD=0.874; ALS=0.124 | 18 | 0.096 (296) |
| `CDK1` | Yes | SARS-CoV-2 (`S`) | AD=0.526; PD=0.523 | 15 | 0.074 (490) |
| `COPG1` | No (Unlabeled) | None recorded | AD=0.465; PD=0.462 | 5 | 0.820 (1) |
| `LRRK2` | No (Unlabeled) | None recorded | PD=0.879; AD=0.369 | 10 | 0.633 (9) |
| `FUS` | No (Unlabeled) | None recorded | ALS=0.843 | 7 | 0.581 (13) |

![Cellular Localization and Evidence-Tier Separation](figures/fig6_cellular_evidence_map.png)
**Fig. 6** Subcellular context and evidence-tier separation for six EBI IntAct-recorded genes (solid borders) and three top-ranked unlabeled Open Targets candidates (dashed borders)

---

## 4. Discussion

### 4.1 Why Network Centrality Enrichment Collapses Under Null Controls

Our negative-control audit demonstrates that unadjusted centrality comparisons in host-virus neurodegeneration networks overstate topological specificity. Although PageRank (p = 0.011), Open Targets score (p = 0.032), and STRING PPI degree (p = 0.050) reach nominal significance before correction, none survive Benjamini-Hochberg FDR < 0.05 across eight tested metrics. Under 1,000-iteration degree-matched null sampling, apparent betweenness centrality enrichment disappears completely under both 5-bin (p = 0.227) and 10-bin (p = 0.172) stratification. Because heavily studied proteins naturally accumulate higher STRING degree and are more frequently assayed in viral pull-down screens, unadjusted centrality tests conflate database degree bias with preferential viral hijacking of network bottlenecks.

### 4.2 Why Sequence Composition Drives Ranking Over Ensemble Fusion

Under strictly out-of-fold RWR without test-label leakage, `NeuroViro_Fusion_2` (ROC-AUC = 0.652, PR-AUC = 0.173) does not outperform `RandomForest_Full` (0.663 / 0.174, Nadeau-Bengio p = 0.581) or `RF_Sequence_Only` (0.625 / 0.167, p = 0.329). Both full models exceed `RF_Network_Only` in ROC-AUC (0.556, p = 0.029), and permutation importance confirms that leucine (`AA_L`, BH-FDR = 0.0018) and serine (`AA_S`, BH-FDR = 0.0310) frequencies carry the strongest predictive signal, with homology-clustered `StratifiedGroupKFold` verifying that this signal is not an artifact of paralogs shared across folds (ROC-AUC = 0.676 at cosine >= 0.80; 0.673 at >= 0.70).

### 4.3 Positive-Unlabeled Interpretation and Prior-Art Context

Framing the 972 non-IntAct genes as unlabeled rather than confirmed negatives explains why `COPG1` (0.820), `LRRK2` (0.633), and `FUS` (0.581) rank highly while several IntAct-curated targets (`RIPK1`, `NDUFB9`, `GRN`) receive low out-of-fold scores when held out. High out-of-fold scores nominate unlabeled proteins whose physicochemical profiles and local neighborhoods resemble known IntAct targets, whereas low scores for `GRN` (STRING degree = 1) or `NDUFB9` illustrate that individual viral interactions can fall outside the dominant SARS-CoV-2 training profile. Compared with exploratory network platforms such as CoVex (Sadegh et al., 2020), Habibi et al. (2021), and classical RWR (Kohler et al., 2008) (Table 13), our contribution is a negative-control-audited benchmark establishing which biological and predictive claims survive strict null, homology, external-virus, and leakage controls.

| Study | Scope | Methodological Focus | Key Difference in Present Audit |
| :--- | :--- | :--- | :--- |
| Sadegh et al. (2020) (Sadegh et al., 2020) | SARS-CoV-2 host interactome | CoVex network exploration and drug repurposing | Tests AD/PD/ALS convergence with 1,000x degree-matched nulls |
| Habibi et al. (2021) (Habibi et al., 2021) | SARS-CoV-2 PPI network | Topological hub ranking for repurposing | Applies BH-FDR correction and non-SARS-CoV-2 sensitivity |
| Kohler et al. (2008) (Kohler et al., 2008) | Human PPI disease prioritization | RWR diffusion across human interactome | Enforces out-of-fold RWR, homology CV, and HIV-1 external test |
| Present Study | AD, PD, ALS + 4 training + 1 held-out virus | Negative-control-audited PU ranking benchmark | Separates recorded PPIs, OOF predictions, and hypotheses |

### 4.4 Limitations and Future Validation

Three primary limitations remain. First, cross-disease Open Targets aggregation (`overall_score` and `n_diseases`) and cross-disease STRING edges prevent clean Leave-One-Disease-Out isolation. Second, removing SARS-CoV-2 leaves only 9 overlapping neurodegeneration genes across HSV-1, EBV, and Zika, and our external HIV-1 test recovered only 3 held-out neurodegeneration targets (`BICD2`, `GAK`, `HEATR1`), so multi-database curation across BioGRID, VirHostNet, and HVint will be needed for higher-powered cross-virus evaluation. Third, experimental co-immunoprecipitation and perturbation assays in human iPSC-derived neurons and microglia are required to test whether `COPG1`, `LRRK2`, `FUS`, or IntAct-recorded candidates participate causally in neurodegenerative cascades (Boyd et al., 2022; Takahashi & Strittmatter, 2025; Zhou et al., 2017; Kafkas et al., 2017).

---

---

## Information Sharing Statement

All source datasets, scripts, audit tables, and figure-generation code supporting this study are publicly available without restriction at https://github.com/Parth-Sharma01/NeuroViro-Fusion-Audit. Primary data were obtained from public repositories: Open Targets Platform GraphQL API v4 (https://platform.opentargets.org/), EBI IntAct PSICQUIC (https://www.ebi.ac.uk/intact/), STRING API v12 (https://string-db.org/), and UniProtKB REST API (https://www.uniprot.org/).

## Acknowledgments

The authors acknowledge the public maintainers of Open Targets, EBI IntAct, STRING, and UniProtKB for providing open computational access to curated biological interaction and genetic association datasets.

## Statements and Declarations

Author Contributions: Parth Sharma conceived the audit pipeline, wrote the Python scripts, executed all statistical and cross-validation analyses, generated the figures, and drafted the manuscript. Vandana Guleria supervised the study, reviewed the methodology, and edited the manuscript. All authors read and approved the final manuscript.

Funding: No funds, grants, or other support was received for conducting this study.

Competing Interests: The authors have no relevant financial or non-financial interests to disclose.

Ethics Approval: Not applicable; this study analyzed only publicly available, non-human-identifiable molecular database records.

AI-Use Disclosure: Artificial intelligence tools were used to assist with Python scripting and copy editing; all data, statistical tests, and scientific conclusions were independently verified by the authors.

---

## References

Alessi, D. R., & Sammler, E. (2018). LRRK2 kinase in Parkinson's disease. *Science*, 360, 36-37. https://doi.org/10.1126/science.aar5683

Andrews, S. (2025). RIPK1-mediated pathways and neurotoxic reactive astrocytes in neurodegeneration: a mini review. *Neurodegenerative Diseases: Current Research*, 4. https://doi.org/10.53043/ndcr-4-002

Banks, W. A. (2023). SARS-CoV-2, the blood-brain barrier, and neuroinflammation. *Journal of Affective Disorders Reports*, 12, 100519. https://doi.org/10.1016/j.jadr.2023.100519

Barabasi, A. L., Gulbahce, N., & Loscalzo, J. (2011). Network medicine: a network-based approach to human disease. *Nature Reviews Genetics*, 12, 56-68. https://doi.org/10.1038/nrg2918

Bartsch, T., Berg, D., Heneka, M., et al. (2023). Parkinson- und Alzheimer-Erkrankung als Systemerkrankungen. *Der Nervenarzt*, 94, 875-884. https://doi.org/10.1007/s00115-023-01542-z

Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: a practical and powerful approach to multiple testing. *Journal of the Royal Statistical Society: Series B*, 57, 289-300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x

Bjornevik, K., Cortese, M., Healy, B. C., et al. (2022). Longitudinal analysis reveals high prevalence of Epstein-Barr virus associated with multiple sclerosis. *Science*, 375, 296-301. https://doi.org/10.1126/science.abj8222

Boyd, R. J., Avramopoulos, D., Jantzie, L. L., et al. (2022). Neuroinflammation represents a common theme amongst genetic and environmental risk factors for Alzheimer and Parkinson diseases. *Journal of Neuroinflammation*, 19. https://doi.org/10.1186/s12974-022-02584-x

Breiman, L. (2001). Random forests. *Machine Learning*, 45, 5-32. https://doi.org/10.1023/A:1010933404324

De Vlieger, L., Van Wonterghem, E., Van Imschoot, G., et al. (2026). Recurrent mild SARS-CoV-2 infection affects the lung-brain axis in wild type and Alzheimer's mice. *Journal of Neuroinflammation*. https://doi.org/10.1186/s12974-026-04072-y

Douaud, G., Lee, S., Alfaro-Almagro, F., et al. (2022). SARS-CoV-2 is associated with changes in brain structure in UK Biobank. *Nature*, 604, 697-707. https://doi.org/10.1038/s41586-022-04569-5

Elkan, C., & Noto, K. (2008). Learning classifiers from only positive and unlabeled data. *Proceedings of the 14th ACM SIGKDD International Conference on Knowledge Discovery and Data Mining*, 213-220. https://doi.org/10.1145/1401890.1401920

Frew, J., Baradaran-Heravi, A., Balgi, A. D., et al. (2020). Premature termination codon readthrough upregulates progranulin expression and improves lysosomal function in preclinical models of GRN deficiency. *Molecular Neurodegeneration*, 15. https://doi.org/10.1186/s13024-020-00369-5

George, G., Valiya Parambath, S., Lokappa, S. B., et al. (2019). Construction of Parkinson's disease marker-based weighted protein-protein interaction network for prioritization of co-expressed genes. *Gene*, 697, 67-77. https://doi.org/10.1016/j.gene.2019.02.026

Ghanem, D. (2018). Clinical Pathogenicis of Alzheimer and Parkinson. *Psychology and Mental Health Care*, 2, 01-01. https://doi.org/10.31579/2637-8892/020

Gordon, D. E., Jang, G. M., Bouhaddou, M., et al. (2020). A SARS-CoV-2 protein interaction map reveals targets for drug repurposing. *Nature*, 583, 459-468. https://doi.org/10.1038/s41586-020-2286-9

Habibi, M., Taheri, G., & Aghdam, R. (2021). A SARS-CoV-2 (COVID-19) biological network to find targets for drug repurposing. *Scientific Reports*, 11, 9378. https://doi.org/10.1038/s41598-021-88427-w

Hooper, C., Killick, R., & Lovestone, S. (2008). The GSK3 hypothesis of Alzheimer's disease. *Journal of Neurochemistry*, 104, 1433-1439. https://doi.org/10.1111/j.1471-4159.2007.05194.x

Kafkas, S., Dunham, I., & McEntyre, J. (2017). Literature evidence in open targets - a target validation platform. *Journal of Biomedical Semantics*, 8. https://doi.org/10.1186/s13326-017-0131-3

Katsoulaki, E., Dimopoulos, D., & Hadjipavlou-Litina, D. (2025). Multitarget Compounds Designed for Alzheimer, Parkinson, and Huntington Neurodegeneration Diseases. *Pharmaceuticals*, 18, 831. https://doi.org/10.3390/ph18060831

Kaushal, P., & Singh, S. (2020). Network-based disease gene prioritization based on protein-protein interaction networks. *Network Modeling Analysis in Health Informatics and Bioinformatics*, 9. https://doi.org/10.1007/s13721-020-00260-9

Kohler, S., Bauer, S., Horn, D., & Robinson, P. N. (2008). Walking the interactome for prioritization of candidate disease genes. *The American Journal of Human Genetics*, 82, 949-958. https://doi.org/10.1016/j.ajhg.2008.02.013

Lee, I., & Nam, H. (2018). Identification of drug-target interaction by a random walk with restart method on an interactome network. *BMC Bioinformatics*, 19. https://doi.org/10.1186/s12859-018-2199-x

Lin, W., Shang, D., & Itzhaki, R. F. (1996). Neurotropic viruses and Alzheimer disease. *Molecular and Chemical Neuropathology*, 28, 135-141. https://doi.org/10.1007/bf02815215

Lu, S., Yan, Y., Li, Z., et al. (2017). Determination of genes related to uveitis by utilization of the random walk with restart algorithm on a protein-protein interaction network. *International Journal of Molecular Sciences*, 18, 1045. https://doi.org/10.3390/ijms18051045

Nadeau, C., & Bengio, Y. (2003). Inference for the generalization error. *Machine Learning*, 52, 239-281. https://doi.org/10.1023/A:1024068626366

Ochoa, D., Hercules, A., Carmona, M., et al. (2023). The next-generation Open Targets Platform: reimagined, redesigned, rebuilt. *Nucleic Acids Research*, 51, D1353-D1359. https://doi.org/10.1093/nar/gkac1046

Orchard, S., Ammari, M., Aranda, B., et al. (2014). The MIntAct project: IntAct as a common curation platform for 11 molecular interaction databases. *Nucleic Acids Research*, 42, D358-D363. https://doi.org/10.1093/nar/gkt1115

Park, Y., & Marcotte, E. M. (2012). Flaws in evaluation schemes for pair-input computational predictions. *Nature Methods*, 9, 1134-1136. https://doi.org/10.1038/nmeth.2259

Peng, W., Wang, J., Chen, L., et al. (2014). Predicting protein functions by using unbalanced bi-random walk algorithm on protein-protein interaction network and functional interrelationship network. *Current Protein & Peptide Science*, 15, 529-539. https://doi.org/10.2174/1389203715666140724085224

Proust, A., Queval, C. J., Harvey, R., et al. (2023). Differential effects of SARS-CoV-2 variants on central nervous system cells and blood-brain barrier functions. *Journal of Neuroinflammation*, 20. https://doi.org/10.1186/s12974-023-02861-3

Ramanan, V. K., & Day, G. S. (2023). Anti-amyloid therapies for Alzheimer disease: finally, good news for patients. *Molecular Neurodegeneration*, 18. https://doi.org/10.1186/s13024-023-00637-0

Readhead, B., Haure-Mirande, J. V., Funk, C. C., et al. (2018). Multiscale analysis of independent Alzheimer's cohorts finds disruption of molecular, genetic, and clinical networks by human herpesvirus. *Neuron*, 99, 64-82.e7. https://doi.org/10.1016/j.neuron.2018.05.023

Sadegh, S., Matschinske, J., Blumenthal, D. B., et al. (2020). Exploring the SARS-CoV-2 virus-host-drug interactome for drug repurposing. *Nature Communications*, 11, 3518. https://doi.org/10.1038/s41467-020-17189-2

Saito, T., & Rehmsmeier, M. (2015). The precision-recall plot is more informative than the ROC plot when evaluating binary classifiers on imbalanced datasets. *PLOS ONE*, 10, e0118432. https://doi.org/10.1371/journal.pone.0118432

Selkoe, D. J., & Hardy, J. (2016). The amyloid hypothesis of Alzheimer's disease at 25 years. *EMBO Molecular Medicine*, 8, 595-608. https://doi.org/10.15252/emmm.201606210

Su, W., Ju, J., Gu, M., et al. (2026). Correction: SARS-CoV-2 envelope protein triggers depression-like behaviors and dysosmia via TLR2-mediated neuroinflammation in mice. *Journal of Neuroinflammation*, 23. https://doi.org/10.1186/s12974-026-04097-3

Szklarczyk, D., Kirsch, R., Koutrouli, M., et al. (2023). The STRING database in 2023: protein-protein association networks and functional enrichment analyses for any sequenced genome of interest. *Nucleic Acids Research*, 51, D638-D646. https://doi.org/10.1093/nar/gkac1000

Takahashi, H., & Strittmatter, S. M. (2025). The role of endolysosomal progranulin and TMEM106B in neurodegenerative diseases. *Molecular Neurodegeneration*, 20. https://doi.org/10.1186/s13024-025-00873-6

Tang, H., Hammack, C., Ogden, S. C., et al. (2016). Zika virus infects human cortical neural progenitors and attenuates their growth. *Cell Stem Cell*, 18, 587-590. https://doi.org/10.1016/j.stem.2016.02.016

UniProt Consortium. (2023). UniProt: the Universal Protein Knowledgebase in 2023. *Nucleic Acids Research*, 51, D523-D531. https://doi.org/10.1093/nar/gkac1052

van Swieten, J. C., & Heutink, P. (2008). Mutations in progranulin (GRN) within the spectrum of clinical and pathological phenotypes of frontotemporal dementia. *The Lancet Neurology*, 7, 965-974. https://doi.org/10.1016/s1474-4422%2808%2970194-7

Vance, C., Rogelj, B., Hortobagyi, T., et al. (2009). Mutations in FUS, an RNA processing protein, cause familial amyotrophic lateral sclerosis type 6. *Science*, 323, 1208-1211. https://doi.org/10.1126/science.1165942

Wallings, R. L., Gillett, D. A., Staley, H. A., et al. (2025). ASO-mediated knock-down of GPNMB in mutant-GRN and in Grn-deficient peripheral myeloid cells disrupts lysosomal function and immune responses. *Molecular Neurodegeneration*, 20. https://doi.org/10.1186/s13024-025-00829-w

Walter, J., & van Echten-Deckert, G. (2013). Cross-talk of membrane lipids and Alzheimer-related proteins. *Molecular Neurodegeneration*, 8, 34. https://doi.org/10.1186/1750-1326-8-34

Wang, J., & Tian, Q. (2012). Molecular Mechanisms Underlie Alzheimer-like Tau Hyperphosphorylation and Neurodegeneration. *Progress in Biochemistry and Biophysics*, 39, 771-777. https://doi.org/10.3724/sp.j.1206.2012.00333

Yang, R., Huang, K., Zhang, H., et al. (2026). Correction: SARS-CoV-2 productively infects human brain microvascular endothelial cells. *Journal of Neuroinflammation*, 23. https://doi.org/10.1186/s12974-026-04153-y

Yuan, J., Amin, P., & Ofengeim, D. (2019). Necroptosis and RIPK1-mediated neuroinflammation in CNS diseases. *Nature Reviews Neuroscience*, 20, 19-33. https://doi.org/10.1038/s41583-018-0093-1

Zempel, H., & Mandelkow, E. (2015). Tau missorting and spastin-induced microtubule disruption in neurodegeneration: Alzheimer Disease and Hereditary Spastic Paraplegia. *Molecular Neurodegeneration*, 10. https://doi.org/10.1186/s13024-015-0064-1

Zhou, X., Paushter, D. H., Feng, T., et al. (2017). Lysosomal processing of progranulin. *Molecular Neurodegeneration*, 12. https://doi.org/10.1186/s13024-017-0205-9
