# Methods and Leakage Audit

## 1. Exact Task Definition
- **Prediction Target:** Recorded presence of at least one human–virus PPI in the curated EBI IntAct subset (`virus_host_ppis_expanded.csv`: SARS-CoV-2, HSV-1, EBV, Zika) among protein-coding neurodegeneration-associated genes (`n = 1,070` from Open Targets AD, PD, ALS).
- **Important Distinction:** This task predicts **recorded database interaction presence** (`is_viral_target = 1`, `n = 98`, prevalence `9.16%`), *not* biological non-interaction (`n = 972` unlabeled/background genes). Absence of an IntAct record reflects incomplete experimental ascertainment (especially for HSV-1, EBV, and Zika) rather than confirmed negative biology.

## 2. Leakage Audit Across Every Pipeline Stage
1. **Out-of-Fold RWR (`RWR_Proximity`):** Verified *clean* in `NeuroViro-Fusion 2.0`. Inside each CV fold, `seed_mask` is zeroed for all test-fold indices (`te_idx`), so held-out positive labels do not enter RWR diffusion.
2. **STRING Network Edges:** Verified *clean* of viral labels (`string_nd_network.csv` contains only human–human PPIs with STRING score $\ge 0.700$).
3. **Preprocessing (`StandardScaler`):** Verified *clean* (`fit_transform` on `X_tr`, `transform` on `X_te`).
4. **Repeated CV Fold Dependence:** 5x5 repeated CV folds share training data, so naive `mean ± SD` across 25 folds underestimates variance. We therefore report 5-repeat 95% CIs and Nadeau–Bengio corrected paired t-tests.
5. **Leave-One-Disease-Out (LODO) Nuance:** Although gene overlap between `tr_mask` and `te_mask` is prevented by `~te_mask`, the features `n_diseases` and `overall_score` were max-aggregated across all three Open Targets diseases *before* splitting, and the STRING graph retains edges to held-out disease genes. LODO should therefore be interpreted as an approximate cross-disease generalization check rather than a strictly isolated external cohort.
6. **Homology / Protein Family Splits:** Random/stratified gene splits do not separate paralogs or sequence homologs across folds; sequence-similarity-aware splitting remains a recommended next step.
