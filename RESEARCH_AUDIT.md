# Research Audit — NeuroViro-Fusion 1.0 & 2.0

## Recommended Disposition
**Major Revision / Repositioning Required.** The study is **not** ready to claim algorithmic superiority or causal viral-hijacking mechanisms. It **is** defensible as a **transparent, negative-control-audited benchmark and candidate-prioritization resource** once overclaims are removed.

## Major Issues Identified & Resolved
1. **Numerical Inconsistencies:** Reconciled `93` (v1, 1,028 PPIs) vs. `98` (v2, 1,218 PPIs) and corrected the erroneous `1,073` human gene count to `1,015`.
2. **Centrality & Degree Bias:** After Benjamini–Hochberg FDR correction across 8 metrics, none pass `FDR < 0.05` (`PageRank` FDR = `0.084`). Under 1,000x degree-matched null sampling, betweenness is not enriched (`p = 0.227` [5-bin], `p = 0.172` [10-bin]), though PageRank shows modest nominal enrichment (`p = 0.041` [5-bin], `p = 0.032` [10-bin]).
3. **Fusion Model Does Not Outperform Random Forest:** In 5x5 repeated CV, `RandomForest_Full` (ROC-AUC `0.663`, PR-AUC `0.174`) slightly exceeds `NeuroViro_Fusion_2` (`0.652`, `0.173`, Nadeau–Bengio $p = 0.581$). Both outperform `RF_Network_Only` (`0.556`, $p = 0.029$ for ROC-AUC), showing that **UniProt sequence features drive the gain**, not the ensemble wrapper.
4. **Virus Sampling Bias:** Removing SARS-CoV-2 leaves only `204` PPIs and `9` ND genes, preventing cross-virus generalization claims.
5. **Unlabeled Negatives:** Non-targeted ND genes (`n = 972`) are unlabeled background, not confirmed non-interactors.
