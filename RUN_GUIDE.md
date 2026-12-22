# Reproducibility & Run Guide (`NeuroViro-Fusion-Audit`)

1. **Environment:** Python 3.13 with `pandas`, `numpy`, `scipy`, `scikit-learn`, `xgboost`, `networkx`, `matplotlib`.
2. **Run Audit & Recomputation:**
   ```bash
   python scripts/01_full_audit_and_recompute.py
   ```
   Outputs `DATA_PROVENANCE.csv`, `results/rigorous_5x5_benchmark.csv`, `results/paired_model_comparisons.csv`, `results/degree_matched_null_1000.csv`, `results/non_sars_sensitivity.csv`, `results/calibration_curves.csv`, and `results/CANDIDATE_EVIDENCE_MATRIX.csv`.
3. **Generate Figures (PNG, SVG, PDF):**
   ```bash
   python scripts/02_generate_audit_figures.py
   ```
4. **Analyses Not Run:** Protein-family/sequence-similarity-aware splitting and 3D structural interface docking were not run in this audit; both are documented as required next steps.
