import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import networkx as nx
from scipy.stats import mannwhitneyu, t as student_t
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier, ExtraTreesClassifier, VotingClassifier
from sklearn.svm import SVC
from sklearn.calibration import calibration_curve
from sklearn.metrics import (
    roc_auc_score, average_precision_score, matthews_corrcoef,
    balanced_accuracy_score, f1_score, precision_score, recall_score,
    brier_score_loss
)
import xgboost as xgb

AUDIT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
V2_ROOT = r"C:\Users\parth\ResearchPaper\NeuroViro-Fusion-2"
ARCH = os.path.join(V2_ROOT, "archive_v1")
RES = os.path.join(AUDIT_ROOT, "results")

AA_LIST = list("ACDEFGHIKLMNPQRSTVWY")
KYTE = {
    'A': 1.8, 'C': 2.5, 'D': -3.5, 'E': -3.5, 'F': 2.8, 'G': -0.4, 'H': -3.2,
    'I': 4.5, 'K': -3.9, 'L': 3.8, 'M': 1.9, 'N': -3.5, 'P': -1.6, 'Q': -3.5,
    'R': -4.5, 'S': -0.8, 'T': -0.7, 'V': 4.2, 'W': -0.9, 'Y': -1.3
}

def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    fdr = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(fdr)
    out[order] = np.clip(fdr, 0.0, 1.0)
    return out

def rank_biserial(u_stat, n1, n2):
    return 1.0 - (2.0 * u_stat) / (n1 * n2)

def nadeau_bengio_ttest(diffs, n_train, n_test):
    # diffs: array of length k*r (here 25)
    k_r = len(diffs)
    m = np.mean(diffs)
    s2 = np.var(diffs, ddof=1)
    if s2 == 0:
        return 0.0, 1.0
    corr_var = (1.0 / k_r + n_test / n_train) * s2
    t_stat = m / np.sqrt(corr_var)
    p_val = 2.0 * student_t.sf(np.abs(t_stat), df=k_r - 1)
    return float(t_stat), float(p_val)

def run_rwr(adj_norm, seed_mask, restart=0.3, max_iter=50):
    p0 = seed_mask.astype(np.float64)
    if p0.sum() == 0:
        return np.zeros_like(p0)
    p0 /= p0.sum()
    p = p0.copy()
    for _ in range(max_iter):
        p_next = (1.0 - restart) * (adj_norm @ p) + restart * p0
        if np.linalg.norm(p_next - p, 1) < 1e-6:
            break
        p = p_next
    return p

def main():
    df_nd = pd.read_csv(os.path.join(ARCH, "data", "ot_neurodegen_all.csv"))
    df_intact_v1 = pd.read_csv(os.path.join(ARCH, "data", "virus_host_ppis_intact.csv"))
    df_exp_v2 = pd.read_csv(os.path.join(ARCH, "data", "virus_host_ppis_expanded.csv"))
    df_edges = pd.read_csv(os.path.join(ARCH, "data", "string_nd_network.csv"))
    df_seq = pd.read_csv(os.path.join(ARCH, "data", "uniprot_sequences.csv"))
    df_u = pd.read_csv(os.path.join(V2_ROOT, "data", "processed", "unified_1070_genes.csv"))

    # --- 1. DATA PROVENANCE ---
    nd_genes = set(df_nd["symbol"].str.upper())
    n_seq_matched = df_u["sequence"].notna().sum()
    prov_rows = [
        {"Artifact": "ot_neurodegen_all.csv", "Source": "Open Targets Platform GraphQL v4", "Scope": "AD (MONDO_0004975), PD (MONDO_0005180), ALS (MONDO_0004976)", "Records": len(df_nd), "Unique_ND_Genes": len(nd_genes)},
        {"Artifact": "virus_host_ppis_intact.csv (v1)", "Source": "EBI IntAct PSICQUIC", "Scope": "SARS-CoV-2, EBV, Zika", "Records": len(df_intact_v1), "Unique_ND_Genes": df_intact_v1[df_intact_v1["human_symbol"].isin(nd_genes)]["human_symbol"].nunique()},
        {"Artifact": "virus_host_ppis_expanded.csv (v2)", "Source": "EBI IntAct PSICQUIC (incl. HSV-1 strains)", "Scope": "SARS-CoV-2 (1014), HSV-1 (190), EBV (13), Zika (1)", "Records": len(df_exp_v2), "Unique_ND_Genes": df_exp_v2[df_exp_v2["human_symbol"].isin(nd_genes)]["human_symbol"].nunique()},
        {"Artifact": "string_nd_network.csv", "Source": "STRING API v12 (score >= 0.700)", "Scope": "Human PPIs among 1,070 ND genes", "Records": len(df_edges), "Unique_ND_Genes": len(set(df_edges["gene_A"]).union(set(df_edges["gene_B"])))},
        {"Artifact": "uniprot_sequences.csv", "Source": "UniProtKB REST (reviewed:true, taxid:9606)", "Scope": "Matched to 1,070 ND genes", "Records": len(df_seq), "Unique_ND_Genes": int(n_seq_matched)},
    ]
    pd.DataFrame(prov_rows).to_csv(os.path.join(AUDIT_ROOT, "DATA_PROVENANCE.csv"), index=False)
    print(f"Sequence match coverage: {n_seq_matched}/{len(df_u)} genes.")

    # --- 2. CENTRALITY WITH EFFECT SIZES & BH-FDR ---
    net_cols = ["ppi_degree", "betweenness", "closeness", "clustering", "pagerank", "kcore", "n_diseases", "overall_score"]
    vt = df_u[df_u["is_viral_target"] == 1]
    nvt = df_u[df_u["is_viral_target"] == 0]
    stat_rows = []
    for c in net_cols:
        u_stat, p = mannwhitneyu(vt[c], nvt[c], alternative="two-sided")
        r_rb = rank_biserial(u_stat, len(vt), len(nvt))
        stat_rows.append({
            "Feature": c,
            "Viral_Mean": vt[c].mean(), "Viral_Median": vt[c].median(),
            "NonViral_Mean": nvt[c].mean(), "NonViral_Median": nvt[c].median(),
            "Rank_Biserial_r": r_rb, "P_value": p,
        })
    df_st = pd.DataFrame(stat_rows)
    df_st["BH_FDR"] = bh_fdr(df_st["P_value"])
    df_st.to_csv(os.path.join(RES, "centrality_with_effect_sizes.csv"), index=False)

    # --- 3. 1,000x DEGREE-MATCHED NULL MODEL (5-bin & 10-bin) ---
    rng = np.random.RandomState(42)
    null_rows = []
    for n_bins in [5, 10]:
        df_u["deg_bin"] = pd.qcut(df_u["ppi_degree"].rank(method="first"), q=n_bins, labels=False)
        bin_counts = df_u.loc[df_u["is_viral_target"] == 1, "deg_bin"].value_counts().to_dict()
        for metric in ["betweenness", "pagerank", "clustering"]:
            obs = vt[metric].mean()
            nulls = []
            for _ in range(1000):
                idx = []
                for b, cnt in bin_counts.items():
                    pool = df_u[df_u["deg_bin"] == b].index.values
                    idx.extend(rng.choice(pool, size=cnt, replace=False))
                nulls.append(df_u.loc[idx, metric].mean())
            nulls = np.array(nulls)
            emp_p = (1.0 + np.sum(nulls >= obs)) / 1001.0
            null_rows.append({
                "Bins": n_bins, "Metric": metric, "Observed": obs,
                "Null_Mean": nulls.mean(), "Null_SD": nulls.std(),
                "Null_95pct": np.percentile(nulls, 95), "Empirical_P_OneSided": emp_p,
            })
            if n_bins == 5:
                pd.DataFrame({"Null_Value": nulls}).to_csv(os.path.join(RES, f"null_1000_{metric}.csv"), index=False)
    df_null = pd.DataFrame(null_rows)
    df_null.to_csv(os.path.join(RES, "degree_matched_null_1000.csv"), index=False)
    print("\n--- 1,000x Degree-Matched Null Model ---")
    print(df_null.to_string(index=False))

    # --- 4. SARS-CoV-2 REMOVED SENSITIVITY ---
    df_no_sars = df_exp_v2[df_exp_v2["virus"] != "SARS-CoV-2"]
    no_sars_nd = set(df_no_sars["human_symbol"]).intersection(nd_genes)
    print(f"\nSARS-CoV-2 removed: {len(df_no_sars)} PPIs total (HSV-1/EBV/Zika), {len(no_sars_nd)} overlapping ND genes.")
    vt_ns = df_u[df_u["symbol_upper"].isin(no_sars_nd)]
    nvt_ns = df_u[~df_u["symbol_upper"].isin(no_sars_nd)]
    ns_rows = []
    for c in ["ppi_degree", "pagerank", "betweenness", "overall_score"]:
        u_s, p_s = mannwhitneyu(vt_ns[c], nvt_ns[c], alternative="two-sided")
        ns_rows.append({"Feature": c, "NonSARS_Mean": vt_ns[c].mean(), "Background_Mean": nvt_ns[c].mean(), "P_value": p_s, "N_Pos": len(vt_ns)})
    pd.DataFrame(ns_rows).to_csv(os.path.join(RES, "non_sars_sensitivity.csv"), index=False)

    # --- 5. RIGOROUS 5x5 REPEATED CV + PAIRED TESTS + CALIBRATION ---
    nodes = df_u["symbol_upper"].tolist()
    node_idx = {n: i for i, n in enumerate(nodes)}
    N = len(nodes)
    A = np.zeros((N, N), dtype=np.float64)
    for _, r in df_edges.iterrows():
        u, v = r["gene_A"], r["gene_B"]
        if u in node_idx and v in node_idx:
            i, j = node_idx[u], node_idx[v]
            A[i, j] = r["score"]
            A[j, i] = r["score"]
    col_sums = A.sum(axis=0)
    col_sums[col_sums == 0] = 1.0
    adj_norm = A / col_sums

    seq_cols = [f"AAC_{aa}" for aa in AA_LIST] + ["log_SeqLen", "GRAVY", "Aromaticity", "NetCharge"]
    X_net = df_u[net_cols].values.astype(np.float32)
    X_seq = df_u[seq_cols].values.astype(np.float32)
    y = df_u["is_viral_target"].values
    spw = (len(y) - y.sum()) / y.sum()

    rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=42)
    configs = {
        "RF_Network_Only": ("net", lambda: RandomForestClassifier(n_estimators=300, max_depth=8, class_weight="balanced", random_state=42, n_jobs=-1)),
        "RF_Sequence_Only": ("seq", lambda: RandomForestClassifier(n_estimators=300, max_depth=8, class_weight="balanced", random_state=42, n_jobs=-1)),
        "LogisticRegression_Full": ("full", lambda: LogisticRegression(C=0.2, max_iter=1000, class_weight="balanced", random_state=42)),
        "RandomForest_Full": ("full", lambda: RandomForestClassifier(n_estimators=300, max_depth=8, class_weight="balanced", random_state=42, n_jobs=-1)),
        "ExtraTrees_Full": ("full", lambda: ExtraTreesClassifier(n_estimators=300, max_depth=8, class_weight="balanced", random_state=42, n_jobs=-1)),
        "XGBoost_Full": ("full", lambda: xgb.XGBClassifier(n_estimators=200, max_depth=4, learning_rate=0.05, scale_pos_weight=spw, eval_metric="logloss", random_state=42, n_jobs=-1)),
        "SVM_RBF_Full": ("full", lambda: SVC(C=1.0, probability=True, class_weight="balanced", random_state=42)),
        "NeuroViro_Fusion_2": ("full", lambda: VotingClassifier([
            ("rf", RandomForestClassifier(n_estimators=300, max_depth=8, class_weight="balanced", random_state=42, n_jobs=-1)),
            ("et", ExtraTreesClassifier(n_estimators=300, max_depth=8, class_weight="balanced", random_state=42, n_jobs=-1)),
            ("lr", LogisticRegression(C=0.2, max_iter=1000, class_weight="balanced", random_state=42)),
        ], voting="soft")),
    }

    fold_metrics = {k: {"auc": [], "pr": []} for k in configs}
    oof_probs_sum = {k: np.zeros(N, dtype=np.float64) for k in configs}
    oof_counts = np.zeros(N, dtype=np.int32)
    bench_rows = []

    splits = list(rskf.split(X_net, y))
    for name, (mode, fn) in configs.items():
        aucs, prs, mccs, bals, precs, recs, f1s, briers = [], [], [], [], [], [], [], []
        for tr_idx, te_idx in splits:
            seed_mask = np.zeros(N, dtype=np.float64)
            seed_mask[tr_idx] = y[tr_idx]
            rwr = run_rwr(adj_norm, seed_mask, restart=0.3).reshape(-1, 1).astype(np.float32)
            if mode == "net":
                X_tr, X_te = X_net[tr_idx], X_net[te_idx]
            elif mode == "seq":
                X_tr, X_te = X_seq[tr_idx], X_seq[te_idx]
            else:
                X_tr = np.hstack([X_net[tr_idx], rwr[tr_idx], X_seq[tr_idx]])
                X_te = np.hstack([X_net[te_idx], rwr[te_idx], X_seq[te_idx]])
            sc = StandardScaler()
            X_tr = sc.fit_transform(X_tr)
            X_te = sc.transform(X_te)
            clf = fn()
            clf.fit(X_tr, y[tr_idx])
            probs = clf.predict_proba(X_te)[:, 1]
            # Threshold at top-10% predicted probability on test fold (rank-based) and 0.50
            preds_05 = (probs >= 0.5).astype(int)
            aucs.append(roc_auc_score(y[te_idx], probs))
            prs.append(average_precision_score(y[te_idx], probs))
            mccs.append(matthews_corrcoef(y[te_idx], preds_05))
            bals.append(balanced_accuracy_score(y[te_idx], preds_05))
            precs.append(precision_score(y[te_idx], preds_05, zero_division=0))
            recs.append(recall_score(y[te_idx], preds_05, zero_division=0))
            f1s.append(f1_score(y[te_idx], preds_05, zero_division=0))
            briers.append(brier_score_loss(y[te_idx], probs))
            oof_probs_sum[name][te_idx] += probs
            if name == "RandomForest_Full":
                oof_counts[te_idx] += 1

        fold_metrics[name]["auc"] = np.array(aucs)
        fold_metrics[name]["pr"] = np.array(prs)
        # 5-repeat means for 95% CI
        rep_aucs = np.array(aucs).reshape(5, 5).mean(axis=1)
        rep_prs = np.array(prs).reshape(5, 5).mean(axis=1)
        bench_rows.append({
            "Model": name,
            "ROC_AUC_Mean": np.mean(aucs), "ROC_AUC_SD": np.std(aucs),
            "ROC_AUC_Rep95CI_Low": np.mean(rep_aucs) - 1.96 * np.std(rep_aucs, ddof=1) / np.sqrt(5),
            "ROC_AUC_Rep95CI_High": np.mean(rep_aucs) + 1.96 * np.std(rep_aucs, ddof=1) / np.sqrt(5),
            "PR_AUC_Mean": np.mean(prs), "PR_AUC_SD": np.std(prs),
            "PR_AUC_Rep95CI_Low": np.mean(rep_prs) - 1.96 * np.std(rep_prs, ddof=1) / np.sqrt(5),
            "PR_AUC_Rep95CI_High": np.mean(rep_prs) + 1.96 * np.std(rep_prs, ddof=1) / np.sqrt(5),
            "Balanced_Acc": np.mean(bals), "Precision_05": np.mean(precs),
            "Recall_05": np.mean(recs), "F1_05": np.mean(f1s),
            "MCC_05": np.mean(mccs), "Brier": np.mean(briers),
        })
    df_bench = pd.DataFrame(bench_rows)
    df_bench.to_csv(os.path.join(RES, "rigorous_5x5_benchmark.csv"), index=False)
    print("\n--- Rigorous 5x5 Benchmark ---")
    print(df_bench[["Model", "ROC_AUC_Mean", "PR_AUC_Mean", "Brier", "Recall_05", "Precision_05"]].to_string(index=False))

    # Paired Nadeau-Bengio tests
    n_tr, n_te = int(0.8 * N), int(0.2 * N)
    pair_rows = []
    for base in ["RandomForest_Full", "RF_Sequence_Only", "RF_Network_Only"]:
        t_auc, p_auc = nadeau_bengio_ttest(fold_metrics["NeuroViro_Fusion_2"]["auc"] - fold_metrics[base]["auc"], n_tr, n_te)
        t_pr, p_pr = nadeau_bengio_ttest(fold_metrics["NeuroViro_Fusion_2"]["pr"] - fold_metrics[base]["pr"], n_tr, n_te)
        pair_rows.append({"Comparison": f"NeuroViro_Fusion_2 vs {base}", "Delta_AUC": float(np.mean(fold_metrics["NeuroViro_Fusion_2"]["auc"] - fold_metrics[base]["auc"])), "P_AUC": p_auc, "Delta_PR": float(np.mean(fold_metrics["NeuroViro_Fusion_2"]["pr"] - fold_metrics[base]["pr"])), "P_PR": p_pr})
    df_pair = pd.DataFrame(pair_rows)
    df_pair.to_csv(os.path.join(RES, "paired_model_comparisons.csv"), index=False)
    print("\n--- Nadeau-Bengio Paired Comparisons ---")
    print(df_pair.to_string(index=False))

    # Calibration curve data for RandomForest_Full and NeuroViro_Fusion_2
    cal_rows = []
    for m_name in ["RandomForest_Full", "NeuroViro_Fusion_2"]:
        mean_oof = oof_probs_sum[m_name] / oof_counts
        prob_true, prob_pred = calibration_curve(y, mean_oof, n_bins=8, strategy="quantile")
        for pt, pp in zip(prob_true, prob_pred):
            cal_rows.append({"Model": m_name, "Mean_Predicted_Prob": pp, "Fraction_Positives": pt})
    pd.DataFrame(cal_rows).to_csv(os.path.join(RES, "calibration_curves.csv"), index=False)

    # Candidate-level evidence matrix for GSK3B, RIPK1, GRN, NDUFB9, APP, CDK1
    mean_rf = oof_probs_sum["RandomForest_Full"] / oof_counts
    mean_nv = oof_probs_sum["NeuroViro_Fusion_2"] / oof_counts
    df_u["OOF_RF_Score"] = mean_rf
    df_u["OOF_NeuroViro2_Score"] = mean_nv
    df_u["OOF_RF_Rank"] = df_u["OOF_RF_Score"].rank(ascending=False).astype(int)

    cands = ["GSK3B", "RIPK1", "GRN", "NDUFB9", "APP", "CDK1", "LRRK2", "FUS", "COPG1"]
    cand_rows = []
    for g in cands:
        sub = df_u[df_u["symbol_upper"] == g].iloc[0]
        ppi_sub = df_exp_v2[df_exp_v2["human_symbol"] == g]
        v_prots = "; ".join(f"{r['virus']}:{r['virus_protein']}" for _, r in ppi_sub.iterrows()) if len(ppi_sub) else "None (Unlabeled)"
        ot_sub = df_nd[df_nd["symbol"].str.upper() == g]
        ot_str = "; ".join(f"{r['disease']}={r['overall_score']:.3f}" for _, r in ot_sub.iterrows())
        cand_rows.append({
            "Gene": g, "In_IntAct": int(sub["is_viral_target"]), "IntAct_Records": v_prots,
            "OpenTargets_Scores": ot_str, "STRING_Degree": int(sub["ppi_degree"]),
            "PageRank": round(float(sub["pagerank"]), 5),
            "OOF_RF_Score": round(float(sub["OOF_RF_Score"]), 3),
            "OOF_RF_Rank": int(sub["OOF_RF_Rank"]),
            "OOF_NeuroViro2_Score": round(float(sub["OOF_NeuroViro2_Score"]), 3),
        })
    df_cand = pd.DataFrame(cand_rows)
    df_cand.to_csv(os.path.join(RES, "CANDIDATE_EVIDENCE_MATRIX.csv"), index=False)
    print("\n--- Candidate Evidence Matrix ---")
    print(df_cand[["Gene", "In_IntAct", "STRING_Degree", "OOF_RF_Score", "OOF_RF_Rank"]].to_string(index=False))

if __name__ == "__main__":
    main()
