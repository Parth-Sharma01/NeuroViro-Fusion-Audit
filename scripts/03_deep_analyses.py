import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import networkx as nx
from scipy.stats import mannwhitneyu
from sklearn.feature_extraction.text import CountVectorizer
from sklearn.metrics.pairwise import cosine_similarity
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import RandomForestClassifier, ExtraTreesClassifier, VotingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.inspection import permutation_importance
from sklearn.metrics import roc_auc_score, average_precision_score, brier_score_loss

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

def compute_seq_features(df_u):
    feats = []
    names = [f"AA_{a}" for a in AA_LIST] + ["log_len", "gravy", "aromaticity", "net_charge"]
    for seq in df_u["sequence"]:
        if not isinstance(seq, str) or len(seq) == 0:
            feats.append([0.0] * len(names))
            continue
        s = seq.upper()
        L = len(s)
        aa_freq = [s.count(a) / L for a in AA_LIST]
        log_len = np.log1p(L)
        gravy = sum(KYTE.get(a, 0.0) for a in s) / L
        arom = sum(s.count(a) for a in ("F", "W", "Y")) / L
        charge = (s.count("K") + s.count("R") + s.count("H")) - (s.count("D") + s.count("E"))
        feats.append(aa_freq + [log_len, gravy, arom, float(charge)])
    return pd.DataFrame(feats, columns=names, index=df_u.index)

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
    df_exp_v2 = pd.read_csv(os.path.join(ARCH, "data", "virus_host_ppis_expanded.csv"))
    df_edges = pd.read_csv(os.path.join(ARCH, "data", "string_nd_network.csv"))
    df_u = pd.read_csv(os.path.join(V2_ROOT, "data", "processed", "unified_1070_genes.csv"))
    df_u["symbol_upper"] = df_u["symbol"].str.upper()

    # 1. Disease Overlap & Viral Intersection Breakdown
    df_nd["symbol_upper"] = df_nd["symbol"].str.upper()
    dis_map = df_nd.groupby("symbol_upper")["disease"].apply(set).to_dict()
    vt_set = set(df_u[df_u["is_viral_target"] == 1]["symbol_upper"])

    combos = [
        ("AD only", lambda s: s == {"Alzheimers"}),
        ("PD only", lambda s: s == {"Parkinsons"}),
        ("ALS only", lambda s: s == {"ALS"}),
        ("AD + PD", lambda s: s == {"Alzheimers", "Parkinsons"}),
        ("AD + ALS", lambda s: s == {"Alzheimers", "ALS"}),
        ("PD + ALS", lambda s: s == {"Parkinsons", "ALS"}),
        ("AD + PD + ALS", lambda s: s == {"Alzheimers", "Parkinsons", "ALS"}),
    ]
    ov_rows = []
    for label, fn in combos:
        genes = [g for g, dset in dis_map.items() if fn(dset)]
        n_vt = sum(1 for g in genes if g in vt_set)
        ov_rows.append({
            "Category": label,
            "Total_Genes": len(genes),
            "Viral_Targets": n_vt,
            "Viral_Pct": (100.0 * n_vt / len(genes)) if genes else 0.0
        })
    pd.DataFrame(ov_rows).to_csv(os.path.join(RES, "disease_overlap_breakdown.csv"), index=False)

    # Virus breakdown
    nd_set = set(df_u["symbol_upper"])
    v_rows = []
    for virus, grp in df_exp_v2.groupby("virus"):
        nd_sub = grp[grp["human_symbol"].str.upper().isin(nd_set)]
        v_rows.append({
            "Virus": virus,
            "Total_IntAct_PPIs": len(grp),
            "Unique_Human_Proteins": grp["human_symbol"].str.upper().nunique(),
            "Intersecting_ND_PPIs": len(nd_sub),
            "Intersecting_ND_Genes": nd_sub["human_symbol"].str.upper().nunique()
        })
    pd.DataFrame(v_rows).sort_values("Total_IntAct_PPIs", ascending=False).to_csv(
        os.path.join(RES, "virus_breakdown.csv"), index=False
    )

    # 2. All 24 Sequence Features Stats
    df_seq_feats = compute_seq_features(df_u)
    vt_mask = df_u["is_viral_target"] == 1
    seq_rows = []
    for col in df_seq_feats.columns:
        v_vals = df_seq_feats.loc[vt_mask, col]
        nv_vals = df_seq_feats.loc[~vt_mask, col]
        u_stat, p = mannwhitneyu(v_vals, nv_vals, alternative="two-sided")
        r_rb = rank_biserial(u_stat, len(v_vals), len(nv_vals))
        seq_rows.append({
            "Feature": col,
            "Viral_Mean": v_vals.mean(),
            "NonViral_Mean": nv_vals.mean(),
            "Rank_Biserial_r": r_rb,
            "P_value": p
        })
    df_seq_st = pd.DataFrame(seq_rows)
    df_seq_st["BH_FDR"] = bh_fdr(df_seq_st["P_value"])
    df_seq_st.sort_values("P_value").to_csv(os.path.join(RES, "sequence_feature_stats.csv"), index=False)

    # 3. Build Graph & Run 5x5 CV Permutation Importance
    G = nx.Graph()
    for sym in df_u["symbol_upper"]:
        G.add_node(sym)
    for _, row in df_edges.iterrows():
        G.add_edge(str(row["gene_A"]).upper(), str(row["gene_B"]).upper())
    nodes = list(df_u["symbol_upper"])
    adj = nx.to_numpy_array(G, nodelist=nodes, dtype=np.float64)
    col_sums = adj.sum(axis=0)
    adj_norm = np.divide(adj, col_sums, out=np.zeros_like(adj), where=col_sums > 0)

    net_base_cols = ["ppi_degree", "betweenness", "closeness", "clustering", "pagerank", "kcore", "n_diseases", "overall_score"]
    X_base = df_u[net_base_cols].values
    X_seq = df_seq_feats.values
    y = df_u["is_viral_target"].values
    all_feat_names = net_base_cols + ["RWR_Proximity"] + list(df_seq_feats.columns)

    rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=42)
    perm_importances = []
    for fold_idx, (tr_idx, te_idx) in enumerate(rskf.split(X_seq, y)):
        seed_mask = np.zeros(len(y), dtype=np.float64)
        seed_mask[tr_idx] = y[tr_idx]
        rwr_oof = run_rwr(adj_norm, seed_mask).reshape(-1, 1)

        X_all = np.hstack([X_base, rwr_oof, X_seq])
        scaler = StandardScaler()
        X_tr = scaler.fit_transform(X_all[tr_idx])
        X_te = scaler.transform(X_all[te_idx])

        rf = RandomForestClassifier(n_estimators=300, max_depth=8, min_samples_leaf=4, class_weight="balanced", random_state=42)
        rf.fit(X_tr, y[tr_idx])
        pi = permutation_importance(rf, X_te, y[te_idx], scoring="roc_auc", n_repeats=10, random_state=42 + fold_idx)
        perm_importances.append(pi.importances_mean)

    perm_arr = np.vstack(perm_importances)
    df_pi = pd.DataFrame({
        "Feature": all_feat_names,
        "Perm_Imp_Mean": perm_arr.mean(axis=0),
        "Perm_Imp_SD": perm_arr.std(axis=0, ddof=1)
    }).sort_values("Perm_Imp_Mean", ascending=False)
    df_pi.to_csv(os.path.join(RES, "feature_permutation_importance.csv"), index=False)

    # 4. Homology / Sequence-Similarity-Clustered CV (3-mer cosine >= 0.80 and >= 0.70)
    seqs = [s if isinstance(s, str) and len(s) >= 3 else f"MISSING_{i}" for i, s in enumerate(df_u["sequence"])]
    vec = CountVectorizer(analyzer="char", ngram_range=(3, 3), lowercase=False)
    X_3mer = vec.fit_transform(seqs)
    sim_mat = cosine_similarity(X_3mer)

    hom_rows = []
    for thresh in [0.80, 0.70]:
        G_hom = nx.Graph()
        G_hom.add_nodes_from(range(len(y)))
        rows_idx, cols_idx = np.where(np.triu(sim_mat, k=1) >= thresh)
        for r_i, c_i in zip(rows_idx, cols_idx):
            # Do not cluster missing strings together
            if isinstance(df_u["sequence"].iloc[r_i], str) and isinstance(df_u["sequence"].iloc[c_i], str):
                G_hom.add_edge(int(r_i), int(c_i))
        groups = np.zeros(len(y), dtype=int)
        n_clusters = 0
        n_multigene_clusters = 0
        for cid, comp in enumerate(nx.connected_components(G_hom)):
            n_clusters += 1
            if len(comp) > 1:
                n_multigene_clusters += 1
            for node_i in comp:
                groups[node_i] = cid

        sgkf = StratifiedGroupKFold(n_splits=5)
        model_scores = {m: {"roc": [], "pr": [], "brier": []} for m in ["RF_Network_Only", "RF_Sequence_Only", "RandomForest_Full", "NeuroViro_Fusion_2"]}
        for tr_idx, te_idx in sgkf.split(X_seq, y, groups):
            seed_mask = np.zeros(len(y), dtype=np.float64)
            seed_mask[tr_idx] = y[tr_idx]
            rwr_oof = run_rwr(adj_norm, seed_mask).reshape(-1, 1)

            X_net = np.hstack([X_base, rwr_oof])
            X_full = np.hstack([X_net, X_seq])

            sc_n = StandardScaler()
            Xn_tr, Xn_te = sc_n.fit_transform(X_net[tr_idx]), sc_n.transform(X_net[te_idx])
            sc_s = StandardScaler()
            Xs_tr, Xs_te = sc_s.fit_transform(X_seq[tr_idx]), sc_s.transform(X_seq[te_idx])
            sc_f = StandardScaler()
            Xf_tr, Xf_te = sc_f.fit_transform(X_full[tr_idx]), sc_f.transform(X_full[te_idx])

            rf_n = RandomForestClassifier(n_estimators=300, max_depth=8, min_samples_leaf=4, class_weight="balanced", random_state=42).fit(Xn_tr, y[tr_idx])
            rf_s = RandomForestClassifier(n_estimators=300, max_depth=8, min_samples_leaf=4, class_weight="balanced", random_state=42).fit(Xs_tr, y[tr_idx])
            rf_f = RandomForestClassifier(n_estimators=300, max_depth=8, min_samples_leaf=4, class_weight="balanced", random_state=42).fit(Xf_tr, y[tr_idx])
            et_f = ExtraTreesClassifier(n_estimators=300, max_depth=8, min_samples_leaf=4, class_weight="balanced", random_state=42)
            lr_f = LogisticRegression(C=0.5, max_iter=2000, class_weight="balanced", random_state=42)
            nv2 = VotingClassifier([
                ("rf", RandomForestClassifier(n_estimators=300, max_depth=8, min_samples_leaf=4, class_weight="balanced", random_state=42)),
                ("et", et_f), ("lr", lr_f)
            ], voting="soft").fit(Xf_tr, y[tr_idx])

            for m_name, clf, Xte in [
                ("RF_Network_Only", rf_n, Xn_te),
                ("RF_Sequence_Only", rf_s, Xs_te),
                ("RandomForest_Full", rf_f, Xf_te),
                ("NeuroViro_Fusion_2", nv2, Xf_te),
            ]:
                prob = clf.predict_proba(Xte)[:, 1]
                model_scores[m_name]["roc"].append(roc_auc_score(y[te_idx], prob))
                model_scores[m_name]["pr"].append(average_precision_score(y[te_idx], prob))
                model_scores[m_name]["brier"].append(brier_score_loss(y[te_idx], prob))

        for m_name, vals in model_scores.items():
            hom_rows.append({
                "Cosine_Threshold": thresh,
                "Total_Clusters": n_clusters,
                "MultiGene_Clusters": n_multigene_clusters,
                "Model": m_name,
                "ROC_AUC_Mean": np.mean(vals["roc"]),
                "ROC_AUC_SD": np.std(vals["roc"], ddof=1),
                "PR_AUC_Mean": np.mean(vals["pr"]),
                "PR_AUC_SD": np.std(vals["pr"], ddof=1),
                "Brier_Mean": np.mean(vals["brier"])
            })
    pd.DataFrame(hom_rows).to_csv(os.path.join(RES, "homology_aware_cv.csv"), index=False)
    print("Completed 03_deep_analyses.py successfully!")

if __name__ == "__main__":
    main()
