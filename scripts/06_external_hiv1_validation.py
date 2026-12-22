import os
import re
import urllib.request
import urllib.parse
import numpy as np
import pandas as pd
import networkx as nx
from scipy.stats import mannwhitneyu
from sklearn.preprocessing import StandardScaler
from sklearn.ensemble import RandomForestClassifier, ExtraTreesClassifier, VotingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, average_precision_score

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

def fetch_intact_virus(virus_name, taxid):
    all_records = []
    q = urllib.parse.quote(f"species:{taxid} AND species:9606")
    for start in range(0, 3000, 500):
        url = f"https://www.ebi.ac.uk/Tools/webservices/psicquic/intact/webservices/current/search/query/{q}?format=tab25&firstResult={start}&maxResults=500"
        req = urllib.request.Request(url, headers={"User-Agent": "NeuroViroAudit/1.0"})
        with urllib.request.urlopen(req, timeout=30) as resp:
            txt = resp.read().decode("utf-8", errors="ignore").strip()
        if not txt:
            break
        lines = txt.splitlines()
        for ln in lines:
            cols = ln.split("\t")
            if len(cols) < 11:
                continue
            taxA, taxB = cols[9], cols[10]
            if "9606" in taxA and taxid in taxB:
                alias_h, id_v = cols[4], cols[1]
            elif "9606" in taxB and taxid in taxA:
                alias_h, id_v = cols[5], cols[0]
            else:
                continue
            m = re.search(r"uniprotkb:([A-Za-z0-9-]+)\(gene name\)", alias_h)
            if m:
                all_records.append({
                    "virus": virus_name,
                    "human_symbol": m.group(1).upper(),
                    "viral_interactor": id_v
                })
        if len(lines) < 500:
            break
    print(f"Fetched {virus_name} (taxid:{taxid}): {len(all_records)} human-mapped PPIs")
    return all_records

def main():
    viruses = [
        ("HIV-1", "11676"),
        ("Influenza-A", "11320"),
        ("HCMV", "10359"),
        ("HCV", "11103"),
    ]
    all_recs = []
    for v_name, tid in viruses:
        try:
            all_recs.extend(fetch_intact_virus(v_name, tid))
        except Exception as e:
            print(f"Skip {v_name}: {e}")

    df_ext_ppi = pd.DataFrame(all_recs).drop_duplicates()
    df_ext_ppi.to_csv(os.path.join(RES, "external_heldout_viruses_intact.csv"), index=False)
    ext_genes = set(df_ext_ppi["human_symbol"])
    print(f"Total unique human genes in held-out viruses: {len(ext_genes)} across {len(df_ext_ppi)} unique PPIs")

    df_u = pd.read_csv(os.path.join(V2_ROOT, "data", "processed", "unified_1070_genes.csv"))
    df_edges = pd.read_csv(os.path.join(ARCH, "data", "string_nd_network.csv"))
    df_u["symbol_upper"] = df_u["symbol"].str.upper()
    df_u["is_ext_virus_target"] = df_u["symbol_upper"].isin(ext_genes).astype(int)

    # Train models on original 98 positives ONLY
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
    X_seq = compute_seq_features(df_u).values
    y_train = df_u["is_viral_target"].values

    rwr_full = run_rwr(adj_norm, y_train).reshape(-1, 1)
    X_net = np.hstack([X_base, rwr_full])
    X_full = np.hstack([X_net, X_seq])

    # Evaluate ONLY on the 972 previously unlabeled genes
    unlab_mask = (y_train == 0)
    y_ext = df_u.loc[unlab_mask, "is_ext_virus_target"].values
    n_ext_pos = int(y_ext.sum())
    print(f"Held-out virus targets among 972 unlabeled ND genes: {n_ext_pos} / {len(y_ext)} ({100*n_ext_pos/len(y_ext):.2f}%)")

    sc_n = StandardScaler().fit(X_net)
    sc_s = StandardScaler().fit(X_seq)
    sc_f = StandardScaler().fit(X_full)

    rf_n = RandomForestClassifier(n_estimators=300, max_depth=8, min_samples_leaf=4, class_weight="balanced", random_state=42).fit(sc_n.transform(X_net), y_train)
    rf_s = RandomForestClassifier(n_estimators=300, max_depth=8, min_samples_leaf=4, class_weight="balanced", random_state=42).fit(sc_s.transform(X_seq), y_train)
    rf_f = RandomForestClassifier(n_estimators=300, max_depth=8, min_samples_leaf=4, class_weight="balanced", random_state=42).fit(sc_f.transform(X_full), y_train)
    nv2 = VotingClassifier([
        ("rf", RandomForestClassifier(n_estimators=300, max_depth=8, min_samples_leaf=4, class_weight="balanced", random_state=42)),
        ("et", ExtraTreesClassifier(n_estimators=300, max_depth=8, min_samples_leaf=4, class_weight="balanced", random_state=42)),
        ("lr", LogisticRegression(C=0.5, max_iter=2000, class_weight="balanced", random_state=42)),
    ], voting="soft").fit(sc_f.transform(X_full), y_train)

    ext_rows = []
    for name, clf, X_te in [
        ("RF_Network_Only", rf_n, sc_n.transform(X_net[unlab_mask])),
        ("RF_Sequence_Only", rf_s, sc_s.transform(X_seq[unlab_mask])),
        ("RandomForest_Full", rf_f, sc_f.transform(X_full[unlab_mask])),
        ("NeuroViro_Fusion_2", nv2, sc_f.transform(X_full[unlab_mask])),
    ]:
        prob = clf.predict_proba(X_te)[:, 1]
        roc = roc_auc_score(y_ext, prob)
        pr = average_precision_score(y_ext, prob)
        _, p_mw = mannwhitneyu(prob[y_ext == 1], prob[y_ext == 0], alternative="greater")
        ext_rows.append({
            "Model": name,
            "Unlabeled_N": len(y_ext),
            "HeldOut_Virus_Positives": n_ext_pos,
            "Baseline_Prevalence": n_ext_pos / len(y_ext),
            "External_ROC_AUC": roc,
            "External_PR_AUC": pr,
            "MW_OneSided_P": p_mw
        })
        print(f"{name}: ROC={roc:.3f}, PR={pr:.3f}, p={p_mw:.4f}")

    pd.DataFrame(ext_rows).to_csv(os.path.join(RES, "external_heldout_virus_validation.csv"), index=False)

    # List which ND genes matched held-out viruses
    matched = df_u[(unlab_mask) & (df_u["is_ext_virus_target"] == 1)]["symbol_upper"].tolist()
    print("Matched unlabeled ND genes in held-out viruses:", matched[:30])

if __name__ == "__main__":
    main()
