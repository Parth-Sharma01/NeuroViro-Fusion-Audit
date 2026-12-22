import os
import shutil
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

AUDIT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(AUDIT_ROOT, "results")
FIG_PNG = os.path.join(AUDIT_ROOT, "figures", "png")
FIG_SVG = os.path.join(AUDIT_ROOT, "figures", "svg")
FIG_PDF = os.path.join(AUDIT_ROOT, "figures", "pdf")
MS_FIG = os.path.join(AUDIT_ROOT, "manuscript", "figures")

for d in [FIG_PNG, FIG_SVG, FIG_PDF, MS_FIG]:
    os.makedirs(d, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
})

def save_all(fig, name):
    for folder, ext in [(FIG_PNG, "png"), (FIG_SVG, "svg"), (FIG_PDF, "pdf")]:
        out = os.path.join(folder, f"{name}.{ext}")
        fig.savefig(out, dpi=300, bbox_inches="tight")
    shutil.copyfile(os.path.join(FIG_PNG, f"{name}.png"), os.path.join(MS_FIG, f"{name}.png"))
    plt.close(fig)

def make_fig2():
    df_dis = pd.read_csv(os.path.join(RES, "disease_overlap_breakdown.csv"))
    df_vir = pd.read_csv(os.path.join(RES, "virus_breakdown.csv"))

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8))

    # Panel A: Disease Overlap Breakdown
    ax = axes[0]
    y_pos = np.arange(len(df_dis))
    non_vt = df_dis["Total_Genes"] - df_dis["Viral_Targets"]
    ax.barh(y_pos, non_vt, color="#CBD5E1", label="Unlabeled ND Genes")
    ax.barh(y_pos, df_dis["Viral_Targets"], left=non_vt, color="#C53030", label="IntAct Viral Targets")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(df_dis["Category"], fontsize=9.5)
    ax.invert_yaxis()
    ax.set_xlabel("Unique Protein-Coding Genes")
    ax.set_title("A. AD, PD, and ALS Gene Overlap (n = 1,070)", fontweight="bold", loc="left")
    for idx, row in df_dis.iterrows():
        ax.text(row["Total_Genes"] + 6, idx, f"{int(row['Total_Genes'])} ({int(row['Viral_Targets'])} viral, {row['Viral_Pct']:.1f}%)",
                va="center", fontsize=8.5, color="#1E293B")
    ax.set_xlim(0, df_dis["Total_Genes"].max() * 1.38)
    ax.legend(frameon=False, loc="lower right", fontsize=8.5)

    # Panel B: Virus-Specific PPI & ND Gene Skew
    ax2 = axes[1]
    x = np.arange(len(df_vir))
    w = 0.36
    b1 = ax2.bar(x - w/2, df_vir["Total_IntAct_PPIs"], width=w, color="#2B6CB0", label="Total IntAct PPIs")
    b2 = ax2.bar(x + w/2, df_vir["Intersecting_ND_Genes"], width=w, color="#DD6B20", label="Intersecting ND Genes")
    ax2.set_yscale("log")
    ax2.set_xticks(x)
    ax2.set_xticklabels(df_vir["Virus"], fontsize=9.5)
    ax2.set_ylabel("Count (Log Scale)")
    ax2.set_title("B. Virus-Sampling Skew Across IntAct (1,218 PPIs)", fontweight="bold", loc="left")
    for rect in b1:
        h = rect.get_height()
        ax2.text(rect.get_x() + rect.get_width()/2, h * 1.15, f"{int(h)}", ha="center", va="bottom", fontsize=8.5)
    for rect in b2:
        h = rect.get_height()
        ax2.text(rect.get_x() + rect.get_width()/2, h * 1.15, f"{int(h)}", ha="center", va="bottom", fontsize=8.5)
    ax2.set_ylim(0.5, 3500)
    ax2.legend(frameon=False, loc="upper right", fontsize=8.5)

    plt.tight_layout()
    save_all(fig, "fig2_disease_virus_landscape")
    print("Generated fig2_disease_virus_landscape")

def make_fig5():
    df_pi = pd.read_csv(os.path.join(RES, "feature_permutation_importance.csv")).head(12)
    df_seq = pd.read_csv(os.path.join(RES, "sequence_feature_stats.csv")).head(8)
    df_hom = pd.read_csv(os.path.join(RES, "homology_aware_cv.csv"))

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.8))

    # Panel A: Top 12 Permutation Feature Importance
    ax = axes[0]
    y_pos = np.arange(len(df_pi))
    colors = ["#2B6CB0" if f in ("RWR_Proximity", "overall_score", "kcore", "pagerank", "clustering") else "#2F855A"
              for f in df_pi["Feature"]]
    ax.barh(y_pos, df_pi["Perm_Imp_Mean"], xerr=df_pi["Perm_Imp_SD"], color=colors, ecolor="#475569", capsize=2.5, alpha=0.9)
    ax.axvline(0, color="#64748B", linestyle="--", linewidth=0.9)
    ax.set_yticks(y_pos)
    ax.set_yticklabels(df_pi["Feature"], fontsize=8.5)
    ax.invert_yaxis()
    ax.set_xlabel("Mean ROC-AUC Drop (5x5 CV)")
    ax.set_title("A. Top Permutation Importance", fontweight="bold", loc="left")

    # Panel B: Top Physicochemical FDR Significance
    ax2 = axes[1]
    y2 = np.arange(len(df_seq))
    neg_log_fdr = -np.log10(np.clip(df_seq["BH_FDR"], 1e-12, 1.0))
    c2 = ["#C53030" if q < 0.05 else "#94A3B8" for q in df_seq["BH_FDR"]]
    ax2.barh(y2, neg_log_fdr, color=c2)
    ax2.axvline(-np.log10(0.05), color="#C53030", linestyle="--", linewidth=1.1, label="FDR = 0.05")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(df_seq["Feature"], fontsize=8.5)
    ax2.invert_yaxis()
    ax2.set_xlabel("-log10(BH-FDR)")
    ax2.set_title("B. Sequence Feature BH-FDR", fontweight="bold", loc="left")
    ax2.legend(frameon=False, loc="lower right", fontsize=8.5)

    # Panel C: Homology-Aware CV vs Random 5x5 CV
    ax3 = axes[2]
    models = ["RF_Network_Only", "RF_Sequence_Only", "RandomForest_Full", "NeuroViro_Fusion_2"]
    labels = ["RF Net", "RF Seq", "RF Full", "Fusion 2.0"]
    x = np.arange(len(models))
    w = 0.35
    h80 = [df_hom[(df_hom["Cosine_Threshold"] == 0.8) & (df_hom["Model"] == m)]["ROC_AUC_Mean"].values[0] for m in models]
    h70 = [df_hom[(df_hom["Cosine_Threshold"] == 0.7) & (df_hom["Model"] == m)]["ROC_AUC_Mean"].values[0] for m in models]
    ax3.bar(x - w/2, h80, width=w, color="#2B6CB0", label="3-mer Cosine >= 0.80")
    ax3.bar(x + w/2, h70, width=w, color="#6B46C1", label="3-mer Cosine >= 0.70")
    ax3.axhline(0.50, color="#64748B", linestyle="--", linewidth=0.9, label="Chance (0.50)")
    ax3.set_xticks(x)
    ax3.set_xticklabels(labels, fontsize=9)
    ax3.set_ylim(0.45, 0.78)
    ax3.set_ylabel("ROC-AUC (5-Fold Group CV)")
    ax3.set_title("C. Homology-Clustered CV", fontweight="bold", loc="left")
    for xi, v1, v2 in zip(x, h80, h70):
        ax3.text(xi - w/2, v1 + 0.006, f"{v1:.3f}", ha="center", va="bottom", fontsize=7.5)
        ax3.text(xi + w/2, v2 + 0.006, f"{v2:.3f}", ha="center", va="bottom", fontsize=7.5)
    ax3.legend(frameon=False, loc="upper left", fontsize=8)

    plt.tight_layout()
    save_all(fig, "fig5_features_and_homology")
    print("Generated fig5_features_and_homology")

def order_existing_figures():
    mapping = [
        ("fig3_evidence_framework.png", "fig1_evidence_framework.png"),
        ("fig2_null_models_and_fdr.png", "fig3_null_models_and_fdr.png"),
        ("fig1_benchmark_and_calibration.png", "fig4_benchmark_and_calibration.png"),
        ("fig4_cellular_evidence_map.png", "fig6_cellular_evidence_map.png"),
    ]
    for src_name, dst_name in mapping:
        src = os.path.join(FIG_PNG, src_name)
        dst = os.path.join(MS_FIG, dst_name)
        if os.path.exists(src):
            shutil.copyfile(src, dst)
            print(f"Copied {src_name} -> manuscript/figures/{dst_name}")

if __name__ == "__main__":
    make_fig2()
    make_fig5()
    order_existing_figures()
