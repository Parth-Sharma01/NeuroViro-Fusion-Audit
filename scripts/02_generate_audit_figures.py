import os
import warnings
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
FIG_PNG = os.path.join(ROOT, "figures", "png")
FIG_SVG = os.path.join(ROOT, "figures", "svg")
FIG_PDF = os.path.join(ROOT, "figures", "pdf")

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Arial"],
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
})

def save_all(name):
    plt.savefig(os.path.join(FIG_PNG, f"{name}.png"))
    plt.savefig(os.path.join(FIG_SVG, f"{name}.svg"))
    plt.savefig(os.path.join(FIG_PDF, f"{name}.pdf"))
    plt.close()

def main():
    df_b = pd.read_csv(os.path.join(RES, "rigorous_5x5_benchmark.csv")).sort_values("ROC_AUC_Mean", ascending=True)
    df_cal = pd.read_csv(os.path.join(RES, "calibration_curves.csv"))
    df_null_b = pd.read_csv(os.path.join(RES, "null_1000_betweenness.csv"))
    df_null_p = pd.read_csv(os.path.join(RES, "null_1000_pagerank.csv"))
    df_null_sum = pd.read_csv(os.path.join(RES, "degree_matched_null_1000.csv"))
    df_st = pd.read_csv(os.path.join(RES, "centrality_with_effect_sizes.csv")).sort_values("Rank_Biserial_r", ascending=True)

    # Figure 1: Model Benchmark (with 95% CI) + Calibration Curve
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
    y_pos = np.arange(len(df_b))
    err_auc = np.vstack([df_b["ROC_AUC_Mean"] - df_b["ROC_AUC_Rep95CI_Low"], df_b["ROC_AUC_Rep95CI_High"] - df_b["ROC_AUC_Mean"]])
    axes[0].barh(y_pos, df_b["ROC_AUC_Mean"], xerr=np.maximum(0, err_auc), capsize=3, color="#4C72B0", alpha=0.9)
    axes[0].axvline(0.50, color="black", linestyle="--", lw=1, label="Chance (0.50)")
    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels(df_b["Model"])
    axes[0].set_xlim(0.35, 0.80)
    axes[0].set_xlabel("ROC-AUC (Mean & 95% Repeat CI)")
    axes[0].set_title("A. 5x5 CV ROC-AUC (n=1,070)")
    axes[0].legend(fontsize=8)

    err_pr = np.vstack([df_b["PR_AUC_Mean"] - df_b["PR_AUC_Rep95CI_Low"], df_b["PR_AUC_Rep95CI_High"] - df_b["PR_AUC_Mean"]])
    axes[1].barh(y_pos, df_b["PR_AUC_Mean"], xerr=np.maximum(0, err_pr), capsize=3, color="#D95F02", alpha=0.9)
    axes[1].axvline(98/1070, color="black", linestyle="--", lw=1, label="Prevalence (0.092)")
    axes[1].set_yticks(y_pos)
    axes[1].set_yticklabels([])
    axes[1].set_xlim(0.0, 0.28)
    axes[1].set_xlabel("PR-AUC (Mean & 95% Repeat CI)")
    axes[1].set_title("B. 5x5 CV PR-AUC")
    axes[1].legend(fontsize=8)

    for m_name, col in [("RandomForest_Full", "#55A868"), ("NeuroViro_Fusion_2", "#C44E52")]:
        sub = df_cal[df_cal["Model"] == m_name]
        brier = df_b[df_b["Model"] == m_name]["Brier"].values[0]
        axes[2].plot(sub["Mean_Predicted_Prob"], sub["Fraction_Positives"], marker="o", lw=2, color=col, label=f"{m_name} (Brier={brier:.3f})")
    axes[2].plot([0, 0.4], [0, 0.4], "k--", lw=1, label="Perfect Calibration")
    axes[2].set_xlabel("Mean Predicted Probability")
    axes[2].set_ylabel("Observed Positive Fraction")
    axes[2].set_title("C. Out-of-Fold Calibration")
    axes[2].legend(fontsize=8)
    plt.tight_layout()
    save_all("fig1_benchmark_and_calibration")

    # Figure 2: 1,000x Degree-Matched Null Models & Effect Sizes
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.8))
    obs_b = df_null_sum[(df_null_sum["Bins"] == 5) & (df_null_sum["Metric"] == "betweenness")]["Observed"].values[0]
    p_b = df_null_sum[(df_null_sum["Bins"] == 5) & (df_null_sum["Metric"] == "betweenness")]["Empirical_P_OneSided"].values[0]
    axes[0].hist(df_null_b["Null_Value"], bins=25, color="#5B7C99", alpha=0.8, edgecolor="black")
    axes[0].axvline(obs_b, color="#D95F02", linestyle="--", lw=2, label=f"Observed ({obs_b:.5f}, p={p_b:.3f})")
    axes[0].set_xlabel("Mean Betweenness Centrality")
    axes[0].set_ylabel("Null Frequency (n=1,000)")
    axes[0].set_title("A. Degree-Matched Null: Betweenness")
    axes[0].legend(fontsize=8)

    obs_p = df_null_sum[(df_null_sum["Bins"] == 5) & (df_null_sum["Metric"] == "pagerank")]["Observed"].values[0]
    p_p = df_null_sum[(df_null_sum["Bins"] == 5) & (df_null_sum["Metric"] == "pagerank")]["Empirical_P_OneSided"].values[0]
    axes[1].hist(df_null_p["Null_Value"], bins=25, color="#5B7C99", alpha=0.8, edgecolor="black")
    axes[1].axvline(obs_p, color="#D95F02", linestyle="--", lw=2, label=f"Observed ({obs_p:.5f}, p={p_p:.3f})")
    axes[1].set_xlabel("Mean PageRank Centrality")
    axes[1].set_ylabel("Null Frequency (n=1,000)")
    axes[1].set_title("B. Degree-Matched Null: PageRank")
    axes[1].legend(fontsize=8)

    y_st = np.arange(len(df_st))
    cols_st = ["#55A868" if f < 0.05 else "#5B7C99" for f in df_st["BH_FDR"]]
    axes[2].barh(y_st, df_st["Rank_Biserial_r"], color=cols_st, alpha=0.9)
    axes[2].axvline(0, color="black", lw=1)
    axes[2].set_yticks(y_pos if len(y_st)==len(y_pos) else y_st)
    axes[2].set_yticklabels(df_st["Feature"])
    axes[2].set_xlabel("Rank-Biserial Correlation (r)")
    axes[2].set_title("C. Effect Sizes (All BH-FDR >= 0.084)")
    plt.tight_layout()
    save_all("fig2_null_models_and_fdr")
    print("Saved audit figures (PNG, SVG, PDF).")

if __name__ == "__main__":
    main()
