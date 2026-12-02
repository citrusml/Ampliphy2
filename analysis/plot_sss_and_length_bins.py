"""Plot SSS-binned and sequence-length-binned TCSr2 error bar comparisons.

Generates two publication-quality 1x2 (Eukaryota, Bacteria) figures comparing
four tree-inference methods:
  - MSA+ML (`msa_ml`)
  - Global Poisson 10/1 (`psa_nj_nw10`)
  - SSS linear (`psa_nj_sss_linear`)
  - MSA+NJ (`msa_nj`)

Figure 1 (`sss_binned_tcsr2_4methods`):
    Bins HOGs by `mean_sss` in 0.2 increments ([0.0, 0.2) to [0.8, 1.0]),
    plots Mean +/- SEM of original-tree TCSr2, and annotates each bin with:
      - sample count N
      - mean MSA gap rate (%)
      - win rate (%) of GP10, SSS linear, and MSA+NJ vs MSA+ML (excluding ties)

Figure 2 (`seqlen_binned_tcsr2_4methods`):
    Bins HOGs by mean sequence length (aa) into [<200, 200-350, 350-500, >=500],
    plots Mean +/- SEM of original-tree TCSr2, and annotates each bin with:
      - win rate (%) of GP10, SSS linear, and MSA+NJ vs MSA+ML (excluding ties)
"""

from __future__ import annotations

import os
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SSS_CSV_PATH = "/Users/aibarakazuki/RealData_Comparison/results/dataset_tcsr_summary_with_sss_psa.csv"
MSA_ROOT = "/Users/aibarakazuki/ampliphy_tcsr/results_max"
OUT_DIR = os.path.join(REPO_ROOT, "results_evalue_bench", "plots")

TARGET_METHODS: List[Tuple[str, str, str, str]] = [
    ("msa_ml", "MSA+ML", "#d62728", "D"),
    ("psa_nj_nw10", "Global Poisson 10/1", "#1f77b4", "o"),
    ("psa_nj_sss_linear", "SSS linear", "#2ca02c", "s"),
    ("msa_nj", "MSA+NJ", "#ff7f0e", "^"),
]

SSS_BINS: List[Tuple[float, float, str]] = [
    (0.0, 0.2, "[0.0, 0.2)"),
    (0.2, 0.4, "[0.2, 0.4)"),
    (0.4, 0.6, "[0.4, 0.6)"),
    (0.6, 0.8, "[0.6, 0.8)"),
    (0.8, 1.01, "[0.8, 1.0]"),
]

SEQLEN_BINS: List[Tuple[float, float, str]] = [
    (0.0, 200.0, "<200 aa"),
    (200.0, 350.0, "200–350 aa"),
    (350.0, 500.0, "350–500 aa"),
    (500.0, 1e9, "≥500 aa"),
]


def compute_mean_seq_length(fasta_path: str) -> float:
    """Compute mean unaligned sequence length for a FASTA file.

    Parameters
    ----------
    fasta_path : str
        Path to unaligned FASTA file.

    Returns
    -------
    float
        Mean sequence length in amino acid residues (aa), or NaN if empty.
    """
    lengths: List[int] = []
    cur_len = 0
    with open(fasta_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_len > 0:
                    lengths.append(cur_len)
                cur_len = 0
            else:
                cur_len += len(line)
        if cur_len > 0:
            lengths.append(cur_len)
    if not lengths:
        return float("nan")
    return float(np.mean(lengths))


def compute_msa_gap_rate(msa_path: str) -> float:
    """Compute overall gap character fraction ('-') in an aligned FASTA file.

    Parameters
    ----------
    msa_path : str
        Path to aligned MSA FASTA file.

    Returns
    -------
    float
        Fraction of gap characters in [0.0, 1.0] (unitless), or NaN if empty.
    """
    total_chars = 0
    gap_chars = 0
    with open(msa_path, "r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith(">"):
                continue
            total_chars += len(line)
            gap_chars += line.count("-")
    if total_chars == 0:
        return float("nan")
    return float(gap_chars / total_chars)


def find_msa_path(clade: str, family_id: str) -> Optional[str]:
    """Locate the original MSA FASTA file for a given clade and family_id.

    Parameters
    ----------
    clade : str
        Clade name ('eukaryota' or 'bacteria').
    family_id : str
        HOG identifier (e.g. 'HOG_E0736661').

    Returns
    -------
    Optional[str]
        Path to the `.msa.fa` file if found, otherwise None.
    """
    hog_short = family_id.replace("HOG_", "")
    candidates = [
        os.path.join(MSA_ROOT, clade, "msa", f"{family_id}.msa.fa"),
        os.path.join(MSA_ROOT, clade, "msa", f"{hog_short}.msa.fa"),
    ]
    for path in candidates:
        if os.path.isfile(path):
            return path
    return None


def load_clade_dataframe(clade: str) -> pd.DataFrame:
    """Load merged per-HOG TCSr2, mean_sss, MSA gap rate, and sequence length.

    Parameters
    ----------
    clade : str
        Clade name ('eukaryota' or 'bacteria').

    Returns
    -------
    pd.DataFrame
        Wide DataFrame indexed by `family_id` with columns for `mean_sss`
        (unitless), `msa_gap_rate` (unitless, 0-1), `mean_seq_len` (aa),
        and TCSr2 scores (unitless, 0-1) for `msa_ml`, `psa_nj_nw10`,
        `psa_nj_sss_linear`, and `msa_nj`.
    """
    ori_path = os.path.join(
        REPO_ROOT, "results_evalue_bench", clade, "report", "ori_tcs_summary.tsv"
    )
    ori_df = pd.read_csv(ori_path, sep="\t")
    methods = ["msa_ml", "psa_nj_nw10", "psa_nj_sss_linear", "msa_nj"]
    ori_sub = ori_df[ori_df["method"].isin(methods)]
    piv = ori_sub.pivot(index="family_id", columns="method", values="tcsr2_ori")

    ds_code = "euk" if clade == "eukaryota" else "bac"
    sss_all = pd.read_csv(SSS_CSV_PATH)
    sss_sub = sss_all[sss_all["dataset"] == ds_code].copy()
    sss_map: Dict[str, float] = dict(
        zip(sss_sub["hog_id"].astype(str), sss_sub["mean_sss"])
    )

    records: List[Dict[str, float]] = []
    for fam_id in piv.index:
        hog_short = fam_id.replace("HOG_", "")
        fasta_path = os.path.join(REPO_ROOT, "input_fasta", clade, f"{fam_id}.fa")
        seq_len = (
            compute_mean_seq_length(fasta_path)
            if os.path.isfile(fasta_path)
            else float("nan")
        )
        msa_path = find_msa_path(clade, fam_id)
        gap_rate = (
            compute_msa_gap_rate(msa_path) if msa_path is not None else float("nan")
        )
        records.append(
            {
                "family_id": fam_id,
                "mean_sss": sss_map.get(hog_short, float("nan")),
                "mean_seq_len": seq_len,
                "msa_gap_rate": gap_rate,
            }
        )

    meta_df = pd.DataFrame(records).set_index("family_id")
    return piv.join(meta_df)


def compute_win_rate_vs_ml(
    df_bin: pd.DataFrame, method_col: str
) -> Tuple[float, int, int, int]:
    """Compute win rate (%) of a method against `msa_ml` excluding ties.

    Parameters
    ----------
    df_bin : pd.DataFrame
        Subset of HOG rows within one bin.
    method_col : str
        Column name of the method to compare against `msa_ml`.

    Returns
    -------
    Tuple[float, int, int, int]
        (win_rate_pct, wins, ties, losses) where `win_rate_pct` is in [0, 100]
        (%) computed as 100 * wins / (wins + losses), or NaN if wins + losses == 0.
    """
    valid = df_bin[[method_col, "msa_ml"]].dropna()
    diff = valid[method_col].to_numpy() - valid["msa_ml"].to_numpy()
    wins = int(np.sum(diff > 1e-9))
    losses = int(np.sum(diff < -1e-9))
    ties = int(len(diff) - wins - losses)
    denom = wins + losses
    win_pct = (100.0 * wins / denom) if denom > 0 else float("nan")
    return win_pct, wins, ties, losses


def plot_sss_binned(
    clade_dfs: Dict[str, pd.DataFrame], out_prefix: str
) -> None:
    """Create 1x2 SSS-binned TCSr2 error-bar plot with gap rate and win rate.

    Parameters
    ----------
    clade_dfs : Dict[str, pd.DataFrame]
        Mapping from clade ('eukaryota', 'bacteria') to merged DataFrame.
    out_prefix : str
        Output file path prefix (without extension).
    """
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.titlesize": 12,
            "axes.labelsize": 11,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "legend.fontsize": 9.5,
        }
    )

    fig, axes = plt.subplots(1, 2, figsize=(14.5, 6.2), sharey=True)
    x_positions = np.arange(len(SSS_BINS), dtype=float)
    offsets = [-0.18, -0.06, 0.06, 0.18]

    print("\n=== SSS-Binned Summary ===")
    for ax, (clade, title) in zip(
        axes, [("eukaryota", "Eukaryota (N=100)"), ("bacteria", "Bacteria (N=100)")]
    ):
        df = clade_dfs[clade]
        bin_labels: List[str] = []
        annot_lines: List[Tuple[int, str]] = []

        for b_idx, (lo, hi, label) in enumerate(SSS_BINS):
            sub = df[(df["mean_sss"] >= lo) & (df["mean_sss"] < hi)]
            n_hog = len(sub)
            gap_mean = sub["msa_gap_rate"].mean() * 100.0 if n_hog > 0 else float("nan")
            bin_labels.append(f"{label}\n(N={n_hog})")

            if n_hog > 0:
                gp_w, _, _, _ = compute_win_rate_vs_ml(sub, "psa_nj_nw10")
                sss_w, _, _, _ = compute_win_rate_vs_ml(sub, "psa_nj_sss_linear")
                nj_w, _, _, _ = compute_win_rate_vs_ml(sub, "msa_nj")

                def fmt_w(val: float) -> str:
                    return f"{val:.0f}%" if not np.isnan(val) else "tie"

                annot = (
                    f"Gap: {gap_mean:.1f}%\n"
                    f"vs ML:\n"
                    f"GP10: {fmt_w(gp_w)}\n"
                    f"SSS: {fmt_w(sss_w)}\n"
                    f"NJ: {fmt_w(nj_w)}"
                )
                annot_lines.append((b_idx, annot))
                print(
                    f"{clade:10s} | {label:11s} | N={n_hog:2d} | "
                    f"Gap={gap_mean:5.1f}% | "
                    f"GP10={sub['psa_nj_nw10'].mean():.4f} (win {fmt_w(gp_w)}) | "
                    f"SSS={sub['psa_nj_sss_linear'].mean():.4f} (win {fmt_w(sss_w)}) | "
                    f"NJ={sub['msa_nj'].mean():.4f} (win {fmt_w(nj_w)})"
                )
            else:
                annot_lines.append((b_idx, "N=0"))
                print(f"{clade:10s} | {label:11s} | N= 0")

        for m_idx, (col, label, color, marker) in enumerate(TARGET_METHODS):
            means: List[float] = []
            sems: List[float] = []
            xs: List[float] = []
            for b_idx, (lo, hi, _) in enumerate(SSS_BINS):
                sub = df[(df["mean_sss"] >= lo) & (df["mean_sss"] < hi)]
                vals = sub[col].dropna().to_numpy()
                if len(vals) == 0:
                    continue
                xs.append(x_positions[b_idx] + offsets[m_idx])
                means.append(float(np.mean(vals)))
                sems.append(
                    float(np.std(vals, ddof=1) / np.sqrt(len(vals)))
                    if len(vals) > 1
                    else 0.0
                )
            ax.errorbar(
                xs,
                means,
                yerr=sems,
                fmt=marker + "-",
                color=color,
                label=label,
                capsize=4,
                linewidth=1.8,
                markersize=6.5,
                alpha=0.9,
            )

        for b_idx, text in annot_lines:
            ax.text(
                x_positions[b_idx],
                0.02,
                text,
                transform=ax.get_xaxis_transform(),
                ha="center",
                va="bottom",
                fontsize=7.8,
                bbox=dict(
                    boxstyle="round,pad=0.25",
                    facecolor="#f8f9fa",
                    edgecolor="#cccccc",
                    alpha=0.92,
                ),
            )

        ax.set_xticks(x_positions)
        ax.set_xticklabels(bin_labels)
        ax.set_xlabel("Mean SSS Bin (unitless)")
        ax.set_title(title, fontweight="bold")
        ax.grid(axis="y", linestyle="--", alpha=0.45)
        ax.set_ylim(0.24, 1.04)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.935),
        ncol=4,
        frameon=True,
        framealpha=0.95,
    )
    axes[0].set_ylabel("Original-Tree TCSr2 Score (Mean ± SEM, unitless)")
    fig.suptitle(
        "TCSr2 by Mean SSS Bin (0.2 intervals): MSA+ML vs Global Poisson 10/1 vs SSS linear vs MSA+NJ",
        fontsize=13,
        fontweight="bold",
        y=0.98,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.89])

    for ext in ("png", "pdf"):
        out_path = f"{out_prefix}.{ext}"
        fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_seqlen_binned(
    clade_dfs: Dict[str, pd.DataFrame], out_prefix: str
) -> None:
    """Create 1x2 sequence-length-binned TCSr2 error-bar plot.

    Parameters
    ----------
    clade_dfs : Dict[str, pd.DataFrame]
        Mapping from clade ('eukaryota', 'bacteria') to merged DataFrame.
    out_prefix : str
        Output file path prefix (without extension).
    """
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.titlesize": 12,
            "axes.labelsize": 11,
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "legend.fontsize": 9.5,
        }
    )

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 6.0), sharey=True)
    x_positions = np.arange(len(SEQLEN_BINS), dtype=float)
    offsets = [-0.18, -0.06, 0.06, 0.18]

    print("\n=== Sequence-Length-Binned Summary ===")
    for ax, (clade, title) in zip(
        axes, [("eukaryota", "Eukaryota (N=100)"), ("bacteria", "Bacteria (N=100)")]
    ):
        df = clade_dfs[clade]
        bin_labels: List[str] = []
        annot_lines: List[Tuple[int, str]] = []

        for b_idx, (lo, hi, label) in enumerate(SEQLEN_BINS):
            sub = df[(df["mean_seq_len"] >= lo) & (df["mean_seq_len"] < hi)]
            n_hog = len(sub)
            bin_labels.append(f"{label}\n(N={n_hog})")
            gp_w, _, _, _ = compute_win_rate_vs_ml(sub, "psa_nj_nw10")
            sss_w, _, _, _ = compute_win_rate_vs_ml(sub, "psa_nj_sss_linear")
            nj_w, _, _, _ = compute_win_rate_vs_ml(sub, "msa_nj")

            def fmt_w(val: float) -> str:
                return f"{val:.0f}%" if not np.isnan(val) else "tie"

            annot = (
                f"vs ML:\n"
                f"GP10: {fmt_w(gp_w)}\n"
                f"SSS: {fmt_w(sss_w)}\n"
                f"NJ: {fmt_w(nj_w)}"
            )
            annot_lines.append((b_idx, annot))
            print(
                f"{clade:10s} | {label:11s} | N={n_hog:2d} | "
                f"ML={sub['msa_ml'].mean():.4f} | "
                f"GP10={sub['psa_nj_nw10'].mean():.4f} (win {fmt_w(gp_w)}) | "
                f"SSS={sub['psa_nj_sss_linear'].mean():.4f} (win {fmt_w(sss_w)}) | "
                f"NJ={sub['msa_nj'].mean():.4f} (win {fmt_w(nj_w)})"
            )

        for m_idx, (col, label, color, marker) in enumerate(TARGET_METHODS):
            means: List[float] = []
            sems: List[float] = []
            xs: List[float] = []
            for b_idx, (lo, hi, _) in enumerate(SEQLEN_BINS):
                sub = df[(df["mean_seq_len"] >= lo) & (df["mean_seq_len"] < hi)]
                vals = sub[col].dropna().to_numpy()
                if len(vals) == 0:
                    continue
                xs.append(x_positions[b_idx] + offsets[m_idx])
                means.append(float(np.mean(vals)))
                sems.append(
                    float(np.std(vals, ddof=1) / np.sqrt(len(vals)))
                    if len(vals) > 1
                    else 0.0
                )
            ax.errorbar(
                xs,
                means,
                yerr=sems,
                fmt=marker + "-",
                color=color,
                label=label,
                capsize=4,
                linewidth=1.8,
                markersize=6.5,
                alpha=0.9,
            )

        for b_idx, text in annot_lines:
            ax.text(
                x_positions[b_idx],
                0.02,
                text,
                transform=ax.get_xaxis_transform(),
                ha="center",
                va="bottom",
                fontsize=8.2,
                bbox=dict(
                    boxstyle="round,pad=0.25",
                    facecolor="#f8f9fa",
                    edgecolor="#cccccc",
                    alpha=0.92,
                ),
            )

        ax.set_xticks(x_positions)
        ax.set_xticklabels(bin_labels)
        ax.set_xlabel("Mean Sequence Length Bin (aa)")
        ax.set_title(title, fontweight="bold")
        ax.grid(axis="y", linestyle="--", alpha=0.45)
        ax.set_ylim(0.30, 1.03)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 0.935),
        ncol=4,
        frameon=True,
        framealpha=0.95,
    )
    axes[0].set_ylabel("Original-Tree TCSr2 Score (Mean ± SEM, unitless)")
    fig.suptitle(
        "TCSr2 by Mean Sequence Length Bin: MSA+ML vs Global Poisson 10/1 vs SSS linear vs MSA+NJ",
        fontsize=13,
        fontweight="bold",
        y=0.98,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.89])

    for ext in ("png", "pdf"):
        out_path = f"{out_prefix}.{ext}"
        fig.savefig(out_path, dpi=300)
    plt.close(fig)


def main() -> None:
    """Run data loading and generate both binned TCSr2 figures."""
    os.makedirs(OUT_DIR, exist_ok=True)
    clade_dfs = {
        "eukaryota": load_clade_dataframe("eukaryota"),
        "bacteria": load_clade_dataframe("bacteria"),
    }
    plot_sss_binned(
        clade_dfs, os.path.join(OUT_DIR, "sss_binned_tcsr2_4methods")
    )
    plot_seqlen_binned(
        clade_dfs, os.path.join(OUT_DIR, "seqlen_binned_tcsr2_4methods")
    )


if __name__ == "__main__":
    main()
