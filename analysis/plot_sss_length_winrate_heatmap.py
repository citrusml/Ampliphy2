"""Plot 2D heatmaps of win rates vs MSA+ML across Mean SSS x Sequence Length bins.

Rows: Eukaryota (N=100), Bacteria (N=100)
Cols: MSA+NJ, PSA+NJ (Poisson 10/1), PSA+NJ (SSS linear)
X-axis: Mean SSS in 0.2 intervals ([0.0, 0.2) to [0.8, 1.0])
Y-axis: Mean sequence length (<200, 200-350, 350-500, >=500 aa)

Outputs `results_evalue_bench/plots/sss_seqlen_winrate_heatmap.{png,pdf}`.
"""

from __future__ import annotations

import os
from typing import List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analysis.plot_sss_and_length_bins import (
    SEQLEN_BINS,
    SSS_BINS,
    compute_win_rate_vs_ml,
    load_clade_dataframe,
)


REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(REPO_ROOT, "results_evalue_bench", "plots")

HEATMAP_METHODS: List[Tuple[str, str]] = [
    ("msa_nj", "MSA+NJ vs MSA+ML"),
    ("psa_nj_nw10", "PSA+NJ (Poisson 10/1) vs MSA+ML"),
    ("psa_nj_sss_linear", "PSA+NJ (SSS linear) vs MSA+ML"),
]


def build_winrate_matrix(
    df: pd.DataFrame, method_col: str
) -> Tuple[np.ndarray, List[List[str]]]:
    """Compute 2D win-rate matrix and cell annotation strings.

    Parameters
    ----------
    df : pd.DataFrame
        Merged clade DataFrame from `load_clade_dataframe`.
    method_col : str
        Column name of the method to compare against `msa_ml`.

    Returns
    -------
    Tuple[np.ndarray, List[List[str]]]
        (matrix_pct, annotations) of shape `(len(SEQLEN_BINS), len(SSS_BINS))`
        where `matrix_pct` holds win rates in [0, 100] (%) or NaN if empty/all-tie.
    """
    n_rows = len(SEQLEN_BINS)
    n_cols = len(SSS_BINS)
    mat = np.full((n_rows, n_cols), np.nan, dtype=float)
    annots: List[List[str]] = [["" for _ in range(n_cols)] for _ in range(n_rows)]

    for r_idx, (l_lo, l_hi, _) in enumerate(SEQLEN_BINS):
        for c_idx, (s_lo, s_hi, _) in enumerate(SSS_BINS):
            sub = df[
                (df["mean_seq_len"] >= l_lo)
                & (df["mean_seq_len"] < l_hi)
                & (df["mean_sss"] >= s_lo)
                & (df["mean_sss"] < s_hi)
            ]
            n_hog = len(sub)
            if n_hog == 0:
                annots[r_idx][c_idx] = "—"
                continue
            win_pct, wins, ties, losses = compute_win_rate_vs_ml(sub, method_col)
            if np.isnan(win_pct):
                annots[r_idx][c_idx] = f"tie\n(N={n_hog})"
            else:
                mat[r_idx, c_idx] = win_pct
                annots[r_idx][c_idx] = f"{win_pct:.0f}%\n({wins}-{ties}-{losses})"
    return mat, annots


def plot_winrate_heatmaps(out_prefix: str) -> None:
    """Create 2x3 2D heatmap figure of win rates vs MSA+ML.

    Parameters
    ----------
    out_prefix : str
        Output file prefix (without extension).
    """
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.titlesize": 11.5,
            "axes.labelsize": 10.5,
            "xtick.labelsize": 9.0,
            "ytick.labelsize": 9.5,
        }
    )

    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad(color="#efefef")

    fig, axes = plt.subplots(
        2, 3, figsize=(15.5, 8.2), sharex=True, sharey=True
    )
    clades: List[Tuple[str, str]] = [
        ("eukaryota", "Eukaryota (N=100)"),
        ("bacteria", "Bacteria (N=100)"),
    ]

    x_labels = [lbl for _, _, lbl in SSS_BINS]
    y_labels = [lbl for _, _, lbl in SEQLEN_BINS]

    im = None
    for row_idx, (clade, clade_label) in enumerate(clades):
        df = load_clade_dataframe(clade)
        for col_idx, (m_col, m_title) in enumerate(HEATMAP_METHODS):
            ax = axes[row_idx, col_idx]
            mat, annots = build_winrate_matrix(df, m_col)
            masked = np.ma.masked_invalid(mat)
            im = ax.imshow(
                masked,
                cmap=cmap,
                vmin=0.0,
                vmax=100.0,
                origin="lower",
                aspect="auto",
            )

            # Cell borders
            ax.set_xticks(np.arange(len(SSS_BINS)))
            ax.set_yticks(np.arange(len(SEQLEN_BINS)))
            ax.set_xticks(np.arange(-0.5, len(SSS_BINS), 1), minor=True)
            ax.set_yticks(np.arange(-0.5, len(SEQLEN_BINS), 1), minor=True)
            ax.grid(which="minor", color="white", linestyle="-", linewidth=1.8)
            ax.tick_params(which="minor", bottom=False, left=False)

            for r_idx in range(len(SEQLEN_BINS)):
                for c_idx in range(len(SSS_BINS)):
                    val = mat[r_idx, c_idx]
                    txt = annots[r_idx][c_idx]
                    if np.isnan(val):
                        color = "#888888"
                        weight = "normal"
                    elif val <= 22.0 or val >= 78.0:
                        color = "white"
                        weight = "bold"
                    else:
                        color = "#111111"
                        weight = "bold"
                    ax.text(
                        c_idx,
                        r_idx,
                        txt,
                        ha="center",
                        va="center",
                        color=color,
                        fontsize=8.8,
                        fontweight=weight,
                    )

            if row_idx == 0:
                ax.set_title(m_title, fontweight="bold", pad=8)
            if col_idx == 0:
                ax.set_ylabel(
                    f"{clade_label}\nMean Sequence Length (aa)",
                    fontweight="bold",
                )
            if row_idx == 1:
                ax.set_xlabel("Mean SSS Bin (unitless)")

            ax.set_xticklabels(x_labels, rotation=20, ha="right")
            ax.set_yticklabels(y_labels)

    fig.subplots_adjust(
        left=0.09, right=0.90, top=0.88, bottom=0.11, wspace=0.08, hspace=0.14
    )
    cbar_ax = fig.add_axes([0.92, 0.14, 0.018, 0.71])
    cbar = fig.colorbar(im, cax=cbar_ax)
    cbar.set_label(
        "Win Rate vs MSA+ML (%, excluding ties; cell = W-T-L)", fontsize=10.5
    )

    fig.suptitle(
        "Original-Tree TCSr2 Win Rate vs MSA+ML by Mean SSS and Mean Sequence Length",
        fontsize=13.5,
        fontweight="bold",
        y=0.96,
    )

    os.makedirs(OUT_DIR, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(f"{out_prefix}.{ext}", dpi=300)
    plt.close(fig)


def main() -> None:
    """Generate 2D SSS x sequence-length win-rate heatmaps."""
    plot_winrate_heatmaps(
        os.path.join(OUT_DIR, "sss_seqlen_winrate_heatmap")
    )


if __name__ == "__main__":
    main()
