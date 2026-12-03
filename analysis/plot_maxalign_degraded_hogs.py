"""Analyze and plot how MaxAlign affects HOGs that degraded upon sequence addition.

Compares `maxa_off_keep_on` vs `maxa_on_keep_on` (across all 5 E-values)
stratified by baseline effect of sequence addition:
  - Degraded:  tcsr2_enr(maxa_off) < tcsr2_ori
  - Improved:  tcsr2_enr(maxa_off) > tcsr2_ori

Outputs `results_evalue_bench/plots/maxalign_effect_on_degraded_hogs.{png,pdf}`.
"""

from __future__ import annotations

import os
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(REPO_ROOT, "results_evalue_bench", "plots")

METHODS: List[Tuple[str, str]] = [
    ("msa_ml", "MSA+ML"),
    ("msa_nj", "MSA+NJ"),
    ("fastme_poisson", "FastME\n(Poisson)"),
    ("gs_poisson", "Graph\nSplitting"),
]


def load_paired_maxalign(clade: str, keep: str = "keep_on") -> pd.DataFrame:
    """Load paired `maxa_off` vs `maxa_on` TCSr2 scores with `tcsr2_ori`.

    Parameters
    ----------
    clade : str
        Clade name ('eukaryota' or 'bacteria').
    keep : str, optional
        Keep-length variant ('keep_on' or 'keep_off'), by default 'keep_on'.

    Returns
    -------
    pd.DataFrame
        DataFrame with `tcsr2_ori`, `tcsr2_enr_off`, `tcsr2_enr_on`,
        `deg_off` (= off - ori, unitless), and `maxa_diff` (= on - off, unitless).
    """
    ori = pd.read_csv(
        os.path.join(REPO_ROOT, "results_evalue_bench", clade, "report", "ori_tcs_summary.tsv"),
        sep="\t",
    )
    tcs = pd.read_csv(
        os.path.join(REPO_ROOT, "results_evalue_bench", clade, "report", "tcs_summary.tsv"),
        sep="\t",
    )
    merged = tcs.merge(
        ori[["family_id", "method", "tcsr2_ori"]],
        on=["family_id", "method"],
        how="left",
    )
    sub_off = merged[merged["variant"] == f"maxa_off_{keep}"].set_index(
        ["family_id", "evalue", "method"]
    )
    sub_on = merged[merged["variant"] == f"maxa_on_{keep}"].set_index(
        ["family_id", "evalue", "method"]
    )
    joined = sub_off[["tcsr2_enr", "tcsr2_ori"]].join(
        sub_on[["tcsr2_enr"]], lsuffix="_off", rsuffix="_on"
    )
    joined["deg_off"] = joined["tcsr2_enr_off"] - joined["tcsr2_ori"]
    joined["maxa_diff"] = joined["tcsr2_enr_on"] - joined["tcsr2_enr_off"]
    return joined


def plot_maxalign_degraded(out_prefix: str) -> None:
    """Generate 2x2 summary figure of MaxAlign effect on degraded vs improved HOGs.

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
            "xtick.labelsize": 9.5,
            "ytick.labelsize": 9.5,
            "legend.fontsize": 9,
        }
    )

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 8.6))
    clades: List[Tuple[str, str]] = [
        ("eukaryota", "Eukaryota"),
        ("bacteria", "Bacteria"),
    ]
    x = np.arange(len(METHODS), dtype=float)
    width = 0.34

    for row_idx, (clade, clade_label) in enumerate(clades):
        df = load_paired_maxalign(clade, keep="keep_on")
        ax_diff = axes[row_idx, 0]
        ax_outcome = axes[row_idx, 1]

        deg_means, deg_sems, deg_ns = [], [], []
        imp_means, imp_sems, imp_ns = [], [], []

        pct_rec, pct_imp_only, pct_same, pct_worse = [], [], [], []

        for m_key, _ in METHODS:
            jm = df.xs(m_key, level="method")
            deg = jm[jm["deg_off"] < -1e-9]
            imp = jm[jm["deg_off"] > 1e-9]

            deg_vals = deg["maxa_diff"].dropna().to_numpy()
            imp_vals = imp["maxa_diff"].dropna().to_numpy()

            deg_means.append(float(np.mean(deg_vals)))
            deg_sems.append(float(np.std(deg_vals, ddof=1) / np.sqrt(len(deg_vals))))
            deg_ns.append(len(deg_vals))

            imp_means.append(float(np.mean(imp_vals)))
            imp_sems.append(float(np.std(imp_vals, ddof=1) / np.sqrt(len(imp_vals))))
            imp_ns.append(len(imp_vals))

            n_deg = len(deg)
            n_rec = int((deg["tcsr2_enr_on"] >= deg["tcsr2_ori"] - 1e-9).sum())
            n_up_not_rec = int(
                (
                    (deg["maxa_diff"] > 1e-9)
                    & (deg["tcsr2_enr_on"] < deg["tcsr2_ori"] - 1e-9)
                ).sum()
            )
            n_same = int((deg["maxa_diff"].abs() <= 1e-9).sum())
            n_down = int((deg["maxa_diff"] < -1e-9).sum())

            pct_rec.append(100.0 * n_rec / n_deg)
            pct_imp_only.append(100.0 * n_up_not_rec / n_deg)
            pct_same.append(100.0 * n_same / n_deg)
            pct_worse.append(100.0 * n_down / n_deg)

        # Left panel: Mean MaxAlign TCSr2 change (Degraded vs Improved)
        bars_deg = ax_diff.bar(
            x - width / 2,
            deg_means,
            width,
            yerr=deg_sems,
            capsize=4,
            color="#2ca02c",
            alpha=0.88,
            label="Originally Degraded (enr < ori)",
        )
        bars_imp = ax_diff.bar(
            x + width / 2,
            imp_means,
            width,
            yerr=imp_sems,
            capsize=4,
            color="#d62728",
            alpha=0.82,
            label="Originally Improved (enr > ori)",
        )
        ax_diff.axhline(0.0, color="black", linewidth=1.0, linestyle="--")

        for b_idx, bar in enumerate(bars_deg):
            h = bar.get_height()
            ax_diff.text(
                bar.get_x() + bar.get_width() / 2,
                h + deg_sems[b_idx] + 0.004,
                f"{h:+.3f}\n(n={deg_ns[b_idx]})",
                ha="center",
                va="bottom",
                fontsize=7.8,
            )
        for b_idx, bar in enumerate(bars_imp):
            h = bar.get_height()
            y_pos = h - imp_sems[b_idx] - 0.004 if h < 0 else h + imp_sems[b_idx] + 0.004
            va = "top" if h < 0 else "bottom"
            ax_diff.text(
                bar.get_x() + bar.get_width() / 2,
                y_pos,
                f"{h:+.3f}\n(n={imp_ns[b_idx]})",
                ha="center",
                va=va,
                fontsize=7.8,
            )

        ax_diff.set_xticks(x)
        ax_diff.set_xticklabels([m[1] for m in METHODS])
        ax_diff.set_ylabel("Mean ΔTCSr2 by MaxAlign (on − off, unitless)")
        ax_diff.set_title(
            f"{clade_label}: MaxAlign Effect by Baseline Outcome", fontweight="bold"
        )
        ax_diff.set_ylim(-0.06, 0.20)
        ax_diff.grid(axis="y", linestyle="--", alpha=0.45)
        ax_diff.legend(loc="upper left", frameon=True, framealpha=0.92)

        # Right panel: Outcome breakdown among Originally Degraded HOGs
        b1 = np.array(pct_rec)
        b2 = np.array(pct_imp_only)
        b3 = np.array(pct_same)
        b4 = np.array(pct_worse)

        ax_outcome.bar(x, b1, 0.55, color="#1b9e77", label="Recovered to ≥ ori")
        ax_outcome.bar(x, b2, 0.55, bottom=b1, color="#a6d854", label="Improved (still < ori)")
        ax_outcome.bar(x, b3, 0.55, bottom=b1 + b2, color="#bdbdbd", label="Unchanged")
        ax_outcome.bar(x, b4, 0.55, bottom=b1 + b2 + b3, color="#e78ac3", label="Worsened further")

        for idx in range(len(METHODS)):
            ax_outcome.text(
                x[idx],
                b1[idx] / 2,
                f"{b1[idx]:.0f}%",
                ha="center",
                va="center",
                color="white",
                fontweight="bold",
                fontsize=9,
            )
            if b2[idx] >= 10:
                ax_outcome.text(
                    x[idx],
                    b1[idx] + b2[idx] / 2,
                    f"{b2[idx]:.0f}%",
                    ha="center",
                    va="center",
                    color="#222222",
                    fontweight="bold",
                    fontsize=8.5,
                )

        ax_outcome.set_xticks(x)
        ax_outcome.set_xticklabels(
            [f"{m[1]}\n(n={deg_ns[i]})" for i, m in enumerate(METHODS)]
        )
        ax_outcome.set_ylabel("Share of Originally Degraded HOGs (%)")
        ax_outcome.set_title(
            f"{clade_label}: Fate of Degraded HOGs After MaxAlign", fontweight="bold"
        )
        ax_outcome.set_ylim(0, 118)
        ax_outcome.grid(axis="y", linestyle="--", alpha=0.45)
        ax_outcome.legend(loc="upper right", frameon=True, framealpha=0.92, ncol=2)

    fig.suptitle(
        "How MaxAlign Changes HOGs That Originally Degraded Upon Sequence Addition (--addfragments, keeplength, 5 E-values)",
        fontsize=12.5,
        fontweight="bold",
        y=0.98,
    )
    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])

    os.makedirs(OUT_DIR, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(f"{out_prefix}.{ext}", dpi=300)
    plt.close(fig)


def main() -> None:
    """Generate MaxAlign effect figure."""
    plot_maxalign_degraded(
        os.path.join(OUT_DIR, "maxalign_effect_on_degraded_hogs")
    )


if __name__ == "__main__":
    main()
