#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_within_hog_ranks.py
========================
Generates Within-HOG Mean Rank (Mean ± SD with underlying jittered scatter and
Best-method highlight) plots for Eukaryota (50 taxa, N=100) and Bacteria
(50 taxa, N=100), for:
1. Original trees (ori): TCSr2 and TCS
2. Amplified+pruned trees (enr at E=1e-3, maxa_off_keep_on & maxa_on_keep_on): TCSr2 and TCS
3. Improvement ratio Delta_{M+T} (at E=1e-3, maxa_off_keep_on): TCSr2 and TCS
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analysis.plot_evalue_benchmark import find_tsv, load_and_compute_deltas

plt.rcParams.update({
    "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica", "sans-serif"],
    "font.size": 11,
    "axes.labelsize": 12,
    "axes.titlesize": 13,
    "xtick.labelsize": 10.5,
    "ytick.labelsize": 10.5,
    "figure.titlesize": 15,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "grid.linestyle": "--",
})

MethodSpec = Tuple[str, str, str, str]

CORE_7_METHODS: List[MethodSpec] = [
    ("msa_ml", "MSA+ML (IQ-TREE 2)", "#2980b9", "o"),
    ("fastme_poisson", "MSA+FastME (-n -s)", "#d35400", "p"),
    ("msa_nj", "MSA+RapidNJ", "#e67e22", "s"),
    ("psa_nj_nw10", "PSA+RapidNJ (NW -10/-1)", "#27ae60", "^"),
    ("psa_fastme_nw10", "PSA+FastME (NW -10/-1)", "#1e8449", "v"),
    ("psa_nj_sss_linear", "PSA+RapidNJ (SSS linear)", "#16a085", "P"),
    ("gs_poisson", "GS (Poisson)", "#c0392b", "D"),
]

ALL_14_METHODS: List[MethodSpec] = [
    ("msa_ml", "MSA+ML (IQ-TREE 2)", "#2980b9", "o"),
    ("fastme_poisson", "MSA+FastME (-n -s)", "#d35400", "p"),
    ("msa_nj", "MSA+RapidNJ", "#e67e22", "s"),
    ("gs_poisson", "GS (Poisson)", "#c0392b", "D"),
    ("psa_nj_nw10", "NW(-10/-1) RapidNJ", "#27ae60", "^"),
    ("psa_fastme_nw10", "NW(-10/-1) FastME", "#1e8449", "v"),
    ("psa_nj_nw20", "NW(-20/-2) RapidNJ", "#2ecc71", "<"),
    ("psa_fastme_nw20", "NW(-20/-2) FastME", "#117864", ">"),
    ("psa_nj_sw10", "Local(-10/-1) RapidNJ", "#3498db", "h"),
    ("psa_fastme_sw10", "Local(-10/-1) FastME", "#1f618d", "H"),
    ("psa_nj_sw20", "Local(-20/-2) RapidNJ", "#f39c12", "8"),
    ("psa_fastme_sw20", "Local(-20/-2) FastME", "#b9770e", "*"),
    ("psa_nj_sss_linear", "SSS linear RapidNJ", "#16a085", "P"),
    ("psa_fastme_sss_linear", "SSS linear FastME", "#8e44ad", "X"),
]


def compute_within_hog_ranks(
    df_long: pd.DataFrame,
    value_col: str,
    methods: List[MethodSpec],
) -> pd.DataFrame:
    """
    Pivot long-format scores to wide per-HOG table and compute within-HOG ranks
    (1.0 = highest score = Best).

    Parameters
    ----------
    df_long : pd.DataFrame
        DataFrame with 'family_id', 'method', and value_col. (unitless)
    value_col : str
        Score column to rank. (unitless)
    methods : List[MethodSpec]
        List of (method_key, label, color, marker). (unitless)

    Returns
    -------
    pd.DataFrame
        Wide DataFrame containing 'rank_<method>' columns. (unitless)
    """
    m_keys = [m[0] for m in methods]
    sub = df_long[df_long["method"].isin(m_keys)].copy()
    sub[value_col] = pd.to_numeric(sub[value_col], errors="coerce")
    wide = sub.pivot_table(index="family_id", columns="method", values=value_col, aggfunc="mean")
    wide = wide.dropna(subset=[k for k in m_keys if k in wide.columns])
    ranks = wide.rank(axis=1, ascending=False, method="average")
    ranks.columns = [f"rank_{c}" for c in ranks.columns]
    return ranks.reset_index()


def plot_rank_1x2(
    ranked_by_taxon: Dict[str, pd.DataFrame],
    methods: List[MethodSpec],
    title: str,
    out_stem: str,
    out_dir: Path,
) -> None:
    """
    Plot a 1x2 Within-HOG Mean Rank (Mean ± SD + jittered scatter + Best badge) figure.

    Parameters
    ----------
    ranked_by_taxon : Dict[str, pd.DataFrame]
        Mapping from taxon ('eukaryota', 'bacteria') to wide ranked DataFrame. (unitless)
    methods : List[MethodSpec]
        Method specifications. (unitless)
    title : str
        Figure super-title. (unitless)
    out_stem : str
        Output filename stem. (unitless)
    out_dir : Path
        Output directory. (unitless)
    """
    taxa_specs = [
        ("eukaryota", "Eukaryota (50 taxa, N=100)"),
        ("bacteria", "Bacteria (50 taxa, N=100)"),
    ]
    n_methods = len(methods)
    fig_w = 15.0 if n_methods <= 8 else 19.5
    fig, axes = plt.subplots(1, 2, figsize=(fig_w, 6.2), sharey=True)
    rng = np.random.default_rng(42)

    y_max_rank = float(n_methods)
    y_upper_lim = y_max_rank + 1.45
    yticks = list(range(1, n_methods + 1))

    for ax_idx, (taxon, panel_title) in enumerate(taxa_specs):
        ax = axes[ax_idx]
        df_r = ranked_by_taxon[taxon]
        x_coords = np.arange(n_methods)

        means = [float(df_r[f"rank_{m[0]}"].mean()) for m in methods]
        sds = [float(df_r[f"rank_{m[0]}"].std(ddof=1)) for m in methods]
        best_idx = int(np.argmin(means))

        for m_idx, (m_key, _, color, marker) in enumerate(methods):
            vals = df_r[f"rank_{m_key}"].dropna().to_numpy(dtype=float)
            mean_val = means[m_idx]
            sd_val = sds[m_idx]
            is_best = m_idx == best_idx

            # 1. Underlying jittered scatter
            x_jit = m_idx + rng.uniform(-0.14, 0.14, size=len(vals))
            y_jit = vals + rng.uniform(-0.07, 0.07, size=len(vals))
            ax.scatter(
                x_jit, y_jit, color=color, alpha=0.28, s=20, edgecolors="none", zorder=2,
            )

            # 2. Foreground Error Bar (Mean ± SD)
            ax.errorbar(
                m_idx, mean_val, yerr=sd_val,
                fmt="none", ecolor="black", elinewidth=2.4, capsize=5.5, capthick=1.8, zorder=4,
            )

            # 3. Mean Marker
            ax.scatter(
                m_idx, mean_val,
                color=color,
                edgecolors="gold" if is_best else "black",
                linewidths=2.2 if is_best else 1.4,
                s=135 if is_best else 105,
                marker=marker,
                zorder=5,
            )

            # 4. Mean Rank badge
            suffix = "\n(Best)" if is_best else ""
            ax.annotate(
                f"{mean_val:.2f}{suffix}",
                xy=(m_idx, mean_val + sd_val),
                xytext=(0, 6),
                textcoords="offset points",
                ha="center", va="bottom",
                fontsize=9.0 if n_methods > 8 else (10.5 if is_best else 9.8),
                fontweight="bold" if is_best else "normal",
                color="#8e44ad" if is_best else "#222222",
                bbox=dict(
                    boxstyle="round,pad=0.22",
                    facecolor="#f5eef8" if is_best else "white",
                    edgecolor="#8e44ad" if is_best else "#cccccc",
                    linewidth=1.2 if is_best else 0.6,
                    alpha=0.92,
                ),
            )

        ax.set_title(panel_title, fontweight="bold", fontsize=13)
        ax.set_xticks(x_coords)
        ax.set_xticklabels(
            [m[1] for m in methods],
            rotation=28 if n_methods > 8 else 20,
            ha="right",
            fontsize=9.5 if n_methods > 8 else 10.2,
        )
        if ax_idx == 0:
            ax.set_ylabel(
                f"Within-HOG Mean Rank (1.0=Best, {y_max_rank:.1f}=Worst)",
                fontsize=11.5,
            )
        ax.set_xlim(-0.6, n_methods - 0.4)
        ax.set_ylim(0.5, y_upper_lim)
        ax.set_yticks(yticks)

    plt.suptitle(
        f"{title}\nMean ± SD with Underlying Scatter",
        fontweight="bold", y=1.01, fontsize=14.5,
    )
    plt.tight_layout()

    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"{out_stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(out_dir / f"{out_stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_dir / out_stem}.png")


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot Within-HOG Mean Rank scatter+errorbar figures")
    parser.add_argument("--results-dir", default="results_evalue_bench", help="Results base directory")
    args = parser.parse_args()

    base_dir = Path(args.results_dir)
    out_dir = base_dir / "plots" / "ranks"
    msa_set = {"msa_ml", "fastme_poisson", "msa_nj", "gs_poisson"}

    for metric_prefix in ["tcsr2", "tcs"]:
        # 1. ori trees
        ori_ranked_7: Dict[str, pd.DataFrame] = {}
        ori_ranked_14: Dict[str, pd.DataFrame] = {}
        for taxon in ["eukaryota", "bacteria"]:
            ori_tsv = find_tsv(base_dir / taxon, "ori_tcs_summary.tsv")
            df_ori = pd.read_csv(ori_tsv, sep="\t")
            ori_ranked_7[taxon] = compute_within_hog_ranks(df_ori, f"{metric_prefix}_ori", CORE_7_METHODS)
            ori_ranked_14[taxon] = compute_within_hog_ranks(df_ori, f"{metric_prefix}_ori", ALL_14_METHODS)

        plot_rank_1x2(
            ori_ranked_7, CORE_7_METHODS,
            f"{metric_prefix.upper()} Original Tree (ori) Within-HOG Mean Rank (7 Methods)",
            f"rank_ori_{metric_prefix}_7methods", out_dir,
        )
        plot_rank_1x2(
            ori_ranked_14, ALL_14_METHODS,
            f"{metric_prefix.upper()} Original Tree (ori) Within-HOG Mean Rank (14 Methods)",
            f"rank_ori_{metric_prefix}_14methods", out_dir,
        )

        # 2. enr & Delta_{M+T} at E=1e-3 (maxa_off_keep_on)
        enr_ranked_7: Dict[str, pd.DataFrame] = {}
        enr_ranked_14: Dict[str, pd.DataFrame] = {}
        dmt_ranked_7: Dict[str, pd.DataFrame] = {}
        dmt_ranked_14: Dict[str, pd.DataFrame] = {}
        for taxon in ["eukaryota", "bacteria"]:
            df = load_and_compute_deltas(base_dir / taxon)
            sub_e = df[df["evalue_str"] == "1e-3"].copy()
            sub_e = sub_e[
                (sub_e["method"].isin(msa_set) & (sub_e["variant"] == "maxa_off_keep_on"))
                | (~sub_e["method"].isin(msa_set))
            ]
            enr_ranked_7[taxon] = compute_within_hog_ranks(sub_e, f"{metric_prefix}_enr", CORE_7_METHODS)
            enr_ranked_14[taxon] = compute_within_hog_ranks(sub_e, f"{metric_prefix}_enr", ALL_14_METHODS)
            dmt_ranked_7[taxon] = compute_within_hog_ranks(sub_e, f"delta_mt_{metric_prefix}", CORE_7_METHODS)
            dmt_ranked_14[taxon] = compute_within_hog_ranks(sub_e, f"delta_mt_{metric_prefix}", ALL_14_METHODS)

        plot_rank_1x2(
            enr_ranked_7, CORE_7_METHODS,
            f"{metric_prefix.upper()} Enriched Tree (enr, E=1e-3) Within-HOG Mean Rank (7 Methods)",
            f"rank_enr_{metric_prefix}_e1e-3_7methods", out_dir,
        )
        plot_rank_1x2(
            enr_ranked_14, ALL_14_METHODS,
            f"{metric_prefix.upper()} Enriched Tree (enr, E=1e-3) Within-HOG Mean Rank (14 Methods)",
            f"rank_enr_{metric_prefix}_e1e-3_14methods", out_dir,
        )
        plot_rank_1x2(
            dmt_ranked_7, CORE_7_METHODS,
            f"{metric_prefix.upper()} Improvement (Delta_{{M+T}}, E=1e-3) Within-HOG Mean Rank (7 Methods)",
            f"rank_delta_mt_{metric_prefix}_e1e-3_7methods", out_dir,
        )
        plot_rank_1x2(
            dmt_ranked_14, ALL_14_METHODS,
            f"{metric_prefix.upper()} Improvement (Delta_{{M+T}}, E=1e-3) Within-HOG Mean Rank (14 Methods)",
            f"rank_delta_mt_{metric_prefix}_e1e-3_14methods", out_dir,
        )


if __name__ == "__main__":
    main()
