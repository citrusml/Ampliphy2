#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_gtdb_bacteria.py
=====================
Generate GTDB-based TCSr2 plots for Bacteria (N=100 HOGs, 50 taxa), including
`msa_ml_est` (IQ-TREE 2 ModelFinder) from `results_ml_est`:
1. Standalone Bacteria (GTDB) Within-HOG Mean Rank (Mean ± SD + scatter, 8 & 15 methods).
2. Standalone Bacteria (GTDB) Raw TCSr2 Score (Mean ± SEM, 8 & 15 methods).
3. Side-by-side 1x2 NCBI vs GTDB comparison for Bacteria (Rank & Raw Score, 8 & 15 methods).
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analysis.plot_evalue_benchmark import find_tsv
from analysis.plot_ori_with_ml_est import (
    ALL_15_METHODS,
    CORE_8_METHODS,
    MethodSpec,
    compute_ml_est_scores,
)
from analysis.plot_within_hog_ranks import compute_within_hog_ranks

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


def _draw_rank_panel(
    ax: plt.Axes,
    df_r: pd.DataFrame,
    methods: List[MethodSpec],
    panel_title: str,
    show_ylabel: bool,
    rng: np.random.Generator,
) -> None:
    """
    Draw a single Within-HOG Mean Rank panel (Mean ± SD + jittered scatter + Best badge).

    Parameters
    ----------
    ax : plt.Axes
        Target matplotlib Axes. (unitless)
    df_r : pd.DataFrame
        Wide ranked DataFrame with `rank_<method>` columns. (unitless)
    methods : List[MethodSpec]
        Method specifications. (unitless)
    panel_title : str
        Panel title. (unitless)
    show_ylabel : bool
        Whether to draw y-axis label. (unitless)
    rng : np.random.Generator
        Random generator for jittered scatter. (unitless)
    """
    n_methods = len(methods)
    x_coords = np.arange(n_methods)
    y_max_rank = float(n_methods)
    y_upper_lim = y_max_rank + 1.45
    yticks = list(range(1, n_methods + 1))

    means = [float(df_r[f"rank_{m[0]}"].mean()) for m in methods]
    sds = [float(df_r[f"rank_{m[0]}"].std(ddof=1)) for m in methods]
    best_idx = int(np.argmin(means))

    for m_idx, (m_key, _, color, marker) in enumerate(methods):
        vals = df_r[f"rank_{m_key}"].dropna().to_numpy(dtype=float)
        mean_val, sd_val = means[m_idx], sds[m_idx]
        is_best = m_idx == best_idx

        x_jit = m_idx + rng.uniform(-0.14, 0.14, size=len(vals))
        y_jit = vals + rng.uniform(-0.07, 0.07, size=len(vals))
        ax.scatter(x_jit, y_jit, color=color, alpha=0.28, s=20, edgecolors="none", zorder=2)

        ax.errorbar(
            m_idx, mean_val, yerr=sd_val,
            fmt="none", ecolor="black", elinewidth=2.4, capsize=5.5, capthick=1.8, zorder=4,
        )
        ax.scatter(
            m_idx, mean_val,
            color=color,
            edgecolors="gold" if is_best else "black",
            linewidths=2.2 if is_best else 1.4,
            s=135 if is_best else 105,
            marker=marker,
            zorder=5,
        )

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
    if show_ylabel:
        ax.set_ylabel(
            f"Within-HOG Mean Rank (1.0=Best, {y_max_rank:.1f}=Worst)",
            fontsize=11.5,
        )
    ax.set_xlim(-0.6, n_methods - 0.4)
    ax.set_ylim(0.5, y_upper_lim)
    ax.set_yticks(yticks)


def _draw_raw_panel(
    ax: plt.Axes,
    df_t: pd.DataFrame,
    methods: List[MethodSpec],
    panel_title: str,
    show_ylabel: bool,
) -> None:
    """
    Draw a single Raw TCSr2 Score panel (Mean ± SEM + Best badge).

    Parameters
    ----------
    ax : plt.Axes
        Target matplotlib Axes. (unitless)
    df_t : pd.DataFrame
        Long DataFrame with 'method' and 'tcsr2_ori'. (unitless)
    methods : List[MethodSpec]
        Method specifications. (unitless)
    panel_title : str
        Panel title. (unitless)
    show_ylabel : bool
        Whether to draw y-axis label. (unitless)
    """
    n_methods = len(methods)
    x_coords = np.arange(n_methods)
    means, sems = [], []
    for m_key, _, _, _ in methods:
        vals = pd.to_numeric(
            df_t[df_t["method"] == m_key]["tcsr2_ori"], errors="coerce"
        ).dropna().to_numpy(dtype=float)
        n_val = len(vals)
        means.append(float(np.mean(vals)) if n_val > 0 else np.nan)
        sems.append(float(np.std(vals, ddof=1) / np.sqrt(n_val)) if n_val > 1 else 0.0)

    best_idx = int(np.nanargmax(means))
    for m_idx, (_, _, color, marker) in enumerate(methods):
        mv, sv = means[m_idx], sems[m_idx]
        if not np.isfinite(mv):
            continue
        is_best = m_idx == best_idx
        ax.errorbar(
            m_idx, mv, yerr=sv,
            fmt="none", ecolor="black" if is_best else color,
            elinewidth=2.2 if is_best else 1.8, capsize=5.0, capthick=1.6, zorder=4,
        )
        ax.scatter(
            m_idx, mv,
            color=color,
            edgecolors="gold" if is_best else "black",
            linewidths=2.2 if is_best else 1.2,
            s=145 if is_best else 100,
            marker=marker,
            zorder=5,
        )
        suffix = "\n(Best)" if is_best else ""
        ax.annotate(
            f"{mv:.3f}{suffix}",
            xy=(m_idx, mv + sv),
            xytext=(0, 6),
            textcoords="offset points",
            ha="center", va="bottom",
            fontsize=8.6 if n_methods > 8 else (10.2 if is_best else 9.5),
            fontweight="bold" if is_best else "normal",
            color="#8e44ad" if is_best else "#222222",
            bbox=dict(
                boxstyle="round,pad=0.20",
                facecolor="#f5eef8" if is_best else "white",
                edgecolor="#8e44ad" if is_best else "#cccccc",
                linewidth=1.2 if is_best else 0.6,
                alpha=0.92,
            ),
        )

    valid_low = [m - s for m, s in zip(means, sems) if np.isfinite(m)]
    valid_high = [m + s for m, s in zip(means, sems) if np.isfinite(m)]
    ax.set_ylim(max(0.0, min(valid_low) - 0.03), min(1.03, max(valid_high) + 0.045))
    ax.set_xlim(-0.6, n_methods - 0.4)
    ax.set_title(panel_title, fontweight="bold", fontsize=13)
    ax.set_xticks(x_coords)
    ax.set_xticklabels(
        [m[1] for m in methods],
        rotation=28 if n_methods > 8 else 22,
        ha="right",
        fontsize=9.3 if n_methods > 8 else 10.0,
    )
    if show_ylabel:
        ax.set_ylabel("Raw TCSr2 Score (Mean ± SEM, unitless)", fontsize=11.5)


def save_figure(fig: plt.Figure, out_dir: Path, out_stem: str) -> None:
    """Save figure as 300 DPI PNG and PDF."""
    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"{out_stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(out_dir / f"{out_stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_dir / out_stem}.png")


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot GTDB-based Bacteria TCSr2 results")
    parser.add_argument("--results-dir", default="results_evalue_bench")
    parser.add_argument("--ml-est-dir", default="results_ml_est")
    parser.add_argument("--gtdb-tsv", default="results_evalue_bench/gtdb_ori_tcs_summary.tsv")
    parser.add_argument("--gtdb-taxa", default="taxonomy/gtdb_bac_taxa.tsv")
    parser.add_argument("--ncbi-taxa", default="ampliphy-analysis/dataset/bac_taxa.tsv")
    args = parser.parse_args()

    base_dir = Path(args.results_dir)
    ml_est_dir = Path(args.ml_est_dir)
    out_dir = base_dir / "plots" / "gtdb"

    # 1. Load GTDB scores + msa_ml_est
    df_gtdb_base = pd.read_csv(args.gtdb_tsv, sep="\t")[["family_id", "method", "tcsr2_ori"]]
    df_ml_est_gtdb = compute_ml_est_scores(
        df_gtdb_base["family_id"].tolist(), "bac", ml_est_dir, Path(args.gtdb_taxa)
    )
    df_gtdb = pd.concat([df_gtdb_base, df_ml_est_gtdb], ignore_index=True)

    # 2. Load NCBI scores + msa_ml_est for side-by-side comparison
    ori_tsv_ncbi = find_tsv(base_dir / "bacteria", "ori_tcs_summary.tsv")
    df_ncbi_base = pd.read_csv(ori_tsv_ncbi, sep="\t")[["family_id", "method", "tcsr2_ori"]]
    df_ml_est_ncbi = compute_ml_est_scores(
        df_ncbi_base["family_id"].tolist(), "bac", ml_est_dir, Path(args.ncbi_taxa)
    )
    df_ncbi = pd.concat([df_ncbi_base, df_ml_est_ncbi], ignore_index=True)

    summary_rows: List[Dict[str, object]] = []
    rng = np.random.default_rng(42)

    for tag, methods in [("8methods", CORE_8_METHODS), ("15methods", ALL_15_METHODS)]:
        n_m = len(methods)
        ranked_gtdb = compute_within_hog_ranks(df_gtdb, "tcsr2_ori", methods)
        ranked_ncbi = compute_within_hog_ranks(df_ncbi, "tcsr2_ori", methods)

        # Standalone Bacteria GTDB Rank
        fig_w_single = 8.5 if n_m <= 8 else 11.2
        fig, ax = plt.subplots(1, 1, figsize=(fig_w_single, 6.2))
        _draw_rank_panel(ax, ranked_gtdb, methods, "Bacteria - GTDB R232 (50 taxa, N=100)", True, rng)
        plt.suptitle(
            f"TCSr2 Original Tree (ori) Within-HOG Mean Rank with ModelFinder ({n_m} Methods)\n"
            "Mean ± SD with Underlying Scatter",
            fontweight="bold", y=1.02, fontsize=14.0,
        )
        plt.tight_layout()
        save_figure(fig, out_dir, f"rank_ori_tcsr2_gtdb_bacteria_{tag}")

        # Standalone Bacteria GTDB Raw Score
        fig, ax = plt.subplots(1, 1, figsize=(fig_w_single, 6.0))
        _draw_raw_panel(ax, df_gtdb, methods, "Bacteria - GTDB R232 (50 taxa, N=100)", True)
        plt.suptitle(
            f"TCSr2 Original Tree (ori) Raw Score with ModelFinder ({n_m} Methods)\n"
            "Mean ± SEM across N=100 HOGs",
            fontweight="bold", y=1.02, fontsize=14.0,
        )
        plt.tight_layout()
        save_figure(fig, out_dir, f"ori_raw_tcsr2_gtdb_bacteria_{tag}")

        # 1x2 NCBI vs GTDB Rank
        fig_w_pair = 15.5 if n_m <= 8 else 19.5
        fig, axes = plt.subplots(1, 2, figsize=(fig_w_pair, 6.2), sharey=True)
        _draw_rank_panel(axes[0], ranked_ncbi, methods, "Bacteria - NCBI Taxonomy (50 taxa, N=100)", True, rng)
        _draw_rank_panel(axes[1], ranked_gtdb, methods, "Bacteria - GTDB R232 (50 taxa, N=100)", False, rng)
        plt.suptitle(
            f"TCSr2 Original Tree (ori) Within-HOG Mean Rank: NCBI vs GTDB ({n_m} Methods)\n"
            "Mean ± SD with Underlying Scatter",
            fontweight="bold", y=1.01, fontsize=14.5,
        )
        plt.tight_layout()
        save_figure(fig, out_dir, f"rank_ori_tcsr2_ncbi_vs_gtdb_bacteria_{tag}")

        # 1x2 NCBI vs GTDB Raw Score
        fig, axes = plt.subplots(1, 2, figsize=(fig_w_pair, 6.2), sharey=True)
        _draw_raw_panel(axes[0], df_ncbi, methods, "Bacteria - NCBI Taxonomy (50 taxa, N=100)", True)
        _draw_raw_panel(axes[1], df_gtdb, methods, "Bacteria - GTDB R232 (50 taxa, N=100)", False)
        plt.suptitle(
            f"TCSr2 Original Tree (ori) Raw Score: NCBI vs GTDB ({n_m} Methods)\n"
            "Mean ± SEM across N=100 HOGs",
            fontweight="bold", y=1.01, fontsize=14.5,
        )
        plt.tight_layout()
        save_figure(fig, out_dir, f"ori_raw_tcsr2_ncbi_vs_gtdb_bacteria_{tag}")

    # Save summary table (15 methods, GTDB)
    ranked_15 = compute_within_hog_ranks(df_gtdb, "tcsr2_ori", ALL_15_METHODS)
    for m_key, m_label, _, _ in ALL_15_METHODS:
        vals = pd.to_numeric(
            df_gtdb[df_gtdb["method"] == m_key]["tcsr2_ori"], errors="coerce"
        ).dropna().to_numpy(dtype=float)
        r_vals = ranked_15[f"rank_{m_key}"].dropna().to_numpy(dtype=float)
        n_val = len(vals)
        summary_rows.append({
            "method": m_key,
            "label": m_label,
            "n": n_val,
            "mean_tcsr2_gtdb": float(np.mean(vals)),
            "sd_tcsr2_gtdb": float(np.std(vals, ddof=1)),
            "sem_tcsr2_gtdb": float(np.std(vals, ddof=1) / np.sqrt(n_val)),
            "mean_rank_15_gtdb": float(np.mean(r_vals)),
            "sd_rank_15_gtdb": float(np.std(r_vals, ddof=1)),
        })
    pd.DataFrame(summary_rows).to_csv(out_dir / "summary_gtdb_bacteria.tsv", sep="\t", index=False)
    print(f"Saved: {out_dir / 'summary_gtdb_bacteria.tsv'}")


if __name__ == "__main__":
    main()
