#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_paper_style.py
===================
Generates AmpliPhy-paper-style figures (clean light-gray grid, no top/right spines,
capless error bars, dodged points with connecting lines, 10^{-100}..10^0 x-ticks):
1. 2x3 Improvement Grid (rows: Eukaryota HOGs / Bacteria HOGs; cols: Delta_{M+T}, Delta_M, Delta_T)
   for both TCS and TCSr2.
2. 1x2 Original Tree (ori) Comparison relative to MSA+ML (= 1.0)
   for both TCS and TCSr2.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analysis.plot_evalue_benchmark import (
    EVALUE_ORDER,
    find_tsv,
    load_and_compute_deltas,
)

plt.rcParams.update({
    "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica", "sans-serif"],
    "font.size": 10.5,
    "axes.labelsize": 11.5,
    "axes.titlesize": 13,
    "xtick.labelsize": 10,
    "ytick.labelsize": 10,
    "legend.fontsize": 9.0,
    "figure.titlesize": 14,
    "axes.edgecolor": "#cccccc",
    "axes.linewidth": 0.8,
})

EVALUE_TEX_LABELS: List[str] = [
    r"$10^{-100}$",
    r"$10^{-10}$",
    r"$10^{-3}$",
    r"$10^{-1}$",
    r"$10^{0}$",
]

PAPER_COLORS: Dict[str, Tuple[str, str]] = {
    "msa_ml": ("MSA+ML (IQ-TREE 2)", "#00a087"),
    "fastme_poisson": ("MSA+FastME (-n -s)", "#e69f00"),
    "msa_nj": ("MSA+RapidNJ", "#56b4e9"),
    "gs_poisson": ("GS (Poisson)", "#f8766d"),
    "psa_nj_nw10": ("PSA+RapidNJ (NW -10/-1)", "#7cae00"),
    "psa_fastme_nw10": ("PSA+FastME (NW -10/-1)", "#00be67"),
    "psa_nj_nw20": ("PSA+RapidNJ (NW -20/-2)", "#00a9ff"),
    "psa_fastme_nw20": ("PSA+FastME (NW -20/-2)", "#c77cff"),
    "psa_nj_sw10": ("PSA+RapidNJ (Local -10/-1)", "#ff61cc"),
    "psa_fastme_sw10": ("PSA+FastME (Local -10/-1)", "#cd9600"),
    "psa_nj_sw20": ("PSA+RapidNJ (Local -20/-2)", "#a3a500"),
    "psa_fastme_sw20": ("PSA+FastME (Local -20/-2)", "#00bfc4"),
    "psa_nj_sss_linear": ("PSA+RapidNJ (SSS linear)", "#619cff"),
    "psa_fastme_sss_linear": ("PSA+FastME (SSS linear)", "#f564e3"),
}


def style_paper_ax(ax: plt.Axes) -> None:
    """
    Apply clean ggplot2-like styling matching the reference AmpliPhy figure.

    Parameters
    ----------
    ax : plt.Axes
        Matplotlib Axes object to style.
    """
    ax.set_facecolor("white")
    ax.grid(True, which="major", color="#ebebeb", linestyle="-", linewidth=0.8, zorder=0)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="both", which="both", length=3, color="#666666")


def plot_paper_2x3_delta(
    dfs: Dict[str, pd.DataFrame],
    metric_prefix: str,
    msa_variant: str,
    methods: List[str],
    out_stem: str,
    out_dir: Path,
    include_psa: bool = False,
) -> None:
    """
    Plot a 2x3 AmpliPhy-paper-style grid (rows: Eukaryota HOGs / Bacteria HOGs;
    cols: Delta_{M+T}, Delta_M, Delta_T) with E-value on x-axis and capless error bars.

    Parameters
    ----------
    dfs : Dict[str, pd.DataFrame]
        Mapping from taxon ('eukaryota', 'bacteria') to merged delta DataFrame. (unitless)
    metric_prefix : str
        'tcs' or 'tcsr2'. (unitless)
    msa_variant : str
        MSA variant key for MSA methods (or 'psa' if PSA-only). (unitless)
    methods : List[str]
        List of method keys to plot. (unitless)
    out_stem : str
        Output filename stem. (unitless)
    out_dir : Path
        Output directory. (unitless)
    include_psa : bool, default=False
        Whether PSA methods are included alongside MSA methods. (unitless)
    """
    taxa = ["eukaryota", "bacteria"]
    row_labels = {"eukaryota": "Eukaryota HOGs", "bacteria": "Bacteria HOGs"}
    col_specs = [
        (f"delta_mt_{metric_prefix}", r"$\Delta_{M+T}$"),
        (f"delta_m_{metric_prefix}", r"$\Delta_{M}$"),
        (f"delta_t_{metric_prefix}", r"$\widetilde{\Delta}_{T}$"),
    ]
    panel_letters = [["a", "b", "c"], ["d", "e", "f"]]
    msa_set = {"msa_ml", "fastme_poisson", "msa_nj", "gs_poisson"}

    fig, axes = plt.subplots(2, 3, figsize=(15.0, 8.6), sharex=True)
    x_base = np.arange(len(EVALUE_ORDER), dtype=float)
    n_m = len(methods)
    offsets = np.linspace(-0.22, 0.22, n_m) if n_m > 1 else [0.0]

    for r_idx, taxon in enumerate(taxa):
        df = dfs[taxon]
        for c_idx, (col, col_title) in enumerate(col_specs):
            ax = axes[r_idx, c_idx]
            style_paper_ax(ax)
            ax.axhline(1.0, color="#666666", linestyle="--", linewidth=1.1, zorder=1)

            for m_idx, method in enumerate(methods):
                label_name, color = PAPER_COLORS.get(method, (method, "#333333"))
                if msa_variant == "psa" or (include_psa and method not in msa_set):
                    sub_m = df[df["method"] == method]
                else:
                    sub_m = df[(df["variant"] == msa_variant) & (df["method"] == method)]

                xs, ys, yerrs = [], [], []
                for e_idx, ev in enumerate(EVALUE_ORDER):
                    vals = sub_m[sub_m["evalue_str"] == ev][col].dropna().to_numpy(dtype=float)
                    if len(vals) == 0:
                        continue
                    xs.append(x_base[e_idx] + offsets[m_idx])
                    ys.append(float(np.mean(vals)))
                    yerrs.append(float(np.std(vals, ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.0)

                if xs:
                    ax.errorbar(
                        xs, ys, yerr=yerrs,
                        fmt="-o", color=color, ecolor=color,
                        markersize=4.8, elinewidth=1.35, capsize=0,
                        alpha=0.95, label=label_name if (r_idx == 0 and c_idx == 0) else None,
                        zorder=3,
                    )

            if r_idx == 0:
                ax.set_title(col_title, fontweight="bold", fontsize=14, pad=10)
            if c_idx == 0:
                ax.set_ylabel(row_labels[taxon], fontsize=12)
            ax.set_xticks(x_base)
            ax.set_xticklabels(EVALUE_TEX_LABELS, rotation=42, ha="right")
            ax.set_xlim(-0.45, len(EVALUE_ORDER) - 0.55)

            # Panel letter (a..f) outside top-left
            ax.text(
                -0.16, 1.06, panel_letters[r_idx][c_idx],
                transform=ax.transAxes, fontsize=15, fontweight="bold", va="bottom", ha="left",
            )

    handles, labels = axes[0, 0].get_legend_handles_labels()
    axes[0, 0].legend(
        handles, labels, loc="best", frameon=False, fontsize=8.5,
    )
    plt.tight_layout(h_pad=2.0, w_pad=1.8)

    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"{out_stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(out_dir / f"{out_stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_dir / out_stem}.png")


def plot_paper_ori_comparison(
    base_dir: Path,
    metric_prefix: str,
    out_dir: Path,
) -> None:
    """
    Plot a 1x2 AmpliPhy-paper-style ori tree comparison (normalized to msa_ml = 1.0)
    for Eukaryota HOGs and Bacteria HOGs with capless error bars.

    Parameters
    ----------
    base_dir : Path
        Path to results_evalue_bench. (unitless)
    metric_prefix : str
        'tcs' or 'tcsr2'. (unitless)
    out_dir : Path
        Output directory. (unitless)
    """
    taxa = ["eukaryota", "bacteria"]
    titles = {"eukaryota": "Eukaryota HOGs", "bacteria": "Bacteria HOGs"}
    panel_letters = ["a", "b"]
    col_ori = f"{metric_prefix}_ori"

    methods_order = [
        "msa_ml",
        "fastme_poisson",
        "msa_nj",
        "gs_poisson",
        "psa_nj_nw10",
        "psa_fastme_nw10",
        "psa_nj_nw20",
        "psa_fastme_nw20",
        "psa_nj_sw10",
        "psa_fastme_sw10",
        "psa_nj_sw20",
        "psa_fastme_sw20",
        "psa_nj_sss_linear",
        "psa_fastme_sss_linear",
    ]
    short_names = {
        "msa_ml": "MSA+ML",
        "fastme_poisson": "MSA+FastME",
        "msa_nj": "MSA+RapidNJ",
        "gs_poisson": "GS(Poisson)",
        "psa_nj_nw10": "NW(-10/-1) RNJ",
        "psa_fastme_nw10": "NW(-10/-1) FME",
        "psa_nj_nw20": "NW(-20/-2) RNJ",
        "psa_fastme_nw20": "NW(-20/-2) FME",
        "psa_nj_sw10": "Local(-10/-1) RNJ",
        "psa_fastme_sw10": "Local(-10/-1) FME",
        "psa_nj_sw20": "Local(-20/-2) RNJ",
        "psa_fastme_sw20": "Local(-20/-2) FME",
        "psa_nj_sss_linear": "SSS lin RNJ",
        "psa_fastme_sss_linear": "SSS lin FME",
    }

    fig, axes = plt.subplots(1, 2, figsize=(13.8, 4.8), sharey=True)

    for idx, taxon in enumerate(taxa):
        ax = axes[idx]
        style_paper_ax(ax)
        ax.axhline(1.0, color="#666666", linestyle="--", linewidth=1.1, zorder=1)
        ax.axvline(3.5, color="#d0d0d0", linestyle=":", linewidth=1.0, zorder=1)

        ori_tsv = find_tsv(base_dir / taxon, "ori_tcs_summary.tsv")
        df_ori = pd.read_csv(ori_tsv, sep="\t")
        df_ml = df_ori[df_ori["method"] == "msa_ml"][["family_id", col_ori]].rename(columns={col_ori: "ml_ori"})
        merged = df_ori.merge(df_ml, on="family_id", how="inner")
        merged[col_ori] = pd.to_numeric(merged[col_ori], errors="coerce")
        merged["ml_ori"] = pd.to_numeric(merged["ml_ori"], errors="coerce")
        valid = (merged["ml_ori"] > 0) & np.isfinite(merged[col_ori]) & np.isfinite(merged["ml_ori"])
        merged["rel_ori"] = np.where(valid, merged[col_ori] / merged["ml_ori"], np.nan)

        methods = [m for m in methods_order if m in set(merged["method"].unique())]
        x_base = np.arange(len(methods), dtype=float)

        for m_idx, method in enumerate(methods):
            _, color = PAPER_COLORS.get(method, (method, "#333333"))
            vals = merged[merged["method"] == method]["rel_ori"].dropna().to_numpy(dtype=float)
            if len(vals) == 0:
                continue
            mv = float(np.mean(vals))
            sv = float(np.std(vals, ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.0
            ax.errorbar(
                [x_base[m_idx]], [mv], yerr=[sv],
                fmt="o", color=color, ecolor=color,
                markersize=6.0, elinewidth=1.6, capsize=0, zorder=3,
            )

        ax.set_title(titles[taxon], fontweight="bold", fontsize=13, pad=10)
        ax.set_xticks(x_base)
        ax.set_xticklabels([short_names.get(m, m) for m in methods], rotation=38, ha="right", fontsize=9.0)
        if idx == 0:
            ax.set_ylabel(f"Relative {metric_prefix.upper()} (ori / MSA+ML)", fontsize=11.5)
        ax.text(
            -0.10, 1.05, panel_letters[idx],
            transform=ax.transAxes, fontsize=15, fontweight="bold", va="bottom", ha="left",
        )

    plt.tight_layout(w_pad=2.0)
    out_dir.mkdir(parents=True, exist_ok=True)
    stem = f"paper_ori_comparison_{metric_prefix}"
    fig.savefig(out_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(out_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_dir / stem}.png")


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate AmpliPhy-paper-style figures")
    parser.add_argument("--results-dir", default="results_evalue_bench", help="Results base directory")
    args = parser.parse_args()

    base_dir = Path(args.results_dir)
    out_dir = base_dir / "plots" / "paper_style"

    dfs = {
        "eukaryota": load_and_compute_deltas(base_dir / "eukaryota"),
        "bacteria": load_and_compute_deltas(base_dir / "bacteria"),
    }

    msa_methods = ["msa_ml", "fastme_poisson", "msa_nj", "gs_poisson"]
    psa_methods = [
        "psa_nj_nw10", "psa_fastme_nw10",
        "psa_nj_nw20", "psa_fastme_nw20",
        "psa_nj_sw10", "psa_fastme_sw10",
        "psa_nj_sw20", "psa_fastme_sw20",
        "psa_nj_sss_linear", "psa_fastme_sss_linear",
    ]
    combined_rep = [
        "msa_ml", "fastme_poisson", "msa_nj", "gs_poisson",
        "psa_nj_nw10", "psa_fastme_nw10", "psa_nj_sw10", "psa_nj_sss_linear",
    ]

    for metric_prefix in ["tcs", "tcsr2"]:
        for v_key in ["maxa_off_keep_on", "maxa_on_keep_on", "maxa_off_keep_off", "maxa_on_keep_off"]:
            plot_paper_2x3_delta(
                dfs, metric_prefix, v_key, msa_methods,
                f"paper_2x3_{metric_prefix}_{v_key}", out_dir,
            )
        plot_paper_2x3_delta(
            dfs, metric_prefix, "psa", psa_methods,
            f"paper_2x3_{metric_prefix}_psa_all", out_dir,
        )
        plot_paper_2x3_delta(
            dfs, metric_prefix, "maxa_off_keep_on", combined_rep,
            f"paper_2x3_{metric_prefix}_combined_rep", out_dir, include_psa=True,
        )
        plot_paper_ori_comparison(base_dir, metric_prefix, out_dir)


if __name__ == "__main__":
    main()
