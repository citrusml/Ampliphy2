#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_ori_with_ml_est.py
=======================
Add IQ-TREE 2 ModelFinder (model estimation) results from `results_ml_est`
(`msa_ml_est`) to the original-tree (`ori`) benchmark (`results_evalue_bench`)
and generate 1x2 (Eukaryota & Bacteria) error bar plots for:
1. Raw TCSr2 scores (Mean ± SEM, with Best-method highlight).
2. Within-HOG Mean Rank (Mean ± SD + jittered scatter + Best-method highlight).
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Set, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from analysis.plot_evalue_benchmark import find_tsv
from analysis.plot_within_hog_ranks import compute_within_hog_ranks, plot_rank_1x2
from src.tcsr2 import compute_tree_tcsr2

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

CORE_8_METHODS: List[MethodSpec] = [
    ("msa_ml", "MSA+ML (JTT+I+G4)", "#2980b9", "o"),
    ("msa_ml_est", "MSA+ML (ModelFinder)", "#1a5276", "*"),
    ("fastme_poisson", "MSA+FastME (-n -s)", "#d35400", "p"),
    ("msa_nj", "MSA+RapidNJ", "#e67e22", "s"),
    ("psa_nj_nw10", "PSA+RapidNJ (NW -10/-1)", "#27ae60", "^"),
    ("psa_fastme_nw10", "PSA+FastME (NW -10/-1)", "#1e8449", "v"),
    ("psa_nj_sss_linear", "PSA+RapidNJ (SSS linear)", "#16a085", "P"),
    ("gs_poisson", "GS (Poisson)", "#c0392b", "D"),
]

ALL_15_METHODS: List[MethodSpec] = [
    ("msa_ml", "MSA+ML (JTT+I+G4)", "#2980b9", "o"),
    ("msa_ml_est", "MSA+ML (ModelFinder)", "#1a5276", "*"),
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
    ("psa_fastme_sw20", "Local(-20/-2) FastME", "#b9770e", "d"),
    ("psa_nj_sss_linear", "SSS linear RapidNJ", "#16a085", "P"),
    ("psa_fastme_sss_linear", "SSS linear FastME", "#8e44ad", "X"),
]


def load_taxa_tsv(taxa_tsv: Path) -> Dict[str, Set[str]]:
    """
    Load species-code-to-lineage mapping from `ampliphy-analysis/dataset/*_taxa.tsv`.

    Parameters
    ----------
    taxa_tsv : Path
        Path to `<ds>_taxa.tsv` (3+ tab-separated columns). (unitless)

    Returns
    -------
    Dict[str, Set[str]]
        Mapping from 5-character species code to set of taxonomic clade tokens. (unitless)
    """
    taxa_map: Dict[str, Set[str]] = {}
    with open(taxa_tsv, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                code = parts[0].strip()[:5]
                taxa_map[code] = {x.strip() for x in parts[2].split(",") if x.strip()}
    return taxa_map


def compute_ml_est_scores(
    family_ids: List[str],
    ds_short: str,
    ml_est_dir: Path,
    taxa_tsv: Path,
) -> pd.DataFrame:
    """
    Compute TCSr2 scores for `results_ml_est` trees matching `family_ids`.

    Parameters
    ----------
    family_ids : List[str]
        Family IDs from `ori_tcs_summary.tsv` (e.g., 'HOG_E0736661' or 'E0866364'). (unitless)
    ds_short : str
        Dataset prefix in `results_ml_est/trees/msa_ml` ('euk' or 'bac'). (unitless)
    ml_est_dir : Path
        Path to `results_ml_est` directory. (unitless)
    taxa_tsv : Path
        Path to `<ds>_taxa.tsv`. (unitless)

    Returns
    -------
    pd.DataFrame
        DataFrame with columns ['family_id', 'method', 'tcsr2_ori']. (unitless)
    """
    taxa_map = load_taxa_tsv(taxa_tsv)
    tree_dir = ml_est_dir / "trees" / "msa_ml"
    rows: List[Dict[str, object]] = []
    for fid in sorted(set(family_ids)):
        hog = fid.replace("HOG_", "")
        tree_path = tree_dir / f"{ds_short}_{hog}.nwk"
        if not tree_path.exists():
            continue
        nwk = tree_path.read_text(encoding="utf-8").strip()
        score = compute_tree_tcsr2(nwk, taxa_map)
        rows.append({
            "family_id": fid,
            "method": "msa_ml_est",
            "tcsr2_ori": score,
        })
    return pd.DataFrame(rows)


def plot_raw_score_1x2(
    df_by_taxon: Dict[str, pd.DataFrame],
    methods: List[MethodSpec],
    title: str,
    out_stem: str,
    out_dir: Path,
) -> None:
    """
    Plot a 1x2 Raw TCSr2 Score (Mean ± SEM + Best-method highlight) figure.

    Parameters
    ----------
    df_by_taxon : Dict[str, pd.DataFrame]
        Mapping from taxon ('eukaryota', 'bacteria') to long DataFrame with 'tcsr2_ori'. (unitless)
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
    fig_w = 15.5 if n_methods <= 8 else 20.0
    fig, axes = plt.subplots(1, 2, figsize=(fig_w, 6.2), sharey=False)

    for ax_idx, (taxon, panel_title) in enumerate(taxa_specs):
        ax = axes[ax_idx]
        df_t = df_by_taxon[taxon]
        x_coords = np.arange(n_methods)

        means: List[float] = []
        sems: List[float] = []
        for m_key, _, _, _ in methods:
            vals = pd.to_numeric(
                df_t[df_t["method"] == m_key]["tcsr2_ori"], errors="coerce"
            ).dropna().to_numpy(dtype=float)
            n_val = len(vals)
            means.append(float(np.mean(vals)) if n_val > 0 else np.nan)
            sems.append(
                float(np.std(vals, ddof=1) / np.sqrt(n_val)) if n_val > 1 else 0.0
            )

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
        y_min = max(0.0, min(valid_low) - 0.03)
        y_max = min(1.03, max(valid_high) + 0.045)
        ax.set_ylim(y_min, y_max)
        ax.set_xlim(-0.6, n_methods - 0.4)
        ax.set_title(panel_title, fontweight="bold", fontsize=13)
        ax.set_xticks(x_coords)
        ax.set_xticklabels(
            [m[1] for m in methods],
            rotation=28 if n_methods > 8 else 22,
            ha="right",
            fontsize=9.3 if n_methods > 8 else 10.0,
        )
        if ax_idx == 0:
            ax.set_ylabel("Raw TCSr2 Score (Mean ± SEM, unitless)", fontsize=11.5)

    plt.suptitle(
        f"{title}\nMean ± SEM across N=100 HOGs",
        fontweight="bold", y=1.01, fontsize=14.5,
    )
    plt.tight_layout()

    out_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_dir / f"{out_stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(out_dir / f"{out_stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_dir / out_stem}.png")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Plot raw TCSr2 and Within-HOG rank errorbar plots including results_ml_est"
    )
    parser.add_argument("--results-dir", default="results_evalue_bench", help="Benchmark results directory")
    parser.add_argument("--ml-est-dir", default="results_ml_est", help="ModelFinder results directory")
    parser.add_argument("--dataset-dir", default="ampliphy-analysis/dataset", help="Dataset taxa TSV directory")
    args = parser.parse_args()

    base_dir = Path(args.results_dir)
    ml_est_dir = Path(args.ml_est_dir)
    dataset_dir = Path(args.dataset_dir)
    out_dir = base_dir / "plots" / "ml_est"

    taxa_cfg = [
        ("eukaryota", "euk"),
        ("bacteria", "bac"),
    ]

    df_by_taxon: Dict[str, pd.DataFrame] = {}
    ranked_8: Dict[str, pd.DataFrame] = {}
    ranked_15: Dict[str, pd.DataFrame] = {}
    summary_rows: List[Dict[str, object]] = []

    for taxon, ds_short in taxa_cfg:
        ori_tsv = find_tsv(base_dir / taxon, "ori_tcs_summary.tsv")
        if ori_tsv is None:
            raise FileNotFoundError(f"ori_tcs_summary.tsv not found for {taxon}")
        df_ori = pd.read_csv(ori_tsv, sep="\t")[["family_id", "method", "tcsr2_ori"]].copy()
        df_ml_est = compute_ml_est_scores(
            df_ori["family_id"].tolist(),
            ds_short,
            ml_est_dir,
            dataset_dir / f"{ds_short}_taxa.tsv",
        )
        df_merged = pd.concat([df_ori, df_ml_est], ignore_index=True)
        df_by_taxon[taxon] = df_merged

        ranked_8[taxon] = compute_within_hog_ranks(df_merged, "tcsr2_ori", CORE_8_METHODS)
        ranked_15[taxon] = compute_within_hog_ranks(df_merged, "tcsr2_ori", ALL_15_METHODS)

        for m_key, m_label, _, _ in ALL_15_METHODS:
            vals = pd.to_numeric(
                df_merged[df_merged["method"] == m_key]["tcsr2_ori"], errors="coerce"
            ).dropna().to_numpy(dtype=float)
            r_vals = ranked_15[taxon][f"rank_{m_key}"].dropna().to_numpy(dtype=float)
            n_val = len(vals)
            summary_rows.append({
                "taxon": taxon,
                "method": m_key,
                "label": m_label,
                "n": n_val,
                "mean_tcsr2": float(np.mean(vals)),
                "sd_tcsr2": float(np.std(vals, ddof=1)),
                "sem_tcsr2": float(np.std(vals, ddof=1) / np.sqrt(n_val)),
                "mean_rank_15": float(np.mean(r_vals)),
                "sd_rank_15": float(np.std(r_vals, ddof=1)),
            })

    plot_raw_score_1x2(
        df_by_taxon, CORE_8_METHODS,
        "TCSr2 Original Tree (ori) Raw Score with ModelFinder (8 Methods)",
        "ori_raw_tcsr2_with_ml_est_8methods", out_dir,
    )
    plot_raw_score_1x2(
        df_by_taxon, ALL_15_METHODS,
        "TCSr2 Original Tree (ori) Raw Score with ModelFinder (15 Methods)",
        "ori_raw_tcsr2_with_ml_est_15methods", out_dir,
    )
    plot_rank_1x2(
        ranked_8, CORE_8_METHODS,
        "TCSr2 Original Tree (ori) Within-HOG Mean Rank with ModelFinder (8 Methods)",
        "rank_ori_tcsr2_with_ml_est_8methods", out_dir,
    )
    plot_rank_1x2(
        ranked_15, ALL_15_METHODS,
        "TCSr2 Original Tree (ori) Within-HOG Mean Rank with ModelFinder (15 Methods)",
        "rank_ori_tcsr2_with_ml_est_15methods", out_dir,
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    summary_df = pd.DataFrame(summary_rows)
    summary_df.to_csv(out_dir / "summary_ori_with_ml_est.tsv", sep="\t", index=False)
    print(f"Saved: {out_dir / 'summary_ori_with_ml_est.tsv'}")


if __name__ == "__main__":
    main()
