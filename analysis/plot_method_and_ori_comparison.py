#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_method_and_ori_comparison.py
=================================
Generates:
1. Method-on-x-axis errorbar plots of improvement ratios (Delta_{M+T} and Delta_T)
   across E-values for eukaryota and bacteria (both TCS and TCSr2).
2. Relative original-tree (ori) performance plots normalized to msa_ml = 1.0
   for all MSA and PSA methods (both TCS and TCSr2).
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
    METHOD_STYLES,
    benjamini_hochberg,
    find_tsv,
    load_and_compute_deltas,
    wilcoxon_vs_one,
)

plt.rcParams.update({
    "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica", "sans-serif"],
    "font.size": 10.5,
    "axes.labelsize": 11.5,
    "axes.titlesize": 12.5,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 10.0,
    "legend.fontsize": 9.0,
    "figure.titlesize": 14,
    "lines.linewidth": 1.6,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "grid.linestyle": "--",
})

EVALUE_COLORS: Dict[str, str] = {
    "1e-100": "#1b4f72",
    "1e-10": "#2980b9",
    "1e-3": "#27ae60",
    "1e-1": "#e67e22",
    "1e-0": "#c0392b",
}

ALL_METHODS_ORDER: List[str] = [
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

SHORT_METHOD_LABELS: Dict[str, str] = {
    "msa_ml": "MSA+ML",
    "fastme_poisson": "MSA+FastME",
    "msa_nj": "MSA+RapidNJ",
    "gs_poisson": "GS(Poisson)",
    "psa_nj_nw10": "NW(-10/-1)\nRapidNJ",
    "psa_fastme_nw10": "NW(-10/-1)\nFastME",
    "psa_nj_nw20": "NW(-20/-2)\nRapidNJ",
    "psa_fastme_nw20": "NW(-20/-2)\nFastME",
    "psa_nj_sw10": "Local(-10/-1)\nRapidNJ",
    "psa_fastme_sw10": "Local(-10/-1)\nFastME",
    "psa_nj_sw20": "Local(-20/-2)\nRapidNJ",
    "psa_fastme_sw20": "Local(-20/-2)\nFastME",
    "psa_nj_sss_linear": "SSS linear\nRapidNJ",
    "psa_fastme_sss_linear": "SSS linear\nFastME",
}


def plot_delta_by_method(
    df: pd.DataFrame,
    taxon: str,
    metric_prefix: str,
    msa_variant: str,
    msa_variant_label: str,
    out_dir: Path,
) -> pd.DataFrame:
    """
    Plot Delta_{M+T} and Delta_T (y-axis) vs Method (x-axis) dodged by E-value.

    Parameters
    ----------
    df : pd.DataFrame
        Merged DataFrame with delta columns. (unitless)
    taxon : str
        Taxon name ('eukaryota' or 'bacteria'). (unitless)
    metric_prefix : str
        'tcs' or 'tcsr2'. (unitless)
    msa_variant : str
        MSA variant key used for the 4 MSA methods (e.g., 'maxa_off_keep_on'). (unitless)
    msa_variant_label : str
        Display label for the MSA variant. (unitless)
    out_dir : Path
        Output directory for figures. (unitless)

    Returns
    -------
    pd.DataFrame
        Summary statistics table (Mean, SEM, N, p_BH). (unitless)
    """
    msa_set = {"msa_ml", "fastme_poisson", "msa_nj", "gs_poisson"}
    methods = [m for m in ALL_METHODS_ORDER if m in set(df["method"].unique())]
    panels = [
        (f"delta_mt_{metric_prefix}", r"$\Delta_{M+T}$ (enr / ori)"),
        (f"delta_t_{metric_prefix}", r"$\widetilde{\Delta}_T$ (enr / imp)"),
    ]

    fig, axes = plt.subplots(2, 1, figsize=(15.5, 9.2), sharex=True)
    x_base = np.arange(len(methods), dtype=float)
    n_e = len(EVALUE_ORDER)
    offsets = np.linspace(-0.28, 0.28, n_e)

    records: List[Tuple[int, int, int, float, float, int, float]] = []
    raw_pvals: List[float] = []

    for p_idx, (col, _) in enumerate(panels):
        for m_idx, method in enumerate(methods):
            if method in msa_set:
                sub_m = df[(df["method"] == method) & (df["variant"] == msa_variant)]
            else:
                sub_m = df[df["method"] == method]
            for e_idx, ev in enumerate(EVALUE_ORDER):
                vals = sub_m[sub_m["evalue_str"] == ev][col].dropna().to_numpy(dtype=float)
                n_val = len(vals)
                if n_val == 0:
                    mv, sv, pv = np.nan, np.nan, np.nan
                else:
                    mv = float(np.mean(vals))
                    sv = float(np.std(vals, ddof=1) / np.sqrt(n_val)) if n_val > 1 else 0.0
                    pv = wilcoxon_vs_one(vals)
                records.append((p_idx, m_idx, e_idx, mv, sv, n_val, pv))
                raw_pvals.append(pv)

    bh_pvals = benjamini_hochberg(raw_pvals)

    summary_rows: List[Dict[str, object]] = []
    for rec_i, (rp, rm, re_i, mv, sv, n_val, pv) in enumerate(records):
        summary_rows.append({
            "taxon": taxon,
            "metric": metric_prefix,
            "panel": "Delta_M+T" if rp == 0 else "Delta_T",
            "msa_variant": msa_variant,
            "method": methods[rm],
            "evalue": EVALUE_ORDER[re_i],
            "n": n_val,
            "mean": mv,
            "sem": sv,
            "p_raw": pv,
            "p_bh": bh_pvals[rec_i],
        })

    for p_idx, (_, p_title) in enumerate(panels):
        ax = axes[p_idx]
        ax.axhline(1.0, color="#555555", linestyle="--", linewidth=1.2, zorder=1)
        ax.axvline(3.5, color="#aaaaaa", linestyle=":", linewidth=1.1, zorder=1)

        for e_idx, ev in enumerate(EVALUE_ORDER):
            color = EVALUE_COLORS[ev]
            xs, ys, yerrs, sigs = [], [], [], []
            for rec_i, (rp, rm, re_i, mv, sv, _, _) in enumerate(records):
                if rp == p_idx and re_i == e_idx and np.isfinite(mv):
                    xs.append(x_base[rm] + offsets[e_idx])
                    ys.append(mv)
                    yerrs.append(sv)
                    sigs.append(bool(np.isfinite(bh_pvals[rec_i]) and bh_pvals[rec_i] < 0.01))
            if not xs:
                continue
            ax.errorbar(
                xs, ys, yerr=yerrs,
                fmt="none", ecolor=color, elinewidth=1.4, capsize=2.8, capthick=1.2, zorder=3,
            )
            for x_pt, y_pt, is_sig in zip(xs, ys, sigs):
                ax.scatter(
                    [x_pt], [y_pt],
                    color=color,
                    marker="^" if is_sig else "o",
                    edgecolors="black" if is_sig else color,
                    linewidths=0.9 if is_sig else 0.4,
                    s=50 if is_sig else 35,
                    zorder=4,
                )
            if p_idx == 0:
                ax.scatter([], [], color=color, marker="o", s=45, label=f"E = {ev}")

        ax.set_title(p_title, fontweight="bold")
        ax.set_ylabel(f"{metric_prefix.upper()} Ratio (Mean ± SEM)")
        ax.set_xlim(-0.6, len(methods) - 0.4)

    axes[1].set_xticks(x_base)
    axes[1].set_xticklabels([SHORT_METHOD_LABELS.get(m, m) for m in methods], rotation=22, ha="right")
    axes[1].set_xlabel("Phylogenetic Tree Inference Method")

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=5, bbox_to_anchor=(0.5, 0.955), frameon=True)
    plt.suptitle(
        f"{taxon.capitalize()} | {metric_prefix.upper()} Improvement by Method ({msa_variant_label})\n"
        r"Mean ± SEM ($\blacktriangle$: $p_{\mathrm{BH}} < 0.01$ vs 1.0)",
        fontweight="bold", y=1.01,
    )
    plt.tight_layout(rect=[0, 0, 1, 0.93])

    out_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{taxon}_{metric_prefix}_by_method_{msa_variant}"
    fig.savefig(out_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(out_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_dir / stem}.png")
    return pd.DataFrame(summary_rows)


def plot_relative_ori_by_method(
    base_dir: Path,
    taxa: List[str],
    metric_prefix: str,
    out_dir: Path,
) -> pd.DataFrame:
    """
    Plot original tree (ori) scores normalized to msa_ml = 1.0 per HOG across methods
    for eukaryota and bacteria side-by-side.

    Parameters
    ----------
    base_dir : Path
        Path to results_evalue_bench. (unitless)
    taxa : List[str]
        List of taxa (e.g., ['eukaryota', 'bacteria']). (unitless)
    metric_prefix : str
        'tcs' or 'tcsr2'. (unitless)
    out_dir : Path
        Output directory for figures. (unitless)

    Returns
    -------
    pd.DataFrame
        Summary statistics table for relative ori scores. (unitless)
    """
    col_ori = f"{metric_prefix}_ori"
    fig, axes = plt.subplots(1, len(taxa), figsize=(8.2 * len(taxa), 5.6), sharey=True)
    if len(taxa) == 1:
        axes = [axes]

    all_rows: List[Dict[str, object]] = []

    for t_idx, taxon in enumerate(taxa):
        ax = axes[t_idx]
        ori_tsv = find_tsv(base_dir / taxon, "ori_tcs_summary.tsv")
        if ori_tsv is None:
            raise FileNotFoundError(f"ori_tcs_summary.tsv not found for {taxon}")
        df_ori = pd.read_csv(ori_tsv, sep="\t")

        df_ml = df_ori[df_ori["method"] == "msa_ml"][["family_id", col_ori]].rename(columns={col_ori: "ml_ori"})
        merged = df_ori.merge(df_ml, on="family_id", how="inner")
        merged[col_ori] = pd.to_numeric(merged[col_ori], errors="coerce")
        merged["ml_ori"] = pd.to_numeric(merged["ml_ori"], errors="coerce")
        valid = (merged["ml_ori"] > 0) & np.isfinite(merged[col_ori]) & np.isfinite(merged["ml_ori"])
        merged["rel_ori"] = np.where(valid, merged[col_ori] / merged["ml_ori"], np.nan)

        methods = [m for m in ALL_METHODS_ORDER if m in set(merged["method"].unique())]
        x_base = np.arange(len(methods), dtype=float)

        means, sems, ns, raw_p = [], [], [], []
        for method in methods:
            vals = merged[merged["method"] == method]["rel_ori"].dropna().to_numpy(dtype=float)
            n_val = len(vals)
            ns.append(n_val)
            if n_val == 0:
                means.append(np.nan)
                sems.append(np.nan)
                raw_p.append(np.nan)
            else:
                means.append(float(np.mean(vals)))
                sems.append(float(np.std(vals, ddof=1) / np.sqrt(n_val)) if n_val > 1 else 0.0)
                raw_p.append(wilcoxon_vs_one(vals) if method != "msa_ml" else np.nan)

        bh_p = benjamini_hochberg(raw_p)

        ax.axhline(1.0, color="#555555", linestyle="--", linewidth=1.3, zorder=1)
        ax.axvline(3.5, color="#aaaaaa", linestyle=":", linewidth=1.1, zorder=1)

        for m_idx, method in enumerate(methods):
            _, color = METHOD_STYLES.get(method, (method, "#333333"))
            mv, sv = means[m_idx], sems[m_idx]
            if not np.isfinite(mv):
                continue
            is_sig = bool(np.isfinite(bh_p[m_idx]) and bh_p[m_idx] < 0.01)
            ax.errorbar(
                [x_base[m_idx]], [mv], yerr=[sv],
                fmt="none", ecolor=color, elinewidth=1.8, capsize=4, capthick=1.4, zorder=3,
            )
            ax.scatter(
                [x_base[m_idx]], [mv],
                color=color,
                marker="^" if is_sig else ("D" if method == "msa_ml" else "o"),
                edgecolors="black" if (is_sig or method == "msa_ml") else color,
                linewidths=1.1 if (is_sig or method == "msa_ml") else 0.5,
                s=75 if is_sig else 60,
                zorder=4,
            )
            all_rows.append({
                "taxon": taxon,
                "metric": metric_prefix,
                "method": method,
                "n": ns[m_idx],
                "mean_rel_ori": mv,
                "sem_rel_ori": sv,
                "p_raw": raw_p[m_idx],
                "p_bh": bh_p[m_idx],
            })

        ax.set_title(f"{taxon.capitalize()} (N={len(df_ml)} HOGs)", fontweight="bold")
        ax.set_xticks(x_base)
        ax.set_xticklabels([SHORT_METHOD_LABELS.get(m, m) for m in methods], rotation=28, ha="right")
        ax.set_xlabel("Method")
        if t_idx == 0:
            ax.set_ylabel(f"Relative {metric_prefix.upper()} (ori / msa_ml, Mean ± SEM)")

    plt.suptitle(
        f"Original Tree (ori) {metric_prefix.upper()} Relative to MSA+ML (= 1.0)\n"
        r"Mean ± SEM ($\blacktriangle$: $p_{\mathrm{BH}} < 0.01$ vs 1.0)",
        fontweight="bold", y=1.03,
    )
    plt.tight_layout()

    out_dir.mkdir(parents=True, exist_ok=True)
    stem = f"ori_relative_to_msa_ml_{metric_prefix}"
    fig.savefig(out_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(out_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_dir / stem}.png")
    return pd.DataFrame(all_rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot method-based Delta_{M+T}/Delta_T and relative ori comparisons")
    parser.add_argument("--results-dir", default="results_evalue_bench", help="Results base directory")
    parser.add_argument("--taxa", nargs="+", default=["eukaryota", "bacteria"], help="Target taxa")
    args = parser.parse_args()

    base_dir = Path(args.results_dir)
    out_dir = base_dir / "plots"

    msa_variants = [
        ("maxa_on_keep_on", "addfragments + MaxAlign ON + keeplength ON"),
        ("maxa_on_keep_off", "addfragments + MaxAlign ON + keeplength OFF"),
        ("maxa_off_keep_on", "addfragments + MaxAlign OFF + keeplength ON"),
        ("maxa_off_keep_off", "addfragments + MaxAlign OFF + keeplength OFF"),
    ]

    delta_tables: List[pd.DataFrame] = []
    for taxon in args.taxa:
        df = load_and_compute_deltas(base_dir / taxon)
        for metric_prefix in ["tcs", "tcsr2"]:
            for v_key, v_label in msa_variants:
                tbl = plot_delta_by_method(df, taxon, metric_prefix, v_key, v_label, out_dir)
                delta_tables.append(tbl)

    pd.concat(delta_tables, ignore_index=True).to_csv(
        base_dir / "summary_delta_by_method.tsv", sep="\t", index=False
    )

    ori_tables: List[pd.DataFrame] = []
    for metric_prefix in ["tcs", "tcsr2"]:
        ori_tbl = plot_relative_ori_by_method(base_dir, args.taxa, metric_prefix, out_dir)
        ori_tables.append(ori_tbl)

    pd.concat(ori_tables, ignore_index=True).to_csv(
        base_dir / "summary_relative_ori.tsv", sep="\t", index=False
    )


if __name__ == "__main__":
    main()
