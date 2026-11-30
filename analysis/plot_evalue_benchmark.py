#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
plot_evalue_benchmark.py
========================
Computes improvement ratios (Delta_{M+T}, Delta_M, Delta_T) for both TCS and TCSr2
from results_evalue_bench/<taxon>/ (tcs_summary.tsv, ori_tcs_summary.tsv,
imp_tcs_summary.tsv) and generates publication-grade 1x3 errorbar plots
(Mean ± SEM with BH-adjusted Wilcoxon signed-rank significance markers)
with E-value on the x-axis.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats


plt.rcParams.update({
    "font.sans-serif": ["Arial", "DejaVu Sans", "Helvetica", "sans-serif"],
    "font.size": 11,
    "axes.labelsize": 12,
    "axes.titlesize": 13,
    "xtick.labelsize": 10.5,
    "ytick.labelsize": 10.5,
    "legend.fontsize": 9.5,
    "figure.titlesize": 14,
    "lines.linewidth": 1.8,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "grid.linestyle": "--",
})

EVALUE_ORDER: List[str] = ["1e-100", "1e-10", "1e-3", "1e-1", "1e-0"]
EVALUE_FLOAT_MAP: Dict[float, str] = {
    1e-100: "1e-100",
    1e-10: "1e-10",
    1e-3: "1e-3",
    1e-1: "1e-1",
    1.0: "1e-0",
}

MSA_VARIANTS: List[Tuple[str, str]] = [
    ("maxa_on_keep_on", "addfragments + MaxAlign ON + keeplength ON"),
    ("maxa_on_keep_off", "addfragments + MaxAlign ON + keeplength OFF"),
    ("maxa_off_keep_on", "addfragments + MaxAlign OFF + keeplength ON"),
    ("maxa_off_keep_off", "addfragments + MaxAlign OFF + keeplength OFF"),
    ("denovo_maxa_on", "de novo + MaxAlign ON"),
    ("denovo_maxa_off", "de novo + MaxAlign OFF"),
]

METHOD_STYLES: Dict[str, Tuple[str, str]] = {
    "msa_ml": ("MSA+ML (IQ-TREE 2)", "#2980b9"),
    "fastme_poisson": ("MSA+FastME (-n -s)", "#e67e22"),
    "msa_nj": ("MSA+NJ (RapidNJ)", "#d35400"),
    "gs_poisson": ("GS (Poisson)", "#c0392b"),
    "psa_nj_nw": ("PSA+NJ (NW -11/-1)", "#27ae60"),
    "psa_fastme_nw": ("PSA+FastME (NW -11/-1)", "#1e8449"),
    "psa_nj_nw10": ("PSA+NJ (NW -10/-1)", "#2ecc71"),
    "psa_fastme_nw10": ("PSA+FastME (NW -10/-1)", "#229954"),
    "psa_nj_nw20": ("PSA+NJ (NW -20/-2)", "#16a085"),
    "psa_fastme_nw20": ("PSA+FastME (NW -20/-2)", "#117864"),
    "psa_nj_sw10": ("PSA+NJ (Local -10/-1)", "#3498db"),
    "psa_fastme_sw10": ("PSA+FastME (Local -10/-1)", "#1f618d"),
    "psa_nj_sw20": ("PSA+NJ (Local -20/-2)", "#f39c12"),
    "psa_fastme_sw20": ("PSA+FastME (Local -20/-2)", "#b9770e"),
    "psa_nj_sss_linear": ("PSA+NJ (SSS linear)", "#8e44ad"),
    "psa_fastme_sss_linear": ("PSA+FastME (SSS linear)", "#5b2c6f"),
}


def find_tsv(taxon_dir: Path, filename: str) -> Optional[Path]:
    """
    Locate a summary TSV file either directly under taxon_dir or taxon_dir/report/.

    Parameters
    ----------
    taxon_dir : Path
        Taxon results directory. (unitless)
    filename : str
        TSV filename to locate. (unitless)

    Returns
    -------
    Optional[Path]
        Resolved Path if found, else None.
    """
    for cand in [taxon_dir / filename, taxon_dir / "report" / filename]:
        if cand.exists():
            return cand
    return None


def benjamini_hochberg(p_values: List[float]) -> List[float]:
    """
    Apply Benjamini-Hochberg FDR correction to a list of p-values.

    Parameters
    ----------
    p_values : List[float]
        Raw p-values (may contain NaN). (unitless)

    Returns
    -------
    List[float]
        BH-adjusted p-values in the same order. (unitless)
    """
    m = len(p_values)
    adjusted = [float("nan")] * m
    valid = [(i, p) for i, p in enumerate(p_values) if np.isfinite(p)]
    if not valid:
        return adjusted

    valid.sort(key=lambda x: x[1])
    n_valid = len(valid)
    bh_vals = [0.0] * n_valid
    min_so_far = 1.0
    for rank_idx in range(n_valid - 1, -1, -1):
        orig_p = valid[rank_idx][1]
        cand = orig_p * n_valid / (rank_idx + 1)
        min_so_far = min(min_so_far, cand)
        bh_vals[rank_idx] = min(1.0, min_so_far)

    for rank_idx, (orig_idx, _) in enumerate(valid):
        adjusted[orig_idx] = bh_vals[rank_idx]
    return adjusted


def wilcoxon_vs_one(values: np.ndarray) -> float:
    """
    Perform a two-sided Wilcoxon signed-rank test against median = 1.0.

    Parameters
    ----------
    values : np.ndarray
        1D array of improvement ratios. (unitless)

    Returns
    -------
    float
        Two-sided p-value (or NaN if insufficient non-zero differences). (unitless)
    """
    clean = values[np.isfinite(values)]
    diffs = clean - 1.0
    diffs = diffs[diffs != 0.0]
    if len(diffs) < 5:
        return float("nan")
    try:
        _, p_val = stats.wilcoxon(diffs, alternative="two-sided")
        return float(p_val)
    except Exception:
        return float("nan")


def normalize_evalue_str(val: object) -> str:
    """
    Normalize e-value representation to canonical label string.

    Parameters
    ----------
    val : object
        Raw e-value from TSV. (unitless)

    Returns
    -------
    str
        Canonical label in EVALUE_ORDER. (unitless)
    """
    s = str(val).strip()
    if s in EVALUE_ORDER:
        return s
    try:
        f = float(s)
        for k, label in EVALUE_FLOAT_MAP.items():
            if np.isclose(f, k, rtol=1e-3, atol=1e-105):
                return label
    except ValueError:
        pass
    return s


def load_and_compute_deltas(taxon_dir: Path) -> pd.DataFrame:
    """
    Load tcs_summary.tsv, ori_tcs_summary.tsv, and imp_tcs_summary.tsv for a taxon
    and compute Delta_{M+T}, Delta_M, and Delta_T for both TCS and TCSr2.

    Parameters
    ----------
    taxon_dir : Path
        Path to results_evalue_bench/<taxon>. (unitless)

    Returns
    -------
    pd.DataFrame
        Merged DataFrame containing ratio columns for TCS and TCSr2. (unitless)
    """
    main_tsv = find_tsv(taxon_dir, "tcs_summary.tsv")
    ori_tsv = find_tsv(taxon_dir, "ori_tcs_summary.tsv")
    imp_tsv = find_tsv(taxon_dir, "imp_tcs_summary.tsv")

    if main_tsv is None:
        raise FileNotFoundError(f"tcs_summary.tsv not found in {taxon_dir}")
    if ori_tsv is None:
        raise FileNotFoundError(
            f"ori_tcs_summary.tsv not found in {taxon_dir}. "
            "Run scripts/run_evalue_ori_imp.sh on NIGSC first."
        )

    df = pd.read_csv(main_tsv, sep="\t")
    for extra_name in ["extra_psa_tcs_summary.tsv", "denovo_tcs_summary.tsv"]:
        extra_tsv = find_tsv(taxon_dir, extra_name)
        if extra_tsv is not None:
            df_extra = pd.read_csv(extra_tsv, sep="\t")
            df = pd.concat([df, df_extra], ignore_index=True)
    df["evalue_str"] = df["evalue"].apply(normalize_evalue_str)

    df_ori = pd.read_csv(ori_tsv, sep="\t")
    df = df.merge(df_ori, on=["family_id", "method"], how="left")

    imp_frames: List[pd.DataFrame] = []
    for imp_name in ["imp_tcs_summary.tsv", "denovo_imp_tcs_summary.tsv"]:
        p = find_tsv(taxon_dir, imp_name)
        if p is not None:
            imp_frames.append(pd.read_csv(p, sep="\t"))

    if imp_frames:
        df_imp = pd.concat(imp_frames, ignore_index=True)
        df_imp["evalue_str"] = df_imp["evalue"].apply(normalize_evalue_str)
        df = df.merge(
            df_imp[["family_id", "evalue_str", "variant", "method", "tcs_imp", "tcsr2_imp"]],
            on=["family_id", "evalue_str", "variant", "method"],
            how="left",
        )
    else:
        df["tcs_imp"] = np.nan
        df["tcsr2_imp"] = np.nan

    # For keep_on and PSA variants, imp == ori by design; keep_off and denovo use computed imp
    has_imp_var = df["variant"].str.contains("keep_off|denovo", na=False)
    df.loc[~has_imp_var, "tcs_imp"] = df.loc[~has_imp_var, "tcs_ori"]
    df.loc[~has_imp_var, "tcsr2_imp"] = df.loc[~has_imp_var, "tcsr2_ori"]

    for prefix in ["tcs", "tcsr2"]:
        enr = pd.to_numeric(df[f"{prefix}_enr"], errors="coerce")
        ori = pd.to_numeric(df[f"{prefix}_ori"], errors="coerce")
        imp = pd.to_numeric(df[f"{prefix}_imp"], errors="coerce")

        valid_ori = (ori > 0) & np.isfinite(ori)
        valid_imp = (imp > 0) & np.isfinite(imp)
        valid_enr = (enr > 0) & np.isfinite(enr)

        df[f"delta_mt_{prefix}"] = np.where(valid_enr & valid_ori, enr / ori, np.nan)
        df[f"delta_m_{prefix}"] = np.where(valid_imp & valid_ori, imp / ori, np.nan)
        df[f"delta_t_{prefix}"] = np.where(valid_enr & valid_imp, enr / imp, np.nan)

    return df


def plot_1x3_errorbar(
    df: pd.DataFrame,
    taxon: str,
    metric_prefix: str,
    variant_key: str,
    variant_label: str,
    methods: List[str],
    out_dir: Path,
) -> None:
    """
    Generate a 1x3 (Delta_{M+T}, Delta_M, Delta_T) Mean ± SEM errorbar plot
    with E-value on the x-axis.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame with computed delta columns. (unitless)
    taxon : str
        Taxon name (e.g., 'eukaryota', 'bacteria'). (unitless)
    metric_prefix : str
        'tcs' or 'tcsr2'. (unitless)
    variant_key : str
        MSA variant key or 'psa' for PSA methods. (unitless)
    variant_label : str
        Human-readable title label for the variant. (unitless)
    methods : List[str]
        List of method keys to plot. (unitless)
    out_dir : Path
        Output directory for PNG/PDF figures. (unitless)
    """
    panels = [
        (f"delta_mt_{metric_prefix}", r"$\Delta_{M+T}$ (enr / ori)"),
        (f"delta_m_{metric_prefix}", r"$\Delta_M$ (imp / ori)"),
        (f"delta_t_{metric_prefix}", r"$\widetilde{\Delta}_T$ (enr / imp)"),
    ]

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), sharey=False)
    x_base = np.arange(len(EVALUE_ORDER), dtype=float)
    n_m = len(methods)
    offsets = np.linspace(-0.22, 0.22, n_m) if n_m > 1 else [0.0]

    # Collect raw p-values across all panels & methods for BH correction
    records: List[Tuple[int, int, int, float, float, float]] = []
    raw_pvals: List[float] = []

    for p_idx, (col, _) in enumerate(panels):
        for m_idx, method in enumerate(methods):
            if variant_key == "psa":
                sub_m = df[df["method"] == method]
            else:
                sub_m = df[(df["variant"] == variant_key) & (df["method"] == method)]
            for e_idx, ev in enumerate(EVALUE_ORDER):
                vals = sub_m[sub_m["evalue_str"] == ev][col].dropna().to_numpy(dtype=float)
                if len(vals) == 0:
                    mean_v, sem_v, p_v = np.nan, np.nan, np.nan
                else:
                    mean_v = float(np.mean(vals))
                    sem_v = float(np.std(vals, ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.0
                    p_v = wilcoxon_vs_one(vals)
                records.append((p_idx, m_idx, e_idx, mean_v, sem_v, p_v))
                raw_pvals.append(p_v)

    bh_pvals = benjamini_hochberg(raw_pvals)

    for p_idx, (_, panel_title) in enumerate(panels):
        ax = axes[p_idx]
        ax.axhline(1.0, color="#555555", linestyle="--", linewidth=1.2, zorder=1)

        for m_idx, method in enumerate(methods):
            label_name, color = METHOD_STYLES.get(method, (method, "#333333"))
            xs: List[float] = []
            ys: List[float] = []
            yerrs: List[float] = []
            sigs: List[bool] = []

            for rec_i, (rp, rm, re_i, mv, sv, _) in enumerate(records):
                if rp == p_idx and rm == m_idx and np.isfinite(mv):
                    xs.append(x_base[re_i] + offsets[m_idx])
                    ys.append(mv)
                    yerrs.append(sv)
                    adj_p = bh_pvals[rec_i]
                    sigs.append(bool(np.isfinite(adj_p) and adj_p < 0.01))

            if not xs:
                continue

            ax.errorbar(
                xs, ys, yerr=yerrs,
                fmt="-", color=color, ecolor=color,
                elinewidth=1.6, capsize=3.5, capthick=1.3,
                alpha=0.9, label=label_name if p_idx == 0 else None, zorder=3,
            )
            for x_pt, y_pt, is_sig in zip(xs, ys, sigs):
                ax.scatter(
                    [x_pt], [y_pt],
                    color=color,
                    marker="^" if is_sig else "o",
                    edgecolors="black" if is_sig else color,
                    linewidths=1.0 if is_sig else 0.5,
                    s=65 if is_sig else 45,
                    zorder=4,
                )

        ax.set_title(panel_title, fontweight="bold")
        ax.set_xticks(x_base)
        ax.set_xticklabels(EVALUE_ORDER)
        ax.set_xlabel("MMseqs2 E-value threshold")
        if p_idx == 0:
            ax.set_ylabel(f"{metric_prefix.upper()} Improvement Ratio (Mean ± SEM)")

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles, labels, loc="lower center", ncol=min(len(methods), 4),
        bbox_to_anchor=(0.5, -0.06), frameon=True,
    )
    plt.suptitle(
        f"{taxon.capitalize()} | {metric_prefix.upper()} Improvement vs E-value ({variant_label})\n"
        r"Mean ± SEM ($\blacktriangle$: $p_{\mathrm{BH}} < 0.01$ vs 1.0)",
        fontweight="bold", y=1.03,
    )
    plt.tight_layout()

    out_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{taxon}_{metric_prefix}_{variant_key}_evalue_errorbar"
    fig.savefig(out_dir / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(out_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_dir / stem}.png")


def plot_raw_enr_errorbar(
    df: pd.DataFrame,
    taxon: str,
    metric_col: str,
    variant_key: str,
    variant_label: str,
    methods: List[str],
    out_dir: Path,
) -> Path:
    """
    Generate a single-panel Mean ± SEM errorbar plot of raw scores (e.g. tcsr2_enr)
    with E-value on the x-axis.

    Parameters
    ----------
    df : pd.DataFrame
        DataFrame loaded from tcs_summary.tsv. (unitless)
    taxon : str
        Taxon name. (unitless)
    metric_col : str
        Column name to plot (e.g. 'tcsr2_enr'). (unitless)
    variant_key : str
        MSA variant key or 'psa'. (unitless)
    variant_label : str
        Title label for the variant. (unitless)
    methods : List[str]
        Method keys to include. (unitless)
    out_dir : Path
        Output directory. (unitless)

    Returns
    -------
    Path
        Path to saved PNG figure.
    """
    fig, ax = plt.subplots(figsize=(7.5, 5.2))
    x_base = np.arange(len(EVALUE_ORDER), dtype=float)
    n_m = len(methods)
    offsets = np.linspace(-0.22, 0.22, n_m) if n_m > 1 else [0.0]

    for m_idx, method in enumerate(methods):
        label_name, color = METHOD_STYLES.get(method, (method, "#333333"))
        if variant_key == "psa":
            sub_m = df[df["method"] == method]
        else:
            sub_m = df[(df["variant"] == variant_key) & (df["method"] == method)]

        xs: List[float] = []
        ys: List[float] = []
        yerrs: List[float] = []
        for e_idx, ev in enumerate(EVALUE_ORDER):
            vals = pd.to_numeric(sub_m[sub_m["evalue_str"] == ev][metric_col], errors="coerce").dropna().to_numpy(dtype=float)
            if len(vals) == 0:
                continue
            xs.append(x_base[e_idx] + offsets[m_idx])
            ys.append(float(np.mean(vals)))
            yerrs.append(float(np.std(vals, ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.0)

        if xs:
            ax.errorbar(
                xs, ys, yerr=yerrs,
                fmt="-o", color=color, ecolor=color,
                markersize=6, elinewidth=1.6, capsize=3.5, capthick=1.3,
                alpha=0.9, label=label_name,
            )

    ax.set_xticks(x_base)
    ax.set_xticklabels(EVALUE_ORDER)
    ax.set_xlabel("MMseqs2 E-value threshold")
    ax.set_ylabel(f"{metric_col} (Mean ± SEM)")
    ax.set_title(f"{taxon.capitalize()} | {metric_col} vs E-value ({variant_label})", fontweight="bold")
    ax.legend(loc="best", frameon=True)
    plt.tight_layout()

    out_dir.mkdir(parents=True, exist_ok=True)
    stem = f"{taxon}_{metric_col}_{variant_key}_evalue_errorbar"
    png_path = out_dir / f"{stem}.png"
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    fig.savefig(out_dir / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {png_path}")
    return png_path


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot Delta_M+T, Delta_M, Delta_T vs E-value errorbars")
    parser.add_argument(
        "--results-dir",
        default="results_evalue_bench",
        help="Path to results_evalue_bench (default: results_evalue_bench)",
    )
    parser.add_argument(
        "--taxa",
        nargs="+",
        default=["eukaryota", "bacteria"],
        help="Target taxa (default: eukaryota bacteria)",
    )
    parser.add_argument(
        "--raw-enr",
        action="store_true",
        help="Plot raw tcsr2_enr directly without requiring ori/imp TSVs",
    )
    args = parser.parse_args()

    base_dir = Path(args.results_dir)
    out_dir = base_dir / "plots"

    msa_methods = ["msa_ml", "fastme_poisson", "msa_nj", "gs_poisson"]
    psa_methods = [
        "psa_nj_nw10", "psa_fastme_nw10",
        "psa_nj_nw20", "psa_fastme_nw20",
        "psa_nj_sw10", "psa_fastme_sw10",
        "psa_nj_sw20", "psa_fastme_sw20",
        "psa_nj_sss_linear", "psa_fastme_sss_linear",
    ]

    for taxon in args.taxa:
        taxon_dir = base_dir / taxon
        if args.raw_enr:
            main_tsv = find_tsv(taxon_dir, "tcs_summary.tsv")
            if main_tsv is None:
                raise FileNotFoundError(f"tcs_summary.tsv not found in {taxon_dir}")
            df = pd.read_csv(main_tsv, sep="\t")
            df["evalue_str"] = df["evalue"].apply(normalize_evalue_str)
            for v_key, v_label in MSA_VARIANTS:
                plot_raw_enr_errorbar(df, taxon, "tcsr2_enr", v_key, v_label, msa_methods, out_dir)
            plot_raw_enr_errorbar(df, taxon, "tcsr2_enr", "psa", "PSA Methods (NW & SSS linear)", psa_methods, out_dir)
            continue

        df = load_and_compute_deltas(taxon_dir)
        df.to_csv(taxon_dir / "tcs_deltas_merged.tsv", sep="\t", index=False)

        for metric_prefix in ["tcs", "tcsr2"]:
            for v_key, v_label in MSA_VARIANTS:
                plot_1x3_errorbar(df, taxon, metric_prefix, v_key, v_label, msa_methods, out_dir)
            plot_1x3_errorbar(df, taxon, metric_prefix, "psa", "PSA Methods (NW & SSS linear)", psa_methods, out_dir)


if __name__ == "__main__":
    main()
