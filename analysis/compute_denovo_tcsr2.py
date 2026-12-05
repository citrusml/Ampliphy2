#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Compute NCBI- and GTDB-based TCSr2 scores for `results_denovo/<taxon>/`.

Scans `results_denovo/<taxon>/` for:
  - `tree/<id>.ori.nwk` (original tree)
  - `tree/<id>.amp.nwk` (amplified tree)
  - `tree/<id>.enr.nwk` (if present; otherwise pruned in-memory from `amp.nwk`
    using original leaf IDs from `input_fasta/<taxon>/<id>.fa`)
  - `tree_imp/<id>.imp.nwk` (impoverished tree)

Outputs:
  - `<results_dir>/<taxon>/report/denovo_tcsr2_summary.tsv` (NCBI taxonomy)
  - `<results_dir>/bacteria/report/gtdb_denovo_tcsr2_summary.tsv` (GTDB)
  - `<results_dir>/actinomycete/report/gtdb_denovo_tcsr2_summary.tsv` (GTDB)
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
import toytree

from src.tcsr2 import compute_tree_tcsr2, load_taxa_lineages


TAXON_TO_DATASET_PREFIX: Dict[str, str] = {
    "eukaryota": "euk",
    "amniota": "amn",
    "bacteria": "bac",
    "actinomycete": "act",
}


def load_3col_taxa_tsv(taxa_tsv: Path) -> Dict[str, Set[str]]:
    """Load 3-column taxa TSV (`code<TAB>taxid<TAB>comma_separated_lineage`).

    Parameters
    ----------
    taxa_tsv : Path
        Path to `<prefix>_taxa.tsv` or `gtdb_<prefix>_taxa.tsv`. (unitless)

    Returns
    -------
    Dict[str, Set[str]]
        Mapping from 5-character species code to set of clade strings. (unitless)
    """
    taxa_map: Dict[str, Set[str]] = {}
    with open(taxa_tsv, "r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                code = parts[0].strip()[:5]
                taxa_map[code] = {x.strip() for x in parts[2].split(",") if x.strip()}
    return taxa_map


def read_fasta_ids(fasta_path: Path) -> Set[str]:
    """Extract sequence IDs from a FASTA file.

    Parameters
    ----------
    fasta_path : Path
        Path to FASTA file. (unitless)

    Returns
    -------
    Set[str]
        Set of sequence identifiers (first whitespace-delimited token). (unitless)
    """
    ids: Set[str] = set()
    with open(fasta_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                ids.add(line[1:].strip().split()[0])
    return ids


def clean_newick_text(nwk_text: str) -> str:
    """Strip quotes and normalize Newick text for `toytree` / `tcsr2`.

    Parameters
    ----------
    nwk_text : str
        Raw Newick string. (unitless)

    Returns
    -------
    str
        Cleaned Newick string. (unitless)
    """
    cleaned = re.sub(r"'([^']+)'", r"\1", nwk_text.strip())
    return cleaned


def prune_tree_to_leaves(nwk_text: str, keep_ids: Set[str]) -> str:
    """Prune a Newick tree in-memory to retain only `keep_ids`.

    Parameters
    ----------
    nwk_text : str
        Input Newick string. (unitless)
    keep_ids : Set[str]
        Leaf IDs to keep. (unitless)

    Returns
    -------
    str
        Pruned Newick string, or empty string if <3 matching leaves remain. (unitless)
    """
    try:
        tree = toytree.tree(clean_newick_text(nwk_text))
        present = [n for n in tree.get_tip_labels() if n in keep_ids]
        if len(present) < 3:
            return ""
        pruned = tree.prune(present, preserve_polytomies=True)
        return pruned.write(None)
    except Exception:
        return ""


def safe_tcsr2(nwk_text: str, taxa_map: Dict[str, Set[str]]) -> float:
    """Compute TCSr2 safely, returning NaN on empty/invalid Newick.

    Parameters
    ----------
    nwk_text : str
        Newick string. (unitless)
    taxa_map : Dict[str, Set[str]]
        Species code to clade set mapping. (unitless)

    Returns
    -------
    float
        TCSr2 score in [0.0, 1.0], or NaN. (unitless)
    """
    if not nwk_text or not nwk_text.strip():
        return float("nan")
    return compute_tree_tcsr2(clean_newick_text(nwk_text), taxa_map)


def read_tree_if_exists(path: Path) -> str:
    """Read a Newick file if it exists and is non-empty.

    Parameters
    ----------
    path : Path
        Path to Newick file. (unitless)

    Returns
    -------
    str
        File contents or empty string. (unitless)
    """
    if path.is_file() and path.stat().st_size > 0:
        return path.read_text(encoding="utf-8").strip()
    return ""


def safe_ratio(num: float, den: float) -> float:
    """Compute ratio `num / den` safely, returning NaN if invalid.

    Parameters
    ----------
    num : float
        Numerator. (unitless)
    den : float
        Denominator. (unitless)

    Returns
    -------
    float
        Ratio or NaN. (unitless)
    """
    if np.isnan(num) or np.isnan(den) or den <= 0.0:
        return float("nan")
    return float(num / den)


def discover_hogs(taxon_dir: Path) -> List[str]:
    """Discover sorted HOG IDs from `tree/` and `tree_imp/` under `taxon_dir`.

    Parameters
    ----------
    taxon_dir : Path
        Path to `results_denovo/<taxon>`. (unitless)

    Returns
    -------
    List[str]
        Sorted list of HOG identifiers. (unitless)
    """
    hogs: Set[str] = set()
    for sub, suffixes in (
        ("tree", (".ori.nwk", ".amp.nwk", ".enr.nwk")),
        ("tree_imp", (".imp.nwk",)),
    ):
        d = taxon_dir / sub
        if not d.is_dir():
            continue
        for p in d.iterdir():
            if not p.is_file():
                continue
            for suf in suffixes:
                if p.name.endswith(suf):
                    hogs.add(p.name[: -len(suf)])
                    break
    return sorted(hogs)


def process_taxon(
    taxon: str,
    results_dir: Path,
    input_dir: Path,
    dataset_dir: Path,
    gtdb_taxa_paths: Dict[str, Path],
) -> None:
    """Compute NCBI and (when applicable) GTDB TCSr2 summaries for one taxon.

    Parameters
    ----------
    taxon : str
        Taxon folder name (e.g. 'eukaryota', 'amniota', 'bacteria', 'actinomycete').
    results_dir : Path
        Root `results_denovo` directory. (unitless)
    input_dir : Path
        Root `input_fasta` directory. (unitless)
    dataset_dir : Path
        Root `ampliphy-analysis/dataset` directory. (unitless)
    gtdb_taxa_paths : Dict[str, Path]
        Mapping from taxon name to GTDB 3-column taxa TSV path. (unitless)
    """
    taxon_dir = results_dir / taxon
    if not taxon_dir.is_dir():
        print(f"[SKIP] Directory not found: {taxon_dir}")
        return

    hogs = discover_hogs(taxon_dir)
    if not hogs:
        print(f"[SKIP] No Newick trees found under {taxon_dir}")
        return

    prefix = TAXON_TO_DATASET_PREFIX.get(taxon, taxon[:3])
    ncbi_taxa_tsv = dataset_dir / f"{prefix}_taxa.tsv"
    if not ncbi_taxa_tsv.is_file():
        print(f"[ERROR] NCBI taxa TSV not found: {ncbi_taxa_tsv}")
        return
    ncbi_map = load_3col_taxa_tsv(ncbi_taxa_tsv)

    lineage_tsv = taxon_dir / "lineage.tsv"
    amp_lineage_map = (
        load_taxa_lineages(lineage_tsv) if lineage_tsv.is_file() else ncbi_map
    )

    gtdb_map: Optional[Dict[str, Set[str]]] = None
    if taxon in gtdb_taxa_paths and gtdb_taxa_paths[taxon].is_file():
        gtdb_map = load_3col_taxa_tsv(gtdb_taxa_paths[taxon])

    ncbi_rows: List[Dict[str, object]] = []
    gtdb_rows: List[Dict[str, object]] = []

    for hog in hogs:
        ori_nwk = read_tree_if_exists(taxon_dir / "tree" / f"{hog}.ori.nwk")
        amp_nwk = read_tree_if_exists(taxon_dir / "tree" / f"{hog}.amp.nwk")
        enr_nwk = read_tree_if_exists(taxon_dir / "tree" / f"{hog}.enr.nwk")
        imp_nwk = read_tree_if_exists(taxon_dir / "tree_imp" / f"{hog}.imp.nwk")

        if not enr_nwk and amp_nwk:
            fa_path = input_dir / taxon / f"{hog}.fa"
            if not fa_path.is_file():
                fa_path = input_dir / taxon / f"HOG_{hog}.fa"
            if fa_path.is_file():
                enr_nwk = prune_tree_to_leaves(amp_nwk, read_fasta_ids(fa_path))

        ori_s = safe_tcsr2(ori_nwk, ncbi_map)
        amp_s = safe_tcsr2(amp_nwk, amp_lineage_map)
        enr_s = safe_tcsr2(enr_nwk, ncbi_map)
        imp_s = safe_tcsr2(imp_nwk, ncbi_map)
        ncbi_rows.append(
            {
                "family_id": hog,
                "tcsr2_ori": ori_s,
                "tcsr2_amp": amp_s,
                "tcsr2_enr": enr_s,
                "tcsr2_imp": imp_s,
                "delta_mt": safe_ratio(enr_s, ori_s),
                "delta_m": safe_ratio(imp_s, ori_s),
                "delta_t": safe_ratio(enr_s, imp_s),
            }
        )

        if gtdb_map is not None:
            g_ori = safe_tcsr2(ori_nwk, gtdb_map)
            g_enr = safe_tcsr2(enr_nwk, gtdb_map)
            g_imp = safe_tcsr2(imp_nwk, gtdb_map)
            gtdb_rows.append(
                {
                    "family_id": hog,
                    "tcsr2_ori": g_ori,
                    "tcsr2_enr": g_enr,
                    "tcsr2_imp": g_imp,
                    "delta_mt": safe_ratio(g_enr, g_ori),
                    "delta_m": safe_ratio(g_imp, g_ori),
                    "delta_t": safe_ratio(g_enr, g_imp),
                }
            )

    report_dir = taxon_dir / "report"
    report_dir.mkdir(parents=True, exist_ok=True)

    ncbi_df = pd.DataFrame(ncbi_rows)
    ncbi_out = report_dir / "denovo_tcsr2_summary.tsv"
    ncbi_df.to_csv(ncbi_out, sep="\t", index=False, float_format="%.6f")
    print(
        f"[OK] {taxon} (NCBI, N={len(ncbi_df)}) -> {ncbi_out} | "
        f"ori={ncbi_df['tcsr2_ori'].mean():.4f}, "
        f"enr={ncbi_df['tcsr2_enr'].mean():.4f}, "
        f"imp={ncbi_df['tcsr2_imp'].mean():.4f}, "
        f"delta_mt={ncbi_df['delta_mt'].mean():.4f}"
    )

    if gtdb_rows:
        gtdb_df = pd.DataFrame(gtdb_rows)
        gtdb_out = report_dir / "gtdb_denovo_tcsr2_summary.tsv"
        gtdb_df.to_csv(gtdb_out, sep="\t", index=False, float_format="%.6f")
        print(
            f"[OK] {taxon} (GTDB, N={len(gtdb_df)}) -> {gtdb_out} | "
            f"ori={gtdb_df['tcsr2_ori'].mean():.4f}, "
            f"enr={gtdb_df['tcsr2_enr'].mean():.4f}, "
            f"imp={gtdb_df['tcsr2_imp'].mean():.4f}, "
            f"delta_mt={gtdb_df['delta_mt'].mean():.4f}"
        )


def main() -> None:
    """Parse CLI arguments and run TCSr2 computation for requested taxa."""
    parser = argparse.ArgumentParser(
        description="Compute NCBI and GTDB TCSr2 summaries for results_denovo/."
    )
    parser.add_argument("--results-dir", default="results_denovo")
    parser.add_argument("--input-dir", default="input_fasta")
    parser.add_argument("--dataset-dir", default="ampliphy-analysis/dataset")
    parser.add_argument("--gtdb-bac-taxa", default="taxonomy/gtdb_bac_taxa.tsv")
    parser.add_argument("--gtdb-act-taxa", default="taxonomy/gtdb_act_taxa.tsv")
    parser.add_argument(
        "--taxa",
        default="eukaryota,amniota,bacteria,actinomycete",
        help="Comma-separated taxon names under --results-dir.",
    )
    args = parser.parse_args()

    gtdb_paths = {
        "bacteria": Path(args.gtdb_bac_taxa),
        "actinomycete": Path(args.gtdb_act_taxa),
    }
    for taxon in [t.strip() for t in args.taxa.split(",") if t.strip()]:
        process_taxon(
            taxon=taxon,
            results_dir=Path(args.results_dir),
            input_dir=Path(args.input_dir),
            dataset_dir=Path(args.dataset_dir),
            gtdb_taxa_paths=gtdb_paths,
        )


if __name__ == "__main__":
    main()
