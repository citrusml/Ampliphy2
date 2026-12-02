#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
compute_gtdb_ori_tcsr2.py
==========================
Compute GTDB-based TCSr2 scores for all bacteria original (`ori`) trees on the
cluster, scanning:
1. `<results_dir>/bacteria/ori/tree/<method>/*.ori.nwk` (MSA & GS methods)
2. `<results_dir>/bacteria/work_ori_imp/**/<id>.<method>.ori.nwk` (PSA methods)
3. `<ml_est_dir>/trees/msa_ml/bac_<id>.nwk` (ModelFinder `msa_ml_est`, if present)

Outputs `<results_dir>/bacteria/report/gtdb_ori_tcs_summary.tsv`.
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Set, Tuple

import pandas as pd

from src.tcsr2 import compute_tree_tcsr2

MSA_GS_METHODS: Tuple[str, ...] = (
    "msa_ml",
    "fastme_poisson",
    "msa_nj",
    "gs_poisson",
)

PSA_METHODS: Tuple[str, ...] = (
    "psa_nj_nw",
    "psa_fastme_nw",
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
)


def load_gtdb_taxa_tsv(taxa_tsv: Path) -> Dict[str, Set[str]]:
    """
    Load 3-column GTDB taxa TSV (`code<TAB>taxid<TAB>comma_separated_lineage`).

    Parameters
    ----------
    taxa_tsv : Path
        Path to `gtdb_bac_taxa.tsv`. (unitless)

    Returns
    -------
    Dict[str, Set[str]]
        Mapping from 5-character species code to set of GTDB clade strings. (unitless)
    """
    taxa_map: Dict[str, Set[str]] = {}
    with open(taxa_tsv, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                code = parts[0].strip()[:5]
                taxa_map[code] = {x.strip() for x in parts[2].split(",") if x.strip()}
    return taxa_map


def collect_ori_trees(
    bac_dir: Path,
    ml_est_dir: Path,
) -> Dict[Tuple[str, str], Path]:
    """
    Locate `.nwk` files for all (family_id, method) pairs under `bac_dir` and `ml_est_dir`.

    Parameters
    ----------
    bac_dir : Path
        Path to `results_evalue_bench/bacteria`. (unitless)
    ml_est_dir : Path
        Path to `results_ml_est`. (unitless)

    Returns
    -------
    Dict[Tuple[str, str], Path]
        Mapping from (family_id, method) to newest `.nwk` Path. (unitless)
    """
    found: Dict[Tuple[str, str], Tuple[float, Path]] = {}

    def register(fid: str, method: str, path: Path) -> None:
        if not path.is_file() or path.stat().st_size == 0:
            return
        mtime = path.stat().st_mtime
        key = (fid, method)
        if key not in found or mtime > found[key][0]:
            found[key] = (mtime, path)

    # 1. Published MSA/GS ori trees
    for method in MSA_GS_METHODS:
        mdir = bac_dir / "ori" / "tree" / method
        if mdir.is_dir():
            for p in mdir.glob("*.ori.nwk"):
                fid = p.name[: -len(".ori.nwk")]
                register(fid, method, p)

    # 2. PSA ori trees in Nextflow work_ori_imp
    work_dir = bac_dir / "work_ori_imp"
    if work_dir.is_dir():
        psa_set = set(PSA_METHODS)
        for p in work_dir.rglob("*.ori.nwk"):
            # Expected filename: <family_id>.<method>.ori.nwk
            stem = p.name[: -len(".ori.nwk")]
            if "." not in stem:
                continue
            fid, method = stem.rsplit(".", 1)
            if method in psa_set:
                register(fid, method, p)

    # 3. ModelFinder msa_ml_est trees
    ml_tree_dir = ml_est_dir / "trees" / "msa_ml"
    if ml_tree_dir.is_dir():
        for p in ml_tree_dir.glob("bac_*.nwk"):
            fid = p.stem[len("bac_") :]
            register(fid, "msa_ml_est", p)

    return {k: v[1] for k, v in found.items()}


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute GTDB-based TCSr2 for all bacteria ori trees"
    )
    parser.add_argument("--results-dir", default="results_evalue_bench")
    parser.add_argument("--ml-est-dir", default="results_ml_est")
    parser.add_argument(
        "--gtdb-taxa",
        default="taxonomy/gtdb_bac_taxa.tsv",
    )
    parser.add_argument(
        "--out",
        default="results_evalue_bench/bacteria/report/gtdb_ori_tcs_summary.tsv",
    )
    args = parser.parse_args()

    bac_dir = Path(args.results_dir) / "bacteria"
    ml_est_dir = Path(args.ml_est_dir)
    taxa_map = load_gtdb_taxa_tsv(Path(args.gtdb_taxa))
    tree_map = collect_ori_trees(bac_dir, ml_est_dir)

    rows: List[Dict[str, object]] = []
    for (fid, method), tree_path in sorted(tree_map.items()):
        nwk = tree_path.read_text(encoding="utf-8").strip()
        score = compute_tree_tcsr2(nwk, taxa_map)
        rows.append({
            "family_id": fid,
            "method": method,
            "tcsr2_ori": score,
        })

    df = pd.DataFrame(rows, columns=["family_id", "method", "tcsr2_ori"])
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, sep="\t", index=False)

    print(f"Saved {len(df)} rows -> {out_path}")
    if not df.empty:
        print(df.groupby("method")["tcsr2_ori"].agg(["count", "mean", "std"]).to_string())


if __name__ == "__main__":
    main()
