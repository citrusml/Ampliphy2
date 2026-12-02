#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
compute_gtdb_enr_tcsr2.py
==========================
Compute GTDB-based TCSr2 scores for bacteria enriched+pruned (`enr`) trees on
the cluster, scanning:
1. `<results_dir>/bacteria/e_<ev>/<variant>/<method>/tree_enr/*.enr.nwk` (MSA & GS)
2. `<results_dir>/bacteria/e_<ev>/psa_<mode>/<method>/tree_enr/*.enr.nwk` (published PSA)
3. `<results_dir>/bacteria/work_ori_imp/**/<id>.<method>.enr.nwk` (extra PSA)

Outputs `<results_dir>/bacteria/report/gtdb_enr_tcs_summary.tsv`.
"""

from __future__ import annotations

import argparse
import os
import re
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import pandas as pd

from analysis.compute_gtdb_ori_tcsr2 import load_gtdb_taxa_tsv
from src.tcsr2 import compute_tree_tcsr2

MSA_GS_METHODS: Tuple[str, ...] = (
    "msa_ml",
    "fastme_poisson",
    "msa_nj",
    "gs_poisson",
)

PUBLISHED_PSA_PATHS: List[Tuple[str, str]] = [
    ("psa_nw", "psa_nj_nw"),
    ("psa_nw", "psa_fastme_nw"),
    ("psa_nw20", "psa_nj_nw20"),
    ("psa_nw20", "psa_fastme_nw20"),
    ("psa_sss_linear", "psa_nj_sss_linear"),
    ("psa_sss_linear", "psa_fastme_sss_linear"),
]

EXTRA_PSA_METHODS: Dict[str, str] = {
    "psa_nj_nw10": "psa_nw10",
    "psa_fastme_nw10": "psa_nw10",
    "psa_nj_sw10": "psa_sw10",
    "psa_fastme_sw10": "psa_sw10",
    "psa_nj_sw20": "psa_sw20",
    "psa_fastme_sw20": "psa_sw20",
}

EVALUE_RE = re.compile(r"e_(1e-\d+)")


def _infer_evalue_from_task_dir(task_dir: Path) -> Optional[str]:
    """Infer E-value string (e.g., '1e-3') from symlinks or .command.sh in a Nextflow task dir."""
    for entry in task_dir.iterdir():
        try:
            target = os.path.realpath(entry)
        except OSError:
            continue
        m = EVALUE_RE.search(target)
        if m:
            return m.group(1)
    cmd_sh = task_dir / ".command.sh"
    if cmd_sh.is_file():
        m = EVALUE_RE.search(cmd_sh.read_text(encoding="utf-8", errors="ignore"))
        if m:
            return m.group(1)
    return None


def collect_enr_trees(
    bac_dir: Path,
    evalues: List[str],
    msa_variant: str,
) -> Dict[Tuple[str, str, str, str], Path]:
    """
    Locate `.enr.nwk` files for all (family_id, evalue, variant, method) keys.

    Parameters
    ----------
    bac_dir : Path
        Path to `results_evalue_bench/bacteria`. (unitless)
    evalues : List[str]
        Target E-value strings (e.g., ['1e-3']). (unitless)
    msa_variant : str
        MSA variant directory name (e.g., 'maxa_off_keep_on'). (unitless)

    Returns
    -------
    Dict[Tuple[str, str, str, str], Path]
        Mapping from (family_id, evalue, variant, method) to newest `.enr.nwk`. (unitless)
    """
    found: Dict[Tuple[str, str, str, str], Tuple[float, Path]] = {}

    def register(fid: str, ev: str, var: str, method: str, path: Path) -> None:
        if not path.is_file() or path.stat().st_size == 0:
            return
        mtime = path.stat().st_mtime
        key = (fid, ev, var, method)
        if key not in found or mtime > found[key][0]:
            found[key] = (mtime, path)

    for ev in evalues:
        ev_dir = bac_dir / f"e_{ev}"
        if not ev_dir.is_dir():
            continue
        # 1. MSA & GS methods
        for method in MSA_GS_METHODS:
            tdir = ev_dir / msa_variant / method / "tree_enr"
            if tdir.is_dir():
                for p in tdir.glob("*.enr.nwk"):
                    fid = p.name[: -len(".enr.nwk")]
                    register(fid, ev, msa_variant, method, p)
        # 2. Published PSA methods
        for psa_var, method in PUBLISHED_PSA_PATHS:
            tdir = ev_dir / psa_var / method / "tree_enr"
            if tdir.is_dir():
                for p in tdir.glob("*.enr.nwk"):
                    fid = p.name[: -len(".enr.nwk")]
                    register(fid, ev, psa_var, method, p)

    # 3. Extra PSA methods in work_ori_imp
    work_dir = bac_dir / "work_ori_imp"
    ev_set = set(evalues)
    if work_dir.is_dir():
        for p in work_dir.rglob("*.enr.nwk"):
            stem = p.name[: -len(".enr.nwk")]
            if "." not in stem:
                continue
            fid, method = stem.rsplit(".", 1)
            if method not in EXTRA_PSA_METHODS:
                continue
            ev = _infer_evalue_from_task_dir(p.parent)
            if ev and ev in ev_set:
                register(fid, ev, EXTRA_PSA_METHODS[method], method, p)

    return {k: v[1] for k, v in found.items()}


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Compute GTDB-based TCSr2 for bacteria enr trees"
    )
    parser.add_argument("--results-dir", default="results_evalue_bench")
    parser.add_argument("--evalues", default="1e-3", help="Comma-separated E-values (e.g. 1e-3)")
    parser.add_argument("--variant", default="maxa_off_keep_on", help="MSA variant")
    parser.add_argument("--gtdb-taxa", default="taxonomy/gtdb_bac_taxa.tsv")
    parser.add_argument(
        "--out",
        default="results_evalue_bench/bacteria/report/gtdb_enr_tcs_summary.tsv",
    )
    args = parser.parse_args()

    evalues = [e.strip() for e in args.evalues.split(",") if e.strip()]
    bac_dir = Path(args.results_dir) / "bacteria"
    taxa_map = load_gtdb_taxa_tsv(Path(args.gtdb_taxa))
    tree_map = collect_enr_trees(bac_dir, evalues, args.variant)

    rows: List[Dict[str, object]] = []
    for (fid, ev, var, method), tree_path in sorted(tree_map.items()):
        nwk = tree_path.read_text(encoding="utf-8").strip()
        score = compute_tree_tcsr2(nwk, taxa_map)
        rows.append({
            "family_id": fid,
            "evalue": ev,
            "variant": var,
            "method": method,
            "tcsr2_enr": score,
        })

    df = pd.DataFrame(rows, columns=["family_id", "evalue", "variant", "method", "tcsr2_enr"])
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, sep="\t", index=False)

    print(f"Saved {len(df)} rows -> {out_path}")
    if not df.empty:
        print(df.groupby(["evalue", "method"])["tcsr2_enr"].agg(["count", "mean", "std"]).to_string())


if __name__ == "__main__":
    main()
