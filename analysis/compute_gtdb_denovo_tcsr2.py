#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Compute GTDB-based TCSr2 scores for `results_evalue_bench/bacteria` de novo trees.

Scans:
  - `<results_dir>/bacteria/e_<ev>/<variant>/<method>/tree_enr/*.enr.nwk`
  - `<results_dir>/bacteria/e_<ev>/<variant>/<method>/tree_imp/*.imp.nwk`
for `variant` in (`denovo_maxa_on`, `denovo_maxa_off`) and `method` in
(`msa_ml`, `fastme_poisson`, `msa_nj`, `gs_poisson`).

Outputs:
  - `<results_dir>/bacteria/report/gtdb_denovo_tcs_summary.tsv`
  - `<results_dir>/bacteria/report/gtdb_denovo_imp_tcs_summary.tsv`
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Dict, List, Set, Tuple

import pandas as pd

from analysis.compute_gtdb_ori_tcsr2 import load_gtdb_taxa_tsv
from src.tcsr2 import compute_tree_tcsr2


DENOVO_VARIANTS: Tuple[str, ...] = (
    "denovo_maxa_on",
    "denovo_maxa_off",
    "denovo_maxa_on_realign",
)

DENOVO_METHODS: Tuple[str, ...] = (
    "msa_ml",
    "fastme_poisson",
    "msa_nj",
    "gs_poisson",
)


def compute_denovo_gtdb_scores(
    bac_dir: Path,
    taxa_map: Dict[str, Set[str]],
    tree_kind: str,
) -> pd.DataFrame:
    """Scan de novo `tree_enr` or `tree_imp` directories and compute GTDB TCSr2.

    Parameters
    ----------
    bac_dir : Path
        Path to `results_evalue_bench/bacteria`. (unitless)
    taxa_map : Dict[str, Set[str]]
        Mapping from 5-character species code to GTDB clade set. (unitless)
    tree_kind : str
        Either `'enr'` (scans `tree_enr/*.enr.nwk`) or `'imp'` (`tree_imp/*.imp.nwk`).

    Returns
    -------
    pd.DataFrame
        DataFrame with columns `['family_id', 'evalue', 'variant', 'method',
        f'tcsr2_{tree_kind}']`. (unitless)
    """
    subdir = f"tree_{tree_kind}"
    suffix = f".{tree_kind}.nwk"
    score_col = f"tcsr2_{tree_kind}"

    rows: List[Dict[str, object]] = []
    for e_dir in sorted(bac_dir.glob("e_*")):
        if not e_dir.is_dir():
            continue
        ev_str = e_dir.name[2:]
        for variant in DENOVO_VARIANTS:
            for method in DENOVO_METHODS:
                tdir = e_dir / variant / method / subdir
                if not tdir.is_dir():
                    continue
                for nwk_path in sorted(tdir.glob(f"*{suffix}")):
                    if nwk_path.stat().st_size == 0:
                        continue
                    fid = nwk_path.name[: -len(suffix)]
                    nwk_text = nwk_path.read_text(encoding="utf-8").strip()
                    score = compute_tree_tcsr2(nwk_text, taxa_map)
                    rows.append(
                        {
                            "family_id": fid,
                            "evalue": ev_str,
                            "variant": variant,
                            "method": method,
                            score_col: score,
                        }
                    )
    return pd.DataFrame(rows)


def main() -> None:
    """Parse CLI arguments and compute GTDB TCSr2 for de novo `enr` and `imp` trees."""
    parser = argparse.ArgumentParser(
        description="Compute GTDB TCSr2 for bacteria de novo (enr & imp) trees."
    )
    parser.add_argument("--results-dir", default="results_evalue_bench")
    parser.add_argument("--gtdb-taxa", default="taxonomy/gtdb_bac_taxa.tsv")
    parser.add_argument(
        "--out-enr",
        default="results_evalue_bench/bacteria/report/gtdb_denovo_tcs_summary.tsv",
    )
    parser.add_argument(
        "--out-imp",
        default="results_evalue_bench/bacteria/report/gtdb_denovo_imp_tcs_summary.tsv",
    )
    args = parser.parse_args()

    bac_dir = Path(args.results_dir) / "bacteria"
    taxa_map = load_gtdb_taxa_tsv(Path(args.gtdb_taxa))

    for kind, out_arg in (("enr", args.out_enr), ("imp", args.out_imp)):
        df = compute_denovo_gtdb_scores(bac_dir, taxa_map, kind)
        out_path = Path(out_arg)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(out_path, sep="\t", index=False, float_format="%.6f")
        if len(df) > 0:
            col = f"tcsr2_{kind}"
            print(
                f"[OK] de novo {kind} GTDB: {len(df)} rows -> {out_path} | "
                f"mean={df[col].mean():.4f}"
            )
        else:
            print(f"[WARN] de novo {kind} GTDB: 0 rows found under {bac_dir}")


if __name__ == "__main__":
    main()
