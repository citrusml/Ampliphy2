#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
fetch_gtdb_bac_lineage.py
=========================
Fetch GTDB taxonomic lineages for the 50 bacterial species in
`ampliphy-analysis/dataset/bac_taxa.tsv` using NCBI E-utilities (to resolve
organism names from NCBI TaxIDs) and the GTDB REST API (`gtdb-api.ecogenomic.org`).

Outputs a 3-column TSV (`code<TAB>taxid<TAB>gtdb_lineage`) compatible with
`load_taxa_tsv` and `src.tcsr2.compute_tree_tcsr2`.
"""

from __future__ import annotations

import argparse
import time
import urllib.parse
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import requests


def fetch_ncbi_names(taxids: List[str]) -> Dict[str, str]:
    """
    Fetch NCBI ScientificName for a list of TaxIDs via Entrez esummary.

    Parameters
    ----------
    taxids : List[str]
        List of NCBI taxonomy IDs. (unitless)

    Returns
    -------
    Dict[str, str]
        Mapping from TaxID string to NCBI ScientificName. (unitless)
    """
    ids_str = ",".join(taxids)
    url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=taxonomy&id={ids_str}"
    resp = requests.get(url, timeout=30)
    resp.raise_for_status()
    root = ET.fromstring(resp.content)
    names: Dict[str, str] = {}
    for doc in root.findall("DocSum"):
        tid_el = doc.find("Id")
        name_el = doc.find("./Item[@Name='ScientificName']")
        if tid_el is not None and name_el is not None and tid_el.text and name_el.text:
            names[tid_el.text.strip()] = name_el.text.strip()
    return names


def query_gtdb_by_assembly(
    session: requests.Session,
    taxid: str,
) -> Optional[Tuple[str, str, str]]:
    """
    Resolve NCBI TaxID -> Assembly Accession -> GTDB taxon-history (latest release).

    Parameters
    ----------
    session : requests.Session
        Shared HTTP session. (unitless)
    taxid : str
        NCBI Taxonomy ID. (unitless)

    Returns
    -------
    Optional[Tuple[str, str, str]]
        (gtdb_taxonomy, release, accession) or None if not found. (unitless)
    """
    accs: List[str] = []
    for filt in (' AND "latest refseq"[filter]', ""):
        try:
            time.sleep(0.35)
            es = session.get(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
                params={
                    "db": "assembly",
                    "term": f"txid{taxid}[Organism:noexp]{filt}",
                    "retmode": "json",
                    "retmax": 10,
                },
                timeout=20,
            ).json()
            ids = es.get("esearchresult", {}).get("idlist", [])
            if not ids:
                continue
            time.sleep(0.35)
            esum = session.get(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                params={"db": "assembly", "id": ",".join(ids), "retmode": "json"},
                timeout=20,
            ).json()
            for i in ids:
                if i in esum.get("result", {}) and "assemblyaccession" in esum["result"][i]:
                    acc = esum["result"][i]["assemblyaccession"]
                    if acc not in accs:
                        accs.append(acc)
            if any(a.startswith("GCF_") for a in accs):
                break
        except Exception:
            continue
    if not accs:
        return None
    # Prefer RefSeq (GCF_) over GenBank (GCA_) to avoid misannotated MAGs
    accs.sort(key=lambda a: (0 if a.startswith("GCF_") else 1, a))

    for acc in accs:
        try:
            hist = session.get(
                f"https://gtdb-api.ecogenomic.org/genome/{acc}/taxon-history",
                timeout=20,
            ).json()
        except Exception:
            continue
        if isinstance(hist, list) and hist:
            latest = hist[0]
            ranks = [latest.get(k, "") for k in ("d", "p", "c", "o", "f", "g", "s")]
            ranks = [r.strip() for r in ranks if r and r.strip()]
            if ranks and ranks[0].startswith("d__"):
                return "; ".join(ranks), str(latest.get("release", "")), acc
    return None


def query_gtdb_taxonomy(
    session: requests.Session,
    org_name: str,
) -> Optional[Tuple[str, str, str]]:
    """
    Query GTDB API for `gtdbTaxonomy` matching `org_name` with strict name verification.

    Parameters
    ----------
    session : requests.Session
        Shared HTTP session. (unitless)
    org_name : str
        NCBI organism/species name. (unitless)

    Returns
    -------
    Optional[Tuple[str, str, str]]
        (gtdb_taxonomy, matched_org, matched_gid) or None if not found. (unitless)
    """
    words = org_name.split()
    binomial = f"{words[0]} {words[1]}" if len(words) >= 2 else org_name
    candidates = [org_name] if binomial == org_name else [org_name, binomial]

    for cand in candidates:
        for rep_only in ("true", "false"):
            params = {
                "search": cand,
                "searchField": "ncbi_org",
                "gtdbSpeciesRepOnly": rep_only,
                "itemsPerPage": 50,
            }
            if len(words) >= 2 and words[1] not in ("sp.", "bacterium"):
                params["filterText"] = words[1]
            try:
                r = session.get(
                    "https://gtdb-api.ecogenomic.org/search/gtdb",
                    params=params,
                    timeout=20,
                )
                r.raise_for_status()
                rows = r.json().get("rows", [])
            except Exception:
                continue

            # Prefer exact strain/org match, then binomial match
            for target in (org_name.lower(), binomial.lower()):
                for row in rows:
                    ncbi_org = str(row.get("ncbiOrgName", "")).lower()
                    ncbi_tax = str(row.get("ncbiTaxonomy", "")).lower()
                    gtax = str(row.get("gtdbTaxonomy", "")).strip()
                    if not gtax or "Undefined" in gtax or not gtax.startswith("d__"):
                        continue
                    if target in ncbi_org or f"s__{target}" in ncbi_tax:
                        return gtax, str(row.get("ncbiOrgName", "")), str(row.get("gid", ""))
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description="Fetch GTDB lineages for bac_taxa.tsv")
    parser.add_argument("--bac-taxa", default="ampliphy-analysis/dataset/bac_taxa.tsv")
    parser.add_argument("--out", default="results_evalue_bench/bacteria/gtdb_bac_taxa.tsv")
    args = parser.parse_args()

    pairs: List[Tuple[str, str]] = []
    with open(args.bac_taxa, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                pairs.append((parts[0].strip(), parts[1].strip()))

    ncbi_names = fetch_ncbi_names([t for _, t in pairs])
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    matched = 0
    missing: List[Tuple[str, str, str]] = []
    session = requests.Session()
    with open(out_path, "w", encoding="utf-8") as out_f:
        for code, tid in pairs:
            org = ncbi_names.get(tid, "")
            res = query_gtdb_by_assembly(session, tid)
            if res is None and org:
                res = query_gtdb_taxonomy(session, org)
            if res is None:
                missing.append((code, tid, org))
                print(f"[MISS] {code}\t{tid}\t{org}")
                continue
            gtax, used_q, gid = res
            # Format as comma-separated clade tokens compatible with load_taxa_tsv / src.tcsr2
            clades = ", ".join(tok.strip() for tok in gtax.split(";") if tok.strip())
            out_f.write(f"{code}\t{tid}\t{clades}\n")
            matched += 1
            print(f"[OK] {code} ({tid}: {org}) -> {gid} | {clades}")

    print(f"\nDone: {matched}/{len(pairs)} matched, {len(missing)} missing -> {out_path}")


if __name__ == "__main__":
    main()
