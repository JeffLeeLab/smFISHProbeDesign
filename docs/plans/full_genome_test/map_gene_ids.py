#!/usr/bin/env python
"""Add FlyBase gene IDs (FBgn) to an expression CSV keyed by gene symbol.

Each ``gene_name`` is resolved in this order:

1. ``exact``: it is a current symbol in the Isoform Explorer data (Ensembl v113).
2. ``flybase_current``: it is a current FlyBase gene symbol (FlyBase may be newer than Ensembl).
3. ``synonym``: it is a FlyBase symbol synonym of exactly one Dmel gene (FBgn).
4. ``ambiguous``: a synonym of several genes; left unmapped and the candidate IDs are listed.
5. ``unmapped``: no match.

A mapped ID that is missing from the Isoform Explorer data is flagged ``not_in_ensembl``. If
two input rows map to the same gene, both are flagged ``duplicate_id``; the sweep script then
keeps the row whose name matched more directly.

Download the synonym table (about 12 MB) from FlyBase:
    https://s3ftp.flybase.org/releases/current/precomputed_files/synonyms/fb_synonym_fb_<release>.tsv.gz

Example:
    ~/miniforge3/envs/probedesign/bin/python docs/plans/full_genome_test/map_gene_ids.py \\
        larval_blood_cpm_marker.csv fb_synonym_fb_2026_03.tsv.gz \\
        -o larval_blood_cpm_marker_fbgn.csv
"""
from __future__ import annotations

import argparse
import gzip
from collections import defaultdict
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[3]
DATA = REPO / "data" / "isoform_explorer" / "Dmel" / "Dmel_summary.parquet"
RANK = {"exact": 0, "flybase_current": 1, "synonym": 2}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("expression", type=Path, help="CSV with a gene_name column")
    ap.add_argument("synonyms", type=Path, help="FlyBase fb_synonym_fb_<release>.tsv(.gz)")
    ap.add_argument("-o", "--output", type=Path, required=True)
    args = ap.parse_args()

    # dtype=str + keep_default_na=False keeps genes named "nan" / "NA"
    expr = pd.read_csv(args.expression, dtype=str, keep_default_na=False)
    ens = pd.read_parquet(DATA, columns=["gene_id", "gene_name"])
    ens_by_name = dict(zip(ens["gene_name"], ens["gene_id"]))
    ens_ids = set(ens["gene_id"])

    # Columns: primary_FBid, organism, current_symbol, current_fullname,
    # fullname_synonym(s), symbol_synonym(s) ('|'-separated). '#' lines are comments.
    opener = gzip.open if args.synonyms.suffix == ".gz" else open
    current: dict[str, str] = {}
    by_synonym: dict[str, set[str]] = defaultdict(set)
    with opener(args.synonyms, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3 or f[1] != "Dmel" or not f[0].startswith("FBgn"):
                continue
            current[f[2]] = f[0]
            for s in (f[5].split("|") if len(f) > 5 else []):
                if s:
                    by_synonym[s].add(f[0])

    ids, how, note = [], [], []
    for name in expr["gene_name"]:
        if name in ens_by_name:
            ids.append(ens_by_name[name]); how.append("exact"); note.append("")
        elif name in current:
            ids.append(current[name]); how.append("flybase_current"); note.append("")
        elif len(by_synonym.get(name, ())) == 1:
            ids.append(next(iter(by_synonym[name]))); how.append("synonym"); note.append("")
        elif by_synonym.get(name):
            ids.append(""); how.append("ambiguous")
            note.append("candidates: " + ";".join(sorted(by_synonym[name])))
        else:
            ids.append(""); how.append("unmapped"); note.append("")

    expr.insert(0, "gene_id", ids)
    expr["id_match"] = how
    expr["id_note"] = note
    has = expr["gene_id"] != ""
    expr.loc[has & ~expr["gene_id"].isin(ens_ids), "id_note"] = "not_in_ensembl"
    dup = has & expr["gene_id"].duplicated(keep=False)
    expr.loc[dup, "id_note"] = (expr.loc[dup, "id_note"] + " duplicate_id").str.strip()
    expr.to_csv(args.output, index=False)

    print(f"{len(expr)} rows → {args.output}")
    print(expr["id_match"].value_counts().to_string())
    print(f"not in Ensembl data: {int(expr['id_note'].str.contains('not_in_ensembl').sum())}")
    print(f"rows sharing an ID:  {int(dup.sum())}")


if __name__ == "__main__":
    main()
