#!/usr/bin/env python
"""Genome-wide smFISH design sweep: every gene's constitutive region, several Gibbs ranges.

For each gene in the Isoform Explorer data, the N-collapsed constitutive sequence is
designed once per allowable-Gibbs range with ``probedesign design``, with no cap on probe
number (``-n`` = the most probes that fit, ``L // (oligo + spacer) + 1``). The target ΔG
is the middle of each range. Jobs run in parallel, longest gene first.

Per-gene text outputs (``_seq.txt``, ``_oligos.txt``, bowtie hits) are written to a
temporary folder, read, and deleted. What is kept, in ``--out``:

    run_log.json      parameters, versions, timings, the run header of one job per range
    jobs.csv          one row per gene × range: probe count, ΔG/Tm mean and SD, time, status
    summary.csv       one row per gene: ID, name, biotype, constitutive length, isoforms,
                      max probes that fit, and n_probes for each range
    overview.csv      one row per range: totals and medians over all genes
    probes.parquet    every designed probe (zstd-compressed)

``jobs.csv`` doubles as a checkpoint: re-running with the same ``--out`` skips finished
jobs, so an interrupted sweep resumes where it stopped.

Example (width-3 windows sliding by 1 from -26 to -20, the default):
    ~/miniforge3/envs/probedesign/bin/python docs/plans/full_genome_test/gibbs_sweep.py \\
        --out ~/dmel_sweep --workers 8

    # quick trial on 200 random genes
    ... gibbs_sweep.py --out /tmp/trial --limit 200
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import platform
import shutil
import statistics
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

REPO = Path(__file__).resolve().parents[3]
DATA_DIR = REPO / "data" / "isoform_explorer"
ENV_BIN = Path(sys.executable).parent  # bowtie and the probedesign CLI live beside python

EXPRESSION_CSV = Path(__file__).resolve().parent / "larval_blood_cpm_marker_fbgn.csv"
SPECIES_FLAG = {"Dmel": "drosophila", "Hsap": "human", "Mmus": "mouse"}

JOB_FIELDS = [
    "gene_id", "gibbs_range", "target_gibbs", "n_max", "n_probes", "probes_per_kb",
    "dG_mean", "dG_sd", "Tm_mean", "Tm_sd", "seconds", "status",
]
PROBE_SCHEMA = pa.schema([
    ("gene_id", pa.string()),
    ("gene_name", pa.string()),
    ("gibbs_range", pa.string()),
    ("probe", pa.int32()),       # 1-based index within the gene's set
    ("start", pa.int32()),       # 1-based start in the constitutive sequence
    ("gc", pa.float64()),        # GC %
    ("tm", pa.float64()),        # °C
    ("dg", pa.float64()),        # kcal/mol
    ("sequence", pa.string()),   # probe (antisense) sequence, 5'→3'
])


# ── helpers ───────────────────────────────────────────────────────────────────

def sliding_ranges(lo: float, hi: float, width: float, step: float) -> list[tuple[float, float]]:
    out, a = [], lo
    while a + width <= hi + 1e-9:
        out.append((round(a, 3), round(a + width, 3)))
        a += step
    return out


def range_str(lo: float, hi: float) -> str:
    return f"{lo:g}_{hi:g}"


def safe(name: str) -> str:
    return "".join(c if c.isalnum() or c in "-_." else "_" for c in name)


def git_hash() -> str:
    try:
        return subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                              capture_output=True, text=True).stdout.strip()
    except OSError:
        return ""


# ── one job ───────────────────────────────────────────────────────────────────

def run_one(job: dict) -> tuple[dict, list[dict], list[str]]:
    """Design one gene × one range. Returns (job row, probe rows, run-header lines)."""
    tmp = Path(job["tmp"])
    tmp.mkdir(parents=True, exist_ok=True)
    fasta = tmp / "in.fa"
    fasta.write_text(f">{job['gene_name']} {job['gene_id']} constitutive\n{job['seq']}\n")
    prefix = tmp / job["name"]
    t0 = time.time()

    cmd = [
        str(ENV_BIN / "probedesign"), "design", str(fasta), "-q",
        "--species", job["species"],
        "-l", str(job["oligo_len"]), "-s", str(job["spacer"]),
        "-n", str(job["n_max"]),
        f"--target-gibbs={job['target']:g}",
        f"--allowable-gibbs={job['lo']:g},{job['hi']:g}",
        "-o", str(prefix),
    ]
    cmd += ["--pseudogene-mask", "--genome-mask"] if job["masks"] else [
        "--no-pseudogene-mask", "--no-genome-mask"]
    env = dict(os.environ, PATH=f"{ENV_BIN}{os.pathsep}{os.environ.get('PATH', '')}")
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env)

    oligos = Path(f"{prefix}_oligos.txt")
    seqfile = Path(f"{prefix}_seq.txt")
    header = [l for l in seqfile.read_text().splitlines() if l.startswith("#")] \
        if seqfile.exists() else []

    probes = []
    if oligos.exists():
        for line in oligos.read_text().splitlines():
            p = line.split("\t")
            if len(p) >= 6 and p[0].isdigit():
                probes.append({
                    "gene_id": job["gene_id"], "gene_name": job["gene_name"],
                    "gibbs_range": job["range"], "probe": int(p[0]), "start": int(p[1]),
                    "gc": float(p[2]), "tm": float(p[3]), "dg": float(p[4]),
                    "sequence": p[5],
                })

    if "Could not find any valid probes" in proc.stderr + proc.stdout:
        status = "no probes"
    elif proc.returncode != 0 or not oligos.exists():
        status = "error: " + (proc.stderr.strip().splitlines() or ["no output"])[-1][:200]
    elif any("FAILED" in l for l in header):
        status = "mask FAILED"
    else:
        status = "ok"
    shutil.rmtree(tmp, ignore_errors=True)

    dgs = [p["dg"] for p in probes]
    tms = [p["tm"] for p in probes]
    sd = lambda xs: round(statistics.stdev(xs), 3) if len(xs) > 1 else ""
    mean = lambda xs: round(statistics.fmean(xs), 3) if xs else ""
    row = {
        "gene_id": job["gene_id"], "gibbs_range": job["range"],
        "target_gibbs": f"{job['target']:g}", "n_max": job["n_max"],
        "n_probes": len(probes), "probes_per_kb": round(1000 * len(probes) / job["length"], 2),
        "dG_mean": mean(dgs), "dG_sd": sd(dgs), "Tm_mean": mean(tms), "Tm_sd": sd(tms),
        "seconds": round(time.time() - t0, 2), "status": status,
    }
    return row, probes, header


# ── main ──────────────────────────────────────────────────────────────────────

def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", required=True, type=Path, help="Output folder")
    ap.add_argument("--species", default="Dmel", choices=sorted(SPECIES_FLAG))
    ap.add_argument("--gibbs-span", default="-26,-20",
                    help="Overall ΔG span the sliding windows cover (default -26,-20)")
    ap.add_argument("--width", type=float, default=3, help="Window width, kcal/mol (default 3)")
    ap.add_argument("--step", type=float, default=1, help="Window step, kcal/mol (default 1)")
    ap.add_argument("--ranges", action="append",
                    help="Explicit range min,max instead of sliding windows; repeat for "
                         "several (write as --ranges=-25,-22)")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--oligo-length", type=int, default=20)
    ap.add_argument("--spacer", type=int, default=3)
    ap.add_argument("--min-length", type=int, default=100,
                    help="Skip genes with a shorter constitutive region (default 100)")
    ap.add_argument("--biotype", default=None,
                    help="Only this gene_biotype, e.g. protein_coding (default: all)")
    ap.add_argument("--genes", default=None,
                    help="Comma-separated gene names or IDs to run (default: all)")
    ap.add_argument("--limit", type=int, default=None,
                    help="Random sample of this many genes, for a trial run")
    ap.add_argument("--expression", type=Path, default=EXPRESSION_CSV,
                    help="CSV of [gene_id,]gene_name,cpm,blood_marker joined into summary.csv, "
                         "by gene_id if present, else gene name (default: "
                         "larval_blood_cpm_marker_fbgn.csv beside this script; 'none' to skip)")
    ap.add_argument("--no-masks", action="store_true",
                    help="Turn off pseudogene and genome masks (on by default)")
    args = ap.parse_args()

    if args.ranges:
        ranges = [tuple(sorted(float(x) for x in r.split(","))) for r in args.ranges]
    else:
        lo, hi = sorted(float(x) for x in args.gibbs_span.split(","))
        ranges = sliding_ranges(lo, hi, args.width, args.step)
    range_labels = [range_str(lo, hi) for lo, hi in ranges]

    data_file = DATA_DIR / args.species / f"{args.species}_summary.parquet"
    df = pd.read_parquet(data_file, columns=[
        "gene_id", "gene_name", "gene_biotype", "isoform_count",
        "constitutive_length", "constitutive_seq_Ncollapsed"])
    n_all = len(df)
    df = df[df["constitutive_length"].fillna(0) >= max(args.min_length, args.oligo_length)]
    if args.biotype:
        df = df[df["gene_biotype"] == args.biotype]
    if args.genes:
        wanted = {g.strip() for g in args.genes.split(",")}
        df = df[df["gene_name"].isin(wanted) | df["gene_id"].isin(wanted)]
    if args.limit:
        df = df.sample(min(args.limit, len(df)), random_state=0)
    df = df.sort_values("constitutive_length", ascending=False).reset_index(drop=True)
    slot = args.oligo_length + args.spacer
    df["n_max"] = df["constitutive_length"].astype(int) // slot + 1

    out = args.out
    parts_dir = out / "probe_parts"
    parts_dir.mkdir(parents=True, exist_ok=True)
    jobs_path = out / "jobs.csv"

    # Resume: skip jobs already in jobs.csv (their probes are already in probe_parts/)
    done: set[tuple[str, str]] = set()
    if jobs_path.exists():
        prev = pd.read_csv(jobs_path, dtype=str)
        done = set(zip(prev["gene_id"], prev["gibbs_range"]))
    resumed = len(done)

    jobs = []
    for row in df.itertuples(index=False):
        name = safe(f"{row.gene_name or row.gene_id}_{row.gene_id}")
        for (lo, hi), label in zip(ranges, range_labels):
            if (row.gene_id, label) in done:
                continue
            jobs.append({
                "gene_id": row.gene_id, "gene_name": row.gene_name,
                "length": int(row.constitutive_length), "seq": row.constitutive_seq_Ncollapsed,
                "name": name, "tmp": str(out / "_tmp" / f"{name}__{label}"),
                "species": SPECIES_FLAG[args.species], "oligo_len": args.oligo_length,
                "spacer": args.spacer, "n_max": int(row.n_max),
                "lo": lo, "hi": hi, "target": (lo + hi) / 2, "range": label,
                "masks": not args.no_masks,
            })

    log = {
        "script": str(Path(__file__).relative_to(REPO)),
        "command": " ".join([Path(sys.executable).name] + sys.argv),
        "started": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "host": platform.node(), "platform": platform.platform(),
        "repo_git": git_hash(),
        "data_file": str(data_file.relative_to(REPO)),
        "species": args.species, "genes_in_data": n_all, "genes_run": len(df),
        "filters": {"min_length": args.min_length, "biotype": args.biotype,
                    "genes": args.genes, "limit": args.limit},
        "design": {"oligo_length": args.oligo_length, "spacer": args.spacer,
                   "n_probes": "max that fits: constitutive_length // (oligo_length + spacer) + 1",
                   "target_gibbs": "midpoint of each range",
                   "pseudogene_mask": not args.no_masks, "genome_mask": not args.no_masks},
        "gibbs_ranges": [{"label": l, "min": lo, "max": hi, "target": (lo + hi) / 2}
                         for (lo, hi), l in zip(ranges, range_labels)],
        "workers": args.workers,
        "jobs_total": len(df) * len(ranges), "jobs_resumed": resumed,
        "run_headers": {},
    }
    log_path = out / "run_log.json"
    if log_path.exists():  # keep headers and earlier sessions from a resumed run
        old = json.loads(log_path.read_text())
        log["run_headers"] = old.get("run_headers", {})
        log["previous_sessions"] = old.get("previous_sessions", []) + [
            {k: old.get(k) for k in ("command", "started", "finished", "repo_git")}]

    print(f"{len(df)} genes × {len(ranges)} ranges ({', '.join(range_labels)}): "
          f"{len(jobs)} jobs to run, {resumed} already done; {args.workers} workers → {out}",
          flush=True)


    # A merged probes.parquet from an earlier session becomes the first part again
    merged = out / "probes.parquet"
    if merged.exists():
        merged.rename(parts_dir / "part-00000.parquet")

    t0 = time.time()
    errors = 0
    probe_buf: list[dict] = []
    row_buf: list[dict] = []
    part_no = max([int(p.stem.split("-")[1]) for p in parts_dir.glob("part-*.parquet")],
                  default=0)

    new_file = not jobs_path.exists()
    with open(jobs_path, "a", newline="") as fh, \
            ProcessPoolExecutor(max_workers=args.workers) as pool:
        writer = csv.DictWriter(fh, JOB_FIELDS)
        if new_file:
            writer.writeheader()

        def checkpoint() -> None:
            # Probes go to disk before their job rows, so every job listed in
            # jobs.csv has its probes saved: safe to resume after an interruption.
            nonlocal part_no
            if probe_buf:
                part_no += 1
                pq.write_table(pa.Table.from_pylist(probe_buf, schema=PROBE_SCHEMA),
                               parts_dir / f"part-{part_no:05d}.parquet", compression="zstd")
            writer.writerows(row_buf)
            fh.flush()
            probe_buf.clear()
            row_buf.clear()

        futures = [pool.submit(run_one, j) for j in jobs]
        for i, fut in enumerate(as_completed(futures), 1):
            row, probes, header = fut.result()
            probe_buf.extend(probes)
            row_buf.append(row)
            if row["status"] == "ok" and row["gibbs_range"] not in log["run_headers"]:
                log["run_headers"][row["gibbs_range"]] = header
            if row["status"].startswith(("error", "mask")):
                errors += 1
            if len(row_buf) >= 500 or len(probe_buf) >= 100_000:
                checkpoint()
            if i % 1000 == 0 or i == len(jobs):
                el = time.time() - t0
                print(f"  {i}/{len(jobs)} jobs, {el/60:.1f} min elapsed, "
                      f"~{el/i*(len(jobs)-i)/60:.1f} min left, {errors} errors", flush=True)
        checkpoint()
    shutil.rmtree(out / "_tmp", ignore_errors=True)

    # ── merge and summarise ──────────────────────────────────────────────────
    parts = sorted(parts_dir.glob("part-*.parquet"))
    probes_tbl = pa.concat_tables([pq.read_table(p) for p in parts]) if parts \
        else PROBE_SCHEMA.empty_table()
    pq.write_table(probes_tbl, merged, compression="zstd")
    shutil.rmtree(parts_dir)

    jobs_df = pd.read_csv(jobs_path, dtype={"gibbs_range": str})
    jobs_df = jobs_df.drop_duplicates(["gene_id", "gibbs_range"], keep="last")
    # every range run in this folder, ordered by (min, max)
    order = sorted(set(jobs_df["gibbs_range"]), key=lambda l: tuple(map(float, l.split("_"))))

    wide = jobs_df.pivot(index="gene_id", columns="gibbs_range", values="n_probes")
    wide = wide[order].add_prefix("n_probes_")
    bad = jobs_df[~jobs_df["status"].isin(["ok", "no probes"])]
    flags = bad.groupby("gene_id")["gibbs_range"].agg(lambda s: "problem in " + ";".join(s))
    genes = df.set_index("gene_id")[["gene_name", "gene_biotype", "constitutive_length",
                                     "isoform_count", "n_max"]]
    genes = genes.rename(columns={"gene_biotype": "biotype", "isoform_count": "n_isoforms",
                                  "n_max": "n_probes_max_fit"})
    summary = genes.join(wide, how="inner").join(flags.rename("status")).reset_index()
    summary["status"] = summary["status"].fillna("ok")

    # Expression: join by gene_id when the file has one (see map_gene_ids.py),
    # else by exact gene name. Read every value as text first, so genes named
    # "nan" or "NA" stay gene names; "NA" in blood_marker means no marker.
    if str(args.expression).lower() != "none":
        expr = pd.read_csv(args.expression, dtype=str, keep_default_na=False)
        expr = expr.rename(columns={"cpm": "blood_cpm", "gene_name": "blood_name"})
        expr["blood_cpm"] = pd.to_numeric(expr["blood_cpm"], errors="coerce")
        expr["blood_marker"] = expr["blood_marker"].replace({"NA": ""})
        if "gene_id" in expr.columns:
            key = "gene_id"
            expr = expr[expr["gene_id"] != ""]
            rank = {"exact": 0, "flybase_current": 1, "synonym": 2}
            expr["_rank"] = expr["id_match"].map(rank).fillna(9)
            expr = expr.sort_values(["gene_id", "_rank"])
            # Two input names on one gene: keep the most direct match, note the other
            others = expr.groupby("gene_id").apply(
                lambda g: "; ".join(
                    f"also {r.blood_name}: cpm {r.blood_cpm:.3g}"
                    + (f", {r.blood_marker}" if r.blood_marker else "")
                    for r in g.iloc[1:].itertuples()),
                include_groups=False).rename("blood_note")
            expr = expr.drop_duplicates("gene_id").join(others, on="gene_id")
            keep = ["gene_id", "blood_cpm", "blood_marker", "blood_name", "id_match",
                    "blood_note"]
            expr = expr[keep].rename(columns={"id_match": "blood_id_match"})
            summary = summary.merge(expr, on="gene_id", how="left")
            # show blood_name only where it differs from the Ensembl name
            same = summary["blood_name"] == summary["gene_name"]
            summary.loc[same, "blood_name"] = ""
        else:
            key = "gene_name"
            expr = expr[["blood_name", "blood_cpm", "blood_marker"]] \
                .drop_duplicates("blood_name")
            summary = summary.merge(expr, left_on="gene_name", right_on="blood_name",
                                    how="left").drop(columns="blood_name")
        cols = list(summary.columns)
        cols.remove("status")
        summary = summary[cols + ["status"]]

        # Expression rows with no gene in the whole species data (not just this run)
        all_genes = pd.read_parquet(data_file, columns=["gene_id", "gene_name"])
        full = pd.read_csv(args.expression, dtype=str, keep_default_na=False)
        if key == "gene_id":
            unmatched = full[~full["gene_id"].isin(all_genes["gene_id"])]
        else:
            unmatched = full[~full["gene_name"].isin(all_genes["gene_name"])]
        unmatched.to_csv(out / "expression_unmatched.csv", index=False)
        log["expression"] = {
            "file": str(args.expression), "join": key,
            "rows": len(full), "matched_genes_run": int(summary["blood_cpm"].notna().sum()),
            "rows_not_in_species_data": len(unmatched),
            "unmatched_markers": unmatched.loc[
                ~unmatched["blood_marker"].isin(["", "NA"]), "gene_name"].tolist(),
        }
    summary.to_csv(out / "summary.csv", index=False)

    overview = jobs_df.groupby("gibbs_range").agg(
        genes=("gene_id", "count"),
        total_probes=("n_probes", "sum"),
        median_probes=("n_probes", "median"),
        genes_0=("n_probes", lambda s: int((s == 0).sum())),
        genes_ge_24=("n_probes", lambda s: int((s >= 24).sum())),
        genes_ge_48=("n_probes", lambda s: int((s >= 48).sum())),
        median_probes_per_kb=("probes_per_kb", "median"),
        median_dG_sd=("dG_sd", "median"),
        median_Tm_sd=("Tm_sd", "median"),
        problems=("status", lambda s: int((~s.isin(["ok", "no probes"])).sum())),
    ).reindex(order)
    overview.to_csv(out / "overview.csv")

    log["finished"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
    log["minutes_this_session"] = round((time.time() - t0) / 60, 1)
    log["problems"] = int(overview["problems"].sum())
    log["outputs_mb"] = {p.name: round(p.stat().st_size / 1e6, 2) for p in sorted(out.iterdir())
                         if p.is_file()}
    log_path.write_text(json.dumps(log, indent=2))

    print("\n" + overview.to_string())
    print(f"\nWrote summary.csv, overview.csv, jobs.csv, probes.parquet "
          f"({probes_tbl.num_rows:,} probes), run_log.json in {out}")


if __name__ == "__main__":
    main()
