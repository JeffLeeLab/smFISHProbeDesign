# Full-genome test: Gibbs-range sweep

Question: for multi-channel smFISH, all probe sets share one hybridisation buffer and temperature, so they should sit in the same narrow ΔG window. How many probes can each gene get in such a window, and where should the window be centred?

[`gibbs_sweep.py`](gibbs_sweep.py) designs smFISH probes for every gene's constitutive region in the Isoform Explorer data (default Dmel). It runs once per Gibbs window, with no cap on probe number. Probe number is set to the most that fit: `L // (oligo + spacer) + 1`. Pseudogene and genome masks are on.

## Run

```bash
~/miniforge3/envs/probedesign/bin/python docs/plans/full_genome_test/gibbs_sweep.py --out docs/plans/full_genome_test/results --workers 8
~/miniforge3/envs/probedesign/bin/python docs/plans/full_genome_test/plot_results.py
```

- Default windows are 3 kcal/mol wide, sliding by 1 across −26 to −20: `−26,−23`, `−25,−22`, `−24,−21`, `−23,−20`. The target is the midpoint of each window.
- Change the windows with `--gibbs-span`, `--width` and `--step`, or give exact ones with `--ranges=-25,-22` (repeatable).
- `--limit 200` runs a random trial; `--biotype protein_coding` and `--genes` filter the genes.
- If a run is interrupted, re-run it with the same `--out` and it carries on. To add windows later, re-run with the new windows; finished jobs are skipped.

Timing: about 15 min per window for all 16,541 Dmel genes ≥100 nt, using 8 workers on a 10-core laptop. Peak memory is under 3 GB.

## Expression data

[`larval_blood_cpm_marker.csv`](larval_blood_cpm_marker.csv) is the original larval blood expression file: `gene_name`, `cpm` and `blood_marker` (LM, PM, CC or PH; `NA` = not a marker), 16,671 genes. Its symbols are older than Ensembl v113, so [`map_gene_ids.py`](map_gene_ids.py) adds FlyBase gene IDs, using the FlyBase synonym table `fb_synonym_fb_2026_03.tsv.gz` (12 MB, [FlyBase precomputed files](https://s3ftp.flybase.org/releases/current/precomputed_files/synonyms/); not kept in the repo). The result is [`larval_blood_cpm_marker_fbgn.csv`](larval_blood_cpm_marker_fbgn.csv), which has two extra columns:

- `id_match` says how each name was resolved:

  | `id_match` | Meaning | Rows |
  |-|-|-|
  | `exact` | current Ensembl v113 symbol | 15,495 |
  | `flybase_current` | current FlyBase symbol | 570 |
  | `synonym` | old symbol of exactly one gene, e.g. `Arf79F` → Arf1, `smt3` → Sumo | 594 |
  | `ambiguous` | old symbol of several genes; left unmapped, candidates in `id_note` | 12 |

- `id_note` flags `not_in_ensembl` and `duplicate_id`:
  - `not_in_ensembl` (688 rows): the gene is missing from the Isoform Explorer data. These are mostly snoRNA, tRNA, snRNA, mitochondrial and other small RNAs.
  - `duplicate_id` (5 genes): two input names resolve to one gene. Example: `Adk3` and `Ady43A` both resolve to FBgn0026602.

The sweep joins this file into `summary.csv` by `gene_id`, adding these columns:

- `blood_cpm` and `blood_marker`.
- `blood_name`: the name in the expression file, filled in only where it differs from the Ensembl name.
- `blood_id_match`.
- `blood_note`: for `duplicate_id` genes, the summary keeps the most direct match (exact before flybase_current before synonym) and lists the other row here, e.g. `also Ady43A: cpm 102, LM`.

Check the 5 duplicates by hand. They look like symbols that FlyBase reassigned between genes, so the CPM values may belong to different genes.

Two markers are still unmatched: `CG30456`, which is ambiguous because the gene was split, and `28SrRNA-Psi:CR45855`, which isn't in the Ensembl data. Use `--expression none` to skip the join, or `--expression <file>` for another CSV (it joins by `gene_id` if the file has that column, else by `gene_name`). The CSVs are read as text, so genes named `nan` or `NA` keep their names.

To rebuild the mapping:

```bash
~/miniforge3/envs/probedesign/bin/python docs/plans/full_genome_test/map_gene_ids.py docs/plans/full_genome_test/larval_blood_cpm_marker.csv fb_synonym_fb_2026_03.tsv.gz -o docs/plans/full_genome_test/larval_blood_cpm_marker_fbgn.csv
```

## Outputs (`--out`)

The full Dmel run is in [`results/`](results/) (see [Results](#results-full-dmel-run-2026-12-03)).

| File | Contents |
|-|-|
| `summary.csv` | One row per gene: `gene_id`, `gene_name`, `biotype`, `constitutive_length`, `n_isoforms`, `n_probes_max_fit`, `n_probes_<min>_<max>` for each window, `blood_cpm`, `blood_marker`, `blood_name`, `blood_id_match`, `blood_note`, `status` |
| `overview.csv` | One row per window: totals, medians, genes with 0 / ≥24 / ≥48 probes, ΔG and Tm SD |
| `jobs.csv` | One row per gene × window: probe count, ΔG/Tm mean and SD, seconds, status. Also the resume checkpoint |
| `probes.parquet` | Every probe: gene, window, probe number, start, GC, Tm, ΔG, sequence (zstd) |
| `expression_unmatched.csv` | Expression rows with no gene in the species data (no `blood_cpm` in the summary) |
| `console.log` | Progress printed during the run (added by hand for `results/`) |
| `probes_vs_length.png`, `probes_per_gene_density.png`, `probes_gt150_<window>.png` | Plots from [`plot_results.py`](plot_results.py) |
| `genes_gt150_probes.csv` | Genes with >150 probes in any window, with their count in each (from `plot_results.py`) |
| `run_log.json` | Command, parameters, windows, git hash, timings, per-file sizes, and one full ProbeDesign run header per window (version, mask indices and fingerprints) |

Per-gene `_seq.txt`, `_oligos.txt` and bowtie files are written to a temp folder and deleted.

Expected size for the 4 default windows is about 30 MB in total: ~2.4 M probes in a ~26 MB `probes.parquet` (~11 bytes per probe), plus ~5 MB of CSVs. Keeping the per-gene text outputs would take about 1 GB, or about 3 GB with the bowtie files.

Read the probes with `pd.read_parquet("probes.parquet", filters=[("gibbs_range", "==", "-25_-22")])`.

## Results: full Dmel run (2026-12-03)

All 16,541 Dmel genes with a constitutive region ≥100 nt, 4 windows, 8 workers. 66,164 jobs in 61 min, no errors, 2,549,975 probes (31 MB in total). The run wrote to `~/dmel_sweep` and was then moved to [`results/`](results/), so `run_log.json` shows the old `--out`.

| Window | Total probes | Median per gene | Genes 0 | Genes ≥24 | Genes ≥48 | Median ΔG SD | Median Tm SD |
|-|-|-|-|-|-|-|-|
| −26,−23 | 721,530 | 33 | 172 | 10,635 (64%) | 5,371 (32%) | 0.52 | 2.5 °C |
| −25,−22 | 678,213 | 31 | 170 | 10,271 (62%) | 4,835 (29%) | 0.53 | 2.4 °C |
| −24,−21 | 614,052 | 28 | 169 | 9,490 (57%) | 4,040 (24%) | 0.53 | 2.3 °C |
| −23,−20 | 536,180 | 24 | 172 | 8,415 (51%) | 3,135 (19%) | 0.54 | 2.2 °C |

Share of genes reaching ≥48 / ≥24 probes:

| Genes | n | −26,−23 | −25,−22 | −24,−21 | −23,−20 |
|-|-|-|-|-|-|
| All | 16,541 | 32% / 64% | 29% / 62% | 24% / 57% | 19% / 51% |
| Blood CPM ≥10 | 5,277 | 40% / 76% | 35% / 73% | 29% / 67% | 22% / 59% |
| 50 ≤ blood CPM ≤ 2000 | 2,209 | 34% / 70% | 30% / 67% | 24% / 61% | 19% / 53% |
| Blood markers | 369 | 40% / 74% | 34% / 73% | 25% / 67% | 18% / 60% |

The ΔG spread is the same (~0.53) in every window, so shifting toward more negative ΔG adds probes without making sets less uniform: −26,−23 gives ~35% more probes than −23,−20, at ~0.3 °C more Tm spread and a higher mean Tm (match it with hybridisation stringency). About 170 genes get no probes because masking removes everything.

![Probes per gene vs constitutive length, one panel per window; orange = 50 ≤ blood CPM ≤ 2000](results/probes_vs_length.png)

Each panel gives the number of genes with more than 150 probes (dash-dot line): 398, 338, 246 and 157 from −26,−23 to −23,−20, of which 62, 56, 40 and 24 have 50 ≤ blood CPM ≤ 2000. These need constitutive regions of roughly 4 kb or more. Naming them all in these panels would be unreadable, so each window has a zoomed plot with every gene named ([−26,−23](results/probes_gt150_-26_-23.png), [−25,−22](results/probes_gt150_-25_-22.png), [−24,−21](results/probes_gt150_-24_-21.png), [−23,−20](results/probes_gt150_-23_-20.png)), and [`genes_gt150_probes.csv`](results/genes_gt150_probes.csv) lists them.

Probe number tracks length closely, just under the most that fit (dashed line). Most genes reach 48 probes from about 1.5–2 kb, and the shortfall below the line grows as the window moves toward −20.

![Density of probes per gene for the 4 windows](results/probes_per_gene_density.png)

Rebuild the plots with `plot_results.py [results_dir]` (log axes; zeros are shown at 0).

## Trial (200 random genes, 2026-12-03)

| Window | Total probes | Median per gene | Genes ≥48 | Median ΔG SD | Median Tm SD |
|-|-|-|-|-|-|
| −26,−20 (default) | 9,302 | 35 | 72 | 1.17 | 3.3 °C |
| −26,−23 | 8,180 | 31 | 59 | 0.53 | 2.5 °C |
| −25,−22 | 7,690 | 29 | 58 | 0.53 | 2.4 °C |
| −24,−21 | 6,987 | 24.5 | 49 | 0.52 | 2.4 °C |
| −23,−20 | 6,119 | 21 | 42 | 0.53 | 2.2 °C |

Dmel 20-mers have a median ΔG of −24.9 kcal/mol, more negative than the default target of −23. So windows shifted toward more negative ΔG give more probes.
