`AGENTS.md` is the file to edit; `CLAUDE.md` is a symlink to it.

## Subagent usage instruction

Use haiku subagents for general codebase exploration and simple documentation updates. Use sonnet subagents for web research or ingesting PDF articles or papers. 

## Project Overview

ProbeDesign designs oligonucleotide probes for single-molecule RNA FISH (smFISH) and HCR v3 split-initiator FISH. The product is the **Python package** (`src/probedesign/`) and the **Streamlit web app** (`streamlit_app/`). The MATLAB code (in `legacy/`) is legacy — don't modify it or chase MATLAB parity.

## Environment

**Always use the `probedesign` mamba/conda env.** Never install Python packages into the base environment. In non-interactive shells, call the env's binaries directly, e.g. `~/miniforge3/envs/probedesign/bin/python`.

```bash
./setup_all.sh                          # env from environment.yml, pip install -e ., bowtie indices
streamlit run streamlit_app/app.py      # web app
probedesign design input.fa --probes 48             # smFISH
probedesign hcrdesign input.fa --pairs 30 -a B1     # HCR
probedesign idtplate a_oligos.txt b_HCR_oligos.txt  # IDT 96-well plate order (.xlsx)
python -m pytest tests/                 # HCR unit, smFISH regression, run-header, IDT plate, analyze tests
```

The app pages put `src/` on `sys.path` themselves; the `probedesign` CLI needs the package installed (`pip install -e .`).

## Layout

```
src/probedesign/            Python package
streamlit_app/              Web app (app.py = top nav only; pages/ = one file per tab)
tests/                      pytest suite; regression/ = reference inputs + outputs (command.txt = original MATLAB call)
data/isoform_explorer/      Isoform Explorer data (Ensembl v113 Parquet; Hsap, Mmus, Dmel)
data/pseudogeneDBs/         Pseudogene FASTAs that setup_all.sh builds indices from
docs/                       references/, issues/, plans/, history/ (see docs/README.md)
scripts/isoform_explorer/   Data-build scripts for the Isoform Explorer Parquet files
bowtie_indexes/             Bowtie indices (gitignored; built/downloaded by setup_all.sh)
legacy/                     Archived upstream MATLAB / Python 2 / R code — ignore
```

## Python package (`src/probedesign/`)

| File | Purpose |
|-|-|
| `cli.py` | Click CLI: `design` (smFISH), `hcrdesign` (HCR pairs), `analyze` (ΔG stats + terminal plot), `idtplate` (IDT plate order) |
| `core.py` | smFISH pipeline `design_probes()`: badness, masks, fixed- and mixed-length DP |
| `hcr.py` | HCR pipeline `design_hcr_probes()`: pair badness, pair DP, initiator attachment |
| `masking.py` | Bowtie pseudogene/genome masks, RepeatMasker, low-complexity checks |
| `thermodynamics.py` | ΔG / Tm (Sugimoto 1995 RNA-DNA; 0.33 M salt, 50 µM primer) |
| `output.py`, `hcr_output.py` | smFISH / HCR output files |
| `idt.py` | IDT 96-well plate order: parse oligo files, pack sets onto plates, write `.xlsx` (openpyxl, imported lazily) |
| `analyze.py` | `analyze`: per-position ΔG profile, summary stats, text plot of ΔG vs start position |
| `provenance.py` | `run_info` → `#` run header and equivalent CLI command for `_seq.txt` / `_HCR_seq.txt` |
| `sequence.py`, `fasta.py` | Sequence utilities; FASTA I/O (multi-entry joined with `>` junction markers) |

## Streamlit app (`streamlit_app/`)

`app.py` only builds the top nav (smFISH, HCR, Isoform Explorer, TransQuant, IDT Plate). Each page owns its own sidebar and widgets, and shows `ProbeDesign v<__version__>` under its sidebar header.

| File | Purpose |
|-|-|
| `pages/smfish.py` | smFISH design, single + batch |
| `pages/hcr.py` | HCR design, single + batch |
| `pages/isoform_explorer.py`, `isoform_data.py` | Isoform browser; exports N-collapsed constitutive FASTA. No probe-design code |
| `pages/idt_plate.py` | IDT Plate Builder: combines uploaded oligo files / batch ZIPs into one plate order |
| `pages/transquant.py` | Embeds external `transquant_w.ui.render()`. Independent of the other tabs |
| `utils.py` | Backend: FASTA validation, temp files, `check_prerequisites()`, run/batch wrappers, batch summaries + ZIPs |

```
pages/smfish.py → run_design() / run_batch()         (utils.py) → design_probes()     (core.py)
pages/hcr.py    → run_hcr_design() / run_hcr_batch() (utils.py) → design_hcr_probes() (hcr.py)
```

TransQuant is pinned to a git tag in **three** places — bump all together: `environment.yml`, `setup_all.sh`, `pages/transquant.py` (install hint).

## smFISH algorithm

0. Input cleaning (`clean_sequence()`): U → T; IUPAC ambiguity and other letters → N, so length and coordinates are kept; non-letters are dropped.
1. Badness per position = `(ΔG − target)²`; `inf` for invalid chars or ΔG outside the allowable range. Defaults: target −23, range −26 to −20 kcal/mol.
2. Masks, each a line in `_seq.txt`:
   - **R** repeats — N's in input, `--repeatmask-file`, or RepeatMasker
   - **P** pseudogene / **B** genome — bowtie hits (genome uses 12/14/16-mer tiers; see "Masking setup" for the two counting modes)
   - **F** thermodynamic — badness is `inf`
   - **L** low-complexity, probe-level — homopolymer ≥ `--hp-threshold` (5) or dinucleotide repeat ≥ `--di-threshold` (3)
3. DP picks placements minimising mean badness. Fixed length: start-position DP.
4. Mixed length (`-l 18-22`): 2D badness `[pos][len]` (`calculate_badness_mixed()`), end-position DP over all lengths (`find_best_probes_mixed()`). F shows only where no length is finite. A single int `-l 20` (the default) runs the fixed-length path unchanged. Spacer defaults to 3 in both modes.

## HCR

Each pair is two 25-nt halves with a 2-nt gap; the 52-nt block is the DP unit. The halves hybridise independently, so ΔG is per half: target −31, strict range −35 to −27. `--asymmetric-gibbs` lets one half go down to `--lenient-gibbs-min` (−42); `--asymmetric-bowtie` requires only one half to be bowtie-clean. `--pair-spacing` (gap between blocks) defaults to 3. The 2-nt gap must be plain a/c/g/t; `>` or `n` there rejects the pair. There are 13 amplifiers (`AMPLIFIER_TABLE` in `hcr.py`). Always use `hcrdesign`, never `design -l 52`.

## Masking setup

- **Bowtie 1** from bioconda (not homebrew, not bowtie2). v1.3+ reads `.bt2` indices directly.
- `--index-dir` defaults to `<repo>/bowtie_indexes`.
- `setup_all.sh` builds indices for human, mouse and drosophila only:

| Species | Pseudogene | Genome |
|-|-|-|
| human | `humanPseudo` | `GCA_000001405.15_GRCh38_no_alt_analysis_set` |
| mouse | `mousePseudo` | `mm10` |
| drosophila | `drosophilaPseudo` | `drosophila` |

  The CLI and app also accept `elegans` (`celegansPseudo` / `celegans`) and `rat` (`ratPseudo` / `rat`). Masking for those needs indices you build yourself.
- Genome mask counting:
  - Default is legacy: `-k 1`, copies on the assembly's `+` strand, fixed thresholds 4000/500/20. This reproduces the MATLAB references.
  - `--genome-count-all` (needs `--genome-mask`) counts hits on both strands with `-k = threshold + 1`; default thresholds 8000/1000/40.
  - `--genome-thresholds t12,t14,t16` (needs `--genome-count-all`) sets the tiers, each 0–100,000.
  - Both flags exist on `design` and `hcrdesign`; the app has them under "Advanced genome mask options". Bad combinations raise `ValueError` (API) or a Click usage error (CLI).
- RepeatMasker: bioconda; mammals need Dfam partition 7 (~56 GB). See `docs/references/repeatmasker.md`.

## Outputs

- `_seq.txt` and `_HCR_seq.txt` start with `#` lines from `provenance.format_header()`:
  - the parameters, input, version and git hash;
  - a `# genome counting:` line (legacy or count-all, with thresholds) when the genome mask was applied;
  - each bowtie mask's status, index and fingerprint;
  - the equivalent CLI command.

  Files are named by basename or upload name, never by temp or server path. A requested mask that failed shows `FAILED`, and the app also shows a warning for it.
- **smFISH** (`output.py`):
  - `_oligos.txt`: TSV of index, start, GC%, Tm, ΔG, sequence, name.
  - `_seq.txt`: sequence blocks with R/P/B/F/L lines and probe labels.
  - `_bowtie_pseudogene.txt` / `_bowtie_genome.txt`: written when masking is on; `--save-bowtie-raw` adds `_raw` versions. In count-all mode `_bowtie_genome.txt` counts are capped at `threshold + 1`.
- **HCR** (`hcr_output.py`): `_HCR_oligos.txt`, `_HCR_seq.txt` and `_HCR_hits.txt`. `--save-bowtie-raw` adds `_HCR_bowtie_*_raw.txt`.
- **IDT plate** (`idt.py`): `IDT_plate-ordering_<YYYYMMDD>_<genes>.xlsx`, one worksheet per plate named after its genes; columns Well Position / Name / Sequence. Wells fill down columns; each set starts a new column and stays on one plate; plates meet `--min-oligos` (24; HOTPlates 48) where possible. Gene = set name before its region token (`gene_label()`).

## Testing

```bash
python -m pytest tests/
```

- `test_hcr.py`: HCR unit tests.
- `test_smfish_regression.py`: smFISH against the references in `tests/regression/`:
  - CDKN1A (repeat-mask file), also through the CLI;
  - the L mask;
  - mixed length;
  - KRT19, mouseMITF and CDKN1A with pseudogene and genome masks (legacy default), plus count-all runs. These skip if bowtie or the indices are missing.
- `test_idt.py`: IDT plate gene labels, parsing, packing, sheet/file names, `.xlsx` round trip, `idtplate` CLI.
- `test_masking.py`: bowtie n-mers skip `>` junction markers; every read sent to bowtie ends in a newline (the last n-mer aligns at full length); legacy vs count-all counting and threshold validation (toy index built in the test; skips without bowtie).
- `test_analyze.py`: `analyze` ΔG profile, stats, plot fits width/height, CLI options.
- `test_sequence.py`: sequence cleaning (U → T, ambiguity → N) and its effect on designs.
- `test_app_utils.py`: app helpers: pasted-FASTA validation, batch name de-duplication, HCR batch ZIP contents; genome count-all options reach the design functions.
- `test_app_pages.py`: smFISH and HCR page sidebars (Streamlit `AppTest`): widget values survive mask toggles, the sidebar layout stays fixed so expanders keep their state, and the values sent to the backend.
- `test_provenance.py`: the `#` run header. It covers:
  - header fields;
  - the overlay being unchanged;
  - the mixed-length overlay;
  - CLI command round trips and flag drift;
  - mask status, fingerprints and failures;
  - the header never showing a path.
- The references predate the L mask and the current defaults. Tests pass `--hp-threshold 10 --di-threshold 10` (the maximum) to effectively switch the L mask off, and `-l 20 -s 2` (`REFERENCE_PARAMS`); do the same when comparing by hand.
- `mixed_length_test/` is an input only, with no reference. `EIF1_CDS_HCR/` uses the old single-52-mer approach and is not a reference for `hcrdesign`.
- If bowtie isn't on `PATH`, masking prints a warning, records `FAILED` in the header and carries on unmasked. The tests put the interpreter's `bin/` on `PATH`. When running the CLI with the env's python directly, add `~/miniforge3/envs/probedesign/bin` yourself.

## Docs

`docs/README.md` indexes everything. In short:
- `docs/references/`: current behaviour and setup (`algorithm.md`, `bowtie.md`, `repeatmasker.md`, `vm-deployment.md`). Keep these in step with the code.
- `docs/issues/`: known issues and open decisions.
- `docs/plans/`: proposals not yet built (`backlog.md` lists unbuilt ideas). Move a plan to `history/` when it ships.
- `docs/history/`: shipped plans and old dev notes. History, not spec.

## Adding features

- **smFISH option**:
  1. Add a Click option to `design` in `cli.py`.
  2. Thread it through `design_probes()` in `core.py`.
  3. Add a widget in `pages/smfish.py`.
  4. Pass it through `run_design()` and the `run_batch()` params dict in `utils.py`.
- **HCR option**: same chain, using `hcrdesign` → `design_hcr_probes()` (`hcr.py`) → `pages/hcr.py` → `run_hcr_design()` / `run_hcr_batch()`.
- For either kind, also:
  - add the option to the `run_info` params dict in the design function;
  - add it to `build_command()` and `format_header()` in `provenance.py`.

  `test_provenance.py` checks that the command's flags exist.
- Then update `README.md` and this file.
