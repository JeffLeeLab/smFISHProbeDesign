# Plan: Genome Mask Bowtie `-k` Restore & Advanced Count-All Mode

> **Status**: Implemented in version 0.2.5 (2026-11-30, branch `genome-mask-count-all`, `3fd8b93`). Where this plan disagrees with the code, the code wins. Known differences:
> - The progress-line text comes from a small helper, `genome_mask_label()` in `masking.py`, which the plan does not name.
> - In `known-issues.md`, issue 1 was removed from the table and given a "Fixed" note (the pattern used for issue 2), not marked resolved in place.
> - Browser check of §3.5: the expander stays open and thresholds survive a `Genome mask` toggle, as planned. Two things the plan does not say: with **both** bowtie masks unticked the expander collapses (the index-directory field above it disappears), though the count-all tick and thresholds are kept; and switching to another page and back resets count-all to off.
> - The current description of the behaviour is in [algorithm.md](../references/algorithm.md) §6C.

Issue reference: [genome-mask-hit-counting.md](../issues/genome-mask-hit-counting.md) (Issue #1 in [known-issues.md](../issues/known-issues.md)).

## 1. Context and Goals

In `src/probedesign/masking.py`, `genome_mask()` currently invokes bowtie 1 with `-k 5000 / 1000 / 100` for the 12/14/16-mer tiers while still taking `column 7 + 1` from the *last* reported alignment line. Because bowtie reports forward (`+`) strand alignments before reverse-complement (`−`) alignments, the last line is usually a `−` line, so the count is usually the **− strand copies only**. The exception is an n-mer whose `+` hits alone fill `-k`: every reported line is then a `+` line and the count is the `+` strand count (e.g. poly-A 12-mers). Legacy MATLAB and Python 2 ran bowtie with `-k 1` and took `column 7 + 1`, which counted **+ strand copies only** (or `−` when no `+` hit existed). Neither version counted all copies across both strands, and the current code drifts from the MATLAB reference on `CDKN1A_32` (27/32 probes).

This plan achieves two goals:

1. **Restore legacy behaviour as the default (`-k 1`)** so default genome masking reproduces all three MATLAB references (`KRT19_withUTRs`, `mouseMITF`, `CDKN1A_32`) identically and runs faster.
2. **Add an opt-in advanced "count-all" mode** (both strands, line-counted) with customizable 12/14/16-mer hit thresholds (defaulting to `8000 / 1000 / 40`, i.e., 2× legacy to maintain comparable masking stringency while being strand-independent), exposed across the Python API, CLI (`design` and `hcrdesign`), provenance headers, and Streamlit app (smFISH and HCR pages).

> **Terminology note:** Legacy `-k 1` with `column 7 + 1` counts copies on the **genome assembly's `+` strand** (or `−` if none exist on `+`), not specifically the same strand as the input transcript (because bowtie always reports `+` reference alignments first regardless of whether the target gene sits on `+` or `−`). All CLI help, Streamlit tooltips, provenance lines, and docs should describe it accurately as assembly `+` strand (legacy) vs both strands (count-all).
>
> **What count-all counts:** one per bowtie alignment line, i.e. **alignments on both strands**, not distinct loci. A self-reverse-complementary n-mer aligns on both strands at the same locus, so it counts twice per locus. This is consistent with the doubled thresholds: such an n-mer has equal `+` and `−` counts, so `2N > 2T` gives exactly the legacy decision `N > T`. User-facing text says "hits on both strands", never "all copies" or "loci"; `algorithm.md` §6C states the palindrome case in one sentence.

---

## 2. Locked-In Design Decisions

| Topic | Decision |
|-|-|
| Mer lengths | Keep existing **12, 14, and 16-mers** in both legacy and count-all modes. |
| Default mode | **Legacy**: `-k 1`, `column 7 + 1`, fixed thresholds **`4000 / 500 / 20`**. |
| Count-all default thresholds | **`8000 / 1000 / 40`** (2× legacy; Option C in the issue doc). |
| Custom thresholds scope | **Count-all mode only.** Legacy mode thresholds stay fixed at `4000 / 500 / 20` so "legacy" always means exact MATLAB parity. |
| Threshold bounds | **`0 <= t <= 100_000`** (`MAX_GENOME_THRESHOLD = 100_000`) enforced uniformly in Python API, CLI, and Streamlit. Bounds `-k` to at most `100_001`, which caps bowtie output **per n-mer, not per run**: total output still scales with input length × hits per n-mer (see the resource note in §3.1). It stops multi-million `-k` typos; it is not an aggregate memory or disk guarantee. |
| Bowtie `-k` cap in count-all mode | **`threshold + 1`** per tier. Guarantees exact masking (`hits > threshold`) while capping output per n-mer; `_bowtie_genome.txt` caps reported counts above threshold at `threshold + 1`. |
| Count-all unit | **Alignment lines on both strands** (see the note in §1). Not distinct loci. |
| API signatures | New parameters are **appended after all existing parameters and keyword-only** in `design_probes()` and `design_hcr_probes()`, so existing positional callers are not rebound. |
| Tool coverage | **Both smFISH and HCR** (Python API, CLI `design` & `hcrdesign`, Streamlit `smfish.py` & `hcr.py`, and provenance). |
| CLI flags | `--genome-count-all` (boolean flag) and `--genome-thresholds t12,t14,t16` (comma-separated integers). |
| Validation consistency (API & CLI) | Both Python API (`ValueError`) and CLI (`click.BadParameter`) reject custom thresholds without count-all, reject count-all without genome masking, and reject out-of-range/malformed thresholds. |
| Streamlit UI | Static-label collapsed `st.expander("Advanced genome mask options", expanded=False)` directly below `Advanced RepeatMasker options` on both smFISH and HCR pages; checkbox off by default; reveals 12/14/16-mer inputs (`8000 / 1000 / 40`, `0..100000`) + speed/experimental note whenever the checkbox is ticked; the checkbox and inputs stay rendered but **disabled** when `Genome mask` is unchecked, so custom thresholds survive toggling `Genome mask`; a compact active-status caption sits directly under the `Genome mask` checkbox in a slot reserved with an unconditional `st.empty()`, so it stays visible while the expander is collapsed and never shifts the widgets below it. |
| Hit files (`_bowtie_genome.txt` & `_HCR_hits.txt`) | Keep `_bowtie_genome.txt` TSV schema unchanged (`position`, `hits_12mer`, `hits_14mer`, `hits_16mer`) and document mode/cap semantics (recorded in `_seq.txt`). Annotate `_HCR_hits.txt` (human-readable report) directly on the `Genome hits:` line with the counting mode and, in count-all mode, the per-n-mer-start caps; the number stays a sum over n-mer starts and tiers. |
| Provenance header | Keep `# genome mask:` format unchanged; emit `# genome counting:` underneath **only** when the genome mask was applied (omit when off or failed). |
| Package version | Bump `0.2.0` → **`0.2.5`** in `pyproject.toml` and `src/probedesign/__init__.py`, since default genome-mask outputs change (5/32 CDKN1A probes) and new options are added. |

---

## 3. Detailed Design by Component

### 3.1 Bowtie Execution and Masking (`src/probedesign/masking.py`)

#### Constants and Validation
Add module-level constants near `GENOME_INDEXES`:

```python
GENOME_MASK_MERS: Tuple[int, int, int] = (12, 14, 16)
LEGACY_GENOME_THRESHOLDS: Tuple[int, int, int] = (4000, 500, 20)
COUNT_ALL_GENOME_THRESHOLDS: Tuple[int, int, int] = (8000, 1000, 40)
MAX_GENOME_THRESHOLD: int = 100_000
```

Add a validation helper:

```python
def validate_genome_mask_options(
    count_all: bool = False,
    thresholds: Optional[Tuple[int, int, int]] = None,
    genome_mask_enabled: bool = True,
) -> Tuple[int, int, int]:
    """Validate genome-mask counting options and return effective (t12, t14, t16)."""
    if thresholds is not None and not count_all:
        raise ValueError(
            "Custom genome_thresholds require genome_count_all=True "
            "(legacy mode uses fixed thresholds 4000, 500, 20)."
        )
    if count_all and not genome_mask_enabled:
        raise ValueError("genome_count_all=True requires genome_mask=True.")
    if thresholds is None:
        return COUNT_ALL_GENOME_THRESHOLDS if count_all else LEGACY_GENOME_THRESHOLDS
    if (
        not isinstance(thresholds, (list, tuple))
        or len(thresholds) != 3
        or any(
            isinstance(t, bool) or not isinstance(t, int) or t < 0 or t > MAX_GENOME_THRESHOLD
            for t in thresholds
        )
    ):
        raise ValueError(
            f"genome_thresholds must be a list or tuple of three integers between 0 and "
            f"{MAX_GENOME_THRESHOLD} (12-mer, 14-mer, 16-mer)."
        )
    return tuple(thresholds)
```

> Only an ordered `list` or `tuple` is accepted: a scalar, set or dict raises `ValueError` (not `TypeError` from `len()`), since those have no 12/14/16 order.

> Minimum threshold `0` allows "any hit masks" (useful when masking a transgene/viral sequence against a host genome); `1` means >1 genomic copy masks. Maximum `100_000` bounds bowtie `-k` to at most `100_001` and prevents accidental multi-million `-k` typos from exhausting memory or ZIP space on shared servers.

#### `run_bowtie()` — Single-Path Temp-File Execution
Update signature (fully backward-compatible):

```python
def run_bowtie(
    seq: str,
    mer_length: int,
    database: str,
    index_dir: Optional[Path] = None,
    mismatches: int = 0,
    max_hits: int = 1,
    count_all: bool = False,
    collect_raw: bool = True,
) -> Tuple[List[int], str]:
```

Execution & parsing (one unified code path, no `Popen`/threads/deadlock risk):
1. Open a temporary text file (`tempfile.TemporaryFile(mode="w+")`) for bowtie's `stdout`.
2. Run:
   ```python
   result = subprocess.run(
       cmd,
       input=nmers_fasta,
       stdout=tmp_stdout,
       stderr=subprocess.PIPE,
       text=True,
       check=False,
   )
   ```
   Because `stdout` goes to a file rather than a pipe, `subprocess.run()` handles `stdin` and `stderr` safely without any pipe-buffer deadlock.
3. If `result.returncode != 0`, raise `BowtieError(result.returncode, cmd, database, output=None, stderr=result.stderr)`. `output=None` is deliberate: stdout is in the temp file and may be large, and nothing in `src/`, `streamlit_app/` or `tests/` reads `BowtieError.output`. `returncode`, `database`, `stderr` and the signal-vs-exit message are unchanged. No alignments still exits `0` with empty stdout.
4. Seek `tmp_stdout` to 0 and iterate line-by-line:
   - `count_all=False` (default): `hits[position] = int(cols[6]) + 1` (with `max_hits=1`, yields assembly `+` strand copy count, or `−` if no `+` alignment exists).
   - `count_all=True`: `hits[position] += 1` (counts alignment lines across both strands, up to `max_hits`).
5. Raw output:
   - If `collect_raw=True`: `tmp_stdout.seek(0); raw_output = tmp_stdout.read()`.
   - If `collect_raw=False`: `raw_output = ""` (avoids holding large multi-thousand `-k` bowtie stdout in memory when `--save-bowtie-raw` is off).
6. Close `tmp_stdout` via `with` block (auto-deleted by OS).

Keep the existing per-line guards (`len(cols) >= 7`, skip on `ValueError`/`IndexError`) in both parsing modes.

> **Resource note (measured, CDKN1A, 2.1 kb, human index, bowtie 1.3.1).** 12-mer tier at `-k 8001`: 1.5 M lines, 80 MB temp file. At the maximum `-k 100001`: 1.6 M lines, 84 MB, 5 s, 20 MB peak memory without raw output. With raw output kept at `-k 8001`: 169 MB peak memory. Real transcripts stay far below the theoretical ceiling (`n-mers × (threshold + 1)` lines per tier), which is only approached by an input made entirely of extreme repeats. The temp file goes to the system temp directory; if that fills, bowtie exits non-zero and the mask is recorded as `FAILED`. No batching or byte budget is built; `docs/references/algorithm.md` §6C states these numbers and that `--save-bowtie-raw` holds the raw text in memory.
#### `genome_mask()`
Update signature (fully backward-compatible):

```python
def genome_mask(
    seq: str,
    species: str = "human",
    index_dir: Optional[Path] = None,
    count_all: bool = False,
    thresholds: Optional[Tuple[int, int, int]] = None,
    collect_raw: bool = True,
) -> Tuple[List[int], dict, str]:
```

Behaviour:
1. Validate species against `GENOME_INDEXES` and call `t12, t14, t16 = validate_genome_mask_options(count_all, thresholds)`.
2. For each `(mer, thr)` in `zip(GENOME_MASK_MERS, (t12, t14, t16))`:
   - `k = (thr + 1) if count_all else 1`
   - `hits, raw = run_bowtie(seq, mer_length=mer, database=db, index_dir=index_dir, max_hits=k, count_all=count_all, collect_raw=collect_raw)`
   - `mask = hits_to_mask(hits, mer_length=mer, threshold=thr)`
3. Combine the three masks with OR logic (unchanged).
4. Format `combined_raw` (when `collect_raw=True`, else `""`):
   - Mode label: `"all"` if `count_all` else `"legacy"`.
   - Section headers:
     - `=== 12-mer alignment (mode=legacy, k=1, threshold=4000) ===`
     - `=== 12-mer alignment (mode=all, k=8001, threshold=8000) ===`
     (and similarly for 14-mer and 16-mer).
5. Return `(combined, {"12mer": hits_12, "14mer": hits_14, "16mer": hits_16}, combined_raw)`.

A `BowtieError` in any tier propagates out of `genome_mask()` unchanged, so a failure in a later tier never returns a partial mask or partial hit counts; the design functions then record the mask as `FAILED`, as today.

Leave `create_full_mask()` untouched (it has no callers in `src/`, `streamlit_app/`, or `tests/`).

---

### 3.2 Core Design Entry Points (`src/probedesign/core.py` & `src/probedesign/hcr.py`)

Add two optional arguments to both `design_probes()` and `design_hcr_probes()`, **appended after the last existing parameter and keyword-only** (after a bare `*`). Do not insert them beside `genome_mask`: both functions accept their existing options positionally, and inserting would silently rebind `index_dir` and everything after it.

```python
    ...,                      # existing parameters, order unchanged
    *,
    genome_count_all: bool = False,
    genome_thresholds: Optional[Tuple[int, int, int]] = None,
```

Behaviour in both functions:
1. **Up-front validation** at the top of the function (right beside the `mixed_lengths` check in `design_probes()` and the `amplifier` check in `design_hcr_probes()`, before reading the FASTA):
   - Call `validate_genome_mask_options(count_all=genome_count_all, thresholds=genome_thresholds, genome_mask_enabled=genome_mask)`.
   - Invalid combinations (including `genome_count_all=True` with `genome_mask=False`, `genome_thresholds` with `genome_count_all=False`, or out-of-range/malformed thresholds) immediately raise `ValueError` instead of being silently ignored or swallowed by the bowtie `try/except` block.
2. **Record in `run_info["params"]`**:
   ```python
   "genome_count_all": genome_count_all,
   "genome_thresholds": tuple(genome_thresholds) if genome_thresholds is not None else None,
   ```
3. **Call `get_genome_mask()`**:
   ```python
   gmask, genome_hits_dict, genome_raw = get_genome_mask(
       seq, species, idx_dir,
       count_all=genome_count_all,
       thresholds=genome_thresholds,
       collect_raw=save_bowtie_raw,
   )
   if not save_bowtie_raw:
       genome_raw = None
   ```
4. **Progress log line**:
   - Legacy: `Genome masking: <N> positions masked`
   - Count-all: `Genome masking (count-all, >t12/t14/t16): <N> positions masked`

---

### 3.3 CLI (`src/probedesign/cli.py`)

Add the following two Click options to **both** `design` and `hcrdesign` (immediately after `--genome-mask/--no-genome-mask`):

```python
@click.option(
    '--genome-count-all',
    is_flag=True,
    default=False,
    help='[Advanced] Count genome mask hits (alignments) on both strands instead of '
         'legacy + strand counting (-k 1). Slower; default thresholds: 8000,1000,40. '
         'Requires --genome-mask.'
)
@click.option(
    '--genome-thresholds',
    default=None,
    type=str,
    help='[Advanced] Custom 12,14,16-mer hit thresholds for genome masking as '
         't12,t14,t16 (0-100000 each; default in count-all mode: 8000,1000,40). '
         'Requires --genome-count-all.'
)
```

Add a shared parser/validator helper in `cli.py`:

```python
def _parse_genome_mask_options(
    genome_mask: bool,
    genome_count_all: bool,
    genome_thresholds: Optional[str],
) -> Optional[Tuple[int, int, int]]:
    from .masking import MAX_GENOME_THRESHOLD

    if genome_thresholds is not None and not genome_count_all:
        raise click.BadParameter(
            "--genome-thresholds requires --genome-count-all "
            "(legacy mode uses fixed thresholds 4000,500,20).",
            param_hint="--genome-thresholds",
        )
    if genome_count_all and not genome_mask:
        raise click.BadParameter(
            "--genome-count-all requires --genome-mask.",
            param_hint="--genome-count-all",
        )
    if genome_thresholds is None:
        return None
    parts = [p.strip() for p in genome_thresholds.split(",")]
    if len(parts) != 3:
        raise click.BadParameter(
            f"Invalid format for --genome-thresholds: {genome_thresholds}. "
            "Expected three comma-separated integers: t12,t14,t16 (e.g., 8000,1000,40).",
            param_hint="--genome-thresholds",
        )
    try:
        vals = tuple(int(p) for p in parts)
    except ValueError:
        raise click.BadParameter(
            f"Invalid integer in --genome-thresholds: {genome_thresholds}. "
            "Expected three comma-separated integers: t12,t14,t16.",
            param_hint="--genome-thresholds",
        )
    if any(v < 0 or v > MAX_GENOME_THRESHOLD for v in vals):
        raise click.BadParameter(
            f"Out-of-range threshold in --genome-thresholds: {genome_thresholds}. "
            f"All thresholds must be between 0 and {MAX_GENOME_THRESHOLD}.",
            param_hint="--genome-thresholds",
        )
    return vals
```

Wiring, in both `design` and `hcrdesign`:
- Add `from typing import Optional, Tuple` to `cli.py` (it currently imports neither, so the helper's annotations would raise `NameError` at import).
- Add `genome_count_all: bool` and `genome_thresholds: str` to both command function signatures (Click passes them by name).
- Call `parsed_genome_thresholds = _parse_genome_mask_options(genome_mask, genome_count_all, genome_thresholds)` as the **first statement of the command body**, before any other parsing and before the RepeatMasker step in `design`, so a bad combination fails in milliseconds rather than after a RepeatMasker run.
- Pass `genome_count_all=genome_count_all` and `genome_thresholds=parsed_genome_thresholds` into `design_probes()` and `design_hcr_probes()`.

#### CLI Examples
- Legacy default (restored `-k 1`, fixed `4000,500,20`):
  ```bash
  probedesign design input.fa --genome-mask --species human
  ```
- Advanced count-all with default doubled thresholds (`8000,1000,40`):
  ```bash
  probedesign design input.fa --genome-mask --genome-count-all --species human
  ```
- Advanced count-all with custom thresholds:
  ```bash
  probedesign design input.fa --genome-mask --genome-count-all --genome-thresholds 8000,1000,30 --species human
  ```
- Invalid usages (rejected immediately with `click.BadParameter`):
  ```bash
  probedesign design input.fa --genome-count-all                              # error: requires --genome-mask
  probedesign design input.fa --genome-mask --genome-thresholds 8000,1000,40  # error: requires --genome-count-all
  probedesign design input.fa --genome-mask --genome-count-all --genome-thresholds 8000000,1000,40  # error: > 100000
  ```

---

### 3.4 Provenance and Hit Output Files (`provenance.py`, `output.py`, `hcr_output.py`)

#### `provenance.py` — `build_command(result)`
Immediately after `add_flag("--genome-mask", p["genome_mask"])`:

```python
if p["genome_mask"] and p.get("genome_count_all"):
    parts.append("--genome-count-all")
    thr = p.get("genome_thresholds")
    if thr is not None and tuple(thr) != COUNT_ALL_GENOME_THRESHOLDS:
        parts.append(_option("--genome-thresholds", ",".join(str(t) for t in thr)))
```

- Legacy runs emit no new flags.
- Count-all with default `(8000, 1000, 40)` emits `--genome-count-all` only, whether the run left `genome_thresholds=None` or passed the default tuple explicitly (as the app does).
- Count-all with custom thresholds emits `--genome-count-all --genome-thresholds t12,t14,t16`.
- The command reflects what was **requested**: a run whose genome mask `FAILED` still emits these flags, so re-running the command retries the same request.

#### `provenance.py` — `format_header(result)`
Keep `# genome mask:` format **identical** to today (`applied  <index>  <assembly>  sha <fp>`, `off`, or `FAILED, not applied: ...`).

Emit `# genome counting:` immediately below `# genome mask:` **only when the `"B"` `MaskRecord` has `status == "applied"`** (omitted when genome masking is off or failed):

```python
genome_record = next((m for m in info["masks"] if m.letter == "B"), None)
if p["genome_mask"] and genome_record is not None and genome_record.status == "applied":
    if p.get("genome_count_all"):
        t12, t14, t16 = p.get("genome_thresholds") or COUNT_ALL_GENOME_THRESHOLDS
        counting = f"count-all (both strands, 12/14/16-mer > {t12}/{t14}/{t16})"
    else:
        t12, t14, t16 = LEGACY_GENOME_THRESHOLDS
        counting = f"legacy (+ strand, 12/14/16-mer > {t12}/{t14}/{t16})"
    lines.append(_line("genome counting", counting))
```

Example header excerpt:
```text
# == Masking ==
# repeat mask:      none
# pseudogene mask:  applied  humanPseudo  sha a1b2c3d4e5f6
# genome mask:      applied  GCA_000001405.15_GRCh38_no_alt_analysis_set  GRCh38 no-alt analysis set  sha 1234567890ab
# genome counting:  legacy (+ strand, 12/14/16-mer > 4000/500/20)
# index dir:        default
# bowtie:           1.3.1
```

#### Hit files (`output.py` & `hcr_output.py`)
- **`_bowtie_genome.txt` (`output.py`)**: Keep the exact TSV schema (`position\thits_12mer\thits_14mer\thits_16mer`) with no `#` comment line so existing scripts/DataFrame readers are never broken. Document clearly in `algorithm.md` §6C and `README.md` that legacy runs report uncapped `+` strand counts while count-all runs report both-strand counts capped at `threshold + 1` per tier (with the exact mode recorded in `_seq.txt`'s `# genome counting:` header and `_bowtie_genome_raw.txt` section headers).
- **`_HCR_hits.txt` (`hcr_output.py`)**: Because `_HCR_hits.txt` is a human-readable block report rather than a TSV, annotate the `Genome hits:` line directly using `result.run_info["params"]`. `<total>` is unchanged: the sum, over the three tiers, of the hit counts at every n-mer start in the 25-nt half. Each summand is capped separately in count-all mode, so the total can exceed any single cap; the label says so:
  - Legacy: `Genome hits: <total> (sum over n-mer starts; legacy + strand counts)`
  - Count-all: `Genome hits: <total> (sum over n-mer starts; both strands, per-start caps <t12+1>/<t14+1>/<t16+1>)`
  - `run_info` empty or without a `genome_count_all` key (a hand-built result): the bare `Genome hits: <total>`, as today.
  - `Genome hits: not checked` and the no-pairs output are unchanged.

---

### 3.5 Streamlit App (`streamlit_app/`)

#### Sidebar layout (`streamlit_app/pages/smfish.py` and `streamlit_app/pages/hcr.py`)
Two Streamlit 1.54 behaviours shape this layout:
- An expander resets to its `expanded` argument when its **label changes**, and `st.expander` has no `key`, so its identity is its position. Anything that appears or disappears *above* it shifts that position and can collapse it too. So the label is static and nothing above the expander is rendered conditionally because of count-all.
- A widget that is **not rendered** in a run loses its state. So the threshold inputs are rendered whenever the count-all checkbox is ticked, and are disabled (not hidden) while `Genome mask` is off.

1. **Reserved status slot under `Genome mask`** (in the "Off-target filter" section, immediately below the `Genome mask` checkbox). Always create the slot; fill it later, after the expander has produced the real values:
   ```python
   genome_status_slot = st.empty()   # always present, so widgets below never shift
   ```
   This keeps the active override visible in the sidebar while the expander is collapsed, without reading widget keys from `st.session_state` ahead of the widgets.
2. **Static-label collapsed expander directly below `Advanced RepeatMasker options`** (and above `Spacer options` on HCR):
   ```python
   with st.expander("Advanced genome mask options", expanded=False):
       if not genome_mask_on:
           st.caption("Enable Genome mask above to configure.")
       genome_count_all_checked = st.checkbox(
           "Count hits on both strands",
           value=False,
           disabled=not genome_mask_on,
           key="smfish_genome_count_all",  # "hcr_genome_count_all" on HCR page
           help=(
               "Default (off): legacy mode (-k 1), counts assembly '+' strand copies "
               "with fixed thresholds (12-mer > 4000, 14-mer > 500, 16-mer > 20) "
               "to match historical MATLAB designs. "
               "On: counts hits on both strands (strand-independent, slower) "
               "with customizable thresholds."
           ),
       )
       # Rendered whenever the box is ticked (disabled while Genome mask is off),
       # so custom values survive unticking and re-ticking Genome mask
       if genome_count_all_checked:
           st.caption(
               "Experimental: counts both strands (slower, especially 12-mers) "
               "and diverges from historical MATLAB references. "
               "Default cutoffs (8000 / 1000 / 40) are 2× legacy."
           )
           t12 = st.number_input(
               "12-mer max hits", min_value=0, max_value=MAX_GENOME_THRESHOLD,
               value=8000, step=100, key="smfish_genome_thr_12",
               disabled=not genome_mask_on,
               help="Mask 12-mers with strictly more than this many hits across both strands.",
           )
           t14 = st.number_input(
               "14-mer max hits", min_value=0, max_value=MAX_GENOME_THRESHOLD,
               value=1000, step=50, key="smfish_genome_thr_14",
               disabled=not genome_mask_on,
               help="Mask 14-mers with strictly more than this many hits across both strands.",
           )
           t16 = st.number_input(
               "16-mer max hits", min_value=0, max_value=MAX_GENOME_THRESHOLD,
               value=40, step=5, key="smfish_genome_thr_16",
               disabled=not genome_mask_on,
               help="Mask 16-mers with strictly more than this many hits across both strands.",
           )

   # Effective values passed to the backend: (False, None) whenever Genome mask is off
   genome_count_all = bool(genome_mask_on and genome_count_all_checked)
   genome_thresholds = (int(t12), int(t14), int(t16)) if genome_count_all else None
   if genome_count_all:
       genome_status_slot.caption(
           f"Count-all active (both strands, > {t12}/{t14}/{t16})"
       )
   ```
   - Mirror the exact same block in `hcr.py` with `hcr_genome_count_all`, `hcr_genome_thr_12`, `hcr_genome_thr_14`, `hcr_genome_thr_16`.
   - When `genome_thresholds == (8000, 1000, 40)`, `build_command()` omits `--genome-thresholds` automatically.
   - Unticking the count-all checkbox itself hides the inputs and so resets them to the defaults on the next tick. That is accepted: it is an explicit "turn this off".
   - Import `MAX_GENOME_THRESHOLD` from `probedesign.masking` in both pages.

#### Backend helpers (`streamlit_app/utils.py`)
- **Single runs:** add `genome_count_all: bool = False` and `genome_thresholds: Optional[Tuple[int, int, int]] = None` to the signatures of `run_design()` (forwards to `design_probes()`) and `run_hcr_design()` (forwards to `design_hcr_probes()`).
- **Batch runs:** the signatures of `run_batch()` and `run_hcr_batch()` do **not** change. The options travel only in the existing `params` dict; each batch function reads `params.get("genome_count_all", False)` and `params.get("genome_thresholds")` and forwards them once to its single-run function.
- A `ValueError` from the up-front API validation is caught by the existing `except Exception` in the single-run functions and returned as `DesignRunResult.error` / `HCRDesignRunResult.error`; in batch mode it becomes that file's `status="error"` and `error_msg`.
- Update both single-mode calls and batch `params` dicts in `streamlit_app/pages/smfish.py` and `streamlit_app/pages/hcr.py` (four call paths in total).

---

### 3.6 Version Bump

Bump the package version from `0.2.0` to **`0.2.5`** in:
- `pyproject.toml` (`version = "0.2.5"`)
- `src/probedesign/__init__.py` (`__version__ = "0.2.5"`)

This ensures `_seq.txt` / `_HCR_seq.txt` headers and the Streamlit sidebar cleanly distinguish designs produced under the old `0.2.0` behaviour (count taken from the last reported line at `-k 5000/1000/100`) from restored-legacy / count-all `0.2.5` runs.

---

## 4. Verification and Testing Plan

### 4.1 Unit Tests (`tests/test_masking.py`)
Build a small toy bowtie index containing a known 16-mer (and/or 12/14-mers) with asymmetric copies on `+` and `−` strands (e.g. 2 copies on `+`, 3 reverse-complement copies on `−` → total 5):
- `run_bowtie(..., max_hits=1, count_all=False)` returns `2` (`+` strand count via col 7 + 1).
- `run_bowtie(..., max_hits=10, count_all=True)` returns `5` (both strands via line count).
- `run_bowtie(..., max_hits=4, count_all=True)` returns `4` (capped at `-k`).
- `run_bowtie(..., max_hits=10, count_all=True, collect_raw=False)` returns the same hit counts as the identical call with `collect_raw=True`, and `raw == ""`. (Same explicit `max_hits` in both calls; the default is `1`.)
- Legacy raw text is unchanged: with `max_hits=1, count_all=False`, the returned `raw` is the bowtie stdout, one line per aligned n-mer.
- A read with no alignment gives `0` and no error; a missing index raises `BowtieError` with `returncode`, `database` and `stderr` set, for both `collect_raw` values.
- **Palindrome case:** add a self-reverse-complementary 16-mer at `N` loci to the toy reference (e.g. `N = 2`). Legacy returns `N`; count-all returns `2N`. This pins the "alignments on both strands" definition.
- `validate_genome_mask_options()`: a scalar, a set, a dict, a wrong length, a negative, a value `> MAX_GENOME_THRESHOLD`, a `bool` element and a non-int element each raise `ValueError`; `0` and `MAX_GENOME_THRESHOLD` are accepted; a list is accepted and returned as a tuple.
- `genome_mask()`:
  - If `run_bowtie` raises on the second tier (patched), `genome_mask()` raises and returns nothing: no partial mask.
  - Legacy mode calls `run_bowtie` with `max_hits=1, count_all=False` and thresholds `(4000, 500, 20)`.
  - Count-all mode with default thresholds calls `run_bowtie` with `max_hits=(8001, 1001, 41), count_all=True`.
  - Count-all mode with custom thresholds `(10, 5, 2)` calls `run_bowtie` with `max_hits=(11, 6, 3), count_all=True` and masks positions strictly above `(10, 5, 2)`.
  - Passing `thresholds` with `count_all=False` raises `ValueError`.
  - Invalid `thresholds` (wrong length, negative, `> MAX_GENOME_THRESHOLD`, bool, non-int) raises `ValueError`.

### 4.2 Regression, API & CLI Tests (`tests/test_smfish_regression.py` & `tests/test_hcr.py`)
- **Add genome-mask-on CDKN1A regression test** in `tests/test_smfish_regression.py`:
  - Run `design_probes(CDKN1A_FA, n_probes=32, pseudogene_mask=True, genome_mask=True, repeatmask_file=CDKN1A_REPEATMASKED, index_dir=human_indices, **REFERENCE_PARAMS, **NO_L_MASK)` and assert exact 32/32 match against `tests/regression/CDKN1A_32/CDKN1A_32_oligos.txt`.
  - Re-verify existing `KRT19_withUTRs` (6/6) and `mouseMITF` (24/24) tests pass unchanged.
- **Count-all end-to-end tests** (index-dependent, skipped without bowtie/indices), so a dropped `count_all=` / `thresholds=` between the API and `genome_mask()` cannot pass:
  - `design_probes(KRT19, ..., pseudogene_mask=True, genome_mask=True, genome_count_all=True)` gives the 6/6 reference, and mouseMITF gives 24/24 (both verified on 2026-11-30 with the default `8000/1000/40`).
  - CDKN1A with `genome_count_all=True` gives 32 probes of which 27 match the reference (issue doc figure, re-verified 2026-11-30). This differs from legacy (32/32), so it fails if count-all silently runs as legacy.
- **Wiring tests without indices** (patch `probedesign.masking.genome_mask` with a recorder returning an empty mask): `design_probes()` and `design_hcr_probes()` each call it with `count_all=True`, the given `thresholds`, and `collect_raw` equal to `save_bowtie_raw`; and with `count_all=False, thresholds=None` by default.
- **API validation tests**:
  - `design_probes(..., genome_mask=False, genome_count_all=True)` and `design_hcr_probes(..., genome_mask=False, genome_count_all=True)` raise `ValueError`.
  - `design_probes(..., genome_mask=True, genome_thresholds=(8000, 1000, 40))` (without `genome_count_all=True`) raises `ValueError`.
  - Both raise before the FASTA is read (e.g. pass a non-existent input path and still get the `ValueError`).
  - Existing positional calls still bind as before: `inspect.signature` shows the two new parameters as keyword-only and last.
- **CLI validation tests** (for both `design` and `hcrdesign` via `CliRunner`). Each invalid case asserts **exit code `2`** (Click usage error) and the offending option name in the output, with the design function patched to fail the test if called. A bare "non-zero" check would also pass on an unexpected-keyword `TypeError` or a missing input file.
  - `--genome-count-all` without `--genome-mask`.
  - `--genome-mask --genome-thresholds 8000,1000,40` without `--genome-count-all`.
  - Malformed or out-of-range `--genome-thresholds` (`8000,1000`, `8000,foo,40`, `8000,-1,40`, `100001,1000,40`).
  - `design --repeatmask --genome-count-all` (no `--genome-mask`) exits `2` with `run_repeatmasker` patched to fail the test if called.
  - Valid `--genome-mask --genome-count-all` and `--genome-mask --genome-count-all --genome-thresholds 8000,1000,30` exit `0` and call the (patched) design function with `genome_count_all=True` and `genome_thresholds=None` / `(8000, 1000, 30)`.
- **HCR hits formatting test** (`tests/test_hcr.py`), using results with non-zero genome hit arrays:
  - Legacy `run_info`: `Genome hits: <total> (sum over n-mer starts; legacy + strand counts)`.
  - Count-all `run_info` with thresholds `(10, 5, 2)`: `(sum over n-mer starts; both strands, per-start caps 11/6/3)`.
  - Empty `run_info`: bare `Genome hits: <total>`. No genome arrays: `Genome hits: not checked`.

### 4.3 Provenance Tests (`tests/test_provenance.py`)
- Update `SMFISH_NON_DEFAULT` and `HCR_NON_DEFAULT` with `genome_count_all=True, genome_thresholds=(6000, 800, 30)`.
- Update `SMFISH_PARSED` and `HCR_PARSED` with `genome_count_all=True, genome_thresholds="6000,800,30"`.
- Add `"--genome-count-all"` and `"--genome-thresholds"` to `expected_flags` in `test_command_flags_exist_and_parse_back`.
- Confirm `test_every_cli_option_is_reproduced_by_the_command` passes for both `smfish` and `hcr`.
- Update `test_smfish_defaults_agree_between_api_cli_and_command` and `test_hcr_defaults_agree_between_api_cli_and_command` to assert `genome_count_all` and `genome_thresholds` defaults match between API and CLI.
- Add header tests asserting:
  - `# genome counting:` is absent when `genome_mask=False` **and** absent when the genome mask failed (`test_broken_index_marks_genome_mask_failed`). In the failed case, run with count-all and custom thresholds and assert the `# command:` line still carries `--genome-count-all --genome-thresholds ...` (the command is the request).
  - `# genome counting:  legacy (+ strand, 12/14/16-mer > 4000/500/20)` when `genome_mask=True, genome_count_all=False` and applied.
  - `# genome counting:  count-all (both strands, 12/14/16-mer > 8000/1000/40)` when `genome_mask=True, genome_count_all=True, genome_thresholds=None` (and `# command:` omits `--genome-thresholds`).
  - The same header and the same command when the default tuple `(8000, 1000, 40)` is passed explicitly, as the app does.
  - `# genome counting:  count-all (both strands, 12/14/16-mer > 6000/800/30)` when custom thresholds are given (and `# command:` includes `--genome-thresholds 6000,800,30`).
- **Executed round trips** (index-dependent, skipped without bowtie/indices). The flag tests above only mutate `run_info` and call Click's `make_context`, which never runs the command body, the validator or the design. So also add count-all cases that go through the existing `_run_command()` helper, for both tools: run a design with `genome_mask=True, genome_count_all=True` (once with default thresholds, once with a custom tuple chosen so that the B mask differs from the default-threshold run while still leaving enough probes/pairs for the existing round-trip assertions), execute the header's command through the CLI, and assert the rerun gives the same probes/pairs, the same overlay (including the B line), the same `# genome counting:` line, and the same command.

### 4.4 App Backend Tests (`tests/test_app_utils.py`)
- With `design_probes` / `design_hcr_probes` patched by a recorder, verify all four paths forward a deliberately distinct tuple (e.g. `(7, 6, 5)`) and `genome_count_all=True`:
  - `run_design(...)` and `run_hcr_design(...)` via their new keyword arguments;
  - `run_batch(...)` and `run_hcr_batch(...)` via the `params` dict (their signatures are unchanged).
- Validation errors (unpatched design functions, e.g. `genome_count_all=True` with `genome_mask=False`):
  - single runs return them in `DesignRunResult.error` / `HCRDesignRunResult.error`;
  - batch runs return them per file as `status == "error"` with the message in `error_msg` (batch results have no `.error`).

---

## 5. Documentation Updates

Once implemented and verified:

1. **`README.md`**:
   - Add `--genome-count-all` and `--genome-thresholds` to both CLI option lists (`design` and `hcrdesign`).
   - Update the "Genome Masking (B Mask)" section to describe the restored legacy default (`-k 1`, `+` strand, `4000 / 500 / 20`), the opt-in count-all mode (both strands, default `8000 / 1000 / 40`, capped at `threshold + 1`), and how `_bowtie_genome.txt` / `_HCR_hits.txt` reflect the chosen mode.
   - Update **both** Streamlit settings tables (smFISH page and HCR page) with `Advanced genome mask options`.
   - Update the testing paragraph (currently "The KRT19 and mouseMITF tests need bowtie and the human/mouse indices"): the genome-mask-on CDKN1A test and the count-all tests need them too.
2. **`CLAUDE.md`**:
   - Document `--genome-count-all` and `--genome-thresholds` under the smFISH/HCR & masking descriptions.
   - Update the `test_masking.py` and `test_smfish_regression.py` entries under `## Testing` (noting count-all/legacy unit tests and the genome-mask-on CDKN1A regression test).
3. **`docs/references/algorithm.md` §6C**:
   - Update the triple-stringency table to reflect the restored legacy default (`-k 1`, thresholds `4000 / 500 / 20`, assembly `+` strand via `column 7 + 1`).
   - Document `--genome-count-all` (line-counted across both strands, `-k = threshold + 1`, default `8000 / 1000 / 40`, max `100,000`), `--genome-thresholds t12,t14,t16`, and the resulting hit-file semantics (`_bowtie_genome.txt` capping and `_HCR_hits.txt` annotation).
   - State that count-all counts alignments, so a self-reverse-complementary n-mer counts twice per locus, and include the resource note from §3.1 of this plan.
   - Replace the "keeping the last line counts − strand copies only" sentence with the accurate description of 0.2.0 (usually the `−` count; the `+` count when `+` hits alone fill `-k`).
   - Outside §6C, add the two options to the smFISH "User-Configurable Parameters (CLI)" table and to the HCR options table row that lists the masking flags, move the genome thresholds out of "Hard-Coded Constants" if they are listed there, and update the output-file descriptions for `_bowtie_genome.txt`, `_HCR_hits.txt` and the raw files' new section headers.
4. **`docs/issues/genome-mask-hit-counting.md`**:
   - Update status line to **resolved** with commit/date and a short summary of the shipped solution (Option A restored as default + opt-in count-all mode with Option C defaults and customizable thresholds).
   - Correct the description of the 0.2.0 behaviour in the Summary and the "What bowtie reports" table in the same way (usually `−`; `+` when `+` hits alone fill `-k`), and note the palindrome case under "all copies".
5. **`docs/issues/known-issues.md`**:
   - Mark Issue #1 as resolved in the table and add a resolution note (matching the pattern used for Issue #2).
6. **`docs/references/vm-deployment.md`**:
   - Update the `probedesign --version      # 0.2.0` example to `0.2.5`.
7. **`docs/README.md` & plan lifecycle**:
   - Per `docs/README.md`, once shipped, move this plan from `docs/plans/plan_genome-mask-hit-bowtie-k.md` to `docs/history/` with a shipped status line and update the index in `docs/README.md`.

---

## 6. Suggested Implementation Order

1. `src/probedesign/masking.py` (constants, `MAX_GENOME_THRESHOLD`, `validate_genome_mask_options`, temp-file `run_bowtie`, `genome_mask`) + unit tests in `tests/test_masking.py`.
2. `src/probedesign/core.py`, `src/probedesign/hcr.py`, and `src/probedesign/hcr_output.py` (API parameters, up-front validation, `run_info`, `_HCR_hits.txt` annotation).
3. `src/probedesign/cli.py` and `src/probedesign/provenance.py` (CLI flags, validation, `# genome counting:` when applied, `build_command`) + tests in `tests/test_provenance.py`, `tests/test_smfish_regression.py`, `tests/test_hcr.py`.
4. `streamlit_app/utils.py`, `streamlit_app/pages/smfish.py`, and `streamlit_app/pages/hcr.py` (static expander label + reserved status slot under `Genome mask`, bounded inputs that stay rendered while disabled, batch forwarding via `params`) + tests in `tests/test_app_utils.py`.
5. Bump version to `0.2.5` in `pyproject.toml` and `src/probedesign/__init__.py`.
6. Run full `pytest` suite (including bowtie-dependent regression tests with local indices) and smoke-test the Streamlit app **in a browser**, on both the smFISH and HCR pages. Neither behaviour below can be checked from Streamlit's test runner alone:
   - ticking "Count hits on both strands" keeps the expander open and shows the status caption under `Genome mask`;
   - changing a threshold updates the caption and keeps the expander open;
   - unticking and re-ticking `Genome mask` keeps count-all ticked **and** keeps the custom thresholds;
   - with `Genome mask` off, a run uses no count-all options (header shows `genome mask: off`, no `--genome-count-all` in the command);
   - switching to another page and back behaves sensibly (note what resets).
7. Update documentation (`README.md`, `CLAUDE.md`, `docs/references/algorithm.md`, `docs/references/vm-deployment.md`, `docs/issues/genome-mask-hit-counting.md`, `docs/issues/known-issues.md`, `docs/README.md`).
