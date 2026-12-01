# Feature Ideas & Enhancement Roadmap

*Status: Exploratory proposals (not yet implemented). Compiled 2026-12-01 against `probedesign` v0.2.5.*

This document expands on high-impact UX, wet-lab ordering, biophysical, and CLI features that go beyond (or concretely extend) the concise items in [backlog.md](backlog.md). It is informed by a full audit of `src/probedesign/` and `streamlit_app/` alongside current practices in modern smFISH, smiFISH, and HCR v3 probe design tools (eFISHent, TrueProbes, Oligostan, PaintSHOP, RAMFISH, HCRProbeMakerCL).

When any proposal below is picked up for implementation, promote it into a dedicated design spec in `docs/plans/` (or implement directly and archive a summary in `docs/history/`).

---

## Priority Matrix

| Priority | Feature | Category | Effort | Extends Backlog? |
|---|---|---|---|---|
| **P1 (Quick Wins)** | Cross-tab session handoffs & batch IDT download | Streamlit UX | Small | Extends `backlog.md` ("Send to probe designer") |
| **P1 (Quick Wins)** | Visual coverage map, ΔG profile & filter attrition breakdown | UX & Diagnostics | Small–Medium | Extends `backlog.md` ("Zero-pair diagnostics") |
| **P1 (Quick Wins)** | Isoform Explorer: MANE / selected-isoform / unique-exon / intron export | Streamlit UX | Small–Medium | New |
| **P1 (Quick Wins)** | Small UX & CLI polish (Start col, single ZIP, plain-seq paste, `--output-dir`, `--strict`, quiet hygiene) | UX & CLI | Small | New |
| **P2 (High Wet-Lab ROI)** | IDT oPools export (+ Twist / 384-well / resuspension sheet) | Ordering | Small–Medium | New |
| **P2 (High Wet-Lab ROI)** | smiFISH mode (FLAP-X/Y/Z & custom overhangs, ≤60 nt guard) | Assay Mode | Small–Medium | New |
| **P2 (High Wet-Lab ROI)** | Full-length secondary structure & dimer QC (`primer3-py`, incl. HCR/FLAP tails) | Biophysical QC | Medium | Deepens `backlog.md` (hairpins, dimers, full-oligo L) |
| **P2 (High Wet-Lab ROI)** | HCR Multiplex Panel Planner (per-gene amplifiers & channel map) | Assay Mode / UX | Medium | Deepens `backlog.md` ("Multi-amplifier design") |
| **P3 (Deeper Specificity)** | Transcriptome & high-abundance ncRNA (rRNA/tRNA/lncRNA) off-target screening | Specificity | Medium–Large | Deepens `backlog.md` ("BLAST-based filtering") |
| **P3 (Deeper Specificity)** | Formamide / buffer-aware thermodynamics, GC% bounds & motif guards | Biophysical QC | Medium | Deepens `backlog.md` ("GC% cap for lenient halves") |
| **P3 (Deeper Specificity)** | Standard bioinformatics & cloning exports (BED/GFF3, FASTA, Benchling/SnapGene) | Interoperability | Small–Medium | New |
| **P3 (Deeper Specificity)** | Spatial dispersion, count-vs.-quality trade-off & custom region masking (`--mask-bed`) | Algorithm | Medium | New |
| **P4 (Automation)** | Native CLI batch mode & reusable presets / config profiles | CLI | Small–Medium | New |

---

## 1. Wet-Lab Ordering & Assay Workflows

### 1.1 IDT oPools Export (Alongside 96-Well Plates)
* **Motivation:** IDT oPools (50 pmol/oligo, 2–384 oligos, up to 350 nt) has become the default low-cost ordering route for custom HCR v3 probe sets and multi-gene smFISH pools. High silicon-chip coupling efficiency lets labs resuspend directly to a 1–5 nM working stock without PCR amplification, at a fraction of 96-well plate cost. Currently users manually reformat `_oligos.txt` / `_HCR_oligos.txt` into IDT's bulk upload sheet and track base counts / 384-oligo caps by hand.
* **Current state:** `src/probedesign/idt.py` and `streamlit_app/pages/idt_plate.py` only support 96-well plate layouts (`Well Position`, `Name`, `Sequence`; column-major packing via `_partition()` with `--min-oligos 24/48`).
* **Proposed design:**
  * Add an oPools builder in `src/probedesign/idt.py` (or a new `opools.py` helper) exposed via `probedesign idtopool` (or `probedesign idtplate --format opool|plate96|plate384`) and a mode toggle in `streamlit_app/pages/idt_plate.py`.
  * Output IDT's oPools upload template (`.xlsx` / `.csv`) with `Pool name` and `Sequence` columns:
    * Option to group **one pool per gene/amplifier** (e.g., `ACTB_HCRB1`) or **combine multiple probe sets into one multiplexed pool** (e.g., all genes for a 4-plex experiment).
    * Automatically enforce IDT's **384-oligo maximum per pool** (splitting cleanly along probe-set or HCR-pair boundaries, never splitting a P1/P2 pair across pools).
    * Report **total oligo count, total cumulative bases, min/max oligo length**, and estimated IDT base-tier bracket (e.g., ≤3,300 nt entry tier) so users can pack pools cost-effectively.
  * **Optional ordering extensions:**
    * **Twist Oligo Pools** export (FASTA/CSV with optional amplification adapters).
    * **384-well plate** support (generalize `ROWS` / `N_COLUMNS` in `idt.py`).
    * **Synthesis & resuspension helper sheet:** Optional second worksheet listing recommended synthesis scale (25 nmol vs. 50 pmol oPool), buffer (IDTE pH 8.0), and µL needed to make equimolar 100 µM / 10 µM working stocks.
    * **Generic TSV/CSV/FASTA import** in `idt.py`: relax `parse_oligos_text()` so users can also pack custom external oligo lists, not just ProbeDesign outputs.

### 1.2 smiFISH Mode (FLAP-X / Y / Z & Custom Overhangs)
* **Motivation:** Single-molecule inexpensive FISH (smiFISH, Tsanov et al. / Oligostan) uses unlabeled primary probes carrying a 28-nt universal 5′ overhang (`FLAP-X`, `FLAP-Y`, `FLAP-Z`, or 5′-acrydite variants for Expansion Microscopy), pre-hybridized *in vitro* to a shared fluorescently labeled secondary oligo. It slashes per-gene cost by ~10× while using the exact same thermodynamic DP placement engine as smFISH.
* **Current state:** `core.py` only outputs bare target-binding probes; users designing smiFISH probes must manually prepend/append FLAP sequences and re-check total oligo length and folding externally.
* **Proposed design:**
  * Add a `FLAP_TABLE` (built-in `FLAP-X`, `FLAP-Y`, `FLAP-Z` plus custom sequence support, configurable 5′ or 3′ attachment) in `core.py` or a small `smifish.py` module.
  * CLI: `--flap X|Y|Z|<SEQ>` and `--flap-end 5|3` on `probedesign design` (plus a toggle/preset in `streamlit_app/pages/smfish.py`).
  * **≤60 nt length guard:** Warn (or cap `--oligo-length` / mixed-length max) when `len(binding) + len(flap) > 60`, since >60 nt jumps IDT's 25 nmol 96-well plate pricing tier. Typical smiFISH uses 26–32 nt target-binding + 28 nt FLAP = 54–60 nt.
  * **Thermodynamics & QC:** Score ΔG on the target-binding arm (optionally targeting Oligostan-like ~−28 to −32 kcal/mol for 26–32 nt probes), and—once §3.1 is built—screen the **full-length concatenated oligo** (binding + FLAP) for hairpins so the FLAP stays single-stranded and accessible for secondary probe annealing.
  * Output both `binding_seq` and `full_oligo` (writing `full_oligo` into the oligo sequence column consumed by `idt.py`), and record `--flap` in `provenance.py`.

### 1.3 HCR Multiplex Panel Planner
* **Motivation:** Designing a 3–5+ color HCR v3 experiment requires assigning orthogonal amplifiers (`B1`–`B17`) across genes without collisions and matching bright/low-autofluorescence channels (e.g., AF647, AF546) to lower-abundance transcripts.
* **Current state:** Batch HCR in `streamlit_app/pages/hcr.py` applies a single sidebar `amplifier` selection to every FASTA in the batch, and the CLI `hcrdesign` processes one file at a time.
* **Proposed design:**
  * In Batch HCR (`pages/hcr.py`), show an editable **Panel Table** (`st.data_editor`) before running, with columns: `File / Gene`, `Amplifier` (dropdown `B1`–`B17`, auto-populated with unique non-colliding defaults `B1, B2, B3, B4, B5, ...`), optional `Channel / Fluorophore` label (e.g., AF488, AF546, AF594, AF647), and `Target pairs`.
  * Validate uniqueness (warn if two genes in the same panel share an amplifier) and include the amplifier/channel assignment in `hcr_batch_summary.tsv` and the IDT Plate / oPools export.
  * Once full-length hairpin QC (§3.1) exists, offer an **"Auto-assign optimal amplifiers"** button that scores each gene against available amplifiers and solves the bipartite assignment minimizing total initiator–target hairpin risk (combining `backlog.md` items "Automatic amplifier selection" and "Multi-amplifier design").

### 1.4 Standard Bioinformatics & Cloning Exports
* **Motivation:** Wet-lab researchers often want to inspect designed probes in **IGV / UCSC Genome Browser** (next to RNA-seq coverage, splice junctions, and RepeatMasker tracks) or directly on their annotated cDNA/plasmid maps in **SnapGene / Benchling**.
* **Current state:** Outputs are custom TSV (`_oligos.txt`, `_HCR_oligos.txt`) and wrapped ASCII overlays (`_seq.txt`).
* **Proposed design:**
  * **FASTA** of designed probes/oligos (useful for quick external BLAST/Bowtie checks).
  * **CSV & JSON** structured exports (including `run_info` metadata and per-probe metrics) for programmatic pipelines.
  * **BED / GFF3** export:
    * Transcript-coordinate BED directly from `Probe.position` / `HCRPair.position` (always available).
    * Genomic-coordinate BED when input comes from **Isoform Explorer** (which already has chromosome, strand, and exon coordinates in Ensembl v113 Parquet).
  * **Benchling / SnapGene-friendly oligo/feature CSV or GenBank (`.gbk`)** annotating the target sequence with each probe (or P1/P2 half) as a named `misc_binding` / `primer_bind` feature.

---

## 2. End-to-End Streamlit UX & Interactive Diagnostics

### 2.1 Seamless Cross-Tab Handoffs (`st.session_state`)
* **Motivation:** The five tabs (`smFISH`, `HCR`, `Isoform Explorer`, `TransQuant`, `IDT Plate`) currently operate in complete isolation. A typical user workflow—finding a gene in Isoform Explorer → designing HCR probes → packing 4 genes onto an IDT plate—requires repeated download/upload round trips.
* **Current state:**
  * `pages/isoform_explorer.py` only offers `st.code` copy and `Download FASTA`.
  * `pages/idt_plate.py` only accepts uploaded `.txt`/`.zip` files; it cannot see designs already in `st.session_state`.
  * Batch results in `pages/smfish.py` and `pages/hcr.py` have no inline `Download IDT plate (.xlsx)` button (unlike single runs).
* **Proposed design:**
  * **Isoform Explorer → smFISH / HCR:** Add `"Design smFISH probes →"` and `"Design HCR probes →"` buttons that store the exported FASTA + suggested output prefix + species in `st.session_state` and call `st.switch_page(...)` to pre-populate the Paste tab and species selector.
  * **smFISH / HCR (Single & Batch) → IDT Order Builder:**
    * Maintain a lightweight session **"Order Cart"** (`st.session_state["idt_cart"]`) where users can click `"Add to IDT Order"` from any single run or batch run, then switch to `IDT Plate` (showing a live count badge) to pack all collected sets into 96-well plates or oPools without re-uploading files.
    * Also add a direct one-click `"Download IDT plate (.xlsx)"` (and `"Download IDT oPool"`) button directly on the Batch results view in `pages/smfish.py` and `pages/hcr.py`.

### 2.2 Visual Transcript Coverage Map & Interactive ΔG Profile
* **Motivation:** Text-only 110-column `_seq.txt` blocks make it hard to judge spatial distribution (e.g., are all 40 probes clustered in the 3′ UTR?), see why a region was skipped, or compare ΔG spread across the transcript.
* **Current state:** `pages/smfish.py` and `pages/hcr.py` render metrics, a table, and raw `_seq.txt` text. Meanwhile `src/probedesign/analyze.py` already computes per-position ΔG profiles and summary statistics for the CLI, but is never used by the web app.
* **Proposed design:**
  * Render a clean **2-track visualization** (matplotlib or Plotly/Altair, keeping Glasgow VM's 3.4 GB RAM budget in mind—lightweight static matplotlib or Plotly scatter/bar works well):
    1. **Transcript Coverage Track:** Horizontal sequence axis (`1 .. L`) showing:
       * `>` multi-FASTA exon/region boundaries as vertical dashed dividers;
       * Shaded mask bands (`R`, `P`, `B`, `F`, `L`) showing *where* and *why* regions were excluded;
       * Placed probes (smFISH) or P1/P2 pairs (HCR, colored by strict vs. lenient half).
    2. **ΔG / GC% Profile Track:** Sliding-window ΔG along the sequence (reusing `analyze.py`) with the allowable ΔG window shaded and selected probes highlighted, plus a compact histogram of selected probe ΔG / Tm / GC%.
  * **Fast "Pre-flight Feasibility" preview:** Before running slow Bowtie/RepeatMasker jobs, offer an instant button (or auto-summary on sequence paste/upload) showing sequence length, cleaned `N`/ambiguous base count, `>` junction count, and % of windows inside the current ΔG range (powered by `analyze.py`).

### 2.3 Filter Attrition / Rejection Diagnostics (Every Run)
* **Motivation:** When a user requests 48 probes (or 30 HCR pairs) and gets 12 (or 0), they need to know *which knob to turn*: relax ΔG? switch to mixed length? inspect RepeatMasker? check why Bowtie masked half the transcript?
* **Current state:** `backlog.md` notes zero-pair diagnostics for HCR. Neither smFISH nor HCR reports a structured per-filter rejection summary on partial or failed runs.
* **Proposed design:**
  * Compute a lightweight `filter_stats` dict inside `design_probes()` and `design_hcr_probes()` recording total candidate positions/blocks and counts excluded by each mask (`junction/invalid`, `R`, `P`, `B`, `F`, `L`, plus `surviving_candidates` and `max_non_overlapping`).
  * Display this as a compact horizontal bar or summary table in both CLI (`--verbose` / on failure) and Streamlit (especially highlighted when `found < requested`), accompanied by concrete suggestions (e.g., *"68% of candidates failed the ΔG range (−26 to −20); try widening ΔG or enabling mixed-length probes `18–22`"*).

### 2.4 Isoform Explorer Enhancements
* **Motivation:** When constitutive sequence is absent or `< 500 nt`, `pages/isoform_explorer.py:119-130` explicitly advises the user to target a MANE/reference isoform—but gives them no way to export one. Additionally, researchers frequently need **isoform-specific** probes (targeting exons unique to one transcript) or **nascent/intronic** probes.
* **Current state:** `isoform_data.py` & `isoform_explorer.py` load Ensembl v113 Parquet (`Hsap`, `Mmus`, `Dmel`), plot isoforms with adaptive TSL filtering, and export only the N-collapsed constitutive sequence.
* **Proposed design:**
  * **Export mode selector** (keeping `Constitutive` as default):
    1. **Constitutive exons** (existing behavior).
    2. **MANE Select / Canonical / User-selected isoform** (clickable from the isoform list; resolves the current dead-end warning when constitutive < 500 nt).
    3. **Isoform-unique regions** (subtract exons shared with other TSL-passing isoforms to design isoform-discriminating probes).
    4. **Introns (nascent transcription FISH)** (extract intronic intervals of the selected/canonical isoform without overlapping exons).
  * **Direct Gene Lookup in smFISH / HCR tabs (optional shortcut):** Reuse the already-bundled `data/isoform_explorer/` Parquet files (or optional Ensembl REST lookup when online) so users who just know a gene symbol (e.g., `GAPDH`, `ACTB`) don't have to fetch a FASTA externally.
  * **Performance & UX fixes spotted in code:**
    * `pages/isoform_explorer.py:62-66`: Avoid running `filtered_df.iterrows()` over all ~55k rows when `search_text` is empty (slice/cap options or use vectorized string ops).
    * Clear or preserve `search_text` cleanly when switching species (`isoform_explorer.py:42-45`).

### 2.5 Small Streamlit UX Polish (Low Effort, Immediate Quality-of-Life)
* **Expose `Start` position in smFISH tables:** `Probe.position` is already computed and written to `_oligos.txt`, but omitted from the Streamlit dataframe in `pages/smfish.py:345-370` (and batch expanders omit both `Start` and `Name`).
* **Accept plain unheaded sequences in Paste mode:** `utils.validate_fasta_text()` currently rejects raw nucleotide strings without a leading `>header`. Auto-wrap bare sequences with `>pasted_sequence` (or the user's `Output name prefix`) with an informational caption.
* **Single-run `"Download all (.zip)"` button:** Reduces clutter from 5–6 separate download buttons in single mode while keeping individual downloads available.
* **"Load example" button:** One-click sample FASTA (e.g., a short bundled test transcript) so first-time users can explore the UI immediately.
* **Disable submit on invalid parameter ranges:** Currently `gibbs_min >= gibbs_max` and `mixed_min > mixed_max` emit `st.warning` without disabling the `Design Probes` button.
* **Batch parity:** Add `write_hcr_batch_summary()` when `batch_output_dir` is set in `pages/hcr.py` (matching `smfish.py:668-669`), add per-gene download & alignment preview inside batch expanders, and add a `24 (Standard) / 48 (HOTPlate)` quick toggle in `pages/idt_plate.py`.

---

## 3. Biophysical Quality & Algorithmic Depth

*(These complement and deepen the probe-quality and HCR items already listed in [backlog.md](backlog.md).)*

### 3.1 Full-Length Secondary Structure & Dimer QC (Including Tails)
* **Motivation:** A major silent failure mode in HCR v3 and smiFISH is **tail-to-binding-arm folding**: the 20-nt initiator+spacer tail (in HCR) or 28-nt FLAP tail (in smiFISH) base-pairs with the target-binding arm, forming a stable intramolecular hairpin that blocks hybridization or sequesters the initiator. Pooled synthesis (especially oPools) is also vulnerable to inter-probe hetero-dimers.
* **Current state:** `attach_initiators()` in `src/probedesign/hcr.py:319-363` runs *after* DP selection with no folding or dimer checks. `thermodynamics.py` has no secondary-structure model (though `tm_dna()` already exists unused).
* **Proposed design:**
  * Integrate **`primer3-py`** (C-backed, fast, lightweight, widely used in `HCRProbeDesign`, no heavy ViennaRNA build needed; runs comfortably within the Glasgow VM's 3.4 GB RAM).
  * **Two-stage integration:**
    1. *Pre-DP / candidate-level filter (optional, on by default or opt-in flag `--check-structure`):* Screen each candidate oligo's intramolecular hairpin $\Delta G$ and self-dimer $\Delta G$ at hybridization temperature (37 °C) — including the attached HCR initiator+spacer (for both P1 and P2) or smiFISH FLAP. Practical modern thresholds: flag/reject hairpin $\Delta G \le -3.0$ kcal/mol or self-dimer $\Delta G \le -5.0$ kcal/mol.
    2. *Post-DP / set-level cross-dimer QC:* Run pairwise `calc_heterodimer` across the chosen probe set (48–60 oligos = ~1,100–1,800 pairs, taking milliseconds in `primer3-py`). Report/flag any cross-dimer $\Delta G \le -5.0$ kcal/mol (or optionally resolve via iterative greedy swap / penalty re-run).
  * Expose per-probe `Hairpin ΔG` and `Self-Dimer ΔG` columns in outputs (or QC summary) and a `S` (Structure) mask track in `_seq.txt` / `_HCR_seq.txt`.
  * Validate `--resolve-spacer` string content in `cli.py` / `hcr.py` (currently unchecked) and check the `binding_rc | spacer` junction for unintended homopolymers or hairpins.

### 3.2 Transcriptome & High-Abundance ncRNA Off-Target Screening
* **Motivation:** Genome Bowtie alone (`mismatches=0` hardcoded in `masking.py:275, 480, 540`) has three blind spots:
  1. It misses **splice-junction-spanning** off-targets in mature mRNAs.
  2. By default, genomic hits with `< 20` (legacy) or `< 40` (count-all) copies are ignored, so a probe can have an exact or 1–2 mismatch hit to a **paralog** or **high-abundance RNA** (rRNA, tRNA, abundant lncRNAs like *MALAT1*/*NEAT1*) and still pass—causing severe diffuse cellular haze.
  3. It masks positions as an opaque `B` without telling the user *which gene* caused the hit.
* **Current state:** `run_bowtie()` in `masking.py` already has a `mismatches: int = 0` parameter, but `pseudogene_mask()` and `genome_mask()` hardcode `0`. No transcriptome or ncRNA index exists.
* **Proposed design:**
  * **Lightweight rRNA / tRNA / ncRNA mask (high ROI, tiny index):** Build small species-specific Bowtie indices for rRNA/tRNA/snRNA/abundant lncRNAs (a few MB on disk, negligible RAM) and reject any 14–16-mer match with `0–1` mismatch.
  * **Transcriptome / cDNA specificity mode (`--transcriptome-mask`):** Align candidate probes (or 16–18-mer seeds) against species cDNA (e.g., Ensembl cDNA) with `1–2` mismatches (Bowtie `-v 1`/`-v 2` or optional local `blastn-short`), excluding the target gene's own transcripts (`--exclude-gene` / auto-detected from Isoform Explorer).
  * **Named off-target hit table:** Output a per-probe `PASS / FLAG / FAIL` QC report naming the top off-target gene/transcript and contiguous match length (inspired by `eFISHent`), so users can manually drop 1–2 suspicious probes rather than discarding an entire set.

### 3.3 Formamide & Buffer-Aware Thermodynamics + Motif Guards
* **Motivation:** Real FISH buffers use 10–30% formamide (smFISH) or 30% formamide (HCR v3) and varying SSC concentrations; formamide lowers $T_m$ by ~0.6–0.7 °C per 1%. Meanwhile, GC% and sequence motifs like G-quadruplexes or 5′-G fluorophore quenching are known wet-lab pitfalls.
* **Current state:** `thermodynamics.py:40-41, 79, 83` hardcodes `DEFAULT_SALT = 0.33` M (2× SSC), `DEFAULT_PRIMER_CONC = 50e-6` M, and `37 °C`. `percent_gc()` is computed only *after* DP selection for reporting.
* **Proposed design:**
  * Expose `--formamide` (default `0.0` to preserve backward compatibility, with presets for 10% smFISH / 30% HCR), `--salt`, `--temp`, and `--probe-conc` in `thermodynamics.py`, `cli.py`, and Streamlit "Advanced thermodynamics".
  * **GC% bounds:** Optional `--gc-min` / `--gc-max` (e.g., 35–65% for smFISH, or ≤76% for HCR lenient halves per `backlog.md`) applied pre-DP alongside the F/L masks.
  * **Sequence motif guards:**
    * **G-quadruplex filter:** Flag/reject canonical G4 patterns (`G{3,}N{1,7}G{3,}N{1,7}G{3,}N{1,7}G{3,}`) and C-rich complements.
    * **5′-G / 3′-G fluorophore-quenching warning:** Flag smFISH probes whose labeled end starts/ends with `G` (guanosine quenches several common fluorophores like Alexa Fluor 488 / FAM / TAMRA).
    * **Target strand verification note:** Audit `core.py:751-752` and `hcr.py:635-636`, which pass `template_region` (sense) into `gibbs_rna_dna()`/`tm_rna_dna()` (document explicitly whether Sugimoto 1995 table orientation expects RNA sense or DNA antisense so future changes stay consistent).

### 3.4 Spatial Dispersion, Count-vs.-Quality Trade-offs & Region Masking
* **Motivation:**
  * Pure mean-squared-ΔG DP can pack probes tightly into one thermodynamically "sweet" exon while leaving the rest of the mRNA bare—risking signal loss if that region is RBP-bound or degraded.
  * `design_probes()` unconditionally picks `solutions[-1]` (maximum count) even if adding the last 3 probes triples mean badness.
  * Users often want to exclude specific sub-regions (e.g., mask a conserved CDS to target only the 3′ UTR, or mask a known SNP/edit site).
* **Proposed design:**
  * **Count-vs.-quality trade-off curve:** `find_best_probes()` already computes optimal solutions for every `k = 1 .. n_probes`! Exposing the `(k, score)` curve in Streamlit (with a slider to pick e.g. 42 tight probes over 48 noisy probes) or `--max-badness` threshold in CLI costs almost zero extra compute.
  * **Spatial uniformity option:** Optional mild spacing/dispersion bonus or `--max-probes-per-window` / per-exon cap to spread probes evenly across the transcript.
  * **Custom region masking / targeting:** Add `--mask-regions start-end,...` / `--mask-bed` (and `--include-regions`) to restrict placement to 5′ UTR, CDS, or 3′ UTR without hand-editing `N`s into the FASTA.
  * **Specialized target modes:**
    * *Short-transcript rescue preset* (`< 800 nt`): automatically suggests mixed-length (`18–22`), smaller spacer (`1–2 nt`), or HCR with asymmetric Gibbs, and warns when probe count falls below typical single-molecule detection thresholds.
    * *Splice-junction targeting:* Currently `>` junctions strictly forbid crossing probes. An opt-in mode to place probes *across* a marked junction (with balanced ΔG/length on each flank) enables exon-skipping / splice-variant FISH.

---

## 4. CLI & Automation Ergonomics

### 4.1 Native CLI Batch Mode
* **Motivation:** The Streamlit app supports batch design across many FASTA files, but the CLI (`probedesign design`, `probedesign hcrdesign`, `probedesign analyze`) only accepts a single `input_file` and always concatenates multi-entry FASTAs with `>` junctions.
* **Proposed design:**
  * Accept multiple `INPUT_FILES...` (or a directory) on `design` and `hcrdesign`, plus `--split-multifasta` to treat each FASTA entry as a separate target instead of concatenating with `>`.
  * Emit the same `batch_summary.tsv` / `hcr_batch_summary.tsv` produced by `streamlit_app/utils.py` (consolidating batch orchestration into `src/probedesign/batch.py` so CLI and Streamlit share one engine).
  * Wire `--output-dir` onto `design` and `hcrdesign` (`write_output_files()` and `write_hcr_output_files()` already accept `output_dir`) and auto-create parent directories (matching `idtplate`).

### 4.2 Presets & Config Profiles
* **Motivation:** Labs frequently standardize a small set of assay recipes (e.g., "standard human smFISH", "low-cost smiFISH FLAP-X", "stringent HCR count-all", "short transcript").
* **Proposed design:**
  * Built-in `--preset` profiles (`smfish-default`, `smfish-mixed`, `smifish-flapx`, `hcr-default`, `hcr-stringent`, `short-target`) and `--config profile.toml|yaml|json` support (with CLI flags overriding config values).
  * Surface the same presets as a one-click selector at the top of the Streamlit sidebars.

### 4.3 Pipeline Hygiene (`--strict`, `--quiet`, Progress & Provenance)
* **`--strict` flag for mask failures:** Currently, missing Bowtie binaries or indices print a warning, mark `FAILED` in the provenance header, and exit with code `0` unmasked. In automated Snakemake/Nextflow pipelines, `--strict` should exit non-zero on any requested mask failure.
* **Respect `--quiet` everywhere:** Route bare `print()` calls in `src/probedesign/core.py` and `src/probedesign/hcr.py` through Python's `logging` module (or an injected callback) so `--quiet` actually stays silent and Streamlit can capture structured log events cleanly.
* **Progress feedback:** Add optional progress output (`click.progressbar` / stderr stage status) for slow steps (RepeatMasker, `--genome-count-all` Bowtie passes, batch loops).
* **Structured `analyze` output:** Add `--json` and `--output` to `probedesign analyze`, and allow `analyze` to optionally evaluate HCR 25-nt half windows and L-mask coverage as a true pre-design dry-run.

---

## 5. Suggested Implementation Phases

1. **Phase 1 — UX & Workflow Glue (High immediate polish, minimal risk):**
   * Cross-tab `st.session_state` handoffs (Isoform Explorer → smFISH/HCR → IDT Order Cart) + batch IDT `.xlsx` download.
   * Visual transcript coverage + ΔG plot (reusing `analyze.py`) and per-filter attrition breakdown.
   * Isoform Explorer MANE / selected-isoform export + `iterrows()` performance fix.
   * Quick CLI/UI fixes (`Start` column, single-run ZIP, bare sequence paste, `--output-dir`, `--strict`, logging cleanup).
2. **Phase 2 — High-ROI Wet-Lab Capabilities:**
   * **IDT oPools export** (with 384-oligo splitting and base-count tier summary).
   * **smiFISH mode** (FLAP-X/Y/Z + custom overhangs + ≤60 nt guard).
   * **Full-length secondary structure & dimer QC** via `primer3-py` (covering bare probes, HCR initiator tails, and smiFISH FLAP tails).
   * **HCR Multiplex Panel Planner** (per-gene amplifier table in batch HCR).
3. **Phase 3 — Specificity, Biophysics & Interoperability:**
   * Lightweight **rRNA/tRNA/ncRNA** and **transcriptome** off-target screening with named hit reports.
   * **Formamide/salt/temp** thermodynamic options + GC% bounds + G-quadruplex / 5′-G guards.
   * **BED / FASTA / Benchling-SnapGene** exports + count-vs.-quality trade-off slider + `--mask-bed`.
   * **CLI batch mode** and `--preset` / config profiles.
