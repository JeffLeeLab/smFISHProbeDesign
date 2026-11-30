# Known issues (not fixed)

From the code review of 2026-11-26 (Codex gpt-6.2-astra, cross-checked by hand and by Gemini 4 Carbon). The review also produced fixes for HCR `N` gaps, sequence cleaning (IUPAC → N, U → T), batch name collisions, IDT parsing and plate splits, HCR raw bowtie downloads, and Isoform Explorer search. Issue 2 (n-mers containing a `>` junction marker sent to bowtie) was fixed on 2026-11-27 and issue 1 (genome mask hit counting) in version 0.2.5 on 2026-11-30; see the notes below the table. This file lists the reported issues that were **left as they are**, with their origin and a suggested fix if one is wanted later.

"Origin" says whether the behaviour came from the legacy code (`legacy/probedesign/*.m`, `legacy/DesignServer/*.py`) or was introduced in the Python package.

| # | Issue | Origin | Severity | Status |
|-|-|-|-|-|
| 5 | Repeat-mask file: reused across a batch; length not checked | App: introduced; length check: inherited | Medium | Not fixed |
| 7 | Isoform Explorer caption says "shared by all isoforms" | By design | — | Wording only |
| 8 | A FASTA junction marker counts as one base of spacing | Inherited | Low | Not fixed |
| 12 | smFISH crashes when the sequence is shorter than the probe | Inherited | Low | Not fixed |
| 13 | Negative spacer / pair spacing accepted on the command line | Introduced | Low | Not fixed |
| 16 | Mask coverage in the run header can exceed 100% | Introduced | Cosmetic | Not fixed |
| 17 | Empty raw bowtie output is written to disk but not offered in the app | Introduced | Low | Not fixed |
| 18 | A file upload that isn't UTF-8 crashes the page | Introduced | Low | Not fixed |

Issues 17 and 18 were noticed while the fixes were being made, not in the review.

**Fixed: issue 2, junction-spanning n-mers sent to bowtie.** The joined sequence starts with `>` and has a `>` between FASTA entries. `sequence_to_nmers()` (`masking.py`) used to send every n-mer to bowtie, including those containing `>`. Bowtie cuts a read at the `>` (an n-mer that starts with `>` is read as a header and dropped). So n-mers just before a junction became reads of 1–14 nt, which align almost anywhere and masked roughly the last 15 nt of one entry and the first 13 nt of the next. This affected only multi-entry FASTAs with masking on, and it could only over-mask. The original report blamed the n-mer that starts with `>`, but that one is harmless. It was introduced when masking was added to the Python port (`b5272dc`); legacy `DesignServer/fasta.py` `to_substrings` skipped any n-mer containing `>`. `sequence_to_nmers()` now skips them too (`tests/test_masking.py`). N's need no such handling: bowtie keeps an N and counts it as a mismatch, so with `-v 0` an N-containing n-mer never aligns, and no probe can contain an N anyway.

**Fixed: issue 1, genome mask counted hits on one strand only.** Version 0.2.0 ran bowtie with `-k 5000/1000/100` and took column 7 plus 1 from the last reported line, which usually counts the `−` strand copies (the `+` count when `+` hits alone fill `-k`); legacy `-k 1` counted the assembly's `+` strand. Neither counted both strands, and 0.2.0 no longer reproduced the genome-mask-on CDKN1A MATLAB reference (27/32 probes). Fixed in version 0.2.5 (2026-11-30, `3fd8b93`): the default restores legacy (`-k 1`, fixed thresholds 4000/500/20, reproduces all three references), and `--genome-count-all` / `--genome-thresholds` add an opt-in mode that counts hits on both strands (default thresholds 8000/1000/40). Full analysis in [genome-mask-hit-counting.md](genome-mask-hit-counting.md).

**Fixed: last n-mer aligned one base short (found 2026-11-30, not in the review).** `sequence_to_nmers()` (`masking.py`) sent bowtie a FASTA with no newline after the last read. Bowtie 1.3.1 then drops that read's final base, so the last n-mer of every bowtie run (pseudogene, and each genome tier) was aligned as an (n−1)-mer and its hit count was too high (e.g. the last CDKN1A 12-mer: 1647 as an 11-mer, 389 as a 12-mer). Only that one n-mer start was affected, and it could only over-mask the last few bases. It was introduced in the Python port (`b5272dc`); legacy `to_substrings` ended every read with a newline. Every read is now newline-terminated (`8bd64f9`, `tests/test_masking.py`). The masks and probes of the three reference designs are unchanged, in both counting modes.

## 5. Repeat-mask file reused across a batch; length not checked

- **Where:** `streamlit_app/utils.py` `run_batch()` / `run_hcr_batch()`; `src/probedesign/core.py` and `hcr.py` where the repeat-mask file is read.
- **What:** in batch mode, "Provide file" repeat masking applies the one uploaded file to every target. Neither the design functions nor the app check that the mask is the same length as the target.
- **Effect of a length mismatch:**
  - smFISH: `IndexError` in both directions, so the run fails rather than misaligning (MATLAB also failed, with "Matrix dimensions must agree").
  - HCR: a shorter mask raises `IndexError`; a longer mask is silently truncated.
  - Two targets of the same length would silently share one mask.
- **Origin:** batch reuse is app code (introduced). The missing length check is inherited.
- **Fix if wanted:** refuse "Provide file" in batch mode, and raise a clear error in `design_probes()` / `design_hcr_probes()` when the mask and the target differ in length.

## 7. Isoform Explorer caption

- **Where:** `streamlit_app/pages/isoform_explorer.py` (main caption).
- **What:** the caption calls the constitutive sequence "the region shared by all isoforms". For human and mouse, isoforms are first filtered by TSL (e.g. TNMD: the TSL 3 transcript is excluded under `TSL<=2`). The page shows the filter and the plot marks excluded transcripts.
- **Origin:** by design.
- **Fix if wanted:** reword to "shared by all isoforms that pass the TSL filter".

## 8. A FASTA junction marker counts as one base of spacing

- **Where:** `src/probedesign/core.py` (fixed- and mixed-length DP), `src/probedesign/hcr.py` (pair DP).
- **What:** the spacing between probes is measured in positions of the joined string, so a `>` between two FASTA entries counts as one base. Probes on either side of a junction can be one base closer in the RNA than the spacer requires.
- **Origin:** inherited (`find_best_matches.m`, legacy `probe_design.py:180,207`).
- **Impact:** only when separate FASTA entries are contiguous in the RNA, e.g. exons given as separate records. With the default spacer of 3, the real gap is still 2 bases.

## 12. smFISH crash on a sequence shorter than the probe

- **Where:** `src/probedesign/core.py` `find_best_probes()`.
- **What:** a sequence shorter than the oligo length gives an empty DP table, and indexing `[0][0]` raises `IndexError` instead of a clear message. HCR already reports "Sequence too short".
- **Origin:** inherited (`findprobesHD.m:126` has no guard either).
- **Fix if wanted:** return an empty result, or raise a clear error, before the DP when `len(seq) < oligo_length`.

## 13. Negative spacing accepted on the command line

- **Where:** `src/probedesign/cli.py` (`-s/--spacer-length` for `design`, `--pair-spacing` for `hcrdesign`).
- **What:** both are plain `int`. `--pair-spacing -52` makes the HCR DP reuse the same position and report duplicate pairs; values below −52 can raise `IndexError`. The app already sets a minimum of 0.
- **Origin:** introduced. MATLAB `findprobesHD.m:60` required a positive integer spacer.
- **Fix if wanted:** `type=click.IntRange(min=0)` on both options.

## 16. Mask coverage over 100%

- **Where:** `src/probedesign/provenance.py` `_coverage()`.
- **What:** coverage is the count of mask letters divided by `length_nt`, which excludes `>` junction markers. Edge cases such as an all-N input can show more than 100%.
- **Origin:** introduced (run-header code).
- **Impact:** cosmetic; only the `#` header line of `_seq.txt` / `_HCR_seq.txt`.

## 17. Empty raw bowtie output not offered in the app

- **Where:** `streamlit_app/utils.py` (smFISH and HCR batch ZIPs), `streamlit_app/pages/smfish.py` and `pages/hcr.py` (single-result downloads).
- **What:** with "Save raw bowtie output" on, the app includes a raw file only when its text is non-empty, while the file writers (`output.py`, `hcr_output.py`) write it whenever it is not `None`. A run where bowtie found no hits therefore gets an empty raw file on disk but no download button and no ZIP entry.
- **Origin:** introduced (smFISH app code; the HCR downloads added in the 2026-11-26 fixes copied the same check).
- **Impact:** the absence of hits is still visible in `_seq.txt` and in the hits files; only the empty raw file is missing.
- **Fix if wanted:** test `is not None` instead of truthiness in the app.

## 18. A file upload that isn't UTF-8 crashes the page

- **Where:** `streamlit_app/utils.py` `save_uploaded_file_to_temp()`.
- **What:** uploads are decoded with `.decode('utf-8')` and no error handling, so a FASTA saved in another encoding (e.g. Latin-1 with an accented character in a header) raises `UnicodeDecodeError` and stops the page instead of showing a message.
- **Origin:** introduced (app code).
- **Fix if wanted:** catch `UnicodeDecodeError` and show an error, or decode with `errors="replace"` (headers only carry names, and sequence lines are cleaned anyway).
