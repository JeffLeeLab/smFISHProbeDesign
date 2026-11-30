# Genome mask: how bowtie hits are counted

Status: **resolved in version 0.2.5 (2026-11-30, commit `3fd8b93`).** Option A (restore legacy) is the default, and an opt-in count-all mode implements Option C with customizable thresholds. The analysis below is kept as written; "current code" and "current" in it mean version 0.2.0, the version before the fix.

**What shipped.** Default genome masking runs bowtie with `-k 1` and `column 7 + 1`, with fixed thresholds 4000 / 500 / 20, and reproduces all three MATLAB references (a genome-mask-on CDKN1A regression test, 32/32, now guards this). `--genome-count-all` counts hits (alignments) on both strands with `-k = threshold + 1` and default thresholds 8000 / 1000 / 40; `--genome-thresholds t12,t14,t16` sets custom values (0 to 100,000 each, count-all only). Both are available in the API, the `design` and `hcrdesign` CLI commands and the Streamlit smFISH and HCR pages, and the mode is recorded in the `# genome counting:` header line. See [algorithm.md](../references/algorithm.md) §6C and the [plan](../history/genome-mask-count-all.md).

## Summary

The genome mask (B) masks an n-mer of the target when it occurs more than a threshold number of times in the genome: 12-mers > 4000, 14-mers > 500, 16-mers > 20.

- **Legacy (MATLAB and Python 2)** counted only the copies on the genome assembly's **+ strand**. It ran bowtie with `-k 1` and used the default-output column 7 plus 1 as the count.
- **The package as of 0.2.0** ran bowtie with `-k 5000/1000/100`. It still used column 7 plus 1, but took it from the *last* reported line, which usually counts the copies on the **− strand** (the `+` count when `+` hits alone fill `-k`, e.g. poly-A 12-mers). This was an unintended change made during the port: commit `b5272dc` by Arjun Raj, co-authored with Claude Opus 4.5, on 2026-01-20 (see [Why the port changed `-k`](#why-the-port-changed--k)).
- **Neither** version counts all copies. Repeats sit about equally on both strands, so the true count is about twice the legacy count (median ratio 2.00).

Version 0.2.0 therefore matched neither legacy nor the true count. On CDKN1A it shares only 27 of 32 probes with the MATLAB reference. Restoring the legacy count reproduces all three MATLAB references exactly.

The count-all mode added in 0.2.5 counts alignments, not loci. A self-reverse-complementary n-mer (a palindrome) aligns on both strands at the same locus, so it counts twice per locus. Its `+` and `−` counts are equal, so with doubled thresholds (`2N > 2T`) the decision is the same as legacy (`N > T`).

## Background

### What bowtie reports

Every legacy and current route runs bowtie 1 on each n-mer of the target (`-f -v 0 --quiet`). Bowtie searches the stored strand of the genome assembly and its reverse complement, and prints one line per alignment. Column 2 holds the strand (`+`/`-`).

From the bowtie 1 manual ([MANUAL.markdown](https://github.com/BenLangmead/bowtie/blob/master/MANUAL.markdown), "Default bowtie output" and "Reporting"):

> **`-k <int>`** — Report up to `<int>` valid alignments per read or pair (default: 1).

> **Column 7** — […] this column contains the number of other instances where the same sequence aligned against the same reference characters as were aligned against in the reported alignment. This is *not* the number of other places the read aligns with the same number of mismatches. The number in this column is generally not a good proxy for that number (e.g., the number in this column may be '0' while the number of other alignments with the same number of mismatches might be large).

In practice, column 7 plus 1 gives the number of copies **on the strand of the reported alignment**. Bowtie finds forward-strand alignments first, so:

| Setting | Lines per n-mer | Column 7 + 1 of the line used |
|-|-|-|
| `-k 1` (legacy) | 1, usually the `+` hit | copies on `+` (or on `−` if there are none on `+`) |
| `-k 100` etc. (0.2.0, last line kept) | all hits, `+` then `−` | usually copies on `−`; copies on `+` if there are no `−` hits, or if `+` hits alone fill `-k` |
| Number of lines with `-k N` | all hits, up to N | all copies, both strands (exact up to N) |

Checked against every n-mer of the three reference genes, excluding n-mers whose count hit the `-k` cap:

| Gene | Tier | N-mers with hits | Legacy = + count | Current = − count | Median (true / legacy) |
|-|-|-|-|-|-|
| KRT19 | 12/14/16-mer | 1374 / 1375 / 1359 | 100% | 100% | 2.01 / 2.06 / 2.00 |
| mouseMITF | 12/14/16-mer | 4656 / 4619 / 3520 | 99.8% / 100% / 100% | 99.9% / 100% / 100% | 2.00 / 2.00 / 2.00 |
| CDKN1A | 12/14/16-mer | 2081 / 2094 / 2083 | 99.95% / 100% / 100% | 99.9% / 100% / 100% | 1.99 / 1.95 / 2.00 |

### Which strand matters biologically

The genome indices (GRCh38 no-alt, mm10, BDGP6) are whole-genome DNA stored as one strand. A − strand gene's mRNA appears in the index reverse-complemented, so bowtie finds it only through the reverse-complement search, as a `−` hit. Each genomic copy is reported exactly once, as `+` or `−`. A copy on either strand can be transcribed into RNA that the probe would bind.

The "+ strand" of an assembly is a convention. Counting only the + strand therefore has no biological basis: it is a strand-independent measure only because repeats are spread about evenly over both strands. The legacy count is in effect about half the true count.

(The pseudogene index is a separate case. Its pseudogene.org sequences appear to be stored in the pseudogene's own reading direction, so `−` hits there over-mask slightly. That mask fires on any single hit, and it is not part of this issue.)

## Evidence: effect on masks and probes

For each method, the design used the regression-test settings: pseudogene and genome masks on, `spacer_length=2`, and the L mask off (`hp/di = 10`). The mouseMITF and CDKN1A designs also used their repeat-mask files. The references are the MATLAB `findprobesLocal` outputs in `tests/regression/`, which were made with the genome mask on (its default).

| Gene (length) | Genome-masked positions: legacy / current / all (same thr) / all (2× thr) | Probes shared with MATLAB reference: legacy / current / all (same thr) / all (2× thr) |
|-|-|-|
| KRT19_withUTRs (1391 nt) | 71 / 73 / 197 / 72 | **6/6** / 6/6 / 5/6 / 6/6 |
| mouseMITF (4800 nt) | 631 / 662 / 1292 / 673 | **24/24** / 24/24 / 22/24 / 24/24 |
| CDKN1A (2118 nt) | 302 / 307 / 446 / 347 | **32/32** / 27/32 / 24/32 (30 probes found) / 27/32 |

- The legacy count reproduces all three references exactly.
- The current code drifts on CDKN1A. The regression test for CDKN1A uses the genome-mask-*off* reference, so this drift was never caught.
- Counting all copies with the unchanged thresholds masks 1.5–2.8× more positions and changes probes in all three genes. In effect it halves every threshold.
- Counting all copies with doubled thresholds (`8000 / 1000 / 40`) closely tracks legacy's masking rate and matches KRT19 (`6/6`) and mouseMITF (`24/24`), while still shifting 5 probes on CDKN1A (`27/32`, 32 probes found).

### Per-tier threshold crossings and borderline examples

Number of n-mer start positions exceeding each tier's threshold (and `+` vs `−` disagreements between legacy and current):

| Gene | Tier | Legacy (`+`) | Current (`−`) | All (same thr) | All (2× thr) | Legacy vs Current disagreements |
|-|-|-|-|-|-|-|
| CDKN1A | 12 / 14 / 16-mer | 10 / 10 / 49 | 10 / 11 / 48 | 40 / 33 / 100 | 10 / 10 / 53 | 0 / 1 (`−`) / 10 (`+`) & 9 (`−`) |
| KRT19_withUTRs | 12 / 14 / 16-mer | 2 / 2 / 4 | 2 / 2 / 6 | 7 / 2 / 24 | 2 / 2 / 5 | 0 / 0 / 2 (`−`) |
| mouseMITF | 12 / 14 / 16-mer | 80 / 70 / 152 | 80 / 72 / 152 | 171 / 139 / 278 | 81 / 71 / 153 | 1 (`+`) & 1 (`−`) / 2 (`−`) / 17 (`+`) & 17 (`−`) |

Sample CDKN1A positions where legacy (`+`) and current (`−`) disagree on crossing the threshold (`> 500` for 14-mers, `> 20` for 16-mers):

| Tier | Pos | n-mer | Legacy (`+`) | Current (`−`) | Total (`+` & `−`) | Legacy (A) | Current (D) | All, same (B) | All, 2× (C) |
|-|-|-|-|-|-|-|-|-|-|
| 14-mer | 812 | `ATTTTTATTTTATG` | 477 | 505 | 982 | — | MASK | MASK | — |
| 16-mer | 680 | `ATTATTTGTGTTTTAA` | 23 | 12 | 35 | MASK | — | MASK | — |
| 16-mer | 730 | `CCCCTGCCCCCCAGCC` | 23 | 20 | 43 | MASK | — | MASK | MASK |
| 16-mer | 857 | `TCTCCTTTTCCTCTCT` | 24 | 18 | 42 | MASK | — | MASK | MASK |
| 16-mer | 457 | `TCAGGGGAGCAGGCTG` | 18 | 23 | 41 | — | MASK | MASK | MASK |
| 16-mer | 681 | `TTATTTGTGTTTTAAT` | 20 | 23 | 43 | — | MASK | MASK | MASK |
| 16-mer | 686 | `TGTGTTTTAATTTAAA` | 20 | 21 | 41 | — | MASK | MASK | MASK |

## Why the port changed `-k`

The genome-tier `-k` values were set when bowtie masking was first added to the Python package:

| | |
|-|-|
| Commit | `b5272dc` ("Add bowtie-based masking and update documentation") |
| Author | Arjun Raj, co-authored with Claude Opus 4.5 (`Co-Authored-By` trailer) |
| Date | 2026-01-20 |
| Change | new `src/probedesign/masking.py`; `genome_mask()` calls `run_bowtie(..., max_hits=5000 / 1000 / 100)` for the 12/14/16-mer tiers |
| Validation reported in the commit message | KRT19_withUTRs 6/6 match with MATLAB; CDKN1A_32 26/32, put down to repeat masking not yet being implemented |

The values and the column-7 parsing have not changed since. The only later commit to touch these lines was `540c254` (jefflee1103, 2026-02-18, "Streamlit app initialised"), which made `run_bowtie()` also return the raw bowtie text and left `-k` and the counting as they were.

The commit added the comment "We need -k to be high enough to count hits above threshold". The reasoning was that `-k` caps the number of reported hits, so a count above 20 needs `-k` above 20. That reasoning holds only if the hits are then counted by lines. The parsing (column 7 plus 1, keeping the last value) was copied unchanged from legacy `bowtie_search.py`, so the change shifted which strand gets counted without making the count total. `docs/references/algorithm.md` §6C used to call this the total hit count; since 2026-11-27 it says it counts − strand copies and points here.

## Where the thresholds come from

They are unchanged from legacy (`findprobesHD.m`, `findprobesLocal.m`, `find_probes.py`). No calibration data or rationale was found in the repository. All past designs that used them, including every MATLAB reference, applied them to the + strand count.

## Options

| | Change | Probes vs MATLAB references | Scientific meaning | Cost |
|-|-|-|-|-|
| **A. Restore legacy** | `-k 1` for the genome tiers, keep column 7 + 1 | identical (verified 3/3) | + strand copies, about half the total; same stringency as all historical designs | smallest change; faster |
| **B. Count all copies, same thresholds** | count lines with `-k 5000/1000/100` | changes (5/6, 22/24, 24/32) | true copy number, but about 2× stricter than any historical design | changes outputs; thresholds not validated at this stringency |
| **C. Count all copies, doubled thresholds** | count lines; thresholds 8000/1000/40, with `-k` above each | 6/6, 24/24, 27/32 (32 probes found) | true copy number at about legacy stringency, strand-independent by construction | new thresholds need validation; 12-mer pass needs `-k` > 8000 (slower) |
| D. Keep current | none | drifts (27/32 on CDKN1A) | − strand copies; matches neither legacy nor the truth | not recommended |

### Recommendation

**A (restore legacy)**, together with:

- a regression test against the genome-mask-on `CDKN1A_32_oligos.txt` reference, so this drift is caught in future;
- updating `docs/references/algorithm.md` §6C to describe the chosen count (it currently describes the − strand behaviour).

Under a "change inherited behaviour only with strong justification" standard, A is the only option that is both justified by evidence and returns to inherited behaviour. The current behaviour is the unjustified deviation. Option C is the scientifically cleaner long-term choice, but it changes the masking definition, so it should be validated, for example by comparing smFISH spot specificity, before adoption.

## Reproducing

```bash
# One 16-mer, fly genome: 10 copies on +, 15 on −, 25 in total
printf '>0\nATCGGATATTTAGGGG\n' | bowtie -f -v 0 -k 1   --quiet -x bowtie_indexes/drosophila - | cut -f2,7   # + 9   -> legacy 10
printf '>0\nATCGGATATTTAGGGG\n' | bowtie -f -v 0 -k 100 --quiet -x bowtie_indexes/drosophila - | cut -f2 | sort | uniq -c
```

The per-gene tables above came from scripts that run each tier with `-k 1`, `-k 5000/1000/100`, and `-k 9000/1500/100` (for Option C), derive the four counts, and re-run `design_probes()` with each mask patched into `masking.genome_mask` (2026-11-26 and 2026-11-27, bowtie 1.3 from the `probedesign` env).
