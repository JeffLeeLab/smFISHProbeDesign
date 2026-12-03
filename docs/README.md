# Docs

**Start here:** read [algorithm.md](references/algorithm.md) to see how probes are scored and chosen, [bowtie.md](references/bowtie.md) and the main [README](../README.md) for installation, and [known-issues.md](issues/known-issues.md) if a result looks unexpected. Only `references/` describes the tool as it works today; `plans/` and `history/` are future ideas and background notes.

| Folder | What you'll find here |
|-|-|
| [references/](references/) | Current guides: how probes are designed, installation, and server setup. Kept up to date with the tool. |
| [issues/](issues/) | Known bugs, limitations, and unresolved questions about how the tool behaves. |
| [plans/](plans/) | Ideas for future features (not in the tool yet). |
| [history/](history/) | Background notes on features already added, and early development logs. Kept for context only: if they disagree with how the tool runs today, trust the current tool. |

*For maintainers:* when a planned feature is added, move its file from `plans/` to `history/` and give it a status line (commit, date, where it differs from the code). Update `references/` to describe the new behaviour.

## references/

| File | Contents |
|-|-|
| **How probe design works** | |
| [algorithm.md](references/algorithm.md) | How smFISH and HCR probes are chosen: ΔG scoring, off-target masks, probe placement, and output files |
| **Installation & server setup** | |
| [bowtie.md](references/bowtie.md) | Installing Bowtie 1, the genome and pseudogene index files, and troubleshooting |
| [repeatmasker.md](references/repeatmasker.md) | Installing RepeatMasker and its repeat database (Dfam) |
| [vm-deployment.md](references/vm-deployment.md) | Server setup notes for the shared Glasgow web app (for admins; skip for local use) |

## issues/

| File | Contents |
|-|-|
| [known-issues.md](issues/known-issues.md) | Known unfixed bugs and quirks, why they happen, and a suggested fix |
| [genome-mask-hit-counting.md](issues/genome-mask-hit-counting.md) | How bowtie genome hits are counted: analysis and evidence (resolved in 0.2.5) |

## plans/

| File | Contents |
|-|-|
| [backlog.md](plans/backlog.md) | Short checklist of unbuilt items carried over from shipped plans, README, and `algorithm.md` |
| [full_genome_test/](plans/full_genome_test/README.md) | Genome-wide smFISH sweep across sliding Gibbs windows (scripts, full Dmel results and plots), for choosing a shared multi-channel ΔG range |
| [feature_ideas.md](plans/feature_ideas.md) | Detailed feature proposals and roadmap (ordering/oPools, smiFISH, UX & visualizations, biophysical QC, CLI automation) |

## history/

| File | Contents |
|-|-|
| [mixed-length.md](history/mixed-length.md) | Mixed-length smFISH probes (`-l 18-22`) |
| [low-complexity-l-mask.md](history/low-complexity-l-mask.md) | L mask (homopolymer / dinucleotide) |
| [hcr-designer.md](history/hcr-designer.md) | HCR v3 split-initiator designer |
| [hcr-designer-review.md](history/hcr-designer-review.md) | Design choices made before adding HCR probe design |
| [isoform-explorer.md](history/isoform-explorer.md) | Isoform Explorer tab |
| [genome-mask-count-all.md](history/genome-mask-count-all.md) | Genome mask: original single-strand counting (`-k 1`) restored as the default; optional both-strand mode with custom thresholds (0.2.5) |
| [devlog-2026-02.md](history/devlog-2026-02.md) | Early setup and development notes (Feb 2026) |

Moved code: the scripts that build the Isoform Explorer gene tables are in [`scripts/isoform_explorer/`](../scripts/isoform_explorer/); the original R script for HCR design is in [`legacy/hcr_r/`](../legacy/hcr_r/).
