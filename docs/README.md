# Docs

| Folder | What goes here |
|-|-|
| [references/](references/) | How things work **now**: algorithm, installation, deployment. Keep in step with the code. |
| [issues/](issues/) | Known bugs and open decisions. |
| [plans/](plans/) | Proposals for features not yet built. |
| [history/](history/) | Plans for features that have shipped, and old dev notes. History, not spec: where they disagree with the code, the code wins. |

When a plan ships, move it from `plans/` to `history/` and give it a status line (commit, date, where it differs from the code). Update `references/` to describe the shipped behaviour.

## references/

| File | Contents |
|-|-|
| **Spec** | |
| [algorithm.md](references/algorithm.md) | smFISH and HCR pipelines: thermodynamics, masks, DP, outputs |
| **Setup & operations** | |
| [bowtie.md](references/bowtie.md) | Bowtie 1 install, index layout, troubleshooting |
| [repeatmasker.md](references/repeatmasker.md) | RepeatMasker and Dfam partition install |
| [vm-deployment.md](references/vm-deployment.md) | Glasgow VM deployment record (systemd, nginx, updates) |

## issues/

| File | Contents |
|-|-|
| [known-issues.md](issues/known-issues.md) | Reported issues left unfixed, with origin and suggested fix |
| [genome-mask-hit-counting.md](issues/genome-mask-hit-counting.md) | How bowtie genome hits are counted: analysis and evidence (resolved in 0.2.5) |

## plans/

| File | Contents |
|-|-|
| [backlog.md](plans/backlog.md) | Unbuilt ideas: probe structure and dimers, per-length ΔG, HCR extensions, app items |
## history/

| File | Contents |
|-|-|
| [mixed-length.md](history/mixed-length.md) | Mixed-length smFISH probes (`-l 18-22`) |
| [low-complexity-l-mask.md](history/low-complexity-l-mask.md) | L mask (homopolymer / dinucleotide) |
| [hcr-designer.md](history/hcr-designer.md) | HCR v3 split-initiator designer |
| [hcr-designer-review.md](history/hcr-designer-review.md) | Decisions from reviewing the HCR plan |
| [isoform-explorer.md](history/isoform-explorer.md) | Isoform Explorer tab |
| [genome-mask-count-all.md](history/genome-mask-count-all.md) | Genome mask: legacy `-k 1` counting restored as the default; opt-in count-all mode with custom thresholds (0.2.5) |
| [devlog-2026-02.md](history/devlog-2026-02.md) | Early setup and development notes (Feb 2026) |

Code that used to live here: the Isoform Explorer data-build scripts are in [`scripts/isoform_explorer/`](../scripts/isoform_explorer/); the upstream R HCR script is in [`legacy/hcr_r/`](../legacy/hcr_r/).
