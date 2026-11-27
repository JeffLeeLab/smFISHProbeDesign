# Backlog

Ideas not yet built, collected from the shipped plans in `../history/`, the README's planned list and the "Not checked" table in `../references/algorithm.md`. Each is a line, not a plan. When one is picked up, write it up as its own file in this folder.

Checked against the code on 2026-11-27.

## Probe quality

- **Secondary-structure check (hairpins, self-dimers).** Applies to smFISH and HCR. Matters most for HCR halves allowed down to −42 kcal/mol with `--asymmetric-gibbs`, where GC-rich 25-mers can form stable hairpins or G-quadruplexes. Today only the L mask guards against this. *From [hcr-designer.md](../history/hcr-designer.md) §1.5 and §12.*
- **Dimers between probes.** No pairwise check that probes in a set can't bind each other. *From README "Planned" and [algorithm.md](../references/algorithm.md) §5.*
- **Per-length ΔG target for mixed-length smFISH.** Scale the target with probe length (e.g. target per bp × L) instead of using one target for every length. *From [mixed-length.md](../history/mixed-length.md).*

## HCR

*From [hcr-designer.md](../history/hcr-designer.md); section numbers refer to it. Items without one are from §12.*

- **L mask on the full synthesised oligo:** check binding region + spacer + initiator, not just the 25-nt half; warn rather than reject, since the initiator is fixed. *§1.5, §4.5.*
- **GC% cap for lenient halves** (e.g. ≤ 76%) as a cheap guard against structure at very negative ΔG. *§1.2.*
- **Zero-pair diagnostics:** when no pairs are found, report how many positions failed each filter (F/R/P/B/L/junction). Today it prints only "No valid pair positions found". *§9.3.*
- **F and L lines in `_HCR_seq.txt`:** the map shows only R/P/B, so thermodynamic and low-complexity rejections aren't visible. *§4.2, §6.2.*
- **Cross-pair off-target analysis:** check whether lenient halves from two different pairs could bind next to each other off-target.
- **Automatic amplifier selection:** choose the amplifier with the fewest initiator–target interactions.
- **Multi-amplifier design:** design probe sets for several channels at once.
- **Mixed-length HCR halves:** let the 25-nt half length vary, like `-l 18-22` for smFISH.
- **BLAST-based filtering:** the upstream R script (`legacy/hcr_r/HCR_design.R`) used BLAST; we use bowtie to match smFISH. Only worth revisiting if bowtie misses off-targets that BLAST catches.

## App

- **`--repeatmask` for `hcrdesign`:** the app's HCR page offers "Auto (RepeatMasker)", but the CLI has only `--repeatmask-file`, so app runs using it can't be repeated exactly from the command line.
- **"Send to probe designer" from the Isoform Explorer:** a button that passes the constitutive FASTA to the smFISH or HCR page instead of downloading and re-uploading it. *From [isoform-explorer.md](../history/isoform-explorer.md), "Open questions / future".*
