# Backlog

Ideas not yet built, collected from the shipped plans in `../history/`. Each is a line, not a plan. When one is picked up, write it up as its own file in this folder.

Checked against the code on 2026-11-27.

## Probe quality

- **Secondary-structure check (hairpins, self-dimers).** Applies to smFISH and HCR. Matters most for HCR halves allowed down to −42 kcal/mol with `--asymmetric-gibbs`, where GC-rich 25-mers can form stable hairpins or G-quadruplexes. Today only the L mask guards against this. *From [hcr-designer.md](../history/hcr-designer.md) §1.5 and §12.*
- **Per-length ΔG target for mixed-length smFISH.** Scale the target with probe length (e.g. target per bp × L) instead of using one target for every length. *From [mixed-length.md](../history/mixed-length.md).*

## HCR

*From [hcr-designer.md](../history/hcr-designer.md) §12.*

- **Cross-pair off-target analysis:** check whether lenient halves from two different pairs could bind next to each other off-target.
- **Automatic amplifier selection:** choose the amplifier with the fewest initiator–target interactions.
- **Multi-amplifier design:** design probe sets for several channels at once.
- **Mixed-length HCR halves:** let the 25-nt half length vary, like `-l 18-22` for smFISH.
- **BLAST-based filtering:** the upstream R script (`legacy/hcr_r/HCR_design.R`) used BLAST; we use bowtie to match smFISH. Only worth revisiting if bowtie misses off-targets that BLAST catches.

## App

- **"Send to probe designer" from the Isoform Explorer:** a button that passes the constitutive FASTA to the smFISH or HCR page instead of downloading and re-uploading it. *From [isoform-explorer.md](../history/isoform-explorer.md), "Open questions / future".*
