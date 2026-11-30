"""Command-line interface for ProbeDesign."""

import click
from pathlib import Path
from typing import Optional, Tuple

from . import __version__
from .core import design_probes
from .output import write_output_files, format_probes_table


def _parse_genome_mask_options(
    genome_mask: bool,
    genome_count_all: bool,
    genome_thresholds: Optional[str],
) -> Optional[Tuple[int, int, int]]:
    """Validate --genome-count-all / --genome-thresholds; return (t12, t14, t16) or None.

    Raises click.BadParameter (exit code 2) for a bad combination or value.
    None means "use the mode's default thresholds".
    """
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


@click.group()
@click.version_option(__version__)  # the source version, even before pip install -e . reruns
def main():
    """ProbeDesign - Design oligonucleotide probes for FISH experiments."""
    pass


@main.command()
@click.argument('input_file', type=click.Path(exists=True))
@click.option(
    '-n', '--probes', 'n_probes',
    default=48,
    type=int,
    help='Number of probes to design (default: 48)'
)
@click.option(
    '-l', '--oligo-length',
    default='20',
    type=str,
    help='Oligo length: single int (e.g. 20) or range for mixed lengths (e.g. 18-22)'
)
@click.option(
    '-s', '--spacer-length',
    default=3,
    type=int,
    help='Minimum gap between probes (default: 3)'
)
@click.option(
    '-g', '--target-gibbs',
    default=-23.0,
    type=float,
    help='Target Gibbs free energy in kcal/mol (default: -23)'
)
@click.option(
    '--allowable-gibbs',
    default='-26,-20',
    type=str,
    help='Allowable Gibbs FE range as min,max (default: -26,-20)'
)
@click.option(
    '-o', '--output',
    default=None,
    type=str,
    help='Output file prefix (default: derived from input filename)'
)
@click.option(
    '--quiet', '-q',
    is_flag=True,
    help='Hide the run summary in the terminal'
)
@click.option(
    '--species',
    default='human',
    type=click.Choice(['human', 'mouse', 'elegans', 'drosophila', 'rat']),
    help='Species for masking databases (default: human)'
)
@click.option(
    '--pseudogene-mask/--no-pseudogene-mask',
    default=False,
    help='Mask regions that align to pseudogenes (default: off)'
)
@click.option(
    '--genome-mask/--no-genome-mask',
    default=False,
    help='Mask repetitive genomic regions (default: off)'
)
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
@click.option(
    '--index-dir',
    default=None,
    type=click.Path(exists=True, file_okay=False),
    help='Directory containing bowtie indexes (default: auto-detect)'
)
@click.option(
    '--repeatmask-file',
    default=None,
    type=click.Path(exists=True),
    help='FASTA file with N\'s marking repeat regions (for manual repeat masking)'
)
@click.option(
    '--repeatmask/--no-repeatmask',
    default=False,
    help='Run RepeatMasker to automatically mask repeat regions (default: off)'
)
@click.option(
    '--save-bowtie-raw',
    is_flag=True,
    default=False,
    help='Save raw bowtie alignment output (large files)'
)
@click.option(
    '--hp-threshold',
    default=5,
    type=click.IntRange(3, 10),
    help='Homopolymer repeat threshold for L-mask (default: 5, range: 3-10). '
         'Probes containing single-nucleotide runs >= this length are excluded.'
)
@click.option(
    '--di-threshold',
    default=3,
    type=click.IntRange(3, 10),
    help='Dinucleotide repeat threshold for L-mask (default: 3, range: 3-10). '
         'Probes containing dinucleotide motifs repeated >= this many times are excluded.'
)
def design(
    input_file: str,
    n_probes: int,
    oligo_length: str,
    spacer_length: int,
    target_gibbs: float,
    allowable_gibbs: str,
    output: str,
    quiet: bool,
    species: str,
    pseudogene_mask: bool,
    genome_mask: bool,
    genome_count_all: bool,
    genome_thresholds: Optional[str],
    index_dir: str,
    repeatmask_file: str,
    repeatmask: bool,
    save_bowtie_raw: bool,
    hp_threshold: int,
    di_threshold: int,
):
    """Design probes for a target sequence.

    INPUT_FILE is a FASTA file containing the target sequence.

    Examples:

        probedesign design input.fa

        probedesign design input.fa -n 6 -l 20 -o MyProbes

        probedesign design input.fa --target-gibbs -23 --allowable-gibbs -26,-20

        probedesign design input.fa --pseudogene-mask --species human
    """
    # Validate the genome-mask options first, so a bad combination fails
    # before anything slow (RepeatMasker, bowtie) runs
    parsed_genome_thresholds = _parse_genome_mask_options(
        genome_mask, genome_count_all, genome_thresholds
    )

    # Parse allowable Gibbs range
    try:
        min_gibbs, max_gibbs = map(float, allowable_gibbs.split(','))
    except ValueError:
        raise click.BadParameter(
            f"Invalid format for --allowable-gibbs: {allowable_gibbs}. "
            "Expected format: min,max (e.g., -26,-20)"
        )

    # Parse oligo length: single int or range (e.g. "20" or "18-22")
    mixed_lengths = None
    parsed_oligo_length = 20  # default
    oligo_length_str = oligo_length.strip()
    if '-' in oligo_length_str:
        parts = oligo_length_str.split('-')
        if len(parts) == 2:
            try:
                lo, hi = int(parts[0]), int(parts[1])
                if lo > hi:
                    raise click.BadParameter(
                        f"Invalid range for --oligo-length: {oligo_length_str}. "
                        "Min must be <= max (e.g., 18-22)"
                    )
                if lo < 10 or hi > 60:
                    raise click.BadParameter(
                        f"Invalid range for --oligo-length: {oligo_length_str}. "
                        "Values must be between 10 and 60"
                    )
                mixed_lengths = (lo, hi)
                parsed_oligo_length = lo  # fallback; not used in mixed mode
            except ValueError:
                raise click.BadParameter(
                    f"Invalid format for --oligo-length: {oligo_length_str}. "
                    "Expected integer or range (e.g., 20 or 18-22)"
                )
        else:
            raise click.BadParameter(
                f"Invalid format for --oligo-length: {oligo_length_str}. "
                "Expected integer or range (e.g., 20 or 18-22)"
            )
    else:
        try:
            parsed_oligo_length = int(oligo_length_str)
        except ValueError:
            raise click.BadParameter(
                f"Invalid format for --oligo-length: {oligo_length_str}. "
                "Expected integer or range (e.g., 20 or 18-22)"
            )

    # Determine output prefix
    if output is None:
        output = Path(input_file).stem

    # Handle --repeatmask flag: run RepeatMasker and use output as repeatmask_file
    actual_repeatmask_file = repeatmask_file
    if repeatmask:
        if repeatmask_file:
            raise click.BadParameter(
                "Cannot use both --repeatmask and --repeatmask-file. "
                "Choose one or the other."
            )
        if not quiet:
            click.echo(f"Running RepeatMasker on {input_file}...")
        try:
            from .masking import run_repeatmasker
            masked_file = run_repeatmasker(Path(input_file), species=species)
            actual_repeatmask_file = str(masked_file)
            if not quiet:
                click.echo(f"RepeatMasker output: {masked_file}")
        except FileNotFoundError as e:
            raise click.ClickException(str(e))
        except RuntimeError as e:
            raise click.ClickException(str(e))

    # Run probe design
    if not quiet:
        if mixed_lengths:
            click.echo(f"Designing mixed-length probes ({mixed_lengths[0]}-{mixed_lengths[1]}bp) for {input_file}...")
        else:
            click.echo(f"Designing probes for {input_file}...")

    result = design_probes(
        input_file=input_file,
        n_probes=n_probes,
        oligo_length=parsed_oligo_length,
        spacer_length=spacer_length,
        target_gibbs=target_gibbs,
        allowable_gibbs=(min_gibbs, max_gibbs),
        output_name=Path(output).name,  # -o may include a directory; names don't
        species=species,
        pseudogene_mask=pseudogene_mask,
        genome_mask=genome_mask,
        index_dir=index_dir,
        repeatmask_file=actual_repeatmask_file,
        save_bowtie_raw=save_bowtie_raw,
        mixed_lengths=mixed_lengths,
        hp_threshold=hp_threshold,
        di_threshold=di_threshold,
        genome_count_all=genome_count_all,
        genome_thresholds=parsed_genome_thresholds,
    )
    if repeatmask:
        # design_probes() saw RepeatMasker's output as a plain repeat-mask file
        result.run_info["repeatmask_mode"] = "auto"
        result.run_info["repeatmask_name"] = None

    if not result.probes:
        click.echo("ERROR: Could not find any valid probes.", err=True)
        raise SystemExit(1)

    # Write output files
    write_output_files(result, output, mask_seqs=result.mask_strings)

    # Print summary
    if not quiet:
        click.echo(f"\nFound {len(result.probes)} probes (score: {result.score:.4f})")
        click.echo(f"\nOutput files:")
        click.echo(f"  {output}_oligos.txt")
        click.echo(f"  {output}_seq.txt")
        if result.bowtie_pseudogene_hits is not None:
            click.echo(f"  {output}_bowtie_pseudogene.txt")
        if result.bowtie_genome_hits is not None:
            click.echo(f"  {output}_bowtie_genome.txt")
        if result.bowtie_pseudogene_raw is not None:
            click.echo(f"  {output}_bowtie_pseudogene_raw.txt")
        if result.bowtie_genome_raw is not None:
            click.echo(f"  {output}_bowtie_genome_raw.txt")
        click.echo(f"\nProbes:")
        click.echo(format_probes_table(result))


@main.command()
@click.argument('input_file', type=click.Path(exists=True))
@click.option(
    '-p', '--pairs', 'n_pairs',
    default=30,
    type=int,
    help='Number of probe pairs to design (default: 30)'
)
@click.option(
    '-a', '--amplifier',
    default='B1',
    type=click.Choice(['B1', 'B2', 'B3', 'B4', 'B5', 'B7', 'B9', 'B10', 'B11', 'B13', 'B14', 'B15', 'B17']),
    help='HCR amplifier (default: B1)'
)
@click.option(
    '-g', '--target-gibbs',
    default=-31.0,
    type=float,
    help='Target ΔG per 25-nt half in kcal/mol (default: -31.0)'
)
@click.option(
    '--allowable-gibbs',
    default='-35,-27',
    type=str,
    help='Strict ΔG range as min,max (default: -35,-27)'
)
@click.option(
    '--asymmetric-gibbs',
    is_flag=True,
    default=False,
    help='Enable asymmetric ΔG leniency (one half strict, one lenient)'
)
@click.option(
    '--lenient-gibbs-min',
    default=-42.0,
    type=float,
    help='Floor ΔG for lenient half (default: -42.0, only with --asymmetric-gibbs)'
)
@click.option(
    '--asymmetric-bowtie',
    is_flag=True,
    default=False,
    help='Enable asymmetric bowtie filtering (at least one half clean)'
)
@click.option(
    '--pair-spacing',
    default=3,
    type=int,
    help='Minimum gap between consecutive 52-nt pair blocks (default: 3)'
)
@click.option(
    '-s', '--species',
    default='human',
    type=click.Choice(['human', 'mouse', 'elegans', 'drosophila', 'rat']),
    help='Species for masking databases (default: human)'
)
@click.option(
    '--pseudogene-mask/--no-pseudogene-mask',
    default=False,
    help='Mask pseudogene alignments (default: off)'
)
@click.option(
    '--genome-mask/--no-genome-mask',
    default=False,
    help='Mask genome alignments (default: off)'
)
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
@click.option(
    '--index-dir',
    default=None,
    type=click.Path(exists=True, file_okay=False),
    help='Directory containing bowtie indexes'
)
@click.option(
    '--repeatmask-file',
    default=None,
    type=click.Path(exists=True),
    help='FASTA file with N\'s marking repeat regions'
)
@click.option(
    '--hp-threshold',
    default=5,
    type=click.IntRange(3, 10),
    help='Homopolymer run threshold (default: 5)'
)
@click.option(
    '--di-threshold',
    default=3,
    type=click.IntRange(3, 10),
    help='Dinucleotide repeat threshold (default: 3)'
)
@click.option(
    '--resolve-spacer',
    default=None,
    type=str,
    help='Resolve WW spacer to explicit bases (e.g. AA, TT). Default: output WW as IUPAC'
)
@click.option(
    '-o', '--output',
    default=None,
    type=str,
    help='Output file prefix (default: derived from input filename)'
)
@click.option(
    '--save-bowtie-raw',
    is_flag=True,
    default=False,
    help='Save raw bowtie alignment output'
)
@click.option(
    '--quiet', '-q',
    is_flag=True,
    help='Hide the run summary in the terminal'
)
def hcrdesign(
    input_file: str,
    n_pairs: int,
    amplifier: str,
    target_gibbs: float,
    allowable_gibbs: str,
    asymmetric_gibbs: bool,
    lenient_gibbs_min: float,
    asymmetric_bowtie: bool,
    pair_spacing: int,
    species: str,
    pseudogene_mask: bool,
    genome_mask: bool,
    genome_count_all: bool,
    genome_thresholds: Optional[str],
    index_dir: str,
    repeatmask_file: str,
    hp_threshold: int,
    di_threshold: int,
    resolve_spacer: str,
    output: str,
    save_bowtie_raw: bool,
    quiet: bool,
):
    """Design HCR split-initiator probe pairs for a target sequence.

    INPUT_FILE is a FASTA file containing the target sequence.

    Each probe pair consists of two 25-nt probes (P1+P2) separated by a
    2-nt gap on the target, with half-initiator sequences for HCR signal
    amplification.

    Examples:

        probedesign hcrdesign input.fa --pairs 20 --amplifier B1

        probedesign hcrdesign input.fa -p 25 -a B2 --asymmetric-gibbs

        probedesign hcrdesign input.fa -p 30 -a B9 --resolve-spacer AA
    """
    # Validate the genome-mask options first, so a bad combination fails
    # before anything slow (RepeatMasker, bowtie) runs
    parsed_genome_thresholds = _parse_genome_mask_options(
        genome_mask, genome_count_all, genome_thresholds
    )

    from .hcr import design_hcr_probes
    from .hcr_output import write_hcr_output_files, format_hcr_oligos

    # Parse allowable Gibbs range
    try:
        min_gibbs, max_gibbs = map(float, allowable_gibbs.split(','))
    except ValueError:
        raise click.BadParameter(
            f"Invalid format for --allowable-gibbs: {allowable_gibbs}. "
            "Expected format: min,max (e.g., -35,-27)"
        )

    # Determine output prefix
    if output is None:
        output = Path(input_file).stem

    if not quiet:
        click.echo(f"Designing HCR probe pairs for {input_file}...")
        click.echo(f"  Amplifier: {amplifier}, Pairs: {n_pairs}, Spacing: {pair_spacing}")
        if asymmetric_gibbs:
            click.echo(f"  Asymmetric ΔG: lenient floor = {lenient_gibbs_min}")
        if asymmetric_bowtie:
            click.echo(f"  Asymmetric bowtie: enabled")

    result = design_hcr_probes(
        input_file=input_file,
        n_pairs=n_pairs,
        amplifier=amplifier,
        target_gibbs=target_gibbs,
        strict_range=(min_gibbs, max_gibbs),
        asymmetric_gibbs=asymmetric_gibbs,
        lenient_gibbs_min=lenient_gibbs_min,
        asymmetric_bowtie=asymmetric_bowtie,
        pair_spacing=pair_spacing,
        species=species,
        pseudogene_mask=pseudogene_mask,
        genome_mask=genome_mask,
        index_dir=index_dir,
        repeatmask_file=repeatmask_file,
        hp_threshold=hp_threshold,
        di_threshold=di_threshold,
        resolve_spacer=resolve_spacer,
        output_name=Path(output).name,  # -o may include a directory; names don't
        save_bowtie_raw=save_bowtie_raw,
        genome_count_all=genome_count_all,
        genome_thresholds=parsed_genome_thresholds,
    )

    if not result.pairs:
        click.echo("ERROR: Could not find any valid HCR probe pairs.", err=True)
        raise SystemExit(1)

    # Write output files
    write_hcr_output_files(result, output)

    # Print summary
    if not quiet:
        click.echo(f"\nFound {len(result.pairs)} HCR probe pairs (score: {result.score:.4f})")
        click.echo(f"\nOutput files:")
        click.echo(f"  {output}_HCR_oligos.txt")
        click.echo(f"  {output}_HCR_seq.txt")
        click.echo(f"  {output}_HCR_hits.txt")
        # Same conditions as write_hcr_output_files()
        if result.bowtie_pseudogene_raw is not None:
            click.echo(f"  {output}_HCR_bowtie_pseudogene_raw.txt")
        if result.bowtie_genome_raw is not None:
            click.echo(f"  {output}_HCR_bowtie_genome_raw.txt")
        click.echo(f"\nProbe pairs:")
        click.echo(format_hcr_oligos(result))


@main.command()
@click.argument('input_file', type=click.Path(exists=True))
@click.option(
    '-l', '--oligo-length',
    default=20,
    type=click.IntRange(5, 100),
    help='Length of oligonucleotide to analyze (default: 20; use 25 for HCR halves)'
)
@click.option(
    '-g', '--target-gibbs',
    default=-23.0,
    type=float,
    help='Target Gibbs free energy in kcal/mol, drawn on the plot (default: -23)'
)
@click.option(
    '--allowable-gibbs',
    default='-26,-20',
    type=str,
    help='Allowable Gibbs FE range as min,max (default: -26,-20)'
)
@click.option(
    '--width',
    default=None,
    type=click.IntRange(20, 1000),
    help='Plot width in characters (default: terminal width)'
)
@click.option(
    '--height',
    default=20,
    type=click.IntRange(5, 200),
    help='Plot height in rows (default: 20)'
)
@click.option(
    '--no-plot',
    is_flag=True,
    help='Print the summary statistics only'
)
def analyze(input_file: str, oligo_length: int, target_gibbs: float,
            allowable_gibbs: str, width: Optional[int], height: int,
            no_plot: bool):
    """Show the ΔG profile of a sequence before designing probes.

    Prints summary statistics of the RNA-DNA ΔG of every oligo start
    position, how many fall inside the allowable range, and a plot of ΔG
    against start position.

    \b
    Examples:
        probedesign analyze input.fa
        probedesign analyze input.fa -l 25 -g -31 --allowable-gibbs -35,-27
    """
    import shutil
    from .analyze import format_summary, gibbs_profile, render_plot, summarize
    from .fasta import read_fasta, sequences_to_single_string
    from .sequence import clean_sequence

    try:
        min_gibbs, max_gibbs = map(float, allowable_gibbs.split(','))
    except ValueError:
        raise click.BadParameter(
            f"use min,max (e.g. -26,-20), got {allowable_gibbs!r}",
            param_hint='--allowable-gibbs',
        )
    if min_gibbs > max_gibbs:
        min_gibbs, max_gibbs = max_gibbs, min_gibbs
    allowable = (min_gibbs, max_gibbs)

    headers, seqs = read_fasta(input_file)
    seq = clean_sequence(sequences_to_single_string(seqs))

    click.echo(f"Input: {Path(input_file).name}")
    click.echo(f"Sequence length: {len(seq)}")
    click.echo(f"Oligo length: {oligo_length}")
    if len(seq) < oligo_length:
        raise click.ClickException(
            f"sequence ({len(seq)} nt) is shorter than the oligo length"
        )

    values = gibbs_profile(seq, oligo_length)
    click.echo()
    click.echo(format_summary(summarize(values, allowable), allowable))

    if not no_plot:
        if width is None:
            width = shutil.get_terminal_size((100, 24)).columns
        click.echo()
        click.echo(render_plot(values, allowable, target_gibbs,
                               width=width, height=height))


@main.command()
@click.argument(
    'oligo_files', nargs=-1, required=True,
    type=click.Path(exists=True, dir_okay=False),
)
@click.option(
    '-o', '--output-dir',
    default='.',
    type=click.Path(file_okay=False),
    help='Directory for the plate file (default: current directory)'
)
@click.option(
    '--min-oligos',
    default=24,
    type=click.IntRange(0, 96),
    help='IDT minimum oligos per plate: 24 for standard 96-well plates, '
         '48 for HOTPlates (default: 24)'
)
def idtplate(oligo_files, output_dir: str, min_oligos: int):
    """Build an IDT 96-well plate order file (.xlsx) from oligo files.

    OLIGO_FILES are _oligos.txt / _HCR_oligos.txt files, or batch-result .zip
    files, in plate order. Each probe set starts on a new column and stays on
    one plate; each plate is a worksheet named after its genes.
    """
    from .idt import build_plates, plate_filename, read_oligo_sets, write_plates_xlsx

    sets = []
    for path in oligo_files:
        try:
            sets.extend(read_oligo_sets(Path(path).name, Path(path).read_bytes()))
        except ValueError as e:
            raise click.ClickException(str(e))

    plates, warnings = build_plates(sets, min_oligos=min_oligos)
    out_path = Path(output_dir) / plate_filename(plates)
    try:
        data = write_plates_xlsx(plates)
    except ImportError as e:
        raise click.ClickException(str(e))
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_bytes(data)

    for plate in plates:
        sets_desc = ", ".join(f"{s.name} ({len(s.oligos)})" for s in plate.sets)
        click.echo(f"Plate '{plate.sheet_name}': {len(plate.wells)} oligos - {sets_desc}")
    for w in warnings:
        click.echo(f"Warning: {w}", err=True)
    click.echo(f"Wrote {out_path}")


if __name__ == '__main__':
    main()
