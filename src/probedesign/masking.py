"""Sequence masking using bowtie alignment and RepeatMasker.

This module provides functions to mask regions of a sequence that align to:
- Pseudogene databases (to avoid cross-hybridization)
- Genome databases (to avoid repetitive regions)
- Repeat regions (using RepeatMasker)

The masking logic mirrors the MATLAB findprobesLocal.m implementation.
"""

import functools
import hashlib
import os
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import List, Optional, Tuple

# Default index directory (can be overridden)
DEFAULT_INDEX_DIR = Path(__file__).parent.parent.parent / "bowtie_indexes"

# Bowtie index basenames per species
PSEUDOGENE_INDEXES = {
    "human": "humanPseudo",
    "mouse": "mousePseudo",
    "elegans": "celegansPseudo",
    "drosophila": "drosophilaPseudo",
    "rat": "ratPseudo",
}

GENOME_INDEXES = {
    "human": "GCA_000001405.15_GRCh38_no_alt_analysis_set",
    "mouse": "mm10",
    "elegans": "celegans",
    "drosophila": "drosophila",
    "rat": "rat",
    "cow": "cow",
}

# Assemblies behind the genome indices that setup_all.sh installs. setup_all.sh
# renames BDGP6 to "drosophila", so index_fingerprint() is the real check.
GENOME_ASSEMBLIES = {
    "human": "GRCh38 no-alt analysis set",
    "mouse": "GRCm38 (mm10)",
    "drosophila": "BDGP6 (setup_all.sh download)",
}

# Genome mask n-mer tiers and their hit thresholds (mask where hits > threshold).
# Legacy mode (-k 1, column 7 + 1) counts copies on the assembly's + strand and
# always uses the legacy thresholds; count-all mode counts alignment lines on
# both strands, so its defaults are 2x legacy.
GENOME_MASK_MERS: Tuple[int, int, int] = (12, 14, 16)
LEGACY_GENOME_THRESHOLDS: Tuple[int, int, int] = (4000, 500, 20)
COUNT_ALL_GENOME_THRESHOLDS: Tuple[int, int, int] = (8000, 1000, 40)
MAX_GENOME_THRESHOLD: int = 100_000


def validate_genome_mask_options(
    count_all: bool = False,
    thresholds: Optional[Tuple[int, int, int]] = None,
    genome_mask_enabled: bool = True,
) -> Tuple[int, int, int]:
    """Validate genome-mask counting options and return effective (t12, t14, t16).

    Raises:
        ValueError: custom thresholds without count_all, count_all without
            genome masking, or thresholds that are not an ordered list/tuple
            of three ints in 0..MAX_GENOME_THRESHOLD.
    """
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


def genome_mask_label(count_all: bool, thresholds: Tuple[int, int, int]) -> str:
    """Label for the genome-mask progress line printed by the design functions."""
    if count_all:
        return "Genome masking (count-all, >{}/{}/{})".format(*thresholds)
    return "Genome masking"


class BowtieError(subprocess.CalledProcessError):
    """bowtie exited non-zero, e.g. because the index is missing or incomplete."""

    def __init__(self, returncode, cmd, database, output=None, stderr=None):
        super().__init__(returncode, cmd, output=output, stderr=stderr)
        self.database = database

    def __str__(self):
        # Name the index, not its path: this text ends up in output headers
        if self.returncode < 0:
            how = f"crashed (signal {-self.returncode})"
        else:
            how = f"exited with status {self.returncode}"
        return f"bowtie {how} on index '{self.database}' (missing or incomplete index?)"


def has_homopolymer(subseq: str, threshold: int = 4) -> bool:
    """Return True if subseq contains a single-nucleotide run >= threshold.

    Only counts runs of a/c/g/t. Characters like '>', 'n' break runs.
    """
    if threshold < 1 or len(subseq) < threshold:
        return False
    count = 1
    for i in range(1, len(subseq)):
        if subseq[i] in 'acgt' and subseq[i] == subseq[i - 1]:
            count += 1
            if count >= threshold:
                return True
        else:
            count = 1
    return False


def has_dinucleotide_repeat(subseq: str, threshold: int = 3) -> bool:
    """Return True if subseq contains any dinucleotide motif repeated >= threshold times.

    Checks all 12 ordered dinucleotide pairs (AT, TA, AC, CA, AG, GA,
    TC, CT, TG, GT, GC, CG). Only considers a/c/g/t characters.

    A threshold of 3 means the 2-nt motif appears 3+ times consecutively
    (i.e. 6+ nucleotides, e.g. ATATAT).
    """
    min_span = threshold * 2
    if len(subseq) < min_span:
        return False

    for i in range(len(subseq) - 1):
        a, b = subseq[i], subseq[i + 1]
        if a not in 'acgt' or b not in 'acgt' or a == b:
            continue
        count = 1
        j = i + 2
        while j + 1 < len(subseq) and subseq[j] == a and subseq[j + 1] == b:
            count += 1
            j += 2
        if count >= threshold:
            return True
    return False


def find_bowtie() -> str:
    """Find the bowtie executable.

    Searches in order:
    1. PATH (e.g. the conda/mamba environment)
    2. /usr/bin/bowtie
    3. BOWTIEHOME environment variable
    4. ~/bowtie/bowtie

    Returns:
        Path to bowtie executable

    Raises:
        FileNotFoundError: If bowtie cannot be found
    """
    # Check if in PATH (e.g., conda environment)
    on_path = shutil.which("bowtie")
    if on_path:
        return on_path

    # Check common locations
    locations = [
        "/usr/bin/bowtie",
        os.path.expandvars("$BOWTIEHOME/bowtie"),
        os.path.expanduser("~/bowtie/bowtie"),
    ]

    for loc in locations:
        if os.path.isfile(loc) and os.access(loc, os.X_OK):
            return loc

    raise FileNotFoundError(
        "Could not find bowtie executable. "
        "Please install bowtie and ensure it is in your PATH, "
        "or set the BOWTIEHOME environment variable."
    )


def bowtie_version() -> Optional[str]:
    """Return the bowtie version string (e.g. '1.3.1'), or None if unavailable."""
    try:
        return _bowtie_version_at(find_bowtie())
    except FileNotFoundError:
        return None


@functools.lru_cache(maxsize=None)
def _bowtie_version_at(bowtie_path: str) -> Optional[str]:
    try:
        result = subprocess.run(
            [bowtie_path, "--version"],
            capture_output=True, text=True, check=True, timeout=10,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    first_line = result.stdout.splitlines()[0] if result.stdout else ""
    return first_line.rsplit("version", 1)[-1].strip() or None


def index_fingerprint(index_dir: Optional[Path], database: str) -> Optional[str]:
    """Short SHA-256 of an index's small .3 file, to tell index builds apart.

    The .3 file (a few KB) holds the reference layout, so two indices built
    from the same reference share it. Returns the first 12 hex digits, or
    None if neither <database>.3.ebwt nor <database>.3.bt2 exists or is readable.
    """
    index_dir = Path(index_dir) if index_dir else DEFAULT_INDEX_DIR
    for ext in ("ebwt", "bt2"):
        path = index_dir / f"{database}.3.{ext}"
        if path.is_file():
            try:
                return hashlib.sha256(path.read_bytes()).hexdigest()[:12]
            except OSError:
                return None
    return None


def sequence_to_nmers(seq: str, mer_length: int) -> str:
    """Convert a sequence to FASTA-formatted n-mer substrings.

    Each n-mer is given a numeric ID corresponding to its start position.
    N-mers containing a '>' junction marker are skipped, as in legacy
    DesignServer ``to_substrings``. Bowtie would cut such a read at the '>'
    and align the short prefix (down to 1 nt), giving spurious hits that
    mask real sequence on both sides of the junction.

    Args:
        seq: Input sequence (lowercase)
        mer_length: Length of each substring

    Returns:
        FASTA-formatted string with each n-mer as a separate entry, every
        line newline-terminated ("" if there are no n-mers)
    """
    lines = []
    for i in range(len(seq) - mer_length + 1):
        nmer = seq[i:i + mer_length]
        if ">" in nmer:
            continue
        lines.append(f">{i}")
        lines.append(nmer)
    # Terminate the last read too, as legacy to_substrings did: without the
    # final newline bowtie 1.3.1 drops the read's last base and aligns an
    # (n-1)-mer
    return "".join(line + "\n" for line in lines)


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
    """Run bowtie alignment and return hit counts per position.

    Args:
        seq: Input sequence (lowercase)
        mer_length: Length of n-mers to align
        database: Name of the bowtie index (e.g., 'humanPseudo', 'human')
        index_dir: Directory containing bowtie indexes
        mismatches: Number of allowed mismatches (default 0)
        max_hits: Maximum alignments to report per read (bowtie -k, default 1)
        count_all: If False (legacy), a position's count is column 7 + 1 of
            its reported line(s); with max_hits=1 that is the number of copies
            on the assembly's + strand (or - strand if no + alignment exists).
            If True, count one per reported alignment line (both strands),
            so counts are capped at max_hits.
        collect_raw: If False, return "" as raw_output instead of holding the
            whole bowtie output in memory.

    Returns:
        Tuple of (hits, raw_output) where hits is a list of hit counts
        per position and raw_output is the raw bowtie alignment text

    Raises:
        BowtieError: bowtie exited non-zero (e.g. missing index)
    """
    if index_dir is None:
        index_dir = DEFAULT_INDEX_DIR

    # Initialize hit counts
    num_positions = len(seq) - mer_length + 1
    hits = [0] * len(seq)

    if num_positions <= 0:
        return hits, ""

    # Generate n-mer FASTA
    nmers_fasta = sequence_to_nmers(seq, mer_length)

    # Find bowtie
    bowtie_path = find_bowtie()

    # Build index path
    index_path = index_dir / database

    # Run bowtie
    # -f: input is FASTA
    # -v: allowed mismatches
    # -k: max alignments to report
    # --quiet: suppress verbose output
    cmd = [
        bowtie_path,
        "-f",
        "-v", str(mismatches),
        "-k", str(max_hits),
        "--quiet",
        str(index_path),
        "-"  # read from stdin
    ]

    # stdout goes to a temp file, not a pipe: with large -k the output can be
    # tens of MB, and a file lets subprocess.run() feed stdin and drain stderr
    # without any pipe-buffer deadlock
    with tempfile.TemporaryFile(mode="w+") as tmp_stdout:
        try:
            result = subprocess.run(
                cmd,
                input=nmers_fasta,
                stdout=tmp_stdout,
                stderr=subprocess.PIPE,
                text=True,
                check=False,  # Don't raise on non-zero exit (no alignments is OK)
            )
        except FileNotFoundError as e:
            raise FileNotFoundError(f"Bowtie not found: {e}")

        # No alignments still exits 0; non-zero means bowtie itself failed (e.g.
        # missing index), which would otherwise look like a clean zero-hit run.
        # output=None: stdout is in the temp file and may be large
        if result.returncode != 0:
            raise BowtieError(
                result.returncode, cmd, database,
                output=None, stderr=result.stderr,
            )

        # Parse bowtie output
        # Default output format: read_name, strand, ref_name, offset, seq, qual, num_other_alignments, mismatches
        tmp_stdout.seek(0)
        for line in tmp_stdout:
            line = line.rstrip("\n")
            if not line:
                continue
            cols = line.split("\t")
            if len(cols) >= 7:
                try:
                    position = int(cols[0])  # Read name is the position
                    if count_all:
                        int(cols[6])  # same guard as legacy: skip malformed lines
                        hits[position] += 1  # one per alignment line, both strands
                    else:
                        num_other = int(cols[6])  # Number of other alignments
                        hits[position] = num_other + 1  # Copies on this line's strand (col 7 + 1), not the total over both strands
                except (ValueError, IndexError):
                    continue

        if collect_raw:
            tmp_stdout.seek(0)
            raw_output = tmp_stdout.read()
        else:
            raw_output = ""

    return hits, raw_output


def hits_to_mask(
    hits: List[int],
    mer_length: int,
    threshold: int = 0,
) -> List[int]:
    """Convert hit counts to a binary mask.

    Positions where hits > threshold are marked as 1, and the mask is
    extended to cover the full mer_length from each hit position.

    Args:
        hits: Hit counts per position
        mer_length: Length of the n-mers used for alignment
        threshold: Minimum hits to trigger masking (default 0 = any hit)

    Returns:
        Binary mask (0 or 1 for each position)
    """
    mask = [0] * len(hits)

    for i, hit_count in enumerate(hits):
        if hit_count > threshold:
            # Extend mask to cover the full mer
            for j in range(i, min(i + mer_length, len(mask))):
                mask[j] = 1

    return mask


def remove_short_runs(
    mask: List[int],
    min_length: int = 20,
    tolerance: int = 2,
) -> List[int]:
    """Remove short masked runs from a mask.

    Keeps only runs of masked positions that are at least (min_length - tolerance)
    long. This helps avoid masking very short regions that are likely spurious.

    Args:
        mask: Binary mask
        min_length: Minimum run length to keep (default 20)
        tolerance: Allow this many gaps in the run (default 2)

    Returns:
        Filtered mask
    """
    out = [0] * len(mask)

    for i in range(len(mask)):
        if mask[i] == 1:
            # Check if this starts a sufficiently long run
            end = min(i + min_length, len(mask))
            window = mask[i:end]
            if sum(window) >= min_length - tolerance:
                # Keep this run
                for j in range(i, end):
                    if j < len(mask):
                        out[j] = mask[j]

    return out


def pseudogene_mask(
    seq: str,
    species: str = "human",
    index_dir: Optional[Path] = None,
) -> Tuple[List[int], List[int], str]:
    """Create a mask for regions that align to pseudogenes.

    Uses 16-mer alignment with threshold of 0 (any hit triggers masking).
    Short runs (<18bp) are removed to avoid spurious masking.

    Args:
        seq: Input sequence (lowercase)
        species: Species for pseudogene database ('human', 'mouse', etc.)
        index_dir: Directory containing bowtie indexes

    Returns:
        Tuple of (mask, hits, raw_bowtie_output) where mask is a binary mask
        (1 = masked, 0 = unmasked), hits is the per-position hit count array,
        and raw_bowtie_output is the raw bowtie alignment text
    """
    db = PSEUDOGENE_INDEXES.get(species.lower())
    if not db:
        raise ValueError(f"Unknown species: {species}. Valid options: {list(PSEUDOGENE_INDEXES)}")

    # Run bowtie with 16-mers
    hits, raw_text = run_bowtie(seq, mer_length=16, database=db, index_dir=index_dir)

    # Convert to mask (threshold=0 means any hit)
    mask = hits_to_mask(hits, mer_length=16, threshold=0)

    # Remove short runs
    mask = remove_short_runs(mask, min_length=20, tolerance=2)

    return mask, hits, raw_text


def genome_mask(
    seq: str,
    species: str = "human",
    index_dir: Optional[Path] = None,
    count_all: bool = False,
    thresholds: Optional[Tuple[int, int, int]] = None,
    collect_raw: bool = True,
) -> Tuple[List[int], dict, str]:
    """Create a mask for regions that align to multiple genomic locations.

    Aligns 12-, 14- and 16-mers and masks n-mers with more hits than the
    tier's threshold. Two counting modes:

    - legacy (default): bowtie -k 1, count = column 7 + 1, i.e. copies on the
      assembly's + strand (or - if none on +). Thresholds are fixed at
      4000 / 500 / 20 (LEGACY_GENOME_THRESHOLDS).
    - count-all: bowtie -k threshold+1, one count per alignment line on both
      strands (capped at threshold + 1). Thresholds default to
      8000 / 1000 / 40 (COUNT_ALL_GENOME_THRESHOLDS) and may be customised.

    Args:
        seq: Input sequence (lowercase)
        species: Species for genome database ('human', 'mouse', etc.)
        index_dir: Directory containing bowtie indexes
        count_all: Use count-all mode instead of legacy
        thresholds: Custom (t12, t14, t16); count-all mode only
        collect_raw: Build the combined raw bowtie text (else return "")

    Returns:
        Tuple of (mask, hits_dict, raw_bowtie_output) where mask is a binary
        mask (1 = masked, 0 = unmasked), hits_dict contains per-position hit
        counts for each tier {"12mer":[], "14mer":[], "16mer":[]}, and
        raw_bowtie_output is the combined raw bowtie alignment text

    Raises:
        ValueError: unknown species or invalid count_all/thresholds
        BowtieError: bowtie failed in any tier (no partial result is returned)
    """
    db = GENOME_INDEXES.get(species.lower())
    if not db:
        raise ValueError(f"Unknown species: {species}. Valid options: {list(GENOME_INDEXES)}")
    tier_thresholds = validate_genome_mask_options(count_all, thresholds)
    mode = "all" if count_all else "legacy"

    combined = [0] * len(seq)
    hits_dict = {}
    sections = []
    for mer, thr in zip(GENOME_MASK_MERS, tier_thresholds):
        k = (thr + 1) if count_all else 1
        hits, raw = run_bowtie(
            seq, mer_length=mer, database=db, index_dir=index_dir,
            max_hits=k, count_all=count_all, collect_raw=collect_raw,
        )
        mask = hits_to_mask(hits, mer_length=mer, threshold=thr)
        # Combine masks (OR)
        for i, v in enumerate(mask):
            if v:
                combined[i] = 1
        hits_dict[f"{mer}mer"] = hits
        if collect_raw:
            if sections:
                sections.append("")
            sections.append(f"=== {mer}-mer alignment (mode={mode}, k={k}, threshold={thr}) ===")
            sections.append(raw)

    combined_raw = "\n".join(sections) if collect_raw else ""
    return combined, hits_dict, combined_raw


def mask_to_badness(
    mask: List[int],
    oligo_length: int,
) -> List[float]:
    """Convert a mask to badness scores for probe design.

    An oligo that overlaps any masked position gets infinite badness.

    Args:
        mask: Binary mask (1 = masked)
        oligo_length: Length of oligonucleotides

    Returns:
        List of badness scores (0 or inf) for each oligo start position
    """
    num_oligos = len(mask) - oligo_length + 1
    badness = [0.0] * num_oligos

    for i in range(num_oligos):
        # Check if any position in this oligo is masked
        if any(mask[i:i + oligo_length]):
            badness[i] = float('inf')

    return badness


def mask_to_badness_mixed(
    mask: List[int],
    min_len: int,
    max_len: int,
) -> List[List[float]]:
    """Convert a mask to 2D badness scores for mixed-length probe design.

    For each position and each candidate probe length, checks whether the
    probe would overlap any masked position. If so, that (position, length)
    pair gets infinite badness.

    Args:
        mask: Binary mask (1 = masked)
        min_len: Minimum probe length
        max_len: Maximum probe length

    Returns:
        2D list: badness[pos][len_idx] where len_idx = L - min_len.
        Length of outer list = len(mask) - min_len + 1.
        Length of inner list = max_len - min_len + 1.
    """
    max_goodlen = len(mask) - min_len + 1
    n_lengths = max_len - min_len + 1
    badness = []

    for i in range(max_goodlen):
        row = [0.0] * n_lengths
        for L_idx in range(n_lengths):
            L = min_len + L_idx
            if i + L > len(mask):
                row[L_idx] = float('inf')
            elif any(mask[i:i + L]):
                row[L_idx] = float('inf')
        badness.append(row)

    return badness


def create_full_mask(
    seq: str,
    species: str = "human",
    pseudogene: bool = True,
    genome: bool = True,
    index_dir: Optional[Path] = None,
) -> Tuple[List[int], List[str]]:
    """Create a combined mask from all masking sources.

    Args:
        seq: Input sequence (lowercase)
        species: Species for databases
        pseudogene: Whether to use pseudogene masking
        genome: Whether to use genome masking
        index_dir: Directory containing bowtie indexes

    Returns:
        Tuple of (combined_mask, mask_strings) where mask_strings contains
        visualization strings for each mask type
    """
    combined = [0] * len(seq)
    mask_strings = []

    if pseudogene:
        try:
            pmask, _, _ = pseudogene_mask(seq, species, index_dir)
            for i, v in enumerate(pmask):
                combined[i] += v
            # Create visualization string
            pstr = "".join("P" if pmask[i] else seq[i] for i in range(len(seq)))
            mask_strings.append(pstr)
        except (FileNotFoundError, subprocess.CalledProcessError) as e:
            print(f"Warning: Pseudogene masking failed: {e}")

    if genome:
        try:
            gmask, _, _ = genome_mask(seq, species, index_dir)
            for i, v in enumerate(gmask):
                combined[i] += v
            # Create visualization string
            gstr = "".join("B" if gmask[i] else seq[i] for i in range(len(seq)))
            mask_strings.append(gstr)
        except (FileNotFoundError, subprocess.CalledProcessError) as e:
            print(f"Warning: Genome masking failed: {e}")

    return combined, mask_strings


def find_repeatmasker() -> str:
    """Find the RepeatMasker executable.

    Searches in order:
    1. Standard conda/mamba location
    2. System PATH

    Returns:
        Path to RepeatMasker executable

    Raises:
        FileNotFoundError: If RepeatMasker cannot be found
    """
    # Check standard conda location first
    conda_path = Path("/opt/homebrew/Caskroom/miniforge/base/share/RepeatMasker/RepeatMasker")
    if conda_path.exists():
        return str(conda_path)

    # Check in PATH using which
    try:
        result = subprocess.run(
            ["which", "RepeatMasker"],
            capture_output=True,
            text=True,
            check=True
        )
        return result.stdout.strip()
    except subprocess.CalledProcessError:
        pass

    # Check common locations
    locations = [
        "/usr/local/bin/RepeatMasker",
        os.path.expanduser("~/RepeatMasker/RepeatMasker"),
    ]

    for loc in locations:
        if os.path.exists(loc):
            return loc

    raise FileNotFoundError(
        "Could not find RepeatMasker executable. "
        "Install with: mamba install -c bioconda -c conda-forge repeatmasker"
    )


def run_repeatmasker(
    fasta_path: Path,
    species: str = "human",
    output_dir: Optional[Path] = None,
) -> Path:
    """Run RepeatMasker on input FASTA and return path to masked file.

    RepeatMasker outputs a .masked file with repeat regions replaced by N's,
    which matches the format expected by probedesign's --repeatmask-file option.

    Args:
        fasta_path: Path to input FASTA file
        species: Species for repeat library (default: human)
        output_dir: Directory for output files (default: temp directory)

    Returns:
        Path to masked FASTA file (input.fa.masked)

    Raises:
        FileNotFoundError: If RepeatMasker is not installed
        RuntimeError: If RepeatMasker fails to run
    """
    fasta_path = Path(fasta_path)

    # Find RepeatMasker
    repeatmasker_path = find_repeatmasker()

    # Create output directory if not specified
    if output_dir is None:
        output_dir = Path(tempfile.mkdtemp(prefix="repeatmasker_"))
    else:
        output_dir = Path(output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)

    # Get conda base path to set Python environment
    conda_bin = Path(repeatmasker_path).parent.parent.parent / "bin"

    # Build command
    # -species: specify species for repeat library
    # -dir: output directory
    # -xsmall: mask repeats with N's (soft masking produces lowercase, but
    #          the default without -xsmall is hard masking with N's which is what we want)
    cmd = [
        repeatmasker_path,
        "-species", species,
        "-dir", str(output_dir),
        str(fasta_path)
    ]

    # Set up environment with conda Python in PATH
    env = os.environ.copy()
    if conda_bin.exists():
        env["PATH"] = str(conda_bin) + ":" + env.get("PATH", "")

    try:
        result = subprocess.run(
            cmd,
            capture_output=True,
            text=True,
            check=False,
            env=env
        )

        if result.returncode != 0:
            # Check for specific error about missing partition
            if "partition" in result.stderr.lower() and "absent" in result.stderr.lower():
                raise RuntimeError(
                    f"RepeatMasker database partition for species '{species}' is not installed.\n"
                    "Please download the required Dfam partition. See docs/references/repeatmasker.md for instructions."
                )
            raise RuntimeError(
                f"RepeatMasker failed with exit code {result.returncode}:\n"
                f"stdout: {result.stdout}\n"
                f"stderr: {result.stderr}"
            )

    except FileNotFoundError as e:
        raise FileNotFoundError(f"RepeatMasker not found: {e}")

    # Find the output masked file
    masked_file = output_dir / f"{fasta_path.name}.masked"

    if not masked_file.exists():
        # RepeatMasker may not create .masked if no repeats found
        # In this case, copy the original file
        shutil.copy(fasta_path, masked_file)

    return masked_file


def repeatmasker_mask_to_sequence(
    original_seq: str,
    masked_fasta_path: Path,
) -> List[int]:
    """Convert RepeatMasker output to a binary mask.

    Compares the masked FASTA (with N's) to the original sequence
    to create a binary mask where 1 = repeat region.

    Args:
        original_seq: Original sequence (lowercase)
        masked_fasta_path: Path to RepeatMasker output (.masked file)

    Returns:
        Binary mask (1 = repeat, 0 = non-repeat)
    """
    from .fasta import read_fasta, sequences_to_single_string
    from .sequence import clean_sequence

    # Read masked sequence
    _, masked_seqs = read_fasta(str(masked_fasta_path))
    masked_seq = clean_sequence(sequences_to_single_string(masked_seqs))

    # Create mask by comparing sequences
    # N's in the masked sequence indicate repeats
    mask = []
    for i in range(len(original_seq)):
        if i < len(masked_seq) and masked_seq[i].upper() == 'N':
            mask.append(1)
        else:
            mask.append(0)

    return mask
