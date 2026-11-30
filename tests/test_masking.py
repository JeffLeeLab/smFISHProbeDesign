"""Tests for bowtie n-mer generation in masking.py.

The bowtie test builds a tiny index in tmp_path, so it needs only bowtie and
bowtie-build (skipped if missing), not the species indices.
"""

import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

_repo_root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(_repo_root / "src"))

from probedesign.fasta import sequences_to_single_string
from probedesign.masking import run_bowtie, sequence_to_nmers


def _nmer_ids(fasta_text):
    return [int(line[1:]) for line in fasta_text.splitlines() if line.startswith(">")]


def test_nmers_skip_junction_marker():
    seq = sequences_to_single_string(["acgtacgt", "ggccggcc"])  # '>acgtacgt>ggccggcc'
    fasta = sequence_to_nmers(seq, 4)
    reads = [line for line in fasta.splitlines() if not line.startswith(">")]

    assert all(">" not in r for r in reads)
    # IDs stay the start position in the joined string
    assert _nmer_ids(fasta) == [i for i in range(len(seq) - 3) if ">" not in seq[i:i + 4]]
    assert _nmer_ids(fasta)[0] == 1 and 9 not in _nmer_ids(fasta)


def test_nmers_end_with_newline():
    # Bowtie 1.3.1 drops the last base of a final read that has no newline
    fasta = sequence_to_nmers("acgtacgt", 4)
    assert fasta.endswith("acgt\n")
    assert sequence_to_nmers("acg", 4) == ""


def test_nmers_keep_n():
    # N-containing n-mers are still sent; with -v 0 bowtie never aligns them
    fasta = sequence_to_nmers("acgtnacgt", 4)
    assert "cgtn" in fasta.splitlines()


@pytest.fixture
def toy_index(tmp_path, monkeypatch):
    env_bin = str(Path(sys.executable).parent)
    monkeypatch.setenv("PATH", env_bin + os.pathsep + os.environ.get("PATH", ""))
    if shutil.which("bowtie") is None or shutil.which("bowtie-build") is None:
        pytest.skip("bowtie / bowtie-build not found on PATH")
    # Contains every base (so 1-3 nt reads would align) and one real 16-mer
    ref = "t" * 20 + "ggcatcgatcgatgca" + "t" * 20 + "acgacgacgacg" + "t" * 20
    (tmp_path / "toy.fa").write_text(f">toy\n{ref}\n")
    subprocess.run(
        ["bowtie-build", "-q", str(tmp_path / "toy.fa"), str(tmp_path / "toy")],
        check=True, capture_output=True,
    )
    return tmp_path


def test_junction_gives_no_spurious_hits(toy_index):
    entry1 = "gattacagattacagattac"  # no 16-mer in the index
    entry2 = "ggcatcgatcgatgcattcc"  # starts with the index's 16-mer
    seq = sequences_to_single_string([entry1, entry2])
    junction = seq.index(">", 1)

    hits, _ = run_bowtie(seq, mer_length=16, database="toy", index_dir=toy_index)

    # Real hit at the start of entry 2, so bowtie did run
    assert hits[junction + 1] > 0
    # No hit in entry 1 or across the junction: before the fix, n-mers
    # spanning it were cut to short reads that aligned and masked the end of
    # entry 1 and the start of entry 2
    assert not any(hits[:junction + 1])


def test_last_nmer_is_aligned_at_full_length(toy_index):
    # The last 16-mer differs from the index's 16-mer only in its final base.
    # Without a trailing newline bowtie read it as the 15-mer prefix, which
    # aligns, and reported a hit for a 16-mer that is not in the index
    seq = "acacacacac" + "ggcatcgatcgatgcg"
    hits, _ = run_bowtie(seq, mer_length=16, database="toy", index_dir=toy_index)
    assert not any(hits)

    # Positive control: the real 16-mer in last position is still found
    seq = "acacacacac" + "ggcatcgatcgatgca"
    hits, _ = run_bowtie(seq, mer_length=16, database="toy", index_dir=toy_index)
    assert hits[len(seq) - 16] == 1 and sum(hits) == 1


# ── Genome-mask counting: legacy (-k 1) vs count-all ─────────────────────────

from probedesign import masking
from probedesign.masking import (
    BowtieError,
    COUNT_ALL_GENOME_THRESHOLDS,
    LEGACY_GENOME_THRESHOLDS,
    MAX_GENOME_THRESHOLD,
    genome_mask,
    validate_genome_mask_options,
)
from probedesign.sequence import reverse_complement

# Non-palindromic 16-mer: 2 copies on the reference + strand, 3 on - (as its
# reverse complement), so legacy counts 2 and count-all counts 5
ASYM_16 = "gattcgcatagtccaa"
# Self-reverse-complementary 16-mer, present at PALINDROME_LOCI loci
PALINDROME_16 = "gaattcgcgcgaattc"
PALINDROME_LOCI = 2
# Absent from the counting reference
ABSENT_16 = "cagtcagtcagtcagt"
# Absent padding placed after every query n-mer. sequence_to_nmers() output
# has no trailing newline and bowtie 1.3.1 then drops the last base of the
# final read, so the n-mer under test must never be the last one. PAD starts
# and ends with "c" so no n-mer spanning a PAD boundary is in the reference.
PAD = "cagtcagtcagtcagc"


def _query(*nmers):
    """Each n-mer followed by PAD; returns (seq, start positions)."""
    seq, starts = "", []
    for nmer in nmers:
        starts.append(len(seq))
        seq += nmer + PAD
    return seq, starts


@pytest.fixture
def counting_index(tmp_path, monkeypatch):
    """Toy index with known + / - copy numbers, one copy per contig.

    Separate from toy_index so test_junction_gives_no_spurious_hits keeps its
    reference unchanged.
    """
    env_bin = str(Path(sys.executable).parent)
    monkeypatch.setenv("PATH", env_bin + os.pathsep + os.environ.get("PATH", ""))
    if shutil.which("bowtie") is None or shutil.which("bowtie-build") is None:
        pytest.skip("bowtie / bowtie-build not found on PATH")
    assert reverse_complement(PALINDROME_16).lower() == PALINDROME_16
    assert reverse_complement(ASYM_16).lower() != ASYM_16
    flank = "t" * 10
    copies = (
        [ASYM_16] * 2
        + [reverse_complement(ASYM_16).lower()] * 3
        + [PALINDROME_16] * PALINDROME_LOCI
    )
    fasta = "".join(f">c{i}\n{flank}{c}{flank}\n" for i, c in enumerate(copies))
    (tmp_path / "count.fa").write_text(fasta)
    subprocess.run(
        ["bowtie-build", "-q", str(tmp_path / "count.fa"), str(tmp_path / "count")],
        check=True, capture_output=True,
    )
    return tmp_path


def _bt(seq, index_dir, **kwargs):
    return run_bowtie(seq, mer_length=16, database="count", index_dir=index_dir, **kwargs)


def test_legacy_counts_plus_strand_copies(counting_index):
    seq, _ = _query(ASYM_16)
    hits, _ = _bt(seq, counting_index, max_hits=1, count_all=False)
    assert hits == [2] + [0] * (len(seq) - 1)


def test_count_all_counts_both_strands(counting_index):
    seq, _ = _query(ASYM_16)
    hits, _ = _bt(seq, counting_index, max_hits=10, count_all=True)
    assert hits == [5] + [0] * (len(seq) - 1)


def test_count_all_is_capped_at_k(counting_index):
    seq, _ = _query(ASYM_16)
    hits, _ = _bt(seq, counting_index, max_hits=4, count_all=True)
    assert hits[0] == 4


def test_collect_raw_false_gives_same_hits_and_no_text(counting_index):
    seq, _ = _query(ASYM_16, PALINDROME_16)
    hits_raw, raw = _bt(seq, counting_index, max_hits=10, count_all=True, collect_raw=True)
    hits_noraw, noraw = _bt(seq, counting_index, max_hits=10, count_all=True, collect_raw=False)
    assert hits_noraw == hits_raw
    assert noraw == ""
    # 5 + 2 * PALINDROME_LOCI alignment lines
    assert len(raw.splitlines()) == 5 + 2 * PALINDROME_LOCI


def test_legacy_raw_is_bowtie_stdout_one_line_per_aligned_nmer(counting_index):
    seq, (a, p) = _query(ASYM_16, PALINDROME_16)
    hits, raw = _bt(seq, counting_index, max_hits=1, count_all=False)
    lines = raw.splitlines()
    assert len(lines) == 2
    assert sorted(int(line.split("\t")[0]) for line in lines) == [a, p]
    assert all(len(line.split("\t")) >= 7 for line in lines)
    assert hits[a] == 2 and hits[p] == PALINDROME_LOCI


def test_unaligned_read_gives_zero(counting_index):
    for count_all, k in ((False, 1), (True, 10)):
        seq, _ = _query(ABSENT_16)
        hits, raw = _bt(seq, counting_index, max_hits=k, count_all=count_all)
        assert hits == [0] * len(seq)
        assert raw == ""


@pytest.mark.parametrize("collect_raw", [True, False])
def test_missing_index_raises_bowtie_error(counting_index, collect_raw):
    with pytest.raises(BowtieError) as excinfo:
        run_bowtie(ASYM_16, mer_length=16, database="no_such_index",
                   index_dir=counting_index, collect_raw=collect_raw)
    err = excinfo.value
    assert err.returncode != 0
    assert err.database == "no_such_index"
    assert isinstance(err.stderr, str) and err.stderr
    assert err.output is None


def test_palindrome_counts_twice_per_locus_in_count_all(counting_index):
    seq, _ = _query(PALINDROME_16)
    legacy, _ = _bt(seq, counting_index, max_hits=1, count_all=False)
    count_all, _ = _bt(seq, counting_index, max_hits=10, count_all=True)
    assert legacy[0] == PALINDROME_LOCI
    assert count_all[0] == 2 * PALINDROME_LOCI


# validate_genome_mask_options

@pytest.mark.parametrize("bad", [
    8000,                       # scalar
    {8000, 1000, 40},           # set: no order
    {"12": 8000, "14": 1000, "16": 40},
    (8000, 1000),               # wrong length
    (8000, 1000, 40, 5),
    (8000, -1, 40),             # negative
    (8000, 1000, MAX_GENOME_THRESHOLD + 1),
    (8000, True, 40),           # bool
    (8000, 1000.0, 40),         # non-int
    (8000, "1000", 40),
])
def test_validate_rejects_bad_thresholds(bad):
    with pytest.raises(ValueError):
        validate_genome_mask_options(count_all=True, thresholds=bad)


def test_validate_accepts_bounds_and_lists():
    assert validate_genome_mask_options(True, (0, 0, 0)) == (0, 0, 0)
    top = (MAX_GENOME_THRESHOLD,) * 3
    assert validate_genome_mask_options(True, top) == top
    result = validate_genome_mask_options(True, [10, 5, 2])
    assert result == (10, 5, 2) and isinstance(result, tuple)


def test_validate_defaults_and_combinations():
    assert validate_genome_mask_options() == LEGACY_GENOME_THRESHOLDS == (4000, 500, 20)
    assert validate_genome_mask_options(True) == COUNT_ALL_GENOME_THRESHOLDS == (8000, 1000, 40)
    with pytest.raises(ValueError, match="genome_count_all"):
        validate_genome_mask_options(False, (8000, 1000, 40))
    with pytest.raises(ValueError, match="genome_mask"):
        validate_genome_mask_options(True, None, genome_mask_enabled=False)


# genome_mask() with run_bowtie patched

class _BowtieRecorder:
    """Stands in for run_bowtie; hits_by_mer maps mer -> {position: count}."""

    def __init__(self, hits_by_mer=None, fail_on_mer=None):
        self.calls = []
        self.hits_by_mer = hits_by_mer or {}
        self.fail_on_mer = fail_on_mer

    def __call__(self, seq, mer_length, database, index_dir=None, mismatches=0,
                 max_hits=1, count_all=False, collect_raw=True):
        self.calls.append({"mer": mer_length, "max_hits": max_hits,
                           "count_all": count_all, "collect_raw": collect_raw})
        if mer_length == self.fail_on_mer:
            raise BowtieError(1, ["bowtie"], database, stderr="boom")
        hits = [0] * len(seq)
        for pos, n in self.hits_by_mer.get(mer_length, {}).items():
            hits[pos] = n
        return hits, f"raw{mer_length}" if collect_raw else ""


SEQ_100 = "acgt" * 25


def test_genome_mask_failure_in_later_tier_propagates(monkeypatch):
    rec = _BowtieRecorder(fail_on_mer=14)
    monkeypatch.setattr(masking, "run_bowtie", rec)
    with pytest.raises(BowtieError):
        genome_mask(SEQ_100, "human")
    assert [c["mer"] for c in rec.calls] == [12, 14]


def test_genome_mask_legacy_calls_k1_and_uses_legacy_thresholds(monkeypatch):
    # Exactly at threshold: not masked; one above: masked
    rec = _BowtieRecorder({12: {0: 4000, 30: 4001}, 14: {50: 500}, 16: {70: 21}})
    monkeypatch.setattr(masking, "run_bowtie", rec)
    mask, hits, raw = genome_mask(SEQ_100, "human")
    assert [(c["mer"], c["max_hits"], c["count_all"]) for c in rec.calls] == [
        (12, 1, False), (14, 1, False), (16, 1, False)]
    expected = [0] * 100
    for i in list(range(30, 42)) + list(range(70, 86)):
        expected[i] = 1
    assert mask == expected
    assert hits["12mer"][30] == 4001 and set(hits) == {"12mer", "14mer", "16mer"}
    assert "=== 12-mer alignment (mode=legacy, k=1, threshold=4000) ===" in raw
    assert "=== 16-mer alignment (mode=legacy, k=1, threshold=20) ===" in raw


def test_genome_mask_count_all_default_k(monkeypatch):
    rec = _BowtieRecorder()
    monkeypatch.setattr(masking, "run_bowtie", rec)
    _, _, raw = genome_mask(SEQ_100, "human", count_all=True)
    assert [(c["max_hits"], c["count_all"]) for c in rec.calls] == [
        (8001, True), (1001, True), (41, True)]
    assert "=== 12-mer alignment (mode=all, k=8001, threshold=8000) ===" in raw
    assert "=== 14-mer alignment (mode=all, k=1001, threshold=1000) ===" in raw


def test_genome_mask_count_all_custom_thresholds(monkeypatch):
    rec = _BowtieRecorder({12: {0: 10, 20: 11}, 14: {40: 5, 60: 6}, 16: {80: 2, 84: 3}})
    monkeypatch.setattr(masking, "run_bowtie", rec)
    mask, _, _ = genome_mask(SEQ_100, "human", count_all=True, thresholds=(10, 5, 2))
    assert [(c["max_hits"], c["count_all"]) for c in rec.calls] == [
        (11, True), (6, True), (3, True)]
    expected = [0] * 100
    for i in list(range(20, 32)) + list(range(60, 74)) + list(range(84, 100)):
        expected[i] = 1
    assert mask == expected


def test_genome_mask_collect_raw_false(monkeypatch):
    rec = _BowtieRecorder()
    monkeypatch.setattr(masking, "run_bowtie", rec)
    _, _, raw = genome_mask(SEQ_100, "human", count_all=True, collect_raw=False)
    assert raw == ""
    assert all(c["collect_raw"] is False for c in rec.calls)


def test_genome_mask_thresholds_without_count_all_raises(monkeypatch):
    monkeypatch.setattr(masking, "run_bowtie", _BowtieRecorder())
    with pytest.raises(ValueError):
        genome_mask(SEQ_100, "human", thresholds=(8000, 1000, 40))


@pytest.mark.parametrize("bad", [
    (8000, 1000), (8000, -1, 40), (8000, 1000, MAX_GENOME_THRESHOLD + 1),
    (True, 1000, 40), (8000, 1000, 40.0),
])
def test_genome_mask_invalid_thresholds_raise(monkeypatch, bad):
    rec = _BowtieRecorder()
    monkeypatch.setattr(masking, "run_bowtie", rec)
    with pytest.raises(ValueError):
        genome_mask(SEQ_100, "human", count_all=True, thresholds=bad)
    assert rec.calls == []
