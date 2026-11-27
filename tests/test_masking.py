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
