"""Tests for sequence cleaning (clean_sequence) and its effect on design."""

import sys
from pathlib import Path

import pytest

_repo_root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(_repo_root / "src"))

from probedesign.core import design_probes
from probedesign.fasta import read_fasta
from probedesign.sequence import clean_sequence

CDKN1A_DIR = _repo_root / "tests" / "regression" / "CDKN1A_32"
CDKN1A_FA = CDKN1A_DIR / "CDKN1A.fa"
CDKN1A_RM_FA = CDKN1A_DIR / "CDKN1A_repeatmasked.fa"


# ── clean_sequence ───────────────────────────────────────────────────────────

def test_rna_u_becomes_t():
    assert clean_sequence("ACGUACGU") == "acgtacgt"
    assert clean_sequence("acguacgu") == "acgtacgt"


def test_ambiguity_base_becomes_n_and_length_preserved():
    assert clean_sequence("ACGRT") == "acgnt"


@pytest.mark.parametrize("code", list("RYSWKMBDHV"))
def test_every_iupac_code_becomes_n(code):
    assert clean_sequence(f"AC{code}GT") == "acngt"
    assert clean_sequence(f"ac{code.lower()}gt") == "acngt"


def test_any_other_letter_becomes_n():
    assert clean_sequence("ACZEQT") == "acnnnt"


def test_whitespace_digits_and_punctuation_removed():
    assert clean_sequence("AC GT\tac\ngt\r\n") == "acgtacgt"
    assert clean_sequence("1 acgt 11 ACGT") == "acgtacgt"
    assert clean_sequence("ac-gt*ac.gt") == "acgtacgt"


def test_junction_marker_x_and_n_kept():
    assert clean_sequence(">ACGT>XXNN") == ">acgt>xxnn"


def test_keep_chars_still_honoured():
    # Characters in keep_chars are kept unchanged; '>' dropped when not listed
    assert clean_sequence(">acgt", keep_chars="acgt") == "acgt"
    assert clean_sequence("ac>gt", keep_chars="acgt>") == "ac>gt"


# ── End-to-end: ambiguity base behaves exactly like an N ─────────────────────

def _write_fasta(path: Path, header: str, seq: str) -> str:
    path.write_text(f">{header}\n" + "\n".join(seq[i:i + 60] for i in range(0, len(seq), 60)) + "\n")
    return str(path)


def _probe_tuples(result):
    return [(p.position, p.length, p.sequence) for p in result.probes]


def _ambiguity_site():
    """Raw CDKN1A sequence and a position in the middle of a designed probe."""
    _, seqs = read_fasta(str(CDKN1A_FA))
    assert len(seqs) == 1
    raw = seqs[0]
    baseline = design_probes(str(CDKN1A_FA), n_probes=32)
    probe = baseline.probes[len(baseline.probes) // 2]
    # result positions index the cleaned sequence, which starts with '>'
    raw_pos = probe.position - 1 + probe.length // 2
    assert raw[raw_pos].upper() in "ACGT"
    return raw, raw_pos


def test_ambiguity_base_masks_like_n(tmp_path):
    """A FASTA with an IUPAC code places no probe over it, and the probes
    match the same sequence with N at that position, coordinates included."""
    raw, pos = _ambiguity_site()
    with_r = _write_fasta(tmp_path / "amb.fa", "amb", raw[:pos] + "R" + raw[pos + 1:])
    with_n = _write_fasta(tmp_path / "nn.fa", "nn", raw[:pos] + "N" + raw[pos + 1:])

    res_r = design_probes(with_r, n_probes=32)
    res_n = design_probes(with_n, n_probes=32)

    seq_pos = pos + 1  # cleaned sequence starts with '>'
    assert res_r.input_sequence[seq_pos] == "n"
    assert len(res_r.input_sequence) == len(res_n.input_sequence)
    assert res_r.probes, "expected probes elsewhere in the sequence"
    for p in res_r.probes:
        assert not (p.position <= seq_pos < p.position + p.length), \
            f"probe {p.index} overlaps the ambiguity base"

    assert _probe_tuples(res_r) == _probe_tuples(res_n)
    assert res_r.mask_strings == res_n.mask_strings
    # Converted ambiguity bases count as N's in the input for the R mask
    assert res_r.mask_kinds[0] == "R"
    assert res_r.mask_strings[0][seq_pos] == "R"
    assert res_r.run_info["repeatmask_mode"] == "input_n"


def test_rna_input_matches_dna(tmp_path):
    """U's in the input are read as T's: same probes as the DNA input."""
    _, seqs = read_fasta(str(CDKN1A_FA))
    rna = _write_fasta(tmp_path / "rna.fa", "rna", seqs[0].replace("T", "U").replace("t", "u"))
    dna = _write_fasta(tmp_path / "dna.fa", "dna", seqs[0])
    assert _probe_tuples(design_probes(rna, n_probes=32)) == \
        _probe_tuples(design_probes(dna, n_probes=32))


def test_ambiguity_base_with_repeatmask_file_stays_aligned(tmp_path):
    """Target and repeat-mask file go through the same cleaning, so an
    ambiguity base in both keeps their lengths aligned."""
    raw, pos = _ambiguity_site()
    _, rm_seqs = read_fasta(str(CDKN1A_RM_FA))
    rm_raw = rm_seqs[0]
    assert len(rm_raw) == len(raw)
    target = _write_fasta(tmp_path / "amb.fa", "amb", raw[:pos] + "Y" + raw[pos + 1:])
    rmfile = _write_fasta(tmp_path / "amb_rm.fa", "amb", rm_raw[:pos] + "Y" + rm_raw[pos + 1:])

    res = design_probes(target, n_probes=32, repeatmask_file=rmfile)
    seq_pos = pos + 1
    assert res.run_info["repeatmask_mode"] == "file"
    for s in res.mask_strings:
        assert len(s) == len(res.input_sequence)
    for p in res.probes:
        assert not (p.position <= seq_pos < p.position + p.length)
