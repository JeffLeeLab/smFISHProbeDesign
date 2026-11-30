"""Tests for the Streamlit app backend (streamlit_app/utils.py)."""

import io
import sys
import zipfile
from pathlib import Path

import pytest

_repo_root = Path(__file__).resolve().parent.parent
for _p in (_repo_root / "src", _repo_root / "streamlit_app"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

from utils import (  # noqa: E402
    package_batch_results_zip,
    package_hcr_batch_results_zip,
    run_batch,
    run_design,
    run_hcr_batch,
    run_hcr_design,
    unique_output_names,
    validate_fasta_text,
)

# First ~1 kb of CDKN1A: enough for a few smFISH probes and HCR pairs
_CDKN1A = _repo_root / "tests" / "regression" / "CDKN1A_32" / "CDKN1A.fa"


def _small_fasta(path: Path, header: str = ">test") -> Path:
    seq_lines = [l for l in _CDKN1A.read_text().splitlines() if not l.startswith(">")]
    path.write_text(header + "\n" + "\n".join(seq_lines[:20]) + "\n")
    return path


# ── validate_fasta_text ─────────────────────────────────────────────────────


@pytest.mark.parametrize("seq", [
    "ACGTN",
    "acgtn",
    "ACGUacgu",
    "ACGTRYSWKMBDHVN",
    "acgtryswkmbdhvn",
])
def test_validate_accepts_bases_u_and_iupac(seq):
    ok, err = validate_fasta_text(f">x\n{seq}\n")
    assert ok, err


@pytest.mark.parametrize("seq,bad", [
    ("ACGTX", "X"),
    ("ACGT-ACGT", "-"),
    ("ACGT1", "1"),
    ("ACGTE", "E"),
])
def test_validate_rejects_other_characters(seq, bad):
    ok, err = validate_fasta_text(f">x\n{seq}\n")
    assert not ok
    assert repr(bad) in err
    assert "IUPAC" in err


def test_validate_structure_checks_unchanged():
    assert not validate_fasta_text("")[0]
    assert not validate_fasta_text("ACGT")[0]
    assert not validate_fasta_text(">a\n>b\nACGT")[0]
    assert not validate_fasta_text(">a\nACGT\n>b\n")[0]


# ── unique_output_names ─────────────────────────────────────────────────────


def test_unique_output_names():
    assert unique_output_names(["a", "b"]) == ["a", "b"]
    assert unique_output_names(["gene", "gene", "gene"]) == ["gene", "gene_2", "gene_3"]
    # case-insensitive: macOS filesystems would clobber Gene with gene
    assert unique_output_names(["Gene", "gene", "GENE"]) == ["Gene", "gene_2", "GENE_3"]
    # a suffixed name already taken is skipped
    assert unique_output_names(["gene", "gene_2", "gene"]) == ["gene", "gene_2", "gene_3"]
    assert unique_output_names([]) == []


# ── Batch name collisions ───────────────────────────────────────────────────


def _zip_names(data: bytes):
    with zipfile.ZipFile(io.BytesIO(data)) as zf:
        return zf.namelist()


def test_run_batch_collisions_unique(tmp_path):
    a = _small_fasta(tmp_path / "gene.fa", ">first")
    b = _small_fasta(tmp_path / "gene.fasta", ">second")
    c = _small_fasta(tmp_path / "GENE.fa.txt", ">third")
    out = tmp_path / "out"
    results = run_batch(
        [a, b, c],
        output_dir=str(out),
        params={"n_probes": 3, "hp_threshold": 10, "di_threshold": 10},
        name_overrides={c: "Gene"},
    )
    assert [r.status for r in results] == ["success"] * 3
    assert [r.filename for r in results] == ["gene", "gene_2", "Gene_3"]

    on_disk = sorted(p.name for p in out.iterdir())
    for prefix in ("gene", "gene_2", "Gene_3"):
        assert f"{prefix}_oligos.txt" in on_disk
        assert f"{prefix}_seq.txt" in on_disk
    # each _seq.txt came from its own input, not overwritten by a later one
    assert "# file:             gene.fa\n" in (out / "gene_seq.txt").read_text()
    assert "# file:             gene.fasta\n" in (out / "gene_2_seq.txt").read_text()
    assert "--output gene_2" in (out / "gene_2_seq.txt").read_text()

    names = _zip_names(package_batch_results_zip(results))
    assert len(names) == len(set(names))
    assert {"gene_oligos.txt", "gene_2_oligos.txt", "Gene_3_oligos.txt"} <= set(names)
    with zipfile.ZipFile(io.BytesIO(package_batch_results_zip(results))) as zf:
        summary = zf.read("batch_summary.tsv").decode()
    assert [l.split("\t")[0] for l in summary.splitlines()[1:]] == ["gene", "gene_2", "Gene_3"]


def test_run_hcr_batch_collisions_unique(tmp_path):
    a = _small_fasta(tmp_path / "gene.fa")
    b = _small_fasta(tmp_path / "gene.fasta")
    out = tmp_path / "out"
    results = run_hcr_batch(
        [a, b],
        output_dir=str(out),
        params={"n_pairs": 2, "hp_threshold": 10, "di_threshold": 10},
    )
    assert [r.status for r in results] == ["success", "success"]
    assert [r.filename for r in results] == ["gene", "gene_2"]
    on_disk = {p.name for p in out.iterdir()}
    assert {"gene_HCR_oligos.txt", "gene_2_HCR_oligos.txt"} <= on_disk

    names = _zip_names(package_hcr_batch_results_zip(results))
    assert len(names) == len(set(names))
    assert {"gene_HCR_oligos.txt", "gene_2_HCR_oligos.txt"} <= set(names)


# ── HCR ZIP raw bowtie output ───────────────────────────────────────────────


def test_hcr_zip_includes_raw_bowtie(tmp_path):
    a = _small_fasta(tmp_path / "gene.fa")
    results = run_hcr_batch([a], params={"n_pairs": 2})
    assert results[0].status == "success"

    names = _zip_names(package_hcr_batch_results_zip(results))
    assert not any("raw" in n for n in names)

    results[0].result.bowtie_pseudogene_raw = "pseudo raw\n"
    results[0].result.bowtie_genome_raw = "genome raw\n"
    data = package_hcr_batch_results_zip(results)
    with zipfile.ZipFile(io.BytesIO(data)) as zf:
        assert zf.read("gene_HCR_bowtie_pseudogene_raw.txt") == b"pseudo raw\n"
        assert zf.read("gene_HCR_bowtie_genome_raw.txt") == b"genome raw\n"


# ── Genome-mask count-all options ───────────────────────────────────────────

_THR = (7, 6, 5)


class _Recorder:
    """Stand-in for design_probes / design_hcr_probes that records its kwargs."""

    def __init__(self):
        self.calls = []

    def __call__(self, **kwargs):
        self.calls.append(kwargs)
        raise RuntimeError("recorded")


def _assert_forwarded(rec):
    assert len(rec.calls) == 1
    assert rec.calls[0]["genome_count_all"] is True
    assert rec.calls[0]["genome_thresholds"] == _THR


def test_run_design_forwards_genome_options(monkeypatch, tmp_path):
    import utils
    rec = _Recorder()
    monkeypatch.setattr(utils, "design_probes", rec)
    out = run_design(
        str(_small_fasta(tmp_path / "g.fa")), genome_mask=True,
        genome_count_all=True, genome_thresholds=_THR,
    )
    assert "recorded" in out.error
    _assert_forwarded(rec)


def test_run_hcr_design_forwards_genome_options(monkeypatch, tmp_path):
    import utils
    rec = _Recorder()
    monkeypatch.setattr(utils, "design_hcr_probes", rec)
    out = run_hcr_design(
        str(_small_fasta(tmp_path / "g.fa")), genome_mask=True,
        genome_count_all=True, genome_thresholds=_THR,
    )
    assert "recorded" in out.error
    _assert_forwarded(rec)


def test_run_batch_forwards_genome_options(monkeypatch, tmp_path):
    import utils
    rec = _Recorder()
    monkeypatch.setattr(utils, "design_probes", rec)
    results = run_batch(
        [_small_fasta(tmp_path / "g.fa")],
        params={"genome_mask": True, "genome_count_all": True, "genome_thresholds": _THR},
    )
    assert results[0].status == "error"
    _assert_forwarded(rec)


def test_run_hcr_batch_forwards_genome_options(monkeypatch, tmp_path):
    import utils
    rec = _Recorder()
    monkeypatch.setattr(utils, "design_hcr_probes", rec)
    results = run_hcr_batch(
        [_small_fasta(tmp_path / "g.fa")],
        params={"genome_mask": True, "genome_count_all": True, "genome_thresholds": _THR},
    )
    assert results[0].status == "error"
    _assert_forwarded(rec)


def test_genome_options_default_to_legacy(monkeypatch, tmp_path):
    import utils
    rec = _Recorder()
    monkeypatch.setattr(utils, "design_probes", rec)
    run_batch([_small_fasta(tmp_path / "g.fa")], params={})
    assert rec.calls[0]["genome_count_all"] is False
    assert rec.calls[0]["genome_thresholds"] is None


_BAD_COMBOS = [
    ({"genome_mask": False, "genome_count_all": True}, "requires genome_mask=True"),
    ({"genome_mask": True, "genome_count_all": False, "genome_thresholds": (1, 2, 3)},
     "require genome_count_all=True"),
    ({"genome_mask": True, "genome_count_all": True, "genome_thresholds": (1, 2, 100001)},
     "between 0 and 100000"),
]


@pytest.mark.parametrize("kwargs,msg", _BAD_COMBOS)
def test_genome_option_errors_single(kwargs, msg, tmp_path):
    fa = str(_small_fasta(tmp_path / "g.fa"))
    for fn in (run_design, run_hcr_design):
        out = fn(fa, **kwargs)
        assert out.result is None
        assert msg in out.error


@pytest.mark.parametrize("kwargs,msg", _BAD_COMBOS)
def test_genome_option_errors_batch(kwargs, msg, tmp_path):
    fa = _small_fasta(tmp_path / "g.fa")
    for fn in (run_batch, run_hcr_batch):
        results = fn([fa], params=dict(kwargs))
        assert results[0].status == "error"
        assert msg in results[0].error_msg
