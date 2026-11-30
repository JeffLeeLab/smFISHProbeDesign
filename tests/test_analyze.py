"""Tests for the ΔG profile behind `probedesign analyze`."""

import re
import sys
from pathlib import Path

import pytest
from click.testing import CliRunner

sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from probedesign.analyze import gibbs_profile, render_plot, summarize  # noqa: E402
from probedesign.cli import main  # noqa: E402
from probedesign.thermodynamics import gibbs_rna_dna  # noqa: E402

CDKN1A = Path(__file__).parent / "regression" / "CDKN1A_32" / "CDKN1A_repeatmasked.fa"
ANSI = re.compile(r"\x1b\[[0-9;]*m")


def test_profile_one_value_per_start_position():
    seq = "ACGTACGTACGTACGTACGTAC"  # 22 nt
    values = gibbs_profile(seq, 20)
    assert len(values) == 3
    assert values[0] == pytest.approx(gibbs_rna_dna(seq[:20]))


def test_profile_marks_invalid_windows_none():
    seq = "A" * 10 + "N" + "C" * 30
    values = gibbs_profile(seq, 20)
    assert values[0] is None and values[10] is None
    assert values[11] is not None


def test_summarize_counts_against_range():
    values = [-30.0, -23.0, -21.0, -10.0, None]
    s = summarize(values, (-26, -20))
    assert (s['positions'], s['valid'], s['invalid']) == (5, 4, 1)
    assert (s['in_range'], s['too_strong'], s['too_weak']) == (2, 1, 1)
    assert s['min'] == -30.0 and s['max'] == -10.0
    assert s['mean'] == pytest.approx(-21.0)


def test_summarize_all_invalid():
    s = summarize([None, None], (-26, -20))
    assert s['valid'] == 0 and 'mean' not in s


def test_plot_fits_width_and_height():
    values = [-23.0 + (i % 7) for i in range(500)] + [None] * 50
    text = render_plot(values, (-26, -20), -23, width=60, height=15, color=False)
    lines = text.splitlines()
    assert sum(1 for l in lines if '┤' in l) == 15
    assert max(len(l) for l in lines) <= 60
    # Columns made only of None windows are flagged under the axis.
    assert '×' in text
    # First and last start positions label the x axis.
    tick_line = next(l for l in lines if l.strip().startswith('1 '))
    assert tick_line.rstrip().endswith('550')


def test_plot_one_column_per_position_when_short():
    values = [-23.0, -24.0, -25.0]
    text = render_plot(values, (-26, -20), -23, width=80, height=10, color=False)
    axis = next(l for l in text.splitlines() if '└' in l)
    assert axis.count('─') == 3


def test_plot_no_valid_positions():
    assert 'no valid' in render_plot([None], (-26, -20), -23, color=False)


def test_cli_analyze_summary_and_plot():
    result = CliRunner().invoke(main, ['analyze', str(CDKN1A), '--width', '80'])
    assert result.exit_code == 0, result.output
    out = ANSI.sub('', result.output)
    assert 'Oligo start positions: 2099' in out
    assert 'In range:' in out and 'Median:' in out
    assert 'oligo start position (nt)' in out
    assert max(len(l) for l in out.splitlines()) <= 80


def test_cli_analyze_no_plot_and_custom_range():
    result = CliRunner().invoke(
        main, ['analyze', str(CDKN1A), '-l', '25', '-g', '-31',
               '--allowable-gibbs', '-35,-27', '--no-plot'])
    assert result.exit_code == 0, result.output
    assert 'Too strong (< -35)' in result.output
    assert '┤' not in result.output


def test_cli_analyze_bad_range():
    result = CliRunner().invoke(
        main, ['analyze', str(CDKN1A), '--allowable-gibbs', 'oops'])
    assert result.exit_code != 0
    assert '--allowable-gibbs' in result.output
