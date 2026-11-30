"""ΔG profile of a sequence: per-position values, summary statistics and a
terminal plot. Used by ``probedesign analyze``."""

import math
import statistics
import textwrap
from typing import Dict, List, Optional, Sequence, Tuple

import click

from .sequence import has_invalid_chars
from .thermodynamics import gibbs_rna_dna


def gibbs_profile(seq: str, oligo_length: int) -> List[Optional[float]]:
    """ΔG of the oligo starting at each position (0-based index).

    Windows with invalid characters (N, ``>`` junctions, ...) are None.
    """
    values: List[Optional[float]] = []
    for i in range(len(seq) - oligo_length + 1):
        oligo = seq[i:i + oligo_length]
        if has_invalid_chars(oligo):
            values.append(None)
            continue
        try:
            values.append(gibbs_rna_dna(oligo))
        except KeyError:
            values.append(None)
    return values


def summarize(
    values: Sequence[Optional[float]],
    allowable: Tuple[float, float],
) -> Dict[str, float]:
    """Summary statistics for a ΔG profile."""
    valid = [v for v in values if v is not None]
    lo, hi = allowable
    stats: Dict[str, float] = {
        'positions': len(values),
        'valid': len(valid),
        'invalid': len(values) - len(valid),
    }
    if valid:
        stats.update(
            min=min(valid),
            max=max(valid),
            mean=statistics.fmean(valid),
            median=statistics.median(valid),
            sd=statistics.pstdev(valid),
            in_range=sum(lo <= v <= hi for v in valid),
            too_strong=sum(v < lo for v in valid),
            too_weak=sum(v > hi for v in valid),
        )
    return stats


def format_summary(
    stats: Dict[str, float],
    allowable: Tuple[float, float],
) -> str:
    lo, hi = allowable
    n = stats['positions']
    valid = stats['valid']

    def pct(k: float, total: float) -> str:
        return f"{100 * k / total:.1f}%" if total else "-"

    lines = [
        f"Oligo start positions: {n}",
        f"  Valid:   {valid} ({pct(valid, n)})",
        f"  Invalid: {stats['invalid']} ({pct(stats['invalid'], n)})"
        "  (contain N or a junction between FASTA entries)",
    ]
    if valid:
        lines += [
            "",
            "ΔG distribution (kcal/mol, valid positions):",
            f"  Min:    {stats['min']:.2f}",
            f"  Max:    {stats['max']:.2f}",
            f"  Mean:   {stats['mean']:.2f}",
            f"  Median: {stats['median']:.2f}",
            f"  SD:     {stats['sd']:.2f}",
            "",
            f"Against the allowable range {lo:g} to {hi:g}:",
        ]
        rows = [
            ("In range:", stats['in_range']),
            (f"Too strong (< {lo:g}):", stats['too_strong']),
            (f"Too weak (> {hi:g}):", stats['too_weak']),
        ]
        w = max(len(label) for label, _ in rows)
        lines += [f"  {label:<{w}}  {k} ({pct(k, valid)})" for label, k in rows]
    return "\n".join(lines)


def _bins(n: int, width: int) -> List[Tuple[int, int]]:
    """Split n positions into at most ``width`` contiguous [start, end) bins."""
    cols = max(1, min(width, n))
    return [(c * n // cols, (c + 1) * n // cols) for c in range(cols)]


def render_plot(
    values: Sequence[Optional[float]],
    allowable: Tuple[float, float],
    target: float,
    width: int = 80,
    height: int = 20,
    color: bool = True,
) -> str:
    """Plot ΔG (y) against oligo start position (x) as text.

    Each column covers one or more consecutive start positions. A vertical
    bar spans the column's min to max ΔG and ``●`` marks its mean. Dashed
    lines mark the allowable range and a dotted line the target. ``×`` under
    the axis marks columns with no valid window.
    """
    valid = [v for v in values if v is not None]
    if not valid:
        return "(no valid positions to plot)"

    lo, hi = allowable
    label_w = 7
    width = max(10, width - label_w - 1)
    height = max(5, height)

    ymin = math.floor(min(min(valid), lo, target))
    ymax = math.ceil(max(max(valid), hi, target))
    if ymax == ymin:
        ymax += 1
    span = ymax - ymin

    def row_of(v: float) -> int:  # row 0 = top = ymax
        return round((ymax - v) / span * (height - 1))

    def value_of(r: int) -> float:
        return ymax - r * span / (height - 1)

    bins = _bins(len(values), width)
    ncols = len(bins)
    grid = [[' '] * ncols for _ in range(height)]

    # Reference lines first, so data draws over them.
    ref_rows = {row_of(lo): '┄', row_of(hi): '┄', row_of(target): '·'}
    for r, ch in ref_rows.items():
        for c in range(ncols):
            grid[r][c] = ch

    empty_cols = []
    for c, (s, e) in enumerate(bins):
        col = [v for v in values[s:e] if v is not None]
        if not col:
            empty_cols.append(c)
            continue
        r_top, r_bot = row_of(max(col)), row_of(min(col))
        for r in range(r_top, r_bot + 1):
            grid[r][c] = '│'
        grid[row_of(statistics.fmean(col))][c] = '●'

    def paint(ch: str, r: int) -> str:
        if not color or ch == ' ':
            return ch
        if ch in '┄·':
            return click.style(ch, dim=True)
        fg = 'green' if lo <= value_of(r) <= hi else 'red'
        return click.style(ch, fg=fg)

    # Y labels: top, bottom and the reference rows.
    labels = {0: ymax, height - 1: ymin, row_of(lo): lo,
              row_of(hi): hi, row_of(target): target}
    out = []
    for r in range(height):
        label = f"{labels[r]:>{label_w}g}" if r in labels else ' ' * label_w
        out.append(label + '┤' + ''.join(paint(ch, r) for ch in grid[r]))

    out.append(' ' * label_w + '└' + '─' * ncols)
    if empty_cols:
        marks = [' '] * ncols
        for c in empty_cols:
            marks[c] = '×'
        out.append(' ' * (label_w + 1) + ''.join(marks))

    # X tick labels (1-based start positions), kept inside the plot width.
    # The last column is labelled, right-aligned, with the last start
    # position; interior ticks are dropped where they would collide with it.
    ticks = [' '] * ncols
    end_text = str(bins[-1][1])
    end_start = max(0, ncols - len(end_text))
    ticks[end_start:] = end_text[:ncols]
    step = max(10, ncols // 6)
    for c in range(0, ncols, step):
        text = str(bins[c][0] + 1)
        if c + len(text) >= end_start:  # need a space before the end label
            break
        ticks[c:c + len(text)] = text
    out.append(' ' * (label_w + 1) + ''.join(ticks).rstrip())
    out.append(' ' * (label_w + 1) + 'oligo start position (nt)')

    total_w = label_w + 1 + ncols
    per_col = len(values) / ncols
    legend = (
        f"y: ΔG (kcal/mol). Each column = {per_col:.1f} start position(s); "
        "│ min–max, ● mean. "
        f"┄ allowable range ({lo:g} to {hi:g}), · target ({target:g})"
        + (", × no valid window." if empty_cols else ".")
    )
    out.append('')
    out.append(textwrap.fill(legend, width=total_w))
    return "\n".join(out)
