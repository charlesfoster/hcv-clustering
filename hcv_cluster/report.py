#!/usr/bin/env python3
"""A progress report (HTML, A4; one page, or two with the network page), run on demand with ``hcv-report RUN_DIR``.

It is a standalone command, not a step of the pipeline: point it at a finished run's output
folder when a report is wanted. The page shows the sequence funnel (received, passed QC,
in a cluster), cluster statistics, who is in the data (age, sex and so on, from the
metadata), clusters by location, collection months, a map of the largest clusters and what
changed in the label registry. With ``network_page`` a second page maps every cluster once for each of location, age,
sex and injecting drug use. Sections whose data are missing (no metadata, no registry, no dates,
no links) are left out. It shows counts only: no sample identifiers.

The page is one self-contained HTML file (inline SVG, no network access; its only scripts are the
button that opens the browser's print window and a few lines that shrink a page a pixel or two too tall to fit its sheet), so it renders in any browser and its
"Save as PDF" button needs nothing but that browser.
"""

from __future__ import annotations

import argparse
import base64
import calendar
import csv
import datetime
import html
import json
import mimetypes
import os
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Collection, Mapping, Sequence

from . import __version__, labels, methods, settings, variants

REPORT_FILENAME = "report.html"
DEFAULT_TITLE = "H2Seq HCV sequencing & transmission-cluster update"
DEFAULT_LOGO: Path | None = Path(__file__).with_name("data") / "h2seq_logo.png"  # replaced by --logo, removed by --no-logo
DATE_FORMATS = ("%d/%m/%Y", "%Y-%m-%d", "%d-%b-%y", "%d-%b-%Y", "%d-%B-%Y", "%d %b %Y", "%d %B %Y")  # d/m/yyyy, yyyy-mm-dd, 5-Mar-24
MAX_LOCATIONS = 15  # locations named in the location table (all of them, unless there are more than fit on the page); the smallest are combined
MAP_CLUSTERS = 5  # clusters drawn on the map, keyed a, b, c… in the largest-clusters table
# Metadata columns recognised without being named (compared lower-case, spaces as underscores).
COLUMN_NAMES = {
    "date": ("sample_collection_date", "collection_date", "doc"),  # DOC: date of collection, as the sample is taken at the interview
    "location": ("location", "site", "setting"),
    "age": ("age",),
    "sex": ("sex", "gender"),
    "diagnosis": ("how_diagnosed", "reason_for_test"),
    "injecting": ("injecting", "injecting_status", "injecting_drug_use", "idu"),
    "indigenous": ("indigenous_status", "indigenous", "aboriginal_status"),
    "moved": ("moved_6m", "moved"),  # in another centre in the last 6 months (cluster reports)
    "previous": ("previous_centre", "prior_centre", "previous_location"),  # the centre before the current one (cluster reports)
}
INJECTING_BINS = ("Last month", "Last 6 months", "Last 2 years", "More than 2 years ago", "Ever (recency unknown)", "Never")
MISSING = {"", "n/a", "na", "unknown", "(missing)", "none", "pending"}

BLUE, RED, INK, MUTE, LINE, GREY = "#1d4f9f", "#d6292f", "#1b2430", "#5d6877", "#d9dee6", "#9aa3b2"
NOT_RECORDED, NOT_RECORDED_COLOUR = "Not recorded", "#d3d8e0"
RAMP_FROM = "#dbe7f5"  # the pale end of the blue ramps (the dark end is BLUE)


def _rgb(colour: str) -> tuple[int, int, int]:
    return int(colour[1:3], 16), int(colour[3:5], 16), int(colour[5:7], 16)


def _blend(start: str, end: str, t: float) -> str:
    """The colour a fraction ``t`` of the way from ``start`` to ``end``."""
    t = min(1.0, max(0.0, t))
    return "#" + "".join(f"{round(a + (b - a) * t):02x}" for a, b in zip(_rgb(start), _rgb(end)))


def _text_on(colour: str) -> str:
    """Dark text on a pale colour, white on a dark one."""
    r, g, b = _rgb(colour)
    return INK if 0.299 * r + 0.587 * g + 0.114 * b > 150 else "#ffffff"
CATEGORY_COLOURS = (BLUE, RED, "#2e9b57", "#e0a526", "#7b4fb3", "#17a2b8", "#e377a2")

_CSS = """
@page { size: A4; margin: 0 }
* { box-sizing: border-box }
body { margin: 0; background: #eef0f4; font: 10.5px/1.4 -apple-system, "Segoe UI", Helvetica, Arial, sans-serif; color: @INK@ }
.page { width: 210mm; min-height: 296mm; margin: 0 auto; background: #fff; padding: 9mm 12mm 6mm; display: flex; flex-direction: column; gap: 5px }
header { display: flex; align-items: center; gap: 14px; border-bottom: 3px solid; border-image: linear-gradient(90deg,@RED@,@BLUE@) 1; padding-bottom: 8px }
header img { height: 62px }
header h1 { margin: 0; font-size: 17px; line-height: 1.15 }
header p { margin: 2px 0 0; color: @MUTE@; font-size: 11px }
header p.range { margin-top: 1px; color: @INK@; font-size: 10.5px; font-weight: 600 }
header .meta { margin-left: auto; text-align: right; font-size: 10.5px; color: @MUTE@; white-space: nowrap }
header .meta b { display: block; font-size: 13px; color: @INK@ }
.kpis { display: flex; gap: 8px }
.kpi { flex: 1; border: 1px solid @LINE@; border-top: 3px solid @BLUE@; border-radius: 6px; padding: 5px 9px }
.kpi.red { border-top-color: @RED@ }
.kpi b { display: block; font-size: 19px; line-height: 1.1 }
.kpi span { color: @MUTE@; font-size: 9.5px }
.funnel { display: flex; align-items: stretch }
.funnel .step { flex: 1; border: 1px solid @LINE@; border-top: 3px solid @BLUE@; border-radius: 6px; padding: 5px 10px }
.funnel .step.red { border-top-color: @RED@ }
.funnel .step b { display: block; font-size: 25px; line-height: 1.1 }
.funnel .step span { color: @MUTE@; font-size: 9.5px }
.funnel .arrow { display: flex; flex-direction: column; justify-content: center; align-items: center; width: 44px; color: @MUTE@ }
.funnel .arrow span { font-size: 17px; line-height: 1 } .funnel .arrow small { font-size: 9px }
.band { display: flex; align-items: center; gap: 8px; margin: 2px 0 6px; font-size: 11.5px; font-weight: 700; letter-spacing: .08em; text-transform: uppercase; color: @BLUE@ }
.band::after { content: ""; flex: 1; height: 1px; background: @LINE@ }
section > .funnel, section > .kpis { margin-bottom: 9px }
.cols { display: grid; gap: 18px; align-items: start } .stack { display: flex; flex-direction: column; gap: 10px }
h2 { margin: 0 0 5px; font-size: 11px; font-weight: 700; color: @INK@ }
th small { font-weight: 400; color: @MUTE@; font-size: 8.5px; margin-left: 3px }
table { width: 100%; border-collapse: collapse; font-size: 10px }
th { text-align: left; font-weight: 600; color: @MUTE@; border-bottom: 1.5px solid @INK@; padding: 3px 4px; font-size: 9px; white-space: nowrap }
th.num, td.num { text-align: right; font-variant-numeric: tabular-nums; padding-left: 8px }
td { padding: 1px 4px; border-bottom: 1px solid @LINE@; white-space: nowrap }
td.last { white-space: nowrap } i.dot { display: inline-block; width: 6px; height: 6px; border-radius: 50%; margin-right: 4px; vertical-align: 1px }
i.dot.on { background: #2e9b57 } i.dot.off { border: 1.2px solid @GREY@; width: 4.6px; height: 4.6px }
td.gt { font-weight: 700 } td.key { font-weight: 700; color: @BLUE@; width: 14px }
tr.total td { font-weight: 700; border-top: 1.5px solid @INK@; border-bottom: 0 }
td.barcell { width: 24% }
td.barcell span { display: block; height: 8px; background: @BLUE@; border-radius: 2px }
table.demo { table-layout: fixed; margin-bottom: 9px } table.demo td.lab { overflow: hidden; text-overflow: ellipsis; padding-left: 4px }
table.demo th.title { font-size: 10.5px; color: @INK@; padding-left: 4px; overflow: visible }
.demos { display: grid; grid-template-columns: 1fr 1fr; gap: 18px; align-items: start }
.funnel .step b em { font-style: normal; font-size: 11px; font-weight: 600; color: #1c6b3a }
.notrun { color: @MUTE@; font-size: 9.5px; margin: -4px 0 8px }
b.new { color: @RED@; font-size: 8.5px } td.up { color: #1c6b3a; font-weight: 600 }
svg { width: 100%; height: auto; display: block }
table.stats { border-collapse: separate; border-spacing: 1.5px; table-layout: fixed; width: 100%; font-size: 8.5px }
table.stats th { border: 0; font-size: 8.5px; text-align: center; white-space: normal; padding: 1px 2px; vertical-align: bottom }
table.stats td { border: 0; border-radius: 2px; text-align: center; padding: 0 2px; line-height: 12px; font-weight: 600 }
table.stats th.cid, table.stats td.cid { text-align: left; background: none; color: @BLUE@; font-weight: 700; padding: 0 4px 0 2px; width: 19% }
table.stats th.act, table.stats td.act { background: none; width: 12px; padding: 0 }
table.stats td.act i.dot { margin: 0 }
.panels { display: grid; grid-template-columns: 1fr 1fr; gap: 16px 20px; align-items: start; margin-bottom: 6px }
.page + .page { margin-top: 10px; break-before: page }
.legend { font-size: 9px; color: @MUTE@; display: flex; gap: 3px 8px; flex-wrap: wrap; margin-top: 2px }
.legend i { display: inline-block; width: 8px; height: 8px; border-radius: 50%; margin-right: 3px }
.note { font-size: 9.5px; color: @MUTE@; margin: 2px 0 0 }
.callout { border-left: 3px solid @RED@; background: #fdf3f3; padding: 6px 9px; border-radius: 0 5px 5px 0; font-size: 10px }
footer { margin-top: auto; border-top: 1px solid @LINE@; padding-top: 6px; color: @MUTE@; font-size: 9px; line-height: 1.45 }
* { -webkit-print-color-adjust: exact; print-color-adjust: exact }  /* keep the shaded bars when a browser prints it */
.toolbar { width: 210mm; margin: 10px auto 8px; display: flex; align-items: center; gap: 12px; color: @MUTE@; font-size: 11px }
.toolbar button { background: @BLUE@; color: #fff; border: 0; border-radius: 6px; padding: 7px 14px; font: inherit; font-size: 12px; font-weight: 600; cursor: pointer }
.toolbar button:hover { background: #163f82 }
@media print { body { background: #fff } .page, .page + .page { margin: 0 } .toolbar { display: none } }
"""


# A page whose content is a pixel or two taller than the sheet would put its footer on a sheet of its own. This shrinks
# such a page just enough to fit (never below ``lowest``), before the page is shown and before it is printed.
def fit_script(lowest: float = 0.85) -> str:
    return (
        "function fit(){var h=(297/25.4*96-6)*0.97;document.querySelectorAll('.page').forEach(function(p){p.style.zoom='';"
        f"var t=p.scrollHeight;if(t>h)p.style.zoom=Math.max({lowest},h/t)}})}}"
        "window.addEventListener('load',fit);window.addEventListener('beforeprint',fit);"
    )


_FIT_SCRIPT = fit_script()


def _css() -> str:
    out = _CSS
    for name, value in (("INK", INK), ("RED", RED), ("BLUE", BLUE), ("MUTE", MUTE), ("LINE", LINE), ("GREY", GREY)):
        out = out.replace(f"@{name}@", value)
    return out


def _e(value: object) -> str:
    return html.escape(str(value))


def _read(path: Path | None) -> list[dict[str, str]]:
    if path is None or not path.exists():
        return []
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _long_date(d: datetime.date) -> str:
    return f"{d.day} {d:%B %Y}"


def _parse_date(value: str | None) -> datetime.date | None:
    text = (value or "").strip()
    for fmt in DATE_FORMATS:
        try:
            return datetime.datetime.strptime(text, fmt).date()
        except ValueError:
            continue
    return None


def _pick(fieldnames: Sequence[str], explicit: str | None, kind: str) -> str | None:
    """The metadata column for ``kind`` (named by the user, else recognised by name), or None."""
    if explicit is not None:
        if explicit not in fieldnames:
            raise ValueError(f"'{explicit}' is not a column of the sample table (available: {', '.join(fieldnames)})")
        return explicit
    return next((f for name in COLUMN_NAMES[kind] for f in fieldnames if f.lower().replace(" ", "_") == name), None)  # earlier names win


def _bars(values: Sequence[int], labels: Sequence[str], colour: str, every: int = 1,
          width: int = 330, height: int = 100) -> str:
    left, bottom, top, right = 26, 20, 8, 14  # the right margin keeps the last label inside the picture
    step = (width - left - right) / len(values)
    peak = max(values) or 1
    out = [f'<svg viewBox="0 0 {width} {height}" role="img">']
    for frac in (0.5, 1.0):
        y = height - bottom - (height - bottom - top) * frac
        out.append(f'<line x1="{left}" x2="{width - right}" y1="{y:.1f}" y2="{y:.1f}" stroke="{LINE}" stroke-width="1"/>')
        out.append(f'<text x="{left - 4}" y="{y + 3:.1f}" text-anchor="end" font-size="8.5" fill="{MUTE}">{peak * frac:.0f}</text>')
    for i, value in enumerate(values):
        h = (height - bottom - top) * value / peak
        x = left + i * step + step * 0.15
        out.append(f'<rect x="{x:.1f}" y="{height - bottom - h:.1f}" width="{step * 0.7:.1f}" height="{h:.1f}" rx="1.5" fill="{colour}"/>')
        if i % every == 0:
            out.append(f'<text x="{x + step * 0.35:.1f}" y="{height - 7}" text-anchor="middle" font-size="8.5" fill="{MUTE}">{_e(labels[i])}</text>')
    out.append("</svg>")
    return "".join(out)


def _timelines(rows: Sequence[tuple[str, Sequence[tuple[datetime.date, str, bool]]]], span: Sequence[tuple[int, int]],
               labels: Sequence[str], every: int = 4, width: int = 330, height: int = 125, left: int = 26, names: bool = False) -> str:
    """One row per cluster: a dot for each sequence at its collection date, on the month axis of ``_bars``.

    ``rows`` is (key, [(date, colour, new since the last report)]). A line joins the first and last sequence.
    ``left`` widens the margin for ``names``, row labels written out in words.
    """
    bottom, top, right = 20, 8, 14  # the same margins as _bars (with ``left`` at its default), so the two charts share an axis
    step = (width - left - right) / len(span)
    rowh = (height - bottom - top) / max(len(rows), 1)

    def x_of(d: datetime.date) -> float:  # inside the month's bar: left edge to right edge over the days of the month
        month = (d.year - span[0][0]) * 12 + d.month - span[0][1]
        return left + (month + 0.15 + 0.7 * (d.day - 1) / calendar.monthrange(d.year, d.month)[1]) * step

    def month_of(d: datetime.date) -> int:
        return (d.year - span[0][0]) * 12 + d.month - span[0][1]

    out = [f'<svg viewBox="0 0 {width} {height}" role="img">']
    for j, (key, dots) in enumerate(rows):
        y = top + rowh * (j + 0.5)
        out.append(f'<line x1="{left}" x2="{width - right}" y1="{y:.1f}" y2="{y:.1f}" stroke="{LINE}" stroke-width="0.6"/>')
        if names:  # a row named in words rather than keyed by a letter
            out.append(f'<text x="{left - 6}" y="{y + 3:.1f}" text-anchor="end" font-size="9" font-weight="600" fill="{INK}">{_e(key)}</text>')
        else:
            out.append(f'<text x="{left - 11}" y="{y + 3.5:.1f}" text-anchor="middle" font-size="10" font-weight="700" fill="{BLUE}">{_e(key)}</text>')
        inside = [dot for dot in dots if 0 <= month_of(dot[0]) < len(span)]
        earlier = any(month_of(d) < 0 for d, _c, _n in dots)  # sequences before the chart: the line runs off its left edge
        xs = [x_of(d) for d, _c, _n in inside]
        start = left + 2 if earlier or not xs else min(xs)
        end = max(xs) if xs else left + 8
        out.append(f'<line x1="{start:.1f}" x2="{end:.1f}" y1="{y:.1f}" y2="{y:.1f}" stroke="{GREY}" stroke-width="1.4"/>')
        if earlier:
            out.append(f'<polygon points="{left - 1},{y:.1f} {left + 5},{y - 3:.1f} {left + 5},{y + 3:.1f}" fill="{GREY}"/>')
        for (d, colour, new), x in sorted(zip(inside, xs), key=lambda pair: pair[1]):
            if new:
                out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="5.2" fill="none" stroke="{INK}" stroke-width="1.2"/>')
            out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="3" fill="{colour}" stroke="#fff" stroke-width="0.7"/>')
    for i, label in enumerate(labels):
        if i % every == 0:
            out.append(f'<text x="{left + (i + 0.5) * step:.1f}" y="{height - 7}" text-anchor="middle" font-size="8.5" fill="{MUTE}">{_e(label)}</text>')
    out.append("</svg>")
    return "".join(out)


def _cluster_graph(
    members: Mapping[str, list[dict[str, str]]], links: Sequence[Mapping[str, str]], chosen: Sequence[str]
) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    """The nodes and links of the chosen clusters, in a fixed order so that a page is reproducible."""
    nodes = sorted(
        ({"sample_id": r["sample_id"], "cluster_id": c} for c in chosen for r in members[c]),
        key=lambda node: node["sample_id"],
    )
    ids = {n["sample_id"] for n in nodes}
    # TN93 writes its links in a different order each run; sort them so the page is reproducible.
    edges = sorted(
        (dict(link) for link in links if link["source"] in ids and link["target"] in ids),
        key=lambda link: tuple(sorted((link["source"], link["target"]))),
    )
    return nodes, edges


def _cluster_map(
    members: Mapping[str, list[dict[str, str]]],
    links: Sequence[Mapping[str, str]],
    category_of: Mapping[str, str],
    names: Mapping[str, str],
    *,
    top: int = 12,
    labelled: int = 3,
    label_size: float = 7,
    added: Collection[str] = (),
    width: int = 330,
    height: int = 128,
    positions: Mapping[str, Sequence[float]] | None = None,
    radius: float = 3,
    node_labels: Mapping[str, str] | None = None,
) -> tuple[str, str] | None:
    """Inline-SVG map of the largest clusters (singletons are not drawn); None if it cannot be drawn.

    ``positions`` (from ``viz.compute_network_layout``) draws the clusters where a caller already laid them out,
    so that several maps of the same clusters (one per metadata column) put every sample in the same place.
    ``node_labels`` writes a short text (a row number) in each node, which then wants a larger ``radius``.
    """
    try:
        from . import viz
    except ImportError:  # the plotting extras (networkx, plotly) are optional
        return None
    chosen = list(names)[:top]  # the clusters the caller chose to show, in order
    nodes, edges = _cluster_graph(members, links, chosen)
    if positions is None:
        positions = viz.compute_network_layout(nodes, edges, mode="components", node_spacing="compact")
    if not positions:
        return None
    xs, ys = [p[0] for p in positions.values()], [p[1] for p in positions.values()]
    pad = 12
    scale = min((width - 2 * pad) / ((max(xs) - min(xs)) or 1), (height - 2 * pad) / ((max(ys) - min(ys)) or 1))

    def at(sample: str) -> tuple[float, float]:
        x, y = positions[sample]
        return pad + (x - min(xs)) * scale + ((width - 2 * pad) - (max(xs) - min(xs)) * scale) / 2, \
            pad + (y - min(ys)) * scale + ((height - 2 * pad) - (max(ys) - min(ys)) * scale) / 2

    out = [f'<svg viewBox="0 0 {width} {height}" role="img">']
    for edge in edges:
        first, second = sorted((edge["source"], edge["target"]))  # TN93 may report a pair either way round
        (x1, y1), (x2, y2) = at(first), at(second)
        out.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{GREY}" stroke-width="0.8"/>')
    for node in nodes:
        x, y = at(node["sample_id"])
        if node["sample_id"] in added:  # a dark halo, so it shows against every location colour
            out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{radius + 2.2:.1f}" fill="none" stroke="{INK}" stroke-width="1.2"/>')
        out.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{radius:g}" fill="{category_of[node["sample_id"]]}" stroke="#fff" stroke-width="0.7"/>')
        if node_labels:
            fill = category_of[node["sample_id"]]
            r, g, b = int(fill[1:3], 16), int(fill[3:5], 16), int(fill[5:7], 16)
            ink = INK if 0.299 * r + 0.587 * g + 0.114 * b > 150 else "#fff"
            out.append(f'<text x="{x:.1f}" y="{y + radius * 0.36:.1f}" text-anchor="middle" font-size="{radius * 0.95:.1f}" '
                       f'font-weight="600" fill="{ink}">{_e(node_labels[node["sample_id"]])}</text>')
    for cluster in chosen[:labelled]:  # name only the largest few; the rest would crowd the map
        points = [at(r["sample_id"]) for r in members[cluster]]
        x = sum(p[0] for p in points) / len(points)
        y = min(p[1] for p in points) - 6
        out.append(
            f'<text x="{x:.1f}" y="{max(y, 7):.1f}" text-anchor="middle" font-size="{label_size}" font-weight="600" fill="{INK}" '
            f'stroke="#fff" stroke-width="2.5" paint-order="stroke">{_e(names[cluster])}</text>'
        )
    out.append("</svg>")
    return "".join(out), f"{len(chosen)} largest of {len(members)} clusters"


def _weighted_layout(
    members: Mapping[str, list[dict[str, str]]], links: Sequence[Mapping[str, str]], clusters: Sequence[str], aspect: float = 1.15
) -> dict[str, tuple[float, float]]:
    """Positions for several clusters, each given room in proportion to its size.

    Every cluster is laid out alone and scaled so that its area grows with its number of sequences (so the nodes are
    equally dense in a pair and in a large cluster), then the clusters are packed in rows, the largest first.
    ``aspect`` is the width of the packing relative to a square (about 2 for a wide, short map).
    """
    from . import viz

    gap, boxes = 0.5, []
    for cluster in clusters:
        nodes, edges = _cluster_graph(members, links, [cluster])
        local = viz.compute_network_layout(nodes, edges, mode="components", node_spacing="compact")
        xs, ys = [p[0] for p in local.values()], [p[1] for p in local.values()]
        centre = ((min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2)
        extent = max(max(xs) - min(xs), max(ys) - min(ys)) or 1.0
        diameter = 1.4 * len(nodes) ** 0.5
        scale = diameter / extent
        width = (max(xs) - min(xs)) * scale
        height = (max(ys) - min(ys)) * scale
        boxes.append((cluster, local, centre, scale, max(width, 0.3), max(height, 0.3)))
    row_width = (sum((b[4] + gap) * (b[5] + gap) for b in boxes) ** 0.5) * aspect
    positions: dict[str, tuple[float, float]] = {}
    x = y = row_height = 0.0
    for cluster, local, centre, scale, width, height in boxes:
        if x and x + width > row_width:  # start a new row
            x, y, row_height = 0.0, y + row_height + gap, 0.0
        for node, (px, py) in local.items():
            positions[node] = (x + width / 2 + (px - centre[0]) * scale, y + height / 2 + (py - centre[1]) * scale)
        x += width + gap
        row_height = max(row_height, height)
    return positions


def _network_panels(
    members: Mapping[str, list[dict[str, str]]],
    links: Sequence[Mapping[str, str]],
    key_of: Mapping[str, str],
    panels: Sequence[tuple[str, Mapping[str, str], Sequence[str] | None]],
    *,
    added: Collection[str] = (),
) -> str:
    """One map of every cluster per metadata column (``title``, sample -> value, value order), all laid out alike.

    The samples sit in the same place in every panel, so a reader can follow a cluster from one column to the next.
    Only the largest clusters (the ones keyed on the first page) are lettered; no sample identifier is drawn.
    """
    try:
        from . import viz
    except ImportError:  # the plotting extras (networkx, plotly) are optional
        return ""
    clusters = [*key_of, *sorted((c for c in members if c not in key_of), key=lambda c: (-len(members[c]), c))]
    nodes, _edges = _cluster_graph(members, links, clusters)
    positions = _weighted_layout(members, links, clusters)
    if not positions:
        return ""
    names = {c: key_of.get(c, c) for c in clusters}
    out = []
    for title, value_of, order in panels:
        counts = Counter(value_of[n["sample_id"]] for n in nodes)
        ranked = [v for v in (order or ()) if v in counts] + [
            v for v, _ in counts.most_common() if v not in (order or ()) and v != NOT_RECORDED]
        colour = {v: CATEGORY_COLOURS[i] for i, v in enumerate(ranked[:len(CATEGORY_COLOURS)])}

        def paint(value: str) -> str:
            return colour.get(value, NOT_RECORDED_COLOUR if value == NOT_RECORDED else GREY)

        drawn = _cluster_map(members, links, {n["sample_id"]: paint(value_of[n["sample_id"]]) for n in nodes}, names,
                             top=len(clusters), labelled=len(key_of), label_size=9, added=added, height=340, positions=positions)
        if drawn is None:
            return ""
        swatches = [(v, colour[v]) for v in ranked if v in colour]
        if len(ranked) > len(colour):
            swatches.append(("Other", GREY))
        if NOT_RECORDED in counts:
            swatches.append((NOT_RECORDED, NOT_RECORDED_COLOUR))
        legend = "".join(f"<span><i style='background:{c}'></i>{_e(v)}</span>" for v, c in swatches)
        out.append(f"<div><h2>{_e(title)}</h2>{drawn[0]}<div class='legend'>{legend}</div></div>")
    return "".join(out)


def _category_key(counts: Counter, order: Sequence[str] | None = None) -> tuple[dict[str, str], str]:
    """A colour for each of the most common values (the rest grey) and the legend that goes with it."""
    ranked = [v for v in (order or ()) if v in counts] + [
        v for v, _ in counts.most_common() if v not in (order or ()) and v != NOT_RECORDED]
    colour = {v: CATEGORY_COLOURS[i] for i, v in enumerate(ranked[:len(CATEGORY_COLOURS)])}
    swatches = [(v, colour[v]) for v in ranked if v in colour]
    if len(ranked) > len(colour):
        swatches.append(("Other", GREY))
    if NOT_RECORDED in counts:
        swatches.append((NOT_RECORDED, NOT_RECORDED_COLOUR))
    return colour, "".join(f"<span><i style='background:{c}'></i>{_e(v)}</span>" for v, c in swatches)


def _cluster_profiles(
    members: Mapping[str, list[dict[str, str]]],
    links: Sequence[Mapping[str, str]],
    name_of: Mapping[str, str],
    place_of: Mapping[str, str],
    dates: Mapping[str, list[datetime.date]],
    active: Collection[str],
    new_ids: Collection[str] | None,
    columns: Mapping[str, str | None],
    min_size: int = 2,
) -> str:
    """Every cluster drawn once, and under it a heatmap with a row for each cluster (the page's alternative to four panels).

    The map is coloured by place and each cluster carries the number its row has in the heatmap, whose columns are the
    cluster's size, sites, first and last sample and the share of its members who are male, ATSI, recent injectors and
    who moved, with the median age. Shares are of the members with the answer recorded; a dash means none is.
    """
    try:
        from . import viz  # noqa: F401  (the plotting extras are optional)
    except ImportError:
        return ""
    clusters = sorted(members, key=lambda c: (-len(members[c]), name_of[c]))
    keys = {c: (name_of[c].rsplit("-", 1)[-1].lstrip("0") or "0") if name_of[c].rsplit("-", 1)[-1].isdigit() else name_of[c] for c in clusters}
    if len(set(keys.values())) != len(keys):  # labels from different tracks can share a number
        keys = {c: name_of[c] for c in clusters}
    colour, legend = _category_key(Counter(place_of[r["sample_id"]] for c in clusters for r in members[c]))
    positions = _weighted_layout(members, links, clusters, aspect=2.3)
    if not positions:
        return ""
    drawn = _cluster_map(members, links, {s: colour.get(v, NOT_RECORDED_COLOUR if v == NOT_RECORDED else GREY) for s, v in place_of.items()},
                         {c: keys[c] for c in clusters}, top=len(clusters), labelled=len(clusters), label_size=8,
                         added=new_ids or (), width=700, height=300, positions=positions)
    if drawn is None:
        return ""

    def share(rows: Sequence[Mapping[str, str]], column: str | None, yes) -> float | None:
        if not column:
            return None
        answers = [yes(report_value) for r in rows if (report_value := _present(r.get(column))) != NOT_RECORDED]
        answers = [a for a in answers if a is not None]
        return 100 * sum(answers) / len(answers) if answers else None

    def median_age(rows: Sequence[Mapping[str, str]]) -> float | None:
        ages = [int(r[columns["age"]]) for r in rows if columns["age"] and r[columns["age"]].strip().isdigit()]
        return statistics.median(ages) if ages else None

    sex = lambda v: True if v.lower() in ("m", "male") else False if v.lower() in ("f", "female") else None
    atsi = lambda v: v.lower() != "neither"
    injecting = lambda v: v in ("Last month", "Last 6 months")
    moved = lambda v: True if v.lower() in ("yes", "y") else False if v.lower() in ("no", "n") else None
    base = datetime.date(2000, 1, 1)
    # heading, value per cluster, how to write it, and how to shade it ("pct": 0 to 100, "rel": across the clusters)
    table: list[tuple[str, dict[str, float | None], object, str]] = [
        ("Seqs", {c: len(members[c]) for c in clusters}, lambda v: f"{v:.0f}", "rel"),
    ]
    if columns["location"]:
        table.append(("Sites", {c: len({place_of[r["sample_id"]] for r in members[c]}) for c in clusters}, lambda v: f"{v:.0f}", "rel"))
    if any(dates.get(c) for c in clusters):
        table.append(("First", {c: (dates[c][0] - base).days if dates.get(c) else None for c in clusters},
                      lambda v: f"{base + datetime.timedelta(days=int(v)):%b} ’{base + datetime.timedelta(days=int(v)):%y}", "rel"))
        table.append(("Last", {c: (dates[c][-1] - base).days if dates.get(c) else None for c in clusters},
                      lambda v: f"{base + datetime.timedelta(days=int(v)):%b} ’{base + datetime.timedelta(days=int(v)):%y}", "rel"))
    for heading, column, yes in (("Male", columns["sex"], sex), ("ATSI", columns["indigenous"], atsi),
                                 ("Injecting ≤6 mo", columns["injecting"], injecting), ("Moved", columns["moved"], moved)):
        if column:
            table.append((f"{heading} %", {c: share(members[c], column, yes) for c in clusters}, lambda v: f"{v:.0f}", "pct"))
    if columns["age"]:
        table.append(("Median age", {c: median_age(members[c]) for c in clusters}, lambda v: f"{v:g}", "rel"))
    if new_ids is not None:
        table.append(("New", {c: sum(r["sample_id"] in new_ids for r in members[c]) for c in clusters}, lambda v: f"{v:.0f}" if v else "", "rel"))

    def cell(value: float | None, write, mode: str, span: tuple[float, float]) -> str:
        if value is None:
            return f"<td style='background:{NOT_RECORDED_COLOUR};color:{MUTE}'>–</td>"
        t = value / 100 if mode == "pct" else (value - span[0]) / ((span[1] - span[0]) or 1)
        fill = _blend(RAMP_FROM, BLUE, t)
        return f"<td style='background:{fill};color:{_text_on(fill)}'>{write(value)}</td>"

    spans = {h: (min((v for v in vals.values() if v is not None), default=0), max((v for v in vals.values() if v is not None), default=1))
             for h, vals, _w, _m in table}
    head = "<th class='cid'>Cluster</th><th class='act'></th>" + "".join(f"<th>{_e(h)}</th>" for h, *_ in table)
    dot = "<i class='dot on'></i>"
    row_label = {c: name_of[c] + (f" ({keys[c]})" if keys[c] != name_of[c] else "") for c in clusters}
    body = "".join(
        f"<tr><td class='cid'>{_e(row_label[c])}</td><td class='act'>{dot if c in active else ''}</td>"
        + "".join(cell(vals[c], write, mode, spans[h]) for h, vals, write, mode in table) + "</tr>"
        for c in clusters)
    return (f"<section><div class='band'>Cluster networks</div>{drawn[0]}<div class='legend'>{legend}</div>"
            f"<p class='note'>All {len(clusters)} clusters of {min_size}+ sequences, each drawn once and sized by its number of sequences. "
            f"Colour is {'location' if columns['location'] else 'subtype'}; the number beside a cluster is the number in brackets after its label in the table below"
            f"{'; circled = new' if new_ids is not None else ''}.</p></section>"
            f"<section><div class='band'>Cluster profiles</div><table class='stats'><tr>{head}</tr>{body}</table>"
            f"<p class='note'>One row per cluster, largest first (● = a sample in the last 6 months). Shading runs from pale (low) to dark (high): "
            f"percentages from 0 to 100, the other columns from the lowest to the highest cluster. Percentages are of the members "
            f"with the answer recorded; a dash means none is.</p></section>")


def _method_text(params: Mapping[str, object]) -> str:
    distance = params.get("distance") or "tn93"
    primary = "snp" if distance == "snp" else "tn93"
    region = str(params.get("region") or "e1-e2")
    raw = params.get("threshold")
    try:
        threshold = methods.resolve_threshold(region, float(raw) if raw not in (None, "", "None", "null") else None, distance=primary)
        rule = f"pairs with {'SNP p' if primary == 'snp' else 'TN93 '}distance ≤ {threshold:g} are linked"
    except (ValueError, TypeError):
        rule = "pairs closer than the clustering threshold are linked"
    text = (
        f"Sequences are assigned a subtype, aligned to the {region.upper()} region and clustered within subtype: "
        f"{rule} and clusters are the connected groups. "
    )
    return text


def _logo_html(logo: Path | None) -> str:
    if logo is None:
        return ""
    mime = mimetypes.guess_type(logo.name)[0] or "image/png"
    return f'<img src="data:{mime};base64,{base64.b64encode(logo.read_bytes()).decode()}" alt="logo">'


WINDOW_CAP_MONTHS = 36  # the time charts show at most this many months unless told otherwise


def _months_before(d: datetime.date, n: int) -> datetime.date:
    year, month = divmod(d.year * 12 + d.month - 1 - n, 12)
    return datetime.date(year, month + 1, min(d.day, calendar.monthrange(year, month + 1)[1]))


def _window_start(first: tuple[int, int], latest: tuple[int, int], chart_from: datetime.date | None,
                  chart_months: int | None) -> tuple[int, int]:
    """First month of the time charts: a given date, or ``chart_months`` back from the latest month, else the whole
    study up to ``WINDOW_CAP_MONTHS``. Never before the first sample, never after the latest."""
    if chart_from is not None:
        start = (chart_from.year, chart_from.month)
    else:
        index = latest[0] * 12 + latest[1] - 1 - ((chart_months or WINDOW_CAP_MONTHS) - 1)
        start = (index // 12, index % 12 + 1)
    return min(max(start, first), latest)


def _delta(now: int, before: int | None) -> str:
    return f" <em>+{now - before}</em>" if before is not None and now > before else ""


def _pct(a: int, b: int) -> str:
    return f"{100 * a / b:.0f}%" if b else "–"


def _band(age: int) -> str:
    return "<25" if age < 25 else "25–34" if age < 35 else "35–44" if age < 45 else "45–54" if age < 55 else "55+"


def _present(value: str | None) -> str:
    value = (value or "").strip()
    return "Not recorded" if value.lower() in MISSING else value


def _breakdown(title: str, keyed: Sequence[tuple[str, bool]], min_cell: int, order: Sequence[str] | None = None,
               note: str = "") -> str:
    """A small table of (label, sequences, % in a cluster). Tiny categories are pooled; missing is shown, in grey."""
    n_by: Counter[str] = Counter()
    c_by: Counter[str] = Counter()
    for label, in_cluster in keyed:
        n_by[label] += 1
        c_by[label] += in_cluster
    named = {k: v for k, v in n_by.items() if k != "Not recorded"}
    if order is not None:
        order = [*order, *(k for k in sorted(named) if k not in order)]  # a value nobody anticipated is still shown
    else:
        order = [k for k, _ in sorted(named.items(), key=lambda kv: (-kv[1], kv[0]))]
        small = [k for k in order if named[k] < min_cell]
        if len(small) > 1:
            for k in small:
                n_by["Other"] += n_by.pop(k)
                c_by["Other"] += c_by.pop(k)
            order = [k for k in order if k not in small] + ["Other"]
    labels = [k for k in order if n_by.get(k)] + (["Not recorded"] if n_by.get("Not recorded") else [])
    peak = max((n_by[k] for k in labels), default=1)
    body = ""
    for k in labels:
        missing = k == "Not recorded"
        share = 100 * n_by[k] / peak
        shade = "#e6e9ef" if missing else "#d3e0f3"  # the bar is the label cell's background, so every panel lines up
        style = f"background:linear-gradient(90deg,{shade} {share:.0f}%,transparent {share:.0f}%)" + (f";color:{MUTE}" if missing else "")
        body += (f"<tr><td class='lab' style='{style}'>{_e(k)}</td>"
                 f"<td class='num'>{n_by[k]}</td><td class='num'>{_pct(c_by[k], n_by[k])}</td></tr>")
    small = f" <small>{_e(note)}</small>" if note else ""
    return (f"<table class='demo'><colgroup><col style='width:60%'><col style='width:15%'><col style='width:25%'></colgroup>"
            f"<tr class='hd'><th class='title'>{_e(title)}{small}</th><th class='num'>Seqs</th><th class='num'>In cluster</th></tr>"
            f"{body}</table>")


# What a sequencing-status list can say about a sample that never reached the input FASTA, in the order the report lists them.
# ``sequenced`` means sequencing was attempted, so the sample belongs in the FASTA (an all-N consensus too). Pass, Borderline
# and Fail, the words an earlier list used, are read as ``sequenced``: pass or fail is decided during clustering.
_NOT_IN_RUN = {"not attempted": "not sequenced", "not sequenced": "not sequenced", "pending": "awaiting sequencing"}
_SEQUENCED = {"sequenced", "pass", "borderline", "fail"}
_REPORTED_DONE = "marked sequenced but not in the input"


def read_sequencing_status(path: Path) -> dict[str, str]:
    """``sample_id -> status`` from a CSV with ``sample_id`` and ``status`` columns (names matched ignoring case and spaces).

    A trailing subtype or repeat tag on an ID (``_1a``, ``_3a_TR2``) is dropped, so ``S_1a`` and ``S_3a`` are one sample,
    ``S``, and the first row's status is kept.
    """
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        names = {(name or "").strip().casefold(): name for name in reader.fieldnames or []}
        if "sample_id" not in names or "status" not in names:
            raise ValueError(f"{path}: the sequencing status file needs 'sample_id' and 'status' columns, found {list(names)}")
        out: dict[str, str] = {}
        for row in reader:
            sample = variants.strip_id_tag((row[names["sample_id"]] or "").strip())
            if sample:
                out.setdefault(sample, (row[names["status"]] or "").strip())  # a repeated ID keeps its first status
    return out


def _sequenced_samples(audit: Sequence[Mapping[str, str]]) -> set[str]:
    """The samples in the run's input: renamed mixed-infection variants (``S__v2``) count once, as ``S``."""
    return {r.get("base_sample_id") or r["sample_id"] for r in audit}


def _reconcile_status(status: Mapping[str, str], sequenced: set[str]) -> tuple[Counter, list[str], list[str]]:
    """Samples the sheet lists that are not in the input, counted by what the sheet says, plus warnings.

    The input FASTA decides what was sequenced; the sheet only adds samples that never reached it (not
    sequenced, pending, failed), because it need not list every sample (residuals, older batches) and
    a failed sample is not necessarily in the FASTA. An ID that matches a sequenced sample ignoring case or
    spaces is that sample, not an extra one.
    """
    folded = {s.casefold() for s in sequenced}
    absent: Counter = Counter()
    warnings: list[str] = []
    reported: list[str] = []
    unknown: Counter = Counter()
    for sample, value in status.items():
        if sample in sequenced:
            continue
        if sample.casefold() in folded:
            warnings.append(f"{sample}: matched to the input sample that differs only in letter case")
            continue
        key = re.sub(r"[\s_-]+", " ", value.casefold())  # Not_attempted, not-attempted and "not attempted" are one word
        if key in _NOT_IN_RUN:
            absent[_NOT_IN_RUN[key]] += 1
        elif key in _SEQUENCED:
            absent[_REPORTED_DONE] += 1
            reported.append(sample)
        else:
            unknown[value or "(blank)"] += 1
            absent[f"status '{value or '(blank)'}'"] += 1
    if reported:
        shown = ", ".join(sorted(reported)[:10]) + (" ..." if len(reported) > 10 else "")
        warnings.append(f"{len(reported)} sample(s) the status file marks as sequenced are not in the input FASTA, "
                        f"which should hold every sample with sequencing attempted (an all-N consensus too): {shown}")
    if unknown:
        warnings.append("unrecognised status value(s) in the status file: " + ", ".join(f"{k} ({n})" for k, n in unknown.items()))
    return absent, reported, warnings


def _not_in_run_note(absent: Counter) -> str:
    order = [*dict.fromkeys(_NOT_IN_RUN.values()), _REPORTED_DONE]
    parts = [f"{absent[k]} {k}" for k in order if absent[k]] + [f"{n} {k}" for k, n in absent.items() if k not in order]
    return f"<p class='notrun'>Collected but not in this run: {_e(', '.join(parts))}.</p>" if parts else ""


def _state_of(rows: Sequence[Mapping[str, str]], received: int | None, date: datetime.date | None, collected: int | None = None) -> dict:
    """What a report showed, in a form that lets the next one say what changed."""
    named = Counter(r["cluster_label"] for r in rows if int(r["cluster_size"]) > 1 and r.get("cluster_label") not in (None, "", "UNASSIGNED"))
    return {"date": date.isoformat() if date else "", "collected": collected or received, "received": received, "passed": len(rows),
            "clustered": sum(int(r["cluster_size"]) > 1 for r in rows), "sizes": dict(named),
            "ids": sorted(r["sample_id"] for r in rows)}


def _run_state(run_dir: Path) -> dict:
    earlier = _read(run_dir / "metadata.surviving_samples.csv") or _read(run_dir / "clusters.csv")
    if not earlier:
        raise FileNotFoundError(f"{run_dir} has no metadata.surviving_samples.csv: is it a finished run?")
    info_file = run_dir / "run_info.json"
    created = json.loads(info_file.read_text()).get("created", "") if info_file.exists() else ""
    return _state_of(earlier, len(_sequenced_samples(_read(run_dir / "sample_audit.csv"))) or None,
                     datetime.date.fromisoformat(created[:10]) if created else None)


def read_snapshot(registry: Path) -> dict | None:
    """What the last report that was saved to this registry showed, if there was one."""
    path = registry / labels.SNAPSHOT_FILE
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else None


def write_snapshot(registry: Path, state: dict) -> None:
    registry.mkdir(parents=True, exist_ok=True)
    tmp = registry / (labels.SNAPSHOT_FILE + ".tmp")
    tmp.write_text(json.dumps(state), encoding="utf-8")
    os.replace(tmp, registry / labels.SNAPSHOT_FILE)


def _compare_state(previous: Mapping[str, object], rows: Sequence[Mapping[str, str]],
                   members: Mapping[str, list[dict[str, str]]], name_of: Mapping[str, str]) -> dict:
    """What changed since ``previous``, matching clusters by their persistent label."""
    if not any(r.get("cluster_label") not in (None, "", "UNASSIGNED") for r in rows):
        raise ValueError("a comparison with an earlier report needs persistent cluster labels: use a registry (--registry)")
    was = previous["sizes"]
    change = {c: len(m) - was.get(name_of[c], 0) for c, m in members.items()}
    return {
        "date": datetime.date.fromisoformat(previous["date"]) if previous.get("date") else None,
        "collected": previous.get("collected"),
        "received": previous.get("received"),
        "passed": previous["passed"],
        "clustered": previous["clustered"],
        "new_ids": {r["sample_id"] for r in rows} - set(previous["ids"]),
        "new": {c for c in members if name_of[c] not in was},
        "grown": {c for c, d in change.items() if d > 0 and name_of[c] in was},
        "change": change,
    }


def find_chrome() -> str | None:
    """A Chrome or Chromium to print the page to PDF (``HCV_CHROME`` names one explicitly)."""
    candidates = [os.environ.get("HCV_CHROME") or "", "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
                  "/Applications/Chromium.app/Contents/MacOS/Chromium"]
    for candidate in candidates:
        if candidate and Path(candidate).is_file():
            return candidate
    return next((found for name in ("google-chrome", "google-chrome-stable", "chromium", "chromium-browser", "chrome")
                 if (found := shutil.which(name))), None)


def _launch(command: list[str]) -> None:
    subprocess.run(command, capture_output=True, timeout=120, check=False)


def write_pdf(html: Path, pdf: Path) -> Path | None:
    """Print the report to an A4 PDF (a page for each page of the report); None if there is no Chrome or it failed."""
    chrome = find_chrome()
    if chrome is None:
        return None
    with tempfile.TemporaryDirectory() as profile:
        command = [chrome, "--headless=new", "--disable-gpu", "--no-pdf-header-footer", f"--user-data-dir={profile}",
                   f"--print-to-pdf={pdf}", html.resolve().as_uri()]
        if hasattr(os, "geteuid") and os.geteuid() == 0:  # a container runs as root, where Chrome needs this
            command.insert(1, "--no-sandbox")
        try:
            _launch(command)
        except (OSError, subprocess.TimeoutExpired):
            return None
    return pdf if pdf.is_file() and pdf.stat().st_size > 0 else None


def build_report(
    run_dir: Path,
    out: Path | None = None,
    *,
    title: str = DEFAULT_TITLE,
    logo: Path | None = None,
    no_logo: bool = False,
    location_column: str | None = None,
    date_column: str | None = None,
    age_column: str | None = None,
    sex_column: str | None = None,
    diagnosis_column: str | None = None,
    injecting_column: str | None = None,
    indigenous_column: str | None = None,
    min_cell: int = 5,
    since: Path | None = None,
    registry: Path | None = None,
    save_snapshot: bool = False,
    sequencing_status: Path | None = None,
    chart_from: datetime.date | None = None,
    chart_months: int | None = None,
    active_months: int = 6,
    active_only: bool = False,
    report_date: datetime.date | None = None,
    network_page: bool = False,
    network_style: str = "heatmap",
    min_cluster_size: int = 2,
) -> Path:
    """Write the report for the run in ``run_dir`` (default ``run_dir/report.html``).

    Reads ``sample_audit.csv`` and ``metadata.surviving_samples.csv`` (or ``clusters.csv``)
    and, where present, ``links.csv``, ``label_changes.csv`` and ``run_info.json``. Metadata
    columns are recognised by name (see ``COLUMN_NAMES``) unless named; a column the run's
    table lacks leaves its section out. ``since`` is the output folder of an earlier run
    (made with the same label registry): clusters are then flagged new or grown since it.
    Without ``since``, the report is compared with the last one saved to ``registry`` (see
    ``save_snapshot``), so "since the last report" needs no folder to be remembered. ``logo``
    defaults to the bundled H2Seq logo; ``no_logo`` leaves it out. ``sequencing_status`` is a CSV of
    ``sample_id,status`` (see ``_reconcile_status``): the samples it lists that are not in the run's input
    are added to the funnel's "samples collected", and warnings about it go to stderr.
    The two time charts start at ``chart_from``, or ``chart_months`` back from the latest sample;
    by default they show the whole study up to 36 months. A cluster is active if it has a sample
    in the last ``active_months`` months of the data; ``active_only`` limits the map, timelines and
    largest-clusters table to those (they otherwise show the largest clusters of all time).
    ``network_page`` adds a second page (off by default). ``network_style="heatmap"`` (the default) draws every
    cluster once, under a heatmap with a row of statistics for each cluster; ``"panels"`` draws a map of every
    cluster for each of location, age, sex and injecting drug use instead. The network page shows only clusters
    of ``min_cluster_size`` or more sequences (2 by default: every cluster).
    """
    if min_cluster_size < 2:
        raise ValueError(f"min_cluster_size must be at least 2 (a cluster has two or more sequences), got {min_cluster_size}")
    if network_style not in ("panels", "heatmap"):
        raise ValueError(f"network_style must be 'panels' or 'heatmap', got {network_style!r}")
    out = out or run_dir / REPORT_FILENAME
    audit = _read(run_dir / "sample_audit.csv")
    rows = _read(run_dir / "metadata.surviving_samples.csv") or _read(run_dir / "clusters.csv")
    if not audit or not rows:
        raise FileNotFoundError(f"{run_dir} has no sample_audit.csv and metadata.surviving_samples.csv: is it a finished run?")
    links = _read(run_dir / "links.csv")
    events_file = run_dir / "label_changes.csv"
    events = _read(events_file)
    info_file = run_dir / "run_info.json"
    info = json.loads(info_file.read_text()) if info_file.exists() else {}
    params = info.get("parameters", {})
    report_date = report_date or datetime.date.today()
    created = info.get("created", "")
    cutoff = datetime.date.fromisoformat(created[:10]) if created else report_date

    fields = list(rows[0])
    loc = _pick(fields, location_column, "location")
    age_col, sex_col = _pick(fields, age_column, "age"), _pick(fields, sex_column, "sex")
    diag_col, inj_col = _pick(fields, diagnosis_column, "diagnosis"), _pick(fields, injecting_column, "injecting")
    ind_col = _pick(fields, indigenous_column, "indigenous")
    date_col = _pick(fields, date_column, "date")

    left_out = {r["sample_id"] for r in _read(run_dir / variants.EXCLUDED_FILENAME)}
    sequenced = _sequenced_samples(audit) - left_out  # samples the run was told to exclude are outside this report
    received = len(sequenced)
    absent: Counter = Counter()
    if sequencing_status is not None:
        status = {sample: value for sample, value in read_sequencing_status(sequencing_status).items() if sample not in left_out}
        absent, _, status_warnings = _reconcile_status(status, sequenced)
        for warning in status_warnings:
            print(f"Warning: {warning}", file=sys.stderr)
    passed = sum(r["overall_status"] == "pass" for r in audit)
    in_cluster = [int(r["cluster_size"]) > 1 for r in rows]
    clustered = [r for r, c in zip(rows, in_cluster) if c]
    members: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in clustered:
        members[r["cluster_id"]].append(r)
    spanning = {c for c, m in members.items() if len({r[loc] for r in m}) > 1} if loc else set()
    in_spanning = sum(len(members[c]) for c in spanning)
    sizes = sorted((len(m) for m in members.values()), reverse=True)
    name_of = {c: (m[0].get("cluster_label") or c) if m[0].get("cluster_label") != "UNASSIGNED" else c for c, m in members.items()}
    previous = _run_state(since) if since is not None else (read_snapshot(registry) if registry is not None else None)
    growth = None
    if previous is not None:
        try:
            growth = _compare_state(previous, rows, members, name_of)
        except ValueError:
            if since is not None:  # asked for explicitly: say why it cannot be done
                raise
    if no_logo:
        logo = None
    elif logo is None and DEFAULT_LOGO is not None and DEFAULT_LOGO.is_file():
        logo = DEFAULT_LOGO

    # the two rows of headline numbers
    collected = received + sum(absent.values())  # without a status file, every sample received counts as collected
    funnel = [(collected, "samples collected", None, growth and (growth["collected"] or growth["received"])),
              (received, "sequenced", _pct(received, collected), growth and growth["received"]),
              (passed, "passed QC and genotyped", _pct(passed, received), growth and growth["passed"]),
              (len(clustered), "in a cluster", _pct(len(clustered), passed), growth and growth["clustered"])]
    funnel_html = "".join(
        (f"<div class='arrow'><span>→</span><small>{share}</small></div>" if share else "")
        + f"<div class='step{' red' if i == len(funnel) - 1 else ''}'><b>{n}{_delta(n, was)}</b><span>{_e(label)}</span></div>"
        for i, (n, label, share, was) in enumerate(funnel)
    )
    kinds = Counter(ev["event"] for ev in events)
    joined = len({ev["label"] for ev in events if ev["event"] == "joined"})  # existing clusters this run added sequences to
    labelled = len({r["cluster_label"] for r in clustered if r.get("cluster_label") not in (None, "", "UNASSIGNED")})
    first_run = bool(events) and kinds["created"] >= labelled > 0 and not (joined or kinds["merged"] or kinds["split"])
    # the same tiles in every report; the last two are "–" when there is nothing earlier to compare with
    if growth:
        new_clusters, grown_clusters = len(growth["new"]), len(growth["grown"])
    elif events and not first_run:
        new_clusters, grown_clusters = kinds["created"], joined
    else:
        new_clusters = grown_clusters = "–"
    tiles = [(len(members), "clusters (2+ sequences)"), (sum(s >= 3 for s in sizes), "clusters of 3+ sequences"),
             (sizes[0] if sizes else 0, "sequences in largest cluster")]
    if loc:
        tiles.append((len(spanning), f"across 2+ locations ({_pct(len(spanning), len(members))})"))
    tiles += [(new_clusters, "new clusters since last report"), (grown_clusters, "existing clusters that grew")]
    tiles_html = "".join(f"<div class='kpi red'><b>{n}</b><span>{_e(label)}</span></div>" for n, label in tiles)

    # who is in the data
    demo: list[str] = []
    if age_col:
        ages = [int(r[age_col]) if r[age_col].strip().isdigit() else None for r in rows]
        known = sorted(a for a in ages if a is not None)
        note = ""
        if len(known) >= 4:
            q1, _, q3 = statistics.quantiles(known, n=4)
            note = f"median {statistics.median(known):g}, IQR {q1:.0f}–{q3:.0f}"  # ages are whole years; quartiles of a small sample are not
        demo.append(_breakdown("Age", [(_band(a) if a is not None else "Not recorded", c) for a, c in zip(ages, in_cluster)],
                               min_cell, order=["<25", "25–34", "35–44", "45–54", "55+"], note=note))
    sex_names = {"M": "Male", "F": "Female"}
    indigenous = lambda v: "Not recorded" if v == "Not recorded" else ("Neither" if v.lower() == "neither" else "Aboriginal and/or TSI")
    for column, heading, names, order in (
        (sex_col, "Sex", sex_names, None),
        (ind_col, "Indigenous status", {}, ["Aboriginal and/or TSI", "Neither"]),
        (inj_col, "Injecting drug use", {}, INJECTING_BINS),
        (diag_col, "How diagnosed", {}, None),
    ):
        if column:
            keyed = [(_present(r[column]), c) for r, c in zip(rows, in_cluster)]
            keyed = [((indigenous(v) if column == ind_col else names.get(v, v)), c) for v, c in keyed]
            demo.append(_breakdown(heading, keyed, min_cell, order=order))
    # keep the panels in order and split them where the taller of the two columns is shortest, so the two end level
    rows_in = [p.count("<tr>") for p in demo]
    split = min(range(len(demo) + 1), key=lambda i: max(sum(rows_in[:i]), sum(rows_in[i:])))
    first_column, second_column = demo[:split], demo[split:]
    demo_html = (f"<div><h2>Who is in the data</h2><div class='demos'><div>{''.join(first_column)}</div><div>{''.join(second_column)}</div></div>"
                 f"<p class='note'>Passing QC. Bars: relative size. In cluster: share of the group in a cluster.</p></div>") if demo else ""

    # by location
    group_of: dict[str, str] = {}
    location_html = ""
    if loc:
        per_location = Counter(r[loc] for r in rows)
        named = [k for k, _ in sorted(per_location.items(), key=lambda kv: (-kv[1], kv[0]))][:MAX_LOCATIONS]
        group_of = {k: (k if k in named else "other") for k in per_location}
        stats: dict[str, dict] = defaultdict(lambda: {"seqs": 0, "clustered": 0, "clusters": set()})
        for r, c in zip(rows, in_cluster):
            s = stats[group_of[r[loc]]]
            s["seqs"] += 1
            if c:
                s["clustered"] += 1
                s["clusters"].add(r["cluster_id"])
        n_other = sum(g == "other" for g in group_of.values())
        body = "".join(
            f"<tr><td class='gt'>{_e(f'Other sites ({n_other})' if name == 'other' else name)}</td><td class='num'>{s['seqs']}</td>"
            f"<td class='num'>{s['clustered']}</td><td class='num'>{_pct(s['clustered'], s['seqs'])}</td>"
            f"<td class='num'>{len(s['clusters'])}</td><td class='num'>{len(s['clusters'] & spanning)}</td></tr>"
            for name, s in sorted(stats.items(), key=lambda kv: (kv[0] == "other", -kv[1]["seqs"], kv[0])))
        body += (f"<tr class='total'><td class='gt'>All</td><td class='num'>{len(rows)}</td><td class='num'>{len(clustered)}</td>"
                 f"<td class='num'>{_pct(len(clustered), len(rows))}</td><td class='num'>{len(members)}</td><td class='num'>{len(spanning)}</td></tr>")
        location_html = (
            "<div><h2>By location</h2><table><tr><th>Location</th><th class='num'>Seqs</th><th class='num'>In cluster</th>"
            "<th class='num'>%</th><th class='num'>Clusters</th><th class='num'>Multi-site</th></tr>"
            f"{body}</table><p class='note'>A cluster counts at every location it includes (multi-site: it includes another location too), "
            f"so rows add up to more than the total.</p></div>")

    # collection months, largest clusters, cluster map
    if chart_months is not None and chart_months < 1 or active_months < 1:
        raise ValueError("--chart-months and --active-months must be at least 1")
    date_of = {r["sample_id"]: _parse_date(r.get(date_col)) for r in rows} if date_col else {}
    latest = max((d for d in date_of.values() if d), default=None)
    cluster_dates = {c: sorted(d for r in m if (d := date_of.get(r["sample_id"]))) for c, m in members.items()}
    active = {c for c, ds in cluster_dates.items() if ds and ds[-1] >= _months_before(latest, active_months)} if latest else set()
    if active_only and not latest:
        raise ValueError("--active-only needs collection dates: the run's table has no usable date column (see --date-column)")
    # the largest clusters of all time, unless only the active ones are wanted
    top = sorted((c for c in members if c in active or not active_only), key=lambda c: (-len(members[c]), c))
    key_of = dict(zip(top[:MAP_CLUSTERS], "abcdefghij"))  # the clusters on the map and the timelines, and their keys in the table
    shown = [r for c in key_of for r in members[c]]
    by = (lambda r: r[loc]) if loc else (lambda r: r["genotype"])
    order = [v for v, _ in Counter(by(r) for r in shown).most_common(len(CATEGORY_COLOURS))]
    palette = {v: CATEGORY_COLOURS[i] for i, v in enumerate(order)}
    value_of = {r["sample_id"]: by(r) if by(r) in palette else "other" for r in shown}
    palette["other"] = GREY
    new_ids = growth["new_ids"] if growth else set()

    months_html = ""
    range_text = ""  # what the data cover, for the header
    all_months = Counter((d.year, d.month) for d in date_of.values() if d)
    if all_months:
        first, last = _window_start(min(all_months), max(all_months), chart_from, chart_months), max(all_months)
        span = [(y, m) for y in range(first[0], last[0] + 1) for m in range(1, 13) if first <= (y, m) <= last]
        labels = [datetime.date(y, m, 1).strftime("%b") + (f" ’{str(y)[2:]}" if m == 1 or i == 0 else "") for i, (y, m) in enumerate(span)]
        hidden = sum(n for k, n in all_months.items() if k < first)
        range_text = f"Samples collected {datetime.date(*min(all_months), 1):%b %Y} to {datetime.date(*last, 1):%b %Y}"
        if left_out:
            range_text += f" · {len(left_out)} sample{'s' if len(left_out) != 1 else ''} left out on request"
        if hidden:  # only the two time charts are windowed; everything else counts every sequence
            range_text += f" · time charts from {datetime.date(*first, 1):%b %Y}"
        earlier = f"; {hidden} earlier not shown" if hidden else ""
        months_html = (f"<div><h2>Sequences by collection month</h2>{_bars([all_months.get(k, 0) for k in span], labels, BLUE, every=4, height=125)}"
                       f"<p class='note'>{sum(all_months.values()) - hidden} sequences, {datetime.date(*first, 1):%b %Y} to {datetime.date(*last, 1):%b %Y}{earlier}.</p></div>")
        lines = [(key_of[c], [(d, palette[value_of[r["sample_id"]]], r["sample_id"] in new_ids)
                              for r in members[c] if (d := date_of.get(r["sample_id"]))]) for c in key_of]
        lines = [(key, dots) for key, dots in lines if dots]
        if lines:
            months_html += (f"<div><h2>Cluster timelines</h2>{_timelines(lines, span, labels, height=125)}"
                            f"<p class='note'>Dots are sequences; rows and colours match the map"
                            f"{'; circled = new' if growth else ''}{'; ◂ = continues earlier' if hidden else ''}.</p></div>")
        months_html = f"<div class='stack'>{months_html}</div>"
    top_html = ""
    if members:
        body = ""
        for c in top[:MAP_CLUSTERS]:
            ds = cluster_dates[c]
            first_cell = f"<td>{ds[0]:%b} ’{ds[0]:%y}</td>" if ds else "<td>–</td>"
            dot = f"<i class='dot {'on' if c in active else 'off'}'></i>"  # filled: a sample in the last few months
            last_cell = f"<td class='last'>{dot}{ds[-1]:%b} ’{ds[-1]:%y}</td>" if ds else "<td>–</td>"
            sites = f"<td class='num'>{len({r[loc] for r in members[c]})}</td>" if loc else ""
            moved = "<td class='num'>–</td>"  # the column is always there; it only has values when there is an earlier report
            if growth:
                d = growth["change"][c]
                moved = ("<td><b class='new'>NEW</b></td>" if c in growth["new"] else f"<td class='num up'>+{d}</td>" if d > 0 else moved)
            body += (f"<tr><td class='key'>{key_of[c]}</td><td>{_e(name_of[c])}</td><td class='num'>{len(members[c])}</td>{moved}{sites}"
                     f"{first_cell}{last_cell}</tr>")
        site_head = "<th class='num'>Sites</th>" if loc else ""
        change_head = "<th class='num'>Change</th>"
        top_html = (f"<div><h2>Largest clusters</h2><table><tr><th></th><th>Label</th><th class='num'>Seqs</th>{change_head}{site_head}"
                    f"<th>First</th><th>Last sample</th></tr>{body}</table><p class='note'>Letters match the map"
                    f"{f'; ● = a sample in the last {active_months} months' if latest else ''}{'; active clusters only' if active_only else ''}.</p></div>")
    map_html = ""
    if members and links:
        drawn = _cluster_map(members, links, {s: palette[v] for s, v in value_of.items()}, key_of, top=MAP_CLUSTERS,
                             labelled=MAP_CLUSTERS, label_size=10, added=new_ids, height=160)
        if drawn:
            svg, _caption = drawn
            used = set(value_of.values())
            legend = "".join(f"<span><i style='background:{palette[v]}'></i>{_e('Other sites' if v == 'other' else v)}</span>"
                             for v in [*order, "other"] if v in used)
            map_html = (f"<div><h2>Cluster map</h2>{svg}<div class='legend'>{legend}</div><p class='note'>{len(key_of)} largest of "
                        f"{f'{len(top)} active clusters ({len(members)} in all)' if active_only else f'{len(members)} clusters'}{'' if loc else '; colour is subtype'}"
                        f"{'; circled = new' if growth else ''}.</p></div>")

    # page two: a map of every cluster for each metadata column the run has
    network_html = ""
    kept = {c: m for c, m in members.items() if len(m) >= min_cluster_size}  # the clusters the network page draws
    if network_page and kept and links:
        age_band = lambda r: _band(int(r[age_col])) if r[age_col].strip().isdigit() else NOT_RECORDED
        panels = [(title, {r["sample_id"]: value(r) for r in clustered}, order) for title, column, value, order in (
            ("Location", loc, lambda r: _present(r[loc]), None),
            ("Age", age_col, age_band, ["<25", "25–34", "35–44", "45–54", "55+"]),
            ("Sex", sex_col, lambda r: sex_names.get(_present(r[sex_col]), _present(r[sex_col])), None),
            ("Injecting drug use", inj_col, lambda r: _present(r[inj_col]), INJECTING_BINS),
        ) if column]
        drawn_panels = _network_panels(kept, links, {c: k for c, k in key_of.items() if c in kept}, panels, added=new_ids) if panels and network_style == "panels" else ""
        profiles = ""
        if network_style == "heatmap":
            place = {r["sample_id"]: (_present(r[loc]) if loc else r["genotype"]) for r in clustered}
            profiles = _cluster_profiles(
                kept, links, name_of, place, cluster_dates, active, new_ids if growth else None,
                {"location": loc, "age": age_col, "sex": sex_col, "indigenous": ind_col, "injecting": inj_col,
                 "moved": _pick(fields, None, "moved")}, min_cluster_size)
        if profiles:
            network_html = (f"<div class='page'>@HEADER@{profiles}<footer><b>Interpretation.</b> A cluster shows genetic similarity "
                            f"and is a lead for epidemiological follow-up, not proof of transmission. No patient identifiers are shown.</footer></div>")
        elif drawn_panels:
            network_html = (
                f"<div class='page'>@HEADER@<section><div class='band'>Cluster networks</div><div class='panels'>{drawn_panels}</div>"
                f"<p class='note'>All {len(kept)} clusters of {min_cluster_size}+ sequences, each sequence in the same place in every panel; "
                f"a line joins two sequences within the clustering threshold. The {sum(c in kept for c in key_of)} largest clusters are lettered as on the first page"
                f"{'; circled = new' if growth else ''}. Colours are chosen for each panel and mean nothing across panels.</p></section>"
                f"<footer><b>Interpretation.</b> A cluster shows genetic similarity and is a lead for epidemiological follow-up, "
                f"not proof of transmission. No patient identifiers are shown.</footer></div>")

    def columns(*blocks: str, widths: str = "1fr") -> str:
        blocks = tuple(b for b in blocks if b)
        template = f"repeat({len(blocks)},1fr)" if len(blocks) != 2 else widths
        return f"<div class='cols' style='grid-template-columns:{template}'>{''.join(blocks)}</div>" if blocks else ""

    sequence_block = columns(months_html, demo_html, widths="0.85fr 1.15fr")
    cluster_block = columns(location_html, f"<div class='stack'>{map_html}{top_html}</div>" if map_html or top_html else "", widths="1fr 1fr")

    # what changed in the registry
    if growth:
        bits = [f"{len(growth['new_ids'])} new sequences", f"{len(growth['new'])} new cluster(s)",
                f"{len(growth['grown'])} existing cluster(s) grew (+{sum(growth['change'][c] for c in growth['grown'])} sequences)"]
        since_text = f"the report of {_long_date(growth['date'])}" if growth["date"] else "the earlier run"
        since_html = f"<b>Since {since_text}:</b> {', '.join(bits)}."
    elif events_file.exists():
        text = (f"{kinds['created']} new cluster(s) named (first run in this registry, so every cluster is new)" if first_run else
                f"{kinds['created']} new, {joined} grown, {kinds['merged']} merged, {kinds['split']} split cluster(s)")
        since_html = f"<b>Since last report:</b> {text}."
    else:
        since_html = ("<b>Since last report:</b> not tracked. Run with a cluster registry (<code>--registry</code>) to report "
                 "new, grown, merged and split clusters.")

    range_html = f"<p class='range'>{range_text}</p>" if range_text else ""
    header_html = (f"<header>{_logo_html(logo)}<div><h1>{_e(title)}</h1><p>Hepatitis C virus genomic surveillance</p>{range_html}</div>"
                   f"<div class='meta'><b>{_long_date(report_date)}</b>Data to {_long_date(cutoff)}</div></header>")
    page = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>{_e(title)}</title><style>{_css()}</style></head><body>
<div class="toolbar"><button onclick="window.print()">Save as PDF</button><span>Opens your browser's print window: choose “Save as PDF” as the destination.</span></div>
<div class="page">
{header_html}
<section><div class="band">Sequence information</div><div class="funnel">{funnel_html}</div>{sequence_block}</section>
<section><div class="band">Cluster information</div><div class="kpis">{tiles_html}</div>{cluster_block}</section>
<section class="callout">{since_html}</section>
<footer><b>Method.</b> {_method_text(params)}Pipeline hcv-cluster {_e(info.get("pipeline_version", __version__))}.<br>
<b>Interpretation.</b> A cluster shows genetic similarity and is a lead for epidemiological follow-up, not proof of transmission. Counts are of sequences, not people. No patient identifiers are shown.</footer>
</div>
{network_html.replace("@HEADER@", header_html)}
<script>{_FIT_SCRIPT}</script></body></html>"""
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page, encoding="utf-8")
    if save_snapshot and registry is not None and any(r.get("cluster_label") not in (None, "", "UNASSIGNED") for r in rows):
        write_snapshot(registry, _state_of(rows, received, report_date, collected))  # the next report compares with this one
    return out


def add_page_options(parser: argparse.ArgumentParser, prefix: str = "", adv=lambda text: text) -> None:
    """The options that shape the report's pages, defined once for ``hcv-report`` and ``hcv-cluster run``.

    ``hcv-cluster run`` gives each name the prefix ``report-`` (``--report-network-page``), so the two commands cannot drift
    apart. ``adv`` marks the help of the options that ``hcv-cluster run`` keeps under ``--help-advanced``.
    """
    flag = lambda name: f"--{prefix}{name}"  # noqa: E731
    parser.add_argument(flag("title"), metavar="STR", default=None, help=adv(f"Report heading (default: {DEFAULT_TITLE})"))
    parser.add_argument(flag("logo"), type=Path, metavar="FILE", default=None,
                        help=adv("PNG, JPG or SVG for the top of the page (default: the bundled H2Seq logo)"))
    parser.add_argument(flag("no-logo"), action="store_true", help=adv("Leave the logo out"))
    parser.add_argument(flag("network-page"), action="store_true",
                        help="Add a second page that draws every cluster once, under a heatmap with a row of statistics for each (off by default)")
    parser.add_argument(flag("network-style"), choices=("heatmap", "panels"), default="heatmap",
                        help=adv(f"With {flag('network-page')}: every cluster drawn once under a heatmap with a row for each cluster "
                                 "(heatmap, the default), or four maps coloured by location, age, sex and injecting drug use (panels)"))
    parser.add_argument(flag("min-cluster-size"), type=int, default=2, metavar="N",
                        help=adv("Only draw clusters of at least N sequences, on the network page and in the cluster reports (default: 2, every cluster)"))
    rows = parser.add_mutually_exclusive_group()
    rows.add_argument(flag("row-ids"), choices=("anonymous", "original"), default="anonymous",
                      help=adv("In cluster reports: row labels S01, S02... (anonymous, the default) or the original sample IDs, "
                               "which encode initials and date of birth"))
    rows.add_argument(flag("no-row-ids"), action="store_true", help=adv("In cluster reports: no row labels"))


def main(argv: Sequence[str] | None = None, prog: str = "hcv-report") -> int:
    p = argparse.ArgumentParser(
        prog=prog,
        description="Write an A4 progress report (HTML) from a finished run's output folder. "
                    "Open it in a browser and click 'Save as PDF', or add --pdf.",
    )
    p.add_argument("run_dir", type=Path, help="Output folder of a finished run")
    p.add_argument("--version", action="version", version=f"{prog} {__version__}")
    p.add_argument("--out", type=Path, default=None, help=f"Where to write the report (default: RUN_DIR/{REPORT_FILENAME})")
    add_page_options(p)
    p.add_argument("--pdf", action="store_true", help="Also write a PDF next to the HTML (needs Chrome or Chromium; HCV_CHROME names one)")
    p.add_argument("--registry", type=Path, default=None, metavar="DIR",
                   help="Cluster label registry to compare with: the report shows what changed since the last report saved to it "
                        "(default: the registry in your settings). Not where a run saves its labels; that is hcv-cluster run --registry")
    p.add_argument("--save-snapshot", action="store_true",
                   help="Remember this report in the registry, so the next one shows what changed since it")
    p.add_argument("--sequencing-status", type=Path, default=None, metavar="CSV",
                   help="CSV of sample_id,status (sequenced, not_attempted, pending). Samples it lists that are not in "
                        "the run's input are added to 'samples collected'; the input decides what was sequenced")
    p.add_argument("--location-column", default=None, help="Default: a column named location, site or setting")
    p.add_argument("--date-column", default=None, help="Collection date column (default: sample_collection_date, collection_date or DOC)")
    p.add_argument("--age-column", default=None, help="Default: a column named age")
    p.add_argument("--sex-column", default=None, help="Default: a column named sex or gender")
    p.add_argument("--diagnosis-column", default=None, help="Default: a column named how_diagnosed or reason_for_test")
    p.add_argument("--injecting-column", default=None, help="Default: a column named injecting_status")
    p.add_argument("--indigenous-column", default=None, help="Default: a column named indigenous_status")
    p.add_argument("--since", type=Path, default=None, metavar="PREV_RUN_DIR",
                   help="Output folder of the run behind the last report (same --registry): flags new and grown clusters")
    window = p.add_mutually_exclusive_group()
    window.add_argument("--chart-from", metavar="YYYY-MM-DD", type=datetime.date.fromisoformat, default=None,
                        help="First month of the two time charts (default: the whole study, at most the last 36 months)")
    window.add_argument("--chart-months", metavar="N", type=int, default=None,
                        help="Show the last N months in the two time charts (default: the whole study, at most 36)")
    p.add_argument("--active-months", metavar="N", type=int, default=6,
                   help="A cluster is active if it has a sample in the last N months of the data (default: 6)")
    p.add_argument("--active-only", action="store_true",
                   help="Limit the map, timelines and largest-clusters table to active clusters (default: largest of all time)")
    p.add_argument("--min-cell", type=int, default=5, help="Demographic groups with fewer sequences are pooled as 'Other' (default: 5)")
    p.add_argument("--report-date", metavar="YYYY-MM-DD", type=datetime.date.fromisoformat, default=None,
                   help="Date on the page (default: today)")
    p.add_argument("--cluster", action="append", metavar="LABEL", default=None,
                   help="Write a page for this cluster (its label or id) instead of the progress report: a heatmap of who is in it, "
                        "a network and a shaded sample-similarity matrix. Repeat for more clusters. The pages are marked confidential")
    p.add_argument("--all-clusters", action="store_true", help="Like --cluster, for every cluster of 2 or more sequences")
    p.add_argument("--testing-timelines", action="store_true",
                   help="Write a testing timeline for each cluster (or each --cluster) instead of the progress report: for each person, "
                        "the window between the last negative and the first positive HCV test, earlier tests, and the sample. "
                        "Needs the test-date columns of the current h2seq_metadata.py. The pages are marked confidential")
    a = p.parse_args(argv)
    if a.testing_timelines:
        if a.network_page or a.save_snapshot or a.all_clusters and a.cluster:
            p.error("--testing-timelines writes its own pages; do not combine it with --network-page, --save-snapshot or both --cluster and --all-clusters")
        try:
            from . import testing_timeline
            written = testing_timeline.build_testing_timelines(
                a.run_dir, a.cluster, a.out, row_ids=None if a.no_row_ids else a.row_ids, title=a.title, logo=a.logo,
                no_logo=a.no_logo, date_column=a.date_column, report_date=a.report_date, min_cluster_size=a.min_cluster_size,
            )
        except (ValueError, FileNotFoundError) as exc:
            p.error(str(exc))
        print(f"Testing timelines written to {written}")
        if a.pdf:
            pdf = write_pdf(written, written.with_suffix(".pdf"))
            print(f"PDF written to {pdf}" if pdf else "No PDF: Chrome or Chromium was not found (set HCV_CHROME), or it failed.")
        return 0
    cluster_mode = bool(a.cluster) or a.all_clusters
    if cluster_mode and a.network_page:
        p.error("--network-page adds a page to the progress report; --cluster and --all-clusters write the cluster pages alone")
    if a.cluster and a.all_clusters:
        p.error("use --cluster or --all-clusters, not both")
    if cluster_mode and a.save_snapshot:
        p.error("--save-snapshot belongs to the progress report, not the cluster pages")
    if a.logo is not None and not a.logo.is_file():
        p.error(f"--logo: no such file: {a.logo}")
    if a.sequencing_status is not None and not a.sequencing_status.is_file():
        p.error(f"--sequencing-status: no such file: {a.sequencing_status}")
    try:
        registry = a.registry or settings.load().registry
        if registry is not None and (a.registry is not None or registry.is_dir()):
            labels.check_location(registry, new_ok=False, strict=True)  # a mistyped or wrong folder is an error, not a silent skip
        if registry is None and a.save_snapshot:
            p.error("--save-snapshot needs a registry (--registry DIR, or one in your settings)")
        if cluster_mode:
            from . import cluster_report
            written = cluster_report.build_cluster_report(
                a.run_dir, a.cluster, a.out, row_ids=None if a.no_row_ids else a.row_ids,
                title=a.title, logo=a.logo, no_logo=a.no_logo,
                location_column=a.location_column, date_column=a.date_column, age_column=a.age_column, sex_column=a.sex_column,
                diagnosis_column=a.diagnosis_column, injecting_column=a.injecting_column, indigenous_column=a.indigenous_column,
                since=a.since, registry=registry, active_months=a.active_months, report_date=a.report_date,
                min_cluster_size=a.min_cluster_size,
            )
            print(f"Cluster report written to {written}")
            if a.pdf:
                pdf = write_pdf(written, written.with_suffix(".pdf"))
                print(f"PDF written to {pdf}" if pdf else "No PDF: Chrome or Chromium was not found (set HCV_CHROME), or it failed.")
            return 0
        written = build_report(
            a.run_dir, a.out, title=a.title or DEFAULT_TITLE, logo=a.logo, no_logo=a.no_logo, registry=registry, save_snapshot=a.save_snapshot, sequencing_status=a.sequencing_status, location_column=a.location_column, date_column=a.date_column,
            age_column=a.age_column, sex_column=a.sex_column, diagnosis_column=a.diagnosis_column,
            injecting_column=a.injecting_column, indigenous_column=a.indigenous_column, min_cell=a.min_cell, since=a.since,
            chart_from=a.chart_from, chart_months=a.chart_months, active_months=a.active_months, active_only=a.active_only,
            report_date=a.report_date, network_page=a.network_page, network_style=a.network_style, min_cluster_size=a.min_cluster_size,
        )
    except (ValueError, FileNotFoundError) as exc:
        p.error(str(exc))
    print(f"Report written to {written}")
    if a.pdf:
        pdf = write_pdf(written, written.with_suffix(".pdf"))
        print(f"PDF written to {pdf}" if pdf else "No PDF: Chrome or Chromium was not found (set HCV_CHROME), or it failed. "
              "Open the HTML in a browser and click 'Save as PDF'.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
