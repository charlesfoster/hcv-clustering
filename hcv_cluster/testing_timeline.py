"""A testing timeline for each cluster: when each person last tested negative, first tested positive and was sampled.

Run with ``hcv-cluster report RUN_DIR --testing-timelines`` (``--cluster LABEL`` for chosen clusters), or
``hcv-cluster run --testing-timelines``. Each page has a row for every person in a cluster on one calendar axis:

* a bar for the **window** in which the infection was acquired, from the last negative test (or the documented
  treatment completion, which is counted as a negative) to the sequenced sample. With no earlier negative there is
  no window, so no bar and no number;
* a white open circle for each negative test, a light grey circle for each earlier infection (a positive test
  followed by a negative one) and a red circle for the sample. Positive tests after the last negative are not drawn.

The window is a bound on when the infection can have been acquired, not an estimate of it. The metadata needs the
columns ``positive_test_date``, ``last_negative_date`` and ``previous_tests`` that ``h2seq_metadata.py`` writes. Rows are in the order of
the cluster report (by collection date), with the same anonymous labels. The pages hold patient-level data and are
marked confidential, like the cluster report.
"""

from __future__ import annotations

import datetime
import json
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

from . import __version__, report
from .cluster_report import ROW_IDS, _clusters_to_report
from .report import BLUE, DEFAULT_LOGO, GREY, INK, LINE, MUTE, RED, _e

TIMELINE_FILENAME = "testing_timelines.html"
TEST_COLUMNS = ("positive_test_date", "last_negative_date", "previous_tests")
EARLIER, EARLIER_EDGE = "#d3d8e0", "#aab2bf"  # light grey: an earlier infection

_CSS = f"""
.conf {{ display: inline-block; margin-top: 3px; color: {RED}; border: 1.5px solid {RED}; border-radius: 3px; padding: 1px 7px;
  font-size: 10px; font-weight: 700; letter-spacing: .08em }}
.tkey {{ display: flex; flex-wrap: wrap; gap: 3px 14px; font-size: 9px; color: {MUTE}; margin: 4px 0 2px; align-items: center }}
.tkey span {{ display: inline-flex; align-items: center; gap: 4px }}
.tkey svg {{ width: 16px; height: 10px; flex: none }}
"""


@dataclass
class Person:
    """One person's dates, and the window they imply."""

    sample: str
    sampled: datetime.date | None
    negatives: list[datetime.date] = field(default_factory=list)
    positives: list[datetime.date] = field(default_factory=list)  # every positive test, this time's included
    current: datetime.date | None = None  # the positive test "this time", which the sequenced sample goes with
    start: datetime.date | None = None  # the last negative test before the sample: where the window starts
    end: datetime.date | None = None  # the sample (or, with no sample date, the positive test): where it ends

    @property
    def days(self) -> int | None:
        return None if self.start is None or self.end is None else (self.end - self.start).days


def parse_tests(text: str | None) -> list[tuple[datetime.date, str, str]]:
    """``date|result|type;...`` as written by ``h2seq_metadata.py``: (date, result, type), a test with a bad date skipped."""
    tests = []
    for part in (text or "").split(";"):
        cells = part.split("|")
        when = report._parse_date(cells[0]) if cells and cells[0].strip() else None
        if when:
            tests.append((when, cells[1].strip() if len(cells) > 1 else "", cells[2].strip() if len(cells) > 2 else ""))
    return tests


def _person(row: dict[str, str], sampled: datetime.date | None) -> Person:
    person = Person(row["sample_id"], sampled)
    for when, result, _kind in parse_tests(row.get("previous_tests")):
        if result.lower().startswith("neg"):
            person.negatives.append(when)
        elif result.lower().startswith("pos"):
            person.positives.append(when)
    last_negative = report._parse_date(row.get("last_negative_date"))
    if last_negative:  # a documented treatment completion counts as a negative test
        person.negatives.append(last_negative)
    person.current = report._parse_date(row.get("positive_test_date"))
    if person.current:
        person.positives.append(person.current)
    person.negatives = sorted(set(person.negatives))
    person.positives = sorted(set(person.positives))
    # The window runs from the latest negative test on or before the positive test and the sample (a negative after
    # either, such as a treatment completion, cannot start it) to the sample, or to the positive test with no sample date.
    limit = min((d for d in (person.current, sampled) if d), default=None)
    before = [d for d in person.negatives if limit is None or d <= limit]
    person.start = max(before) if before else None
    person.end = sampled or person.current
    return person


def _axis(low: datetime.date, high: datetime.date) -> list[tuple[datetime.date, str, bool]]:
    """Tick dates and labels: years for a long span, quarters for a medium one, months for a short one."""
    ticks = []
    span = (high - low).days
    year, month = low.year, low.month
    step = 12 if span > 1460 else 3 if span > 540 else 1
    month = ((month - 1) // step) * step + 1
    while True:
        when = datetime.date(year, month, 1)
        if when > high:
            break
        if when >= low:
            major = month == 1
            label = f"{when:%Y}" if step == 12 else (f"{when:%b ’%y}" if major or not ticks else f"{when:%b}")  # a year at each January and at the start
            ticks.append((when, label, major))
        month += step
        if month > 12:
            year, month = year + (month - 1) // 12, (month - 1) % 12 + 1
    return ticks


def _plot(people: Sequence[Person], keys: dict[str, str] | None, original: bool) -> str:
    """The rows, newest sample last, on one calendar axis."""
    dates = [d for p in people for d in (*p.negatives, p.sampled, *(x for x in p.positives if p.start is not None and x < p.start)) if d]  # what is drawn
    low, high = min(dates), max(dates)
    pad = max(10, (high - low).days // 40)
    low, high = low - datetime.timedelta(days=pad), high + datetime.timedelta(days=pad)
    width = 700
    left = 128 if original else 40 if keys else 14
    right, top, bottom = 40, 8, 22
    row_h = 28 if len(people) <= 8 else 22 if len(people) <= 14 else 16 if len(people) <= 24 else 11 if len(people) <= 40 else 8
    height = top + row_h * len(people) + bottom
    scale = (width - left - right) / (high - low).days

    def x_of(d: datetime.date) -> float:
        return left + (d - low).days * scale

    out = [f'<svg viewBox="0 0 {width} {height}" role="img" aria-label="Testing timeline">']
    base = top + row_h * len(people)
    for when, label, major in _axis(low, high):
        x = x_of(when)
        out.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{top}" y2="{base}" stroke="{LINE}" stroke-width="{0.9 if major else 0.5}"/>')
        out.append(f'<text x="{x:.1f}" y="{height - 8}" text-anchor="middle" font-size="8.5" fill="{MUTE}">{_e(label)}</text>')
    for i, p in enumerate(people):
        y = top + row_h * (i + 0.5)
        bar = min(7.0, row_h * 0.46)
        out.append(f'<line x1="{left}" x2="{width - right}" y1="{y:.1f}" y2="{y:.1f}" stroke="{LINE}" stroke-width="0.4"/>')
        if keys:
            text = p.sample if original else keys[p.sample]
            out.append(f'<text x="{left - 6}" y="{y + 3:.1f}" text-anchor="end" font-size="{9 if original else 10}" '
                       f'font-weight="{600 if original else 700}" fill="{INK if original else BLUE}">{_e(text)}</text>')
        if p.start is not None and p.end is not None:
            x1, x2 = x_of(p.start), x_of(p.end)
            out.append(f'<rect x="{x1:.1f}" y="{y - bar / 2:.1f}" width="{max(x2 - x1, 0.8):.1f}" height="{bar:.1f}" rx="2" '
                       f'fill="{BLUE}" fill-opacity="0.28"/>')
        for d in p.positives:
            if p.start is not None and d < p.start:  # an earlier infection: positive, then negative
                out.append(f'<circle cx="{x_of(d):.1f}" cy="{y:.1f}" r="3.3" fill="{EARLIER}" stroke="{EARLIER_EDGE}" stroke-width="0.8"/>')
        for d in p.negatives:
            out.append(f'<circle cx="{x_of(d):.1f}" cy="{y:.1f}" r="3.2" fill="#fff" stroke="{BLUE}" stroke-width="1.4"/>')
        if p.sampled:
            out.append(f'<circle cx="{x_of(p.sampled):.1f}" cy="{y:.1f}" r="3" fill="{RED}" stroke="#fff" stroke-width="0.7"/>')
        if p.start is not None and p.days is not None:
            out.append(f'<text x="{width - right + 6}" y="{y + 3:.1f}" font-size="8.5" fill="{MUTE}">{p.days} d</text>')
    out.append(f'<line x1="{left}" x2="{width - right}" y1="{base}" y2="{base}" stroke="{GREY}" stroke-width="0.8"/>')
    out.append("</svg>")
    return "".join(out)


def _key() -> str:
    def glyph(inner: str) -> str:
        return f'<svg width="16" height="10" viewBox="0 0 16 10" style="vertical-align:middle">{inner}</svg>'

    items = [
        (glyph(f'<rect x="1" y="2" width="14" height="6" rx="2" fill="{BLUE}" fill-opacity="0.28"/>'), "window"),
        (glyph(f'<circle cx="8" cy="5" r="3.2" fill="#fff" stroke="{BLUE}" stroke-width="1.4"/>'), "negative test"),
        (glyph(f'<circle cx="8" cy="5" r="3.3" fill="{EARLIER}" stroke="{EARLIER_EDGE}" stroke-width="0.8"/>'), "earlier infection"),
        (glyph(f'<circle cx="8" cy="5" r="3" fill="{RED}"/>'), "sample"),
    ]
    return "<div class='tkey'>" + "".join(f"<span>{g}{_e(t)}</span>" for g, t in items) + "</div>"


def build_testing_timelines(
    run_dir: Path,
    clusters: Sequence[str] | None = None,
    out: Path | None = None,
    *,
    row_ids: str | None = "anonymous",
    title: str | None = None,
    logo: Path | None = None,
    no_logo: bool = False,
    date_column: str | None = None,
    report_date: datetime.date | None = None,
    min_cluster_size: int = 2,
) -> Path:
    """Write ``testing_timelines.html`` (one page per cluster) for a finished run.

    ``clusters`` are cluster labels or ids (every cluster of ``min_cluster_size`` or more sequences if empty).
    ``row_ids`` is ``"anonymous"`` (S01, S02..., as in the cluster report), ``"original"`` or ``None``.
    """
    if min_cluster_size < 2:
        raise ValueError(f"min_cluster_size must be at least 2 (a cluster has two or more sequences), got {min_cluster_size}")
    if row_ids not in (None, *ROW_IDS):
        raise ValueError(f"row_ids must be one of {ROW_IDS} or None, got {row_ids!r}")
    out = out or run_dir / TIMELINE_FILENAME
    rows = report._read(run_dir / "metadata.surviving_samples.csv") or report._read(run_dir / "clusters.csv")
    if not rows:
        raise FileNotFoundError(f"{run_dir} has no metadata.surviving_samples.csv: is it a finished run?")
    fields = list(rows[0])
    absent = [c for c in TEST_COLUMNS if c not in fields]
    if len(absent) == len(TEST_COLUMNS):
        raise ValueError("the run's metadata has no test dates (columns " + ", ".join(TEST_COLUMNS) + "): build it with the current "
                         "h2seq_metadata.py (version 0.4.0 or later) and run again")
    date_col = report._pick(fields, date_column, "date")
    info_file = run_dir / "run_info.json"
    info = json.loads(info_file.read_text()) if info_file.exists() else {}
    report_date = report_date or datetime.date.today()
    created = info.get("created", "")
    cutoff = datetime.date.fromisoformat(created[:10]) if created else report_date
    if no_logo:
        logo = None
    elif logo is None and DEFAULT_LOGO is not None and DEFAULT_LOGO.is_file():
        logo = DEFAULT_LOGO
    members: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in rows:
        if int(r["cluster_size"]) > 1:
            members[r["cluster_id"]].append(r)
    chosen = _clusters_to_report(members, clusters, min_cluster_size)
    page_title = title or report.DEFAULT_TITLE
    header_logo = report._logo_html(logo)

    pages = []
    for cluster in chosen:
        group = members[cluster]
        sampled = {r["sample_id"]: report._parse_date(r.get(date_col)) if date_col else None for r in group}
        ordered = sorted(group, key=lambda r: (sampled[r["sample_id"]] is None, sampled[r["sample_id"]] or datetime.date.min, r["sample_id"]))
        people = [_person(r, sampled[r["sample_id"]]) for r in ordered]
        keys = {p.sample: f"S{i:02d}" for i, p in enumerate(people, 1)} if row_ids else None
        label = group[0].get("cluster_label") if group[0].get("cluster_label") not in (None, "", "UNASSIGNED") else cluster
        if any(p.negatives or p.sampled for p in people):
            plot = _plot(people, keys, row_ids == "original")
        else:
            plot = "<p class='note'>No test dates are recorded for anyone in this cluster.</p>"
        id_note = ("Rows are labelled with the original sample IDs, which encode initials and date of birth. " if row_ids == "original" else "")
        pages.append(
            f"<div class='page'><header>{header_logo}<div><h1>Testing timeline: cluster {_e(label)}</h1><p>{_e(page_title)}</p></div>"
            f"<div class='meta'><b>{report._long_date(report_date)}</b>Data to {report._long_date(cutoff)}<br><span class='conf'>CONFIDENTIAL</span></div></header>"
            f"<section>{_key()}{plot}"
            f"<p class='note'>Window: from the last negative test (treatment completion counts) to the sample, in days. "
            f"The infection was acquired within it.</p></section>"
            f"<footer><b>Confidential:</b> patient-level data, not for onward distribution. {id_note}"
            f"Rows match the cluster report. A cluster is a lead for follow-up, not proof of transmission.</footer></div>"
        )

    page = (f"<!doctype html>\n<html lang='en'><head><meta charset='utf-8'><title>Testing timelines</title><style>{report._css()}{_CSS}</style></head><body>"
            f"<div class='toolbar'><button onclick='window.print()'>Save as PDF</button>"
            f"<span>Opens your browser's print window: choose “Save as PDF” as the destination.</span></div>{''.join(pages)}"
            f"<script>{report.fit_script(0.5)}</script></body></html>")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page, encoding="utf-8")
    return out
