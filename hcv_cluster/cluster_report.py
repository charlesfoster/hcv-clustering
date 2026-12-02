"""A page for each cluster: who is in it, shown as a heatmap, with how far apart the sequences are.

Run with ``hcv-report RUN_DIR --cluster LABEL`` (or ``--all-clusters``). Each page has a row for every sequence
in the cluster, in order of collection date, and a coloured cell for each of the epidemiological columns the run's
metadata has (collection date, location, age, sex, Indigenous status, injecting drug use, how diagnosed, and whether
the sequence is new since the last report), then a network of the cluster and a shaded matrix of how alike the samples are.

The pages hold patient-level data and are marked confidential. Row labels are anonymous by default (S01, S02...,
numbered in the page's own row order); ``row_ids="original"`` shows the sample IDs, which encode initials and
date of birth, and ``row_ids=None`` leaves the row labels out.
"""

from __future__ import annotations

import datetime
import json
from collections import Counter, defaultdict
from pathlib import Path
from typing import Mapping, Sequence

from . import __version__, report
from .report import (
    BLUE, CATEGORY_COLOURS, DEFAULT_LOGO, GREY, INJECTING_BINS, INK, LINE, MUTE, NOT_RECORDED, NOT_RECORDED_COLOUR, RAMP_FROM, RED, _blend, _e,
    _text_on,
)

CLUSTER_REPORT_FILENAME = "cluster_report.html"
ROW_IDS = ("anonymous", "original")
AGE_BANDS = ("<25", "25–34", "35–44", "45–54", "55+")
# Colours for a category (two more than the report's seven). A column with more values than colours does not repeat one:
# the rest share a single grey, and the cell text still says which value each is.
CLUSTER_COLOURS = (*CATEGORY_COLOURS, "#8c564b", "#9aa31f")
BLANK_COLOUR = "#eef0f4"  # a cell left empty on purpose (nothing to say), paler than one that is not recorded
SEX_COLOURS = {"M": BLUE, "F": "#7b4fb3", "U": NOT_RECORDED_COLOUR}
INJECTING_SHORT = {"Last month": "1 mo", "Last 6 months": "6 mo", "Last 2 years": "2 yr", "More than 2 years ago": ">2 yr",
                   "Ever (recency unknown)": "Ever", "Never": "Never"}
DIAGNOSIS_SHORT = {"Voluntary screening": "Voluntary", "Reception screening": "Reception"}

_CSS = f"""
table.hm {{ border-collapse: separate; border-spacing: 2px; width: 100%; font-size: 9.5px }}
table.hm th {{ border: 0; text-align: center; font-size: 9px; padding: 2px 3px; white-space: normal; vertical-align: bottom }}
table.hm td {{ border: 0; text-align: center; padding: 3px 5px; border-radius: 3px; font-weight: 600; white-space: nowrap }}
table.hm td.rid {{ text-align: left; background: none; color: {INK}; font-weight: 700; padding-left: 2px }}
table.hm tr {{ break-inside: avoid }}
.conf {{ display: inline-block; margin-top: 3px; color: {RED}; border: 1.5px solid {RED}; border-radius: 3px; padding: 1px 7px;
  font-size: 10px; font-weight: 700; letter-spacing: .08em }}
.lower {{ display: grid; grid-template-columns: 1fr 1fr; gap: 18px; align-items: start }}
.kpi.small b {{ font-size: 15px }}
.compact table.hm {{ border-spacing: 1.5px }} .compact table.hm td {{ padding: 1px 4px; font-size: 8.5px }}
.compact table.hm th {{ padding: 1px 3px }}
.dense table.hm {{ border-spacing: 1px }} .dense table.hm td {{ padding: 0 3px; font-size: 7px; line-height: 9px }}
.dense table.hm th {{ padding: 0 2px; font-size: 8px }}
"""


def _indigenous(value: str | None) -> str:
    value = report._present(value)
    return NOT_RECORDED if value == NOT_RECORDED else ("Neither" if value.lower() == "neither" else "Aboriginal and/or TSI")


def _short_date(d: datetime.date) -> str:
    return f"{d.day} {d:%b} ’{d:%y}"


def _month(d: datetime.date) -> str:
    return f"{d:%b} ’{d:%y}"


class _Column:
    """One heatmap column: a heading, the text in each cell and how the cells are shaded."""

    def __init__(self, heading: str, text: Mapping[str, str], *, order: Sequence[str] | None = None,
                 shade: Mapping[str, float | None] | None = None, fill: Mapping[str, str] | None = None,
                 palette: Mapping[str, str] | None = None) -> None:
        self.heading, self.text, self.order, self.shade, self.fill = heading, text, order, shade, fill
        self.preset = palette  # colours decided across several columns (a location, and where someone was before)
        self.palette: dict[str, str] = {}  # the value each colour stands for, for a categorical column
        self.capped = False  # more values than colours: the rest are grey

    def colours(self, samples: Sequence[str]) -> dict[str, str]:
        """Each sample's cell colour: by value for a category, along a ramp for an ordered column, pale where not recorded."""
        if self.fill is not None:
            return {s: self.fill.get(s, NOT_RECORDED_COLOUR) for s in samples}
        if self.shade is not None:
            return {s: NOT_RECORDED_COLOUR if self.shade.get(s) is None else _blend(RAMP_FROM, BLUE, self.shade[s]) for s in samples}
        counts = Counter(self.text[s] for s in samples if self.text[s] not in (NOT_RECORDED, ""))
        self.palette = dict(self.preset) if self.preset is not None else {
            v: CLUSTER_COLOURS[i] for i, (v, _) in enumerate(counts.most_common(len(CLUSTER_COLOURS)))}
        self.capped = any(v not in self.palette for v in counts)

        def colour(text: str) -> str:
            return BLANK_COLOUR if text == "" else NOT_RECORDED_COLOUR if text == NOT_RECORDED else self.palette.get(text, GREY)

        return {s: colour(self.text[s]) for s in samples}


def _yes_no(heading: str, answer: Mapping[str, bool | None]) -> _Column:
    """A Y/N column: dark for yes, pale for no, grey and a dash where it is not recorded."""
    return _Column(heading, {s: NOT_RECORDED if a is None else "Y" if a else "N" for s, a in answer.items()},
                   fill={s: NOT_RECORDED_COLOUR if a is None else BLUE if a else RAMP_FROM for s, a in answer.items()})


def _columns(members: Sequence[Mapping[str, str]], fields: Sequence[str], cols: Mapping[str, str | None],
             new_ids: set[str] | None) -> tuple[list[_Column], _Column | None]:
    """The heatmap's columns for the metadata this run has, and the location column (its colours also draw the network).

    The text in the cells is kept short: Y/N, M/F/U, age bands and abbreviated answers.
    """
    ids = [r["sample_id"] for r in members]
    by_id = {r["sample_id"]: r for r in members}
    out: list[_Column] = []
    location: _Column | None = None
    if cols["date"]:
        dates = {s: report._parse_date(by_id[s].get(cols["date"])) for s in ids}
        known = [d for d in dates.values() if d]
        first, span = (min(known), (max(known) - min(known)).days or 1) if known else (None, 1)
        out.append(_Column("Collected", {s: _short_date(d) if d else "–" for s, d in dates.items()},
                           shade={s: (d - first).days / span if d else None for s, d in dates.items()}))
    where = {s: report._present(by_id[s][cols["location"]]) for s in ids} if cols["location"] else {}
    moved = ({s: _answer(by_id[s][cols["moved"]]) for s in ids} if cols["moved"] else {})
    before = {s: ("" if moved.get(s) is not True else report._present(by_id[s][cols["previous"]]) if cols["previous"] else "")
              for s in ids} if cols["moved"] and cols["previous"] else {}
    palette = None
    if where and before:  # a place has the same colour whether someone is there now or was there before
        counts = Counter(v for v in (*where.values(), *before.values()) if v not in (NOT_RECORDED, ""))
        palette = {v: CLUSTER_COLOURS[i] for i, (v, _) in enumerate(counts.most_common(len(CLUSTER_COLOURS)))}
    if where:
        location = _Column("Location", where, palette=palette)
        out.append(location)
    if moved:
        out.append(_yes_no("Moved", moved))
    if before:
        out.append(_Column("Prior location", before, palette=palette))
    if cols["age"]:
        ages = {s: by_id[s][cols["age"]].strip() for s in ids}
        band = {s: AGE_BANDS.index(report._band(int(a))) if a.isdigit() else None for s, a in ages.items()}
        out.append(_Column("Age", {s: AGE_BANDS[b] if b is not None else NOT_RECORDED for s, b in band.items()},
                           shade={s: None if b is None else b / (len(AGE_BANDS) - 1) for s, b in band.items()}))
    if cols["sex"]:
        letter = {s: {"male": "M", "m": "M", "female": "F", "f": "F"}.get(by_id[s][cols["sex"]].strip().lower(), "U") for s in ids}
        out.append(_Column("Sex", letter, fill={s: SEX_COLOURS[v] for s, v in letter.items()}))
    if cols["indigenous"]:
        out.append(_yes_no("ATSI", {s: {"Aboriginal and/or TSI": True, "Neither": False}.get(_indigenous(by_id[s][cols["indigenous"]]))
                                    for s in ids}))
    if cols["injecting"]:
        value = {s: report._present(by_id[s][cols["injecting"]]) for s in ids}
        rank = {s: INJECTING_BINS.index(v) if v in INJECTING_BINS else None for s, v in value.items()}
        # the last bin, "Never", is the lightest and the most recent injecting the darkest
        out.append(_Column("Injecting", {s: INJECTING_SHORT.get(v, v) for s, v in value.items()},
                           shade={s: None if r is None else 1 - r / (len(INJECTING_BINS) - 1) for s, r in rank.items()}))
    if cols["diagnosis"]:
        out.append(_Column("Diagnosed", {s: DIAGNOSIS_SHORT.get(v, v) for s, v in
                                         ((s, report._present(by_id[s][cols["diagnosis"]])) for s in ids)}))
    if new_ids is not None:
        out.append(_Column("New", {s: "New" if s in new_ids else "" for s in ids}, fill={s: RED for s in ids if s in new_ids}))
    return out, location


def _answer(value: str | None) -> bool | None:
    """True for a yes, False for a no, None where it is not recorded."""
    text = (value or "").strip().lower()
    return True if text in ("yes", "y", "true", "1") else False if text in ("no", "n", "false", "0") else None


def _timeline(ids: Sequence[str], date_of: Mapping[str, datetime.date | None], location: _Column | None,
              colour: Mapping[str, str], new_ids: set[str] | None) -> str:
    """The cluster's sequences on a month axis, as in the main report: a dot at each collection date, a row for each location."""
    dated = [s for s in ids if date_of[s]]
    if not dated:
        return ""
    months = sorted({(date_of[s].year, date_of[s].month) for s in dated})
    first, last = months[0], months[-1]
    span = [(y, m) for y in range(first[0], last[0] + 1) for m in range(1, 13) if first <= (y, m) <= last]
    labels = [datetime.date(y, m, 1).strftime("%b") + (f" ’{str(y)[2:]}" if m == 1 or i == 0 else "") for i, (y, m) in enumerate(span)]
    rows: dict[str, list[tuple[datetime.date, str, bool]]] = defaultdict(list)
    for s in dated:
        place = location.text[s] if location else ""
        rows[place].append((date_of[s], colour.get(s, GREY), bool(new_ids and s in new_ids)))
    ordered = sorted(rows.items(), key=lambda item: (min(d for d, _c, _n in item[1]), item[0]))  # the place the cluster started first
    height = max(70, 38 + (18 if len(ordered) <= 8 else 12 if len(ordered) <= 20 else 8) * len(ordered))
    every = 1 if len(span) <= 14 else 3 if len(span) <= 40 else 6
    svg = report._timelines([(place[:18] if place else "", dots) for place, dots in ordered], span, labels, every=every, width=700,
                            height=height, left=96 if location else 26, names=bool(location))
    new = " Circled: new since the last report." if new_ids is not None else ""
    return (f"<section><h2>Timeline</h2>{svg}<p class='note'>Each dot is a sequence at its collection date"
            f"{', with a row for each location' if location else ''}.{new}</p></section>")


def _read_distances(run_dir: Path, genotype: str, ids: set[str], links: Sequence[Mapping[str, str]],
                    cache: dict[str, list[dict[str, str]]]) -> tuple[dict[frozenset, float], bool]:
    """Differences between the sequences of a cluster, and whether every pair is known.

    All pairs of the subtype are in ``iap_pairs.csv`` when the IAP model was run (SNP differences). Without it only the
    linked pairs are known (TN93 distance), and the other pairs are left out.
    """
    path = run_dir / "by_genotype" / genotype / "iap_pairs.csv"
    if path.is_file():
        if genotype not in cache:
            cache[genotype] = report._read(path)
        pairs = {frozenset((r["seqid_1"], r["seqid_2"])): float(r["raw_dist"]) for r in cache[genotype]
                 if r["seqid_1"] in ids and r["seqid_2"] in ids and r["raw_dist"] != ""}
        if pairs:
            return pairs, True
    return {frozenset((r["source"], r["target"])): float(r["distance"]) for r in links if r["source"] in ids and r["target"] in ids}, False


def _matrix(order: Sequence[str], pairs: Mapping[frozenset, float], keys: Mapping[str, str] | None, uid: str, size: int = 300) -> str:
    """SVG matrix of how alike the sequences are, in the heatmap's row order, with a colour scale beside it.

    The closer two sequences, the darker their square. No numbers are written: the scale says only more or less alike.
    A pair with no known difference (not close enough to be linked, when only the links are known) is grey.
    """
    n = len(order)
    margin = 24 if keys else 2  # room for the row labels, which sit left of the first square
    cell = min(28.0, (size - margin - 2) / n)
    side = margin + cell * n
    top = max(pairs.values(), default=0) or 1
    unknown = any(frozenset((a, b)) not in pairs for i, a in enumerate(order) for b in order[i + 1:])
    scale_x, scale_h = side + 12, max(cell * n, 60.0)
    width = scale_x + 62
    # drawn at its own size (a unit is a pixel): left to fill its column, a small matrix would be blown up and its labels with it
    out = [f'<svg viewBox="0 0 {width:.0f} {side + 2:.0f}" role="img" style="width:{width:.0f}px;max-width:100%">',
           f'<defs><linearGradient id="scale{uid}" x1="0" y1="0" x2="0" y2="1"><stop offset="0" stop-color="{BLUE}"/>'
           f'<stop offset="1" stop-color="{RAMP_FROM}"/></linearGradient></defs>']
    font = min(8.5, cell * 0.55)
    for i, a in enumerate(order):
        if keys:
            x, y = margin + cell * (i + 0.5), margin + cell * (i + 0.5)
            out.append(f'<text x="{x:.1f}" y="{margin - 4}" text-anchor="middle" font-size="{font:.1f}" fill="{MUTE}">{_e(keys[a])}</text>')
            out.append(f'<text x="{margin - 3}" y="{y + font / 3:.1f}" text-anchor="end" font-size="{font:.1f}" fill="{MUTE}">{_e(keys[a])}</text>')
        for j, b in enumerate(order):
            x, y = margin + cell * j, margin + cell * i
            if i == j:
                colour = LINE
            else:
                v = pairs.get(frozenset((a, b)))
                colour = NOT_RECORDED_COLOUR if v is None else _blend(BLUE, RAMP_FROM, v / top)
            out.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{cell - 1:.1f}" height="{cell - 1:.1f}" fill="{colour}"/>')
    out.append(f'<rect x="{scale_x:.1f}" y="{margin:.1f}" width="9" height="{scale_h:.1f}" fill="url(#scale{uid})"/>')
    out.append(f'<text x="{scale_x + 14:.1f}" y="{margin + 7:.1f}" font-size="8" fill="{INK}">More alike</text>')
    out.append(f'<text x="{scale_x + 14:.1f}" y="{margin + scale_h:.1f}" font-size="8" fill="{INK}">Less alike</text>')
    if unknown:
        y = margin + scale_h + 14
        out.append(f'<rect x="{scale_x:.1f}" y="{y:.1f}" width="9" height="9" fill="{NOT_RECORDED_COLOUR}"/>')
        out.append(f'<text x="{scale_x + 14:.1f}" y="{y + 8:.1f}" font-size="8" fill="{INK}">Not linked</text>')
    out.append("</svg>")
    return "".join(out)


def _network(members: Sequence[Mapping[str, str]], links: Sequence[Mapping[str, str]], colour: Mapping[str, str],
             keys: Mapping[str, str] | None, added: set[str], cluster: str) -> str:
    """SVG network of the cluster: coloured by location, numbered like the heatmap's rows when it has row labels."""
    try:
        from . import viz
    except ImportError:  # the plotting extras (networkx, plotly) are optional
        return ""
    group = {cluster: list(members)}
    nodes, edges = report._cluster_graph(group, links, [cluster])
    positions = viz.compute_network_layout(nodes, edges, mode="spring", node_spacing="normal")
    drawn = report._cluster_map(group, links, {r["sample_id"]: colour.get(r["sample_id"], GREY) for r in members}, {cluster: cluster},
                                top=1, labelled=0, added=added, width=330, height=250, positions=positions,
                                radius=7 if keys else 4.5, node_labels=keys)
    return drawn[0] if drawn else ""


def _clusters_to_report(members: Mapping[str, list[dict[str, str]]], wanted: Sequence[str] | None, min_size: int = 2) -> list[str]:
    """Cluster ids for the labels or ids asked for (every cluster of ``min_size`` or more sequences, largest first, if none)."""
    if not wanted:
        chosen = sorted((c for c in members if len(members[c]) >= min_size), key=lambda c: (-len(members[c]), c))
        if not chosen:
            raise ValueError(f"no cluster of {min_size} or more sequences in this run")
        return chosen
    lookup: dict[str, str] = {}
    for cluster, rows in members.items():
        lookup[cluster] = cluster
        label = rows[0].get("cluster_label")
        if label and label != "UNASSIGNED":
            lookup[label] = cluster
    unknown = [w for w in wanted if w not in lookup]
    if unknown:
        known = ", ".join(sorted({rows[0].get("cluster_label") or c for c, rows in members.items()})[:8])
        raise ValueError(f"no cluster of two or more sequences named {', '.join(unknown)} in this run (for example: {known} ...)")
    small = [w for w in wanted if len(members[lookup[w]]) < min_size]
    if small:
        raise ValueError(f"{', '.join(small)} has fewer than {min_size} sequences (--min-cluster-size)")
    return list(dict.fromkeys(lookup[w] for w in wanted))


def build_cluster_report(
    run_dir: Path,
    clusters: Sequence[str] | None = None,
    out: Path | None = None,
    *,
    row_ids: str | None = "anonymous",
    title: str | None = None,
    logo: Path | None = None,
    no_logo: bool = False,
    location_column: str | None = None,
    date_column: str | None = None,
    age_column: str | None = None,
    sex_column: str | None = None,
    diagnosis_column: str | None = None,
    injecting_column: str | None = None,
    indigenous_column: str | None = None,
    since: Path | None = None,
    registry: Path | None = None,
    active_months: int = 6,
    report_date: datetime.date | None = None,
    min_cluster_size: int = 2,
) -> Path:
    """Write ``cluster_report.html`` (one page per cluster) for a finished run.

    Each cluster stays on one A4 page: rows are tightened for a large cluster and, if that is not enough, the page
    is shrunk to fit (down to half size). ``min_cluster_size`` leaves out the clusters with fewer sequences.

    ``clusters`` are cluster labels or ids (all clusters of 2+ sequences if empty). ``row_ids`` is ``"anonymous"``
    (S01, S02... in each page's row order), ``"original"`` (the sample IDs) or ``None`` (no row labels). The new-since-last-report
    column appears when ``since`` or ``registry`` gives an earlier report to compare with.
    """
    if min_cluster_size < 2:
        raise ValueError(f"min_cluster_size must be at least 2 (a cluster has two or more sequences), got {min_cluster_size}")
    if row_ids not in (None, *ROW_IDS):
        raise ValueError(f"row_ids must be one of {ROW_IDS} or None, got {row_ids!r}")
    out = out or run_dir / CLUSTER_REPORT_FILENAME
    rows = report._read(run_dir / "metadata.surviving_samples.csv") or report._read(run_dir / "clusters.csv")
    if not rows:
        raise FileNotFoundError(f"{run_dir} has no metadata.surviving_samples.csv: is it a finished run?")
    links = report._read(run_dir / "links.csv")
    info_file = run_dir / "run_info.json"
    info = json.loads(info_file.read_text()) if info_file.exists() else {}
    report_date = report_date or datetime.date.today()
    created = info.get("created", "")
    cutoff = datetime.date.fromisoformat(created[:10]) if created else report_date
    if no_logo:
        logo = None
    elif logo is None and DEFAULT_LOGO is not None and DEFAULT_LOGO.is_file():
        logo = DEFAULT_LOGO

    fields = list(rows[0])
    cols = {kind: report._pick(fields, explicit, kind) for kind, explicit in (
        ("date", date_column), ("location", location_column), ("age", age_column), ("sex", sex_column),
        ("diagnosis", diagnosis_column), ("injecting", injecting_column), ("indigenous", indigenous_column),
        ("moved", None), ("previous", None))}
    members: dict[str, list[dict[str, str]]] = defaultdict(list)
    for r in rows:
        if int(r["cluster_size"]) > 1:
            members[r["cluster_id"]].append(r)
    chosen = _clusters_to_report(members, clusters, min_cluster_size)

    previous = report._run_state(since) if since is not None else (report.read_snapshot(registry) if registry is not None else None)
    growth = None
    if previous is not None:
        name_of = {c: (m[0].get("cluster_label") or c) if m[0].get("cluster_label") != "UNASSIGNED" else c for c, m in members.items()}
        try:
            growth = report._compare_state(previous, rows, members, name_of)
        except ValueError:
            if since is not None:
                raise
    new_ids = growth["new_ids"] if growth else None

    dated = [d for r in rows if cols["date"] and (d := report._parse_date(r.get(cols["date"])))]
    latest = max(dated, default=None)
    page_title = title or f"{report.DEFAULT_TITLE}"
    pairs_cache: dict[str, list[dict[str, str]]] = {}
    header_logo = report._logo_html(logo)

    pages = []
    for cluster in chosen:
        group = members[cluster]
        date_of = {r["sample_id"]: report._parse_date(r.get(cols["date"])) if cols["date"] else None for r in group}
        ordered = sorted(group, key=lambda r: (date_of[r["sample_id"]] is None, date_of[r["sample_id"]] or datetime.date.min, r["sample_id"]))
        ids = [r["sample_id"] for r in ordered]
        label = group[0].get("cluster_label") if group[0].get("cluster_label") not in (None, "", "UNASSIGNED") else cluster
        keys = {s: f"S{i:02d}" for i, s in enumerate(ids, 1)} if row_ids else None
        columns, location_column = _columns(ordered, fields, cols, set(new_ids) if new_ids is not None else None)
        painted = [(c, c.colours(ids)) for c in columns]

        head = "".join(f"<th>{_e(c.heading)}</th>" for c, _ in painted)
        if row_ids == "original":
            head = "<th>Sample</th>" + head
        body = []
        for i, s in enumerate(ids):
            cells = ""
            if keys:
                cells += f"<td class='rid'>{_e(keys[s])}</td>"
            if row_ids == "original":
                cells += f"<td class='rid' style='font-weight:600'>{_e(s)}</td>"
            for c, colours in painted:
                cells += f"<td style='background:{colours[s]};color:{_text_on(colours[s])}'>{'–' if c.text[s] == NOT_RECORDED else _e(c.text[s])}</td>"
            body.append(f"<tr>{cells}</tr>")
        rid_head = "<th></th>" if keys else ""
        table = f"<table class='hm'><tr>{rid_head}{head}</tr>{''.join(body)}</table>"

        known = [d for d in date_of.values() if d]
        active = bool(known and latest and max(known) >= report._months_before(latest, active_months))
        sites = len({r[cols["location"]] for r in group}) if cols["location"] else None
        tiles = [(len(group), "sequences"), (group[0].get("genotype", "–"), "subtype")]
        if sites is not None:
            tiles.append((sites, "locations"))
        if known:
            tiles += [(_month(min(known)), "first sample"), (_month(max(known)), "last sample · " + ("active" if active else "inactive"))]
        if new_ids is not None:
            tiles.append((sum(s in new_ids for s in ids), "new since last report"))
        kpis = "".join(f"<div class='kpi red small'><b>{_e(str(n))}</b><span>{_e(label_)}</span></div>" for n, label_ in tiles)

        pairs, complete = _read_distances(run_dir, group[0].get("genotype", ""), set(ids), links, pairs_cache)
        location_colour = location_column.colours(ids) if location_column else {}
        timeline = _timeline(ids, date_of, location_column, location_colour, new_ids)
        network = _network(ordered, links, location_colour, keys, set(new_ids or ()), cluster)
        key = ""
        if location_column:  # a legend, so that the network can be read without the heatmap
            here = set(location_column.text.values())
            items = [(v, c) for v, c in location_column.palette.items() if v in here]
            if location_column.capped:
                items.append(("Other locations", GREY))
            if any(t == NOT_RECORDED for t in location_column.text.values()):
                items.append((NOT_RECORDED, NOT_RECORDED_COLOUR))
            key = "<div class='legend'>" + "".join(f"<span><i style='background:{c}'></i>{_e(v)}</span>" for v, c in items) + "</div>"
        lower = ""
        if network:
            where = (" Colour is location." if location_colour else "") + (" Circled: new since the last report." if new_ids is not None else "")
            lower += f"<div><h2>Network</h2>{network}{key}<p class='note'>A line joins two sequences within the clustering threshold.{where}" \
                     f"{' Numbers match the rows above.' if keys else ''}</p></div>"
        if len(ids) > 1:
            grey = "" if complete else " Grey: the two are not close enough to be linked."
            lower += (f"<div><h2>Sample similarity</h2>{_matrix(ids, pairs, keys, uid=str(len(pages)))}<p class='note'>The darker the square, "
                      f"the more alike the two samples' viruses. Same order as the rows above.{grey}</p></div>")
        lower = f"<div class='lower'>{lower}</div>" if lower else ""

        id_note = ("Row labels are the original sample IDs, which encode initials and date of birth. " if row_ids == "original" else
                   "Row labels (S01, S02...) are anonymous and only mean something on this page. " if row_ids == "anonymous" else "")
        pages.append(
            f"<div class='page {'compact' if len(group) > 16 else ''} {'dense' if len(group) > 40 else ''}'><header>{header_logo}<div><h1>Cluster {_e(label)}</h1><p>{_e(page_title)}</p></div>"
            f"<div class='meta'><b>{report._long_date(report_date)}</b>Data to {report._long_date(cutoff)}<br><span class='conf'>CONFIDENTIAL</span></div></header>"
            f"<section><div class='kpis'>{kpis}</div></section>"
            f"<section><div class='band'>Who is in the cluster</div>{table}"
            f"<p class='note'>One row per sequence, in order of collection date. ATSI: Aboriginal and/or Torres Strait Islander. "
            f"Moved: in another centre in the last 6 months; Prior location: the other centre the person was in before the current one (a dash if none is recorded). "
            f"Injecting: when last injected (1 mo, 6 mo, 2 yr, over 2 yr ago), ever (when unknown) or never. Paler to darker runs from "
            f"earlier to later, younger to older and never to most recent injecting. Grey dash: not recorded. "
            f"Active: a sample in the last {active_months} months of the data.</p></section>"
            f"{timeline}"
            f"<section>{lower}</section>"
            f"<footer><b>Confidential.</b> This page holds patient-level epidemiological data for public-health follow-up and is not "
            f"for onward distribution. {id_note}<b>Interpretation.</b> A cluster shows genetic similarity and is a lead for follow-up, "
            f"not proof of transmission. Pipeline hcv-cluster {_e(info.get('pipeline_version', __version__))}.</footer></div>"
        )

    page = (f"<!doctype html>\n<html lang='en'><head><meta charset='utf-8'><title>Cluster report</title><style>{report._css()}{_CSS}</style></head><body>"
            f"<div class='toolbar'><button onclick='window.print()'>Save as PDF</button>"
            f"<span>Opens your browser's print window: choose “Save as PDF” as the destination.</span></div>{''.join(pages)}<script>{report.fit_script(0.5)}</script></body></html>")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(page, encoding="utf-8")
    return out
