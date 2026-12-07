#!/usr/bin/env python3
"""Handle repeated FASTA identifiers (e.g. mixed infections) for hcv-cluster runs.

A sample may appear several times in the input FASTA under one identifier. Exact
repeats are dropped. Distinct sequences are renamed ``SAMPLE__v1``, ``SAMPLE__v2``,
... so every downstream step keeps a unique key, and each renamed sequence remembers
its original sample identifier for the metadata join.

Variants assigned to different genotypes are all kept (they land in different
networks). Among variants sharing a genotype only one is kept, chosen by either:

* ``region-coverage``: best coverage of the selected clustering region, then the
  most complete sequence when coverage ties;
* ``completeness``: the most complete sequence (most unambiguous A/C/G/T bases).

Remaining ties fall to input order.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Mapping

from . import genotyping, prep

VARIANT_SEPARATOR = "__v"
SELECTION_MODES = ("region-coverage", "completeness")
BASE_SAMPLE_FIELD = "base_sample_id"
MIXED_INFECTION_FIELD = "mixed_infection"
VARIANTS_FILENAME = "sequence_variants.csv"
EXCLUDED = "excluded"
EXCLUDED_FILENAME = "excluded_samples.csv"
VARIANT_FIELDS = (
    "sequence_id",
    BASE_SAMPLE_FIELD,
    "variant",
    "n_variants",
    "input_record",
    "completeness",
    "genotype",
    "region_coverage",
    "status",
    "detail",
)


@dataclass
class VariantRecord:
    sequence_id: str
    sample_id: str
    variant: str
    n_variants: int
    input_record: int
    completeness: int
    genotype: str = ""
    region_coverage: float | None = None
    status: str = "kept"
    detail: str = ""

    def as_row(self) -> dict[str, str | int]:
        return {
            "sequence_id": self.sequence_id,
            BASE_SAMPLE_FIELD: self.sample_id,
            "variant": self.variant,
            "n_variants": self.n_variants,
            "input_record": self.input_record,
            "completeness": self.completeness,
            "genotype": self.genotype,
            "region_coverage": "" if self.region_coverage is None else f"{self.region_coverage:.6f}",
            "status": self.status,
            "detail": self.detail,
        }


@dataclass
class VariantPlan:
    """Result of resolving repeated identifiers in one input FASTA."""

    records: list[prep.FastaRecord]
    variants: list[VariantRecord] = field(default_factory=list)

    @property
    def has_duplicates(self) -> bool:
        """True when the input was changed (repeats resolved or samples excluded), so the resolved FASTA must be used."""
        return bool(self.variants)

    def excluded_samples(self) -> list[VariantRecord]:
        return [variant for variant in self.variants if variant.status == EXCLUDED]

    def base_sample_ids(self) -> dict[str, str]:
        return {variant.sequence_id: variant.sample_id for variant in self.variants}

    def mixed_sample_ids(self) -> set[str]:
        return {variant.sample_id for variant in self.variants if variant.n_variants > 1}


def _normalized_sequence(sequence: str) -> str:
    return "".join(sequence.split()).upper().replace("U", "T")


def completeness(sequence: str) -> int:
    """Count unambiguous nucleotides; gaps, Ns and IUPAC ambiguity codes do not count."""
    return sum(1 for base in _normalized_sequence(sequence) if base in "ACGT")


# A subtype or repeat tag some people add to an ID (``S_1a``, ``S_3a_TR2``). Sample IDs themselves have no underscore,
# so this only ever removes a tag, and ``S__v2`` (a variant name made here) is not matched.
_ID_TAG = re.compile(r"(?:_(?:[1-8][a-z]{1,2}|TR\d+))+$", re.IGNORECASE)


def strip_id_tag(sample_id: str) -> str:
    """``S_1a`` and ``S_3a_TR2`` are both the sample ``S``."""
    return _ID_TAG.sub("", sample_id)


def strip_header_tags(records: list[prep.FastaRecord]) -> tuple[list[prep.FastaRecord], list[tuple[str, str]]]:
    """Drop a tag from each header's ID (the first word; the description after it is kept), and say which changed.

    Two tagged records of one sample (``S_1a``, ``S_3a``) then share an ID and are handled as a mixed infection.
    """
    out: list[prep.FastaRecord] = []
    changed: list[tuple[str, str]] = []
    for record in records:
        first, _, rest = record.header.partition(" ")
        plain = strip_id_tag(first)
        if plain != first:
            changed.append((first, plain))
        out.append(prep.FastaRecord(f"{plain} {rest}" if rest else plain, record.sequence))
    return out, changed


def read_sample_list(spec: str) -> list[str]:
    """Sample IDs from ``--exclude-samples``: a file (one ID per line, or a CSV with a ``sample_id`` column) or IDs separated by commas.

    A subtype or repeat tag on an ID (``S_1a``) is dropped, as it is on the FASTA's. Blank lines and ``#`` comments are ignored.
    """
    path = Path(spec).expanduser()
    if path.is_file():
        with path.open(newline="", encoding="utf-8-sig") as handle:
            lines = [line.rstrip("\r\n") for line in handle if line.strip() and not line.lstrip().startswith("#")]
        rows = list(csv.reader(lines))
        column = 0
        if rows:
            names = [name.strip().casefold() for name in rows[0]]
            if "sample_id" in names:
                column, rows = names.index("sample_id"), rows[1:]
        ids = [row[column].strip() for row in rows if len(row) > column]
    elif re.search(r"[/\\]|\.(csv|tsv|txt)$", spec, re.IGNORECASE):
        raise ValueError(f"--exclude-samples: no such file: {spec}")
    else:
        ids = [part.strip() for part in spec.split(",")]
    cleaned = list(dict.fromkeys(strip_id_tag(i) for i in ids if i))
    if not cleaned:
        raise ValueError(f"--exclude-samples: no sample IDs found in {spec}")
    return cleaned


def write_excluded_csv(plan: VariantPlan, path: Path) -> Path:
    """``sample_id``, ``input_record`` and ``reason`` for each record left out by ``--exclude-samples``."""
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["sample_id", "input_record", "reason"])
        for variant in sorted(plan.excluded_samples(), key=lambda v: v.input_record):
            writer.writerow([variant.sample_id, variant.input_record, variant.detail])
    return path


def read_input_records(path: Path) -> list[prep.FastaRecord]:
    """Read FASTA records (plain or .gz) without rejecting repeated identifiers."""
    records: list[prep.FastaRecord] = []
    header: str | None = None
    chunks: list[str] = []
    with genotyping.open_text(path) as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append(prep.FastaRecord(header, "".join(chunks)))
                header = line[1:].strip()
                if not header:
                    raise ValueError(f"Blank FASTA header at line {line_number}: {path}")
                chunks = []
            elif header is None:
                raise ValueError(f"Sequence data found before first FASTA header at line {line_number}: {path}")
            else:
                chunks.append(line)
    if header is not None:
        records.append(prep.FastaRecord(header, "".join(chunks)))
    return records


def resolve_duplicate_ids(records: list[prep.FastaRecord], excluded: Iterable[str] = ()) -> VariantPlan:
    """Drop exact repeats and give distinct same-ID sequences unique variant names.

    Records whose ID is in ``excluded`` are removed first, whatever else is true of them, and kept in the plan as
    ``excluded`` so the audit can say so.
    """
    excluded_ids = set(excluded)
    by_id: dict[str, list[tuple[int, prep.FastaRecord]]] = {}
    variants: list[VariantRecord] = []
    for index, record in enumerate(records, start=1):
        sample_id = record.header.split()[0]
        if sample_id in excluded_ids:
            variants.append(
                VariantRecord(
                    sequence_id="", sample_id=sample_id, variant="", n_variants=1, input_record=index,
                    completeness=completeness(record.sequence), status=EXCLUDED, detail="listed in --exclude-samples",
                )
            )
            continue
        by_id.setdefault(sample_id, []).append((index, record))
    if not variants and all(len(group) == 1 for group in by_id.values()):
        return VariantPlan(records=list(records))

    existing_ids = set(by_id)
    output: list[prep.FastaRecord] = []
    for sample_id, group in by_id.items():
        if len(group) == 1:
            continue
        distinct: dict[str, int] = {}
        for index, record in group:
            distinct.setdefault(_normalized_sequence(record.sequence), index)
        n_variants = len(distinct)
        variant_by_index = {index: number for number, index in enumerate(distinct.values(), start=1)}
        for index, record in group:
            key = _normalized_sequence(record.sequence)
            first_index = distinct[key]
            if index != first_index:
                variants.append(
                    VariantRecord(
                        sequence_id="",
                        sample_id=sample_id,
                        variant="",
                        n_variants=n_variants,
                        input_record=index,
                        completeness=completeness(record.sequence),
                        status="dropped_identical_repeat",
                        detail=f"identical to input record {first_index}",
                    )
                )
                continue
            if n_variants == 1:
                sequence_id, variant = sample_id, ""
            else:
                variant = f"v{variant_by_index[index]}"
                sequence_id = f"{sample_id}{VARIANT_SEPARATOR}{variant_by_index[index]}"
                if sequence_id in existing_ids:
                    raise ValueError(
                        f"Cannot rename repeated FASTA ID '{sample_id}' to '{sequence_id}': "
                        "that ID already exists in the input"
                    )
            variants.append(
                VariantRecord(
                    sequence_id=sequence_id,
                    sample_id=sample_id,
                    variant=variant,
                    n_variants=n_variants,
                    input_record=index,
                    completeness=completeness(record.sequence),
                )
            )

    kept_names = {
        variant.input_record: variant.sequence_id for variant in variants if variant.status == "kept"
    }
    dropped = {variant.input_record for variant in variants if variant.status != "kept"}
    for index, record in enumerate(records, start=1):
        if index in dropped:
            continue
        name = kept_names.get(index)
        output.append(prep.FastaRecord(name, record.sequence) if name else record)
    return VariantPlan(records=output, variants=variants)


def record_genotypes(plan: VariantPlan, genotype_rows: Iterable[Mapping[str, str]]) -> None:
    by_sequence = {(row.get("sequence_id") or "").strip(): row for row in genotype_rows}
    for variant in plan.variants:
        if variant.status != "kept":
            continue
        row = by_sequence.get(variant.sequence_id, {})
        variant.genotype = (row.get("assigned_genotype") or "").strip()
        if (row.get("assignment_status") or "").strip() != "pass":
            variant.status = "genotype_not_assigned"
            variant.detail = (row.get("qc_fail_reason") or "").strip()


def _read_region_qc(qc_path: Path) -> dict[str, tuple[bool, float]]:
    """Map sequence ID to (passed region QC, region coverage) from a prep qc.csv."""
    qc: dict[str, tuple[bool, float]] = {}
    if not qc_path.exists():
        return qc
    with qc_path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            try:
                coverage = float(row.get("coverage_fraction") or 0)
            except ValueError:
                coverage = 0.0
            qc[row["sample_id"]] = ((row.get("passed_qc") or "").strip() == "true", coverage)
    return qc


def select_same_genotype(
    plan: VariantPlan,
    genotype: str,
    qc_path: Path,
    mode: str,
) -> list[VariantRecord]:
    """Keep one variant per sample within ``genotype``; return the variants dropped.

    Only variants that passed region QC compete: a variant that fails QC is already
    excluded, and must not be able to displace a usable one. If none passes, none is
    dropped here (all are reported as failing region QC).
    """
    if mode not in SELECTION_MODES:
        raise ValueError(f"Unknown duplicate selection mode: {mode}")
    qc = _read_region_qc(qc_path)
    groups: dict[str, list[VariantRecord]] = {}
    for variant in plan.variants:
        if variant.status == "kept" and variant.genotype == genotype:
            passed, variant.region_coverage = qc.get(variant.sequence_id, (False, 0.0))
            if passed:  # coverage is recorded for every variant, but only usable ones compete
                groups.setdefault(variant.sample_id, []).append(variant)

    dropped: list[VariantRecord] = []
    for group in groups.values():
        if len(group) < 2:
            continue
        if mode == "region-coverage":
            # Coverage is compared at the precision qc.csv reports, so equal coverage ties.
            ranked = sorted(
                group,
                key=lambda v: (-round(v.region_coverage or 0.0, 6), -v.completeness, v.input_record),
            )
        else:
            ranked = sorted(group, key=lambda v: (-v.completeness, v.input_record))
        winner = ranked[0]
        for loser in ranked[1:]:
            loser.status = "dropped_same_genotype"
            loser.detail = f"{mode}: {winner.sequence_id} kept for genotype {genotype}"
            dropped.append(loser)
    return dropped


def remove_from_fasta(path: Path, sequence_ids: set[str]) -> None:
    if not sequence_ids or not path.exists():
        return
    records = prep.read_fasta_records(path)
    kept = [record for record in records if record.header.split()[0] not in sequence_ids]
    prep.write_fasta_records(kept, path)


def annotate_cluster_table(path: Path, plan: VariantPlan) -> None:
    """Add base_sample_id and mixed_infection columns to a clusters CSV in place."""
    if not path.exists():
        return
    with path.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        fieldnames = list(reader.fieldnames or ())
        rows = list(reader)
    base_ids = plan.base_sample_ids()
    mixed = plan.mixed_sample_ids()
    for extra in (BASE_SAMPLE_FIELD, MIXED_INFECTION_FIELD):
        if extra not in fieldnames:
            insert_at = fieldnames.index("sample_id") + 1 if extra == BASE_SAMPLE_FIELD else len(fieldnames)
            fieldnames.insert(insert_at, extra)
    for row in rows:
        base = base_ids.get(row["sample_id"], row["sample_id"])
        row[BASE_SAMPLE_FIELD] = base
        row[MIXED_INFECTION_FIELD] = "true" if base in mixed else "false"
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def read_variants_csv(path: Path, records: list[prep.FastaRecord] | None = None) -> VariantPlan:
    """Rebuild a plan from ``sequence_variants.csv`` (the file-based hand-off between stages)."""
    variants: list[VariantRecord] = []
    if path.exists():
        with path.open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                coverage = row.get("region_coverage") or ""
                variants.append(
                    VariantRecord(
                        sequence_id=row["sequence_id"],
                        sample_id=row[BASE_SAMPLE_FIELD],
                        variant=row["variant"],
                        n_variants=int(row["n_variants"]),
                        input_record=int(row["input_record"]),
                        completeness=int(row["completeness"]),
                        genotype=row.get("genotype", ""),
                        region_coverage=float(coverage) if coverage else None,
                        status=row["status"],
                        detail=row.get("detail", ""),
                    )
                )
    return VariantPlan(records=list(records or []), variants=variants)


DECISION_FIELDS = ("sequence_id", "genotype", "region_coverage", "status", "detail")


def write_decisions(plan: VariantPlan, genotype: str, path: Path) -> Path:
    """Record what same-genotype selection decided for one subtype's variants."""
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=DECISION_FIELDS)
        writer.writeheader()
        for variant in plan.variants:
            if variant.genotype == genotype and variant.status in {"kept", "dropped_same_genotype"}:
                row = variant.as_row()
                writer.writerow({field: row[field] for field in DECISION_FIELDS})
    return path


def apply_decisions(plan: VariantPlan, path: Path) -> None:
    by_id = {variant.sequence_id: variant for variant in plan.variants}
    with path.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            variant = by_id.get(row["sequence_id"])
            if variant is None:
                continue
            variant.status = row["status"]
            variant.detail = row["detail"]
            variant.region_coverage = float(row["region_coverage"]) if row["region_coverage"] else None


def write_variants_csv(plan: VariantPlan, path: Path) -> Path:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=VARIANT_FIELDS)
        writer.writeheader()
        for variant in sorted(plan.variants, key=lambda v: v.input_record):
            writer.writerow(variant.as_row())
    return path
