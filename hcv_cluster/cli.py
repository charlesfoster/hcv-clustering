#!/usr/bin/env python3
"""User-facing CLI for HCV genomic clustering with genotype-aware thresholds."""

from __future__ import annotations

import argparse
import contextlib
import csv
import datetime
import logging
import os
import sys
from pathlib import Path
from typing import Any, Mapping, Sequence

from . import __version__, genotyping, iap, iap_support, labels, metadata, plotting, prep, provenance, report, settings, stages, variants, workflow


from .methods import (  # noqa: F401  (re-exported for existing callers)
    REGION_THRESHOLDS_TN93,
    REGION_THRESHOLDS_SNP,
    EVIDENCE_ANCHORED_REGIONS_TN93,
    EVIDENCE_ANCHORED_REGIONS_SNP,
    REGION_THRESHOLDS,
    FALLBACK_THRESHOLD,
    FALLBACK_THRESHOLD_SNP,
    canonical_threshold_region,
    resolve_threshold,
    region_threshold_is_evidence_based,
    region_threshold_is_explicit,
    compute_snp_distances_detailed,
    compute_snp_distances,
    write_snp_csv,
    write_snp_links_csv,
    _snp_count_summary,
)


@contextlib.contextmanager
def _quiet_logging():
    logging.disable(logging.INFO)
    try:
        yield
    finally:
        logging.disable(logging.NOTSET)


def _read_qc_stats(qc_path: Path) -> dict[str, int]:
    with qc_path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    return {
        "total": len(rows),
        "passed": sum(1 for r in rows if r.get("passed_qc") == "true"),
    }


def _read_cluster_stats(clusters_path: Path) -> dict[str, int]:
    with clusters_path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if not rows:
        return {"total": 0, "singletons": 0, "n_multi": 0, "largest": 0}
    singletons = sum(1 for r in rows if int(r["cluster_size"]) == 1)
    multi_ids = {r["cluster_id"] for r in rows if int(r["cluster_size"]) > 1}
    largest = max(int(r["cluster_size"]) for r in rows)
    return {"total": len(rows), "singletons": singletons, "n_multi": len(multi_ids), "largest": largest}


def _fasta_has_records(path: Path) -> bool:
    with path.open(encoding="utf-8") as handle:
        return any(line.startswith(">") for line in handle)


def _read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _label_track(args: argparse.Namespace) -> str:
    """The primary metric drives the cluster tables, so it is the tracked clustering."""
    return "snp" if args.distance == "snp" else "tn93"


def _label_definition(args: argparse.Namespace) -> dict[str, object]:
    return stages.label_definition(
        _label_track(args),
        args.region,
        args.threshold,
        args.region_strategy,
        args.ambiguities,
        args.ambiguity_fraction,
        args.min_overlap,
        args.extra_tn93_args,
        args.snp_count_threshold,
        bool(args.exclude_samples),
    )


def _resolve_lab_defaults(args: argparse.Namespace) -> None:
    """Fill what the command line left open from the user's settings file (see hcv_cluster.settings)."""
    config = settings.load()
    args.registry_from_settings = False
    if args.no_registry:
        args.registry, args.update_registry = None, False
    elif args.registry is None and config.registry is not None:
        args.registry, args.registry_from_settings = config.registry, True
    if args.update_registry is None:  # a registry in use is updated, whether it came from the settings or --registry
        args.update_registry = args.registry is not None
    if args.threads is None:
        args.threads = config.threads or 1
    if args.generate_report is None:
        args.generate_report = config.generate_report


def _check_label_options(args: argparse.Namespace) -> None:
    """Fail before any pipeline work if the registry cannot be used for this run."""
    if args.update_registry and args.registry is None:
        raise ValueError("--update-registry requires --registry")
    for prefix in (args.label_prefix, args.iap_label_prefix):
        labels.Registry().check_prefix("", prefix)  # a bad prefix stops the run now, not after the clustering
    if args.exclude_samples and args.label_prefix == labels.DEFAULT_PREFIX:
        print(f"Note: this run leaves samples out, so its clusters are not those of a full-set run, yet its labels start "
              f"{labels.DEFAULT_PREFIX}- like theirs. Consider --label-prefix (for example {labels.DEFAULT_PREFIX}X) to tell the two schemes apart.")
    if args.label_date is not None:
        try:
            args.label_date = datetime.date.fromisoformat(args.label_date).isoformat()
        except ValueError:
            raise ValueError(f"--label-date must be YYYY-MM-DD, got {args.label_date!r}") from None
    if args.registry is not None:
        # A registry must already exist, or be declared new with --new-registry: a typo or an unmounted drive
        # should stop the run, not start a second registry whose labels restart at 001.
        new = labels.check_location(args.registry, new_ok=args.new_registry, strict=True,
                                    need_write=bool(args.update_registry))
        if not new:
            registry = labels.load_registry(args.registry)
            registry.check_definition(_label_track(args), _label_definition(args))
            registry.check_prefix(_label_track(args), args.label_prefix)
            if args.iap_model:  # the IAP clusters are a second track in the same registry, pinned to their own definition
                registry.check_definition(iap_support.TRACK, iap_support.label_definition(args.iap_min_index))
                registry.check_prefix(iap_support.TRACK, args.iap_label_prefix)
        what = "will be created" if new else labels.describe(args.registry)
        print(f"Cluster label registry: {args.registry} ({what}); this run {'saves its labels' if args.update_registry else 'does not change it'}.")
    else:
        print(f"Note: no cluster label registry, so cluster names are run-local and will not persist between runs "
              f"(--registry DIR, or set one in {settings.config_path()}).")


def _apply_cluster_labels(args: argparse.Namespace, outdir: Path, clusters_csv: Path) -> None:
    """Add persistent ``cluster_label`` to the merged cluster table and write label reports."""
    stages.label_clusters(
        clusters_csv,
        registry=args.registry,
        update_registry=args.update_registry,
        track=_label_track(args),
        definition=_label_definition(args),
        prefix=args.label_prefix,
        label_date=args.label_date,
        out_clusters=clusters_csv,
        out_labels=outdir / "cluster_labels.csv",
        out_changes=outdir / "label_changes.csv",
        outdir_label=str(outdir.resolve()),
        allow_mismatch=args.allow_registry_mismatch,
    )


def _write_sample_outputs(
    args: argparse.Namespace,
    outdir: Path,
    input_path: Path,
    metadata_rows: Sequence[Mapping[str, Any]],
    *,
    genotypes: Sequence[str] = (),
    clusters_csv: Path | None = None,
) -> None:
    """Run the audit stage over the files this run wrote (same code the workflow uses)."""
    by_genotype = outdir / "by_genotype"
    paths = {
        gt: by_genotype / workflow.safe_genotype_name(gt) for gt in genotypes
    }
    variants_csv = outdir / variants.VARIANTS_FILENAME
    resolved = outdir / "input.variants_resolved.fasta"
    stages.write_sample_outputs(
        outdir,
        input_fasta=input_path,
        genotypes_csv=outdir / "genotypes.csv",
        variants_csv=variants_csv if variants_csv.exists() else None,
        resolved_fasta=resolved if resolved.exists() else None,
        qc={gt: d / "prep.qc.csv" for gt, d in paths.items()},
        validation={gt: d / "prep.genotype_validation.csv" for gt, d in paths.items()},
        decisions={gt: d / "variant_decisions.csv" for gt, d in paths.items() if (d / "variant_decisions.csv").exists()},
        clusters_csv=clusters_csv,
        metadata_rows=metadata_rows,
        min_query_coverage=args.min_query_coverage,
        min_identity=args.min_identity,
        min_coverage=args.min_coverage,
        genotype_filter=args.genotype,
        reference_map=args.reference_map,
    )


def default_outdir(base: Path = Path(".")) -> Path:
    """``results_YYYY-MM-DD`` (``_2``, ``_3``... if that folder exists), so a new run never lands on an old one."""
    stem = base / f"results_{datetime.date.today().isoformat()}"
    candidate, n = stem, 1
    while candidate.exists():
        n += 1
        candidate = stem.with_name(f"{stem.name}_{n}")
    return candidate


def command_run(args: argparse.Namespace) -> int:
    outdir: Path = args.outdir or default_outdir()
    input_path: Path = Path(args.input)
    genotype_fasta_dir = outdir / "genotype_fastas"
    genotype_csv = outdir / "genotypes.csv"
    metadata_rows = (
        metadata.load_metadata_csv(args.metadata) if args.metadata is not None else []
    )
    plotting.validate_plot_fields(args, metadata_rows)
    _resolve_lab_defaults(args)
    _check_label_options(args)
    stages.check_grouping_columns(metadata_rows, args.patient_column, args.sample_column)
    collection_dates = {}
    if args.iap_model:
        iap.check_region(args.region, args.region_strategy)
        collection_dates = iap.collection_dates(metadata_rows, args.date_column)
        if not 0 <= args.iap_min_index <= 1:
            raise ValueError(f"--iap-min-index must be between 0 and 1, got {args.iap_min_index}")

    if args.dry_run:
        genotype_argv_display = [
            "genotyping",
            "--input", str(input_path),
            "--output-csv", str(genotype_csv),
            "--outdir", str(genotype_fasta_dir),
            "--write-genotype-fastas",
        ]
        print(workflow.shell_join(genotype_argv_display))
        genotype_hint = args.genotype or ["<each detected pass genotype>"]
        for genotype in genotype_hint:
            genotype_dir = outdir / "by_genotype" / workflow.safe_genotype_name(genotype)
            prefix = genotype_dir / "prep"
            genotype_fasta = genotype_fasta_dir / f"hcv_{genotype}.fasta"
            clustering_fasta = Path(f"{prefix}.clustering.fasta")
            threshold = resolve_threshold(args.region, args.threshold)
            prep_cmd = [
                "prep", "prep-align",
                "--input", str(genotype_fasta),
                "--genotype", genotype,
                "--out-prefix", str(prefix),
            ]
            if args.reuse_alignments:
                cached_prefix = (
                    args.reuse_alignments
                    / "by_genotype"
                    / workflow.safe_genotype_name(genotype)
                    / "prep"
                )
                cached_alignment = Path(f"{cached_prefix}.aligned.fasta")
                # Only print a flag that would actually work; the real run applies the
                # same existence check, and prep-align errors on a missing cache file.
                if cached_alignment.exists():
                    prep_cmd.extend(["--cached-alignment", str(cached_alignment)])
            print(workflow.shell_join(prep_cmd))
            if args.distance in ("tn93", "both"):
                tn93_csv = genotype_dir / "tn93.csv"
                tn93_cmd = [
                    args.tn93,
                    *workflow.shell_split(args.extra_tn93_args),
                    "-t", str(threshold),
                    "-a", args.ambiguities,
                ]
                if args.ambiguity_fraction is not None:
                    tn93_cmd.extend(["-g", str(args.ambiguity_fraction)])
                if args.min_overlap is not None:
                    tn93_cmd.extend(["-l", str(args.min_overlap)])
                tn93_cmd.extend(["-o", str(tn93_csv), str(clustering_fasta)])
                print(workflow.shell_join(tn93_cmd))
            if args.distance in ("snp", "both"):
                snp_csv = genotype_dir / "snp.csv"
                print(workflow.shell_join(["write_snp_csv", str(snp_csv), str(clustering_fasta)]))
            if args.iap_model:
                print(workflow.shell_join(["write_iap_pairs", str(genotype_dir / iap.IAP_FILENAME), str(clustering_fasta)]))
        if args.iap_model:
            print(workflow.shell_join(["merge_iap_pairs", str(outdir / iap.IAP_FILENAME)]))
            print(workflow.shell_join(["write_iap_support", "--min-index", str(args.iap_min_index), str(outdir)]))
        return 0

    if args.reuse_alignments and not args.reuse_alignments.is_dir():
        raise RuntimeError(
            f"Alignment results directory does not exist: {args.reuse_alignments}"
        )

    outdir.mkdir(parents=True, exist_ok=True)
    if args.metadata is not None:
        metadata.write_metadata_csv(metadata_rows, outdir / "metadata.csv")
    suppress = _quiet_logging if not args.verbose else contextlib.nullcontext

    # --- Repeated FASTA IDs (e.g. mixed infections) ---
    excluded_ids = variants.read_sample_list(args.exclude_samples) if args.exclude_samples else []
    _input_records, variant_plan = stages.resolve_ids(input_path, None, None, excluded_ids)
    genotype_input = input_path
    if variant_plan.has_duplicates:
        genotype_input = outdir / "input.variants_resolved.fasta"
        prep.write_fasta_records(variant_plan.records, genotype_input)
        variants.write_variants_csv(variant_plan, outdir / variants.VARIANTS_FILENAME)
        if variant_plan.excluded_samples():
            variants.write_excluded_csv(variant_plan, outdir / variants.EXCLUDED_FILENAME)
    repeats = sum(1 for v in variant_plan.variants if v.status == "dropped_identical_repeat")
    mixed = variant_plan.mixed_sample_ids()
    if mixed or repeats:
        print(
            f"NOTE: repeated FASTA IDs found. {len(mixed)} sample(s) have distinct sequences "
            f"(renamed ID{variants.VARIANT_SEPARATOR}1, "
            f"ID{variants.VARIANT_SEPARATOR}2, ...); {repeats} identical repeat(s) dropped. "
            f"Same-genotype variants are reduced to one per sample by {args.duplicate_selection}. "
            f"Details: {variants.VARIANTS_FILENAME}"
        )

    # --- Genotyping ---
    print(f"Checking subtypes for: {input_path}")

    genotype_argv = [
        "--input", str(genotype_input),
        "--output-csv", str(genotype_csv),
        "--outdir", str(genotype_fasta_dir),
        "--panel-fasta", str(args.panel_fasta),
        "--minimap2", args.minimap2,
        "--preset", args.minimap2_preset,
        "--max-secondary", str(args.max_secondary),
        "--min-query-coverage", str(args.min_query_coverage),
        "--min-identity", str(args.min_identity),
        "--close-hit-fraction", str(args.close_hit_fraction),
        "--write-genotype-fastas",
    ]
    if args.extra_minimap2_args:
        genotype_argv.extend(["--extra-minimap2-args", args.extra_minimap2_args])
    if args.keep_paf:
        genotype_argv.append("--keep-paf")
    rc = genotyping.main(genotype_argv)
    if rc:
        return rc

    genotype_rows = workflow.read_genotype_assignments(genotype_csv)
    reference_catalog = prep.load_reference_catalog(args.reference_map)
    genotypes, unsupported = stages.plan_genotypes(
        genotype_rows, args.genotype, reference_catalog
    )
    stages.warn_unsupported(unsupported)
    if not genotypes:
        _write_sample_outputs(args, outdir, input_path, metadata_rows)
        raise RuntimeError(
            "No passing genotype assignments have a configured reference genome"
            if unsupported
            else "No passing genotype assignments were available to process"
        )

    gt_counts = {
        gt: sum(1 for r in genotype_rows if r.get("assigned_genotype") == gt)
        for gt in genotypes
    }
    gt_summary = ", ".join(f"{gt} ({gt_counts[gt]})" for gt in genotypes)
    print(f"--> {len(genotypes)} subtype(s) found: {gt_summary}")
    if args.snp_count_threshold is not None:
        print(
            f"WARNING: --snp-count-threshold {args.snp_count_threshold} links on raw SNP "
            "count. Pairs are compared over differing numbers of sites (N/gap positions "
            "are skipped), so the same count means different divergence for different "
            "pairs, and no HCV clustering threshold in the literature is defined this "
            "way. Prefer the p-distance default for anything reportable."
        )
    if args.threshold is None and not region_threshold_is_evidence_based(args.region):
        if region_threshold_is_explicit(args.region):
            print(
                f"NOTE: the {resolve_threshold(args.region, None):.3g} default for region "
                f"'{args.region}' is an operational convention, not a "
                "region-validated cutoff. Sensitivity analysis is recommended."
            )
        else:
            print(
                f"WARNING: no HCV-specific clustering threshold evidence for region '{args.region}'; "
                f"using {FALLBACK_THRESHOLD:.3g} as a provisional fallback. "
                "See docs/threshold_rationale.md and consider passing --threshold explicitly."
            )
    print()

    cluster_tables: list[tuple[str, Path]] = []
    snp_cluster_tables: list[tuple[str, Path]] = []
    link_tables: list[tuple[str, Path]] = []
    snp_link_tables: list[tuple[str, Path]] = []
    iap_tables: dict[str, Path] = {}
    iap_base_ids = variant_plan.base_sample_ids()
    for genotype in genotypes:
        print(f"Analysing subtype: {genotype}")

        genotype_dir = outdir / "by_genotype" / workflow.safe_genotype_name(genotype)
        genotype_dir.mkdir(parents=True, exist_ok=True)
        prefix = genotype_dir / "prep"
        genotype_fasta = genotype_fasta_dir / f"hcv_{genotype}.fasta"

        prep_argv = [
            "prep-align",
            "--input", str(genotype_fasta),
            "--genotype", genotype,
            "--out-prefix", str(prefix),
            "--refs-dir", str(args.refs_dir),
            "--min-coverage", str(args.min_coverage),
            "--region-strategy", args.region_strategy,
            "--mafft", args.mafft,
            "--threads", str(args.threads),
            "--genotype-validation", args.genotype_validation,
            "--genotype-validation-kmer-size", str(args.genotype_validation_kmer_size),
        ]
        if args.reference_map:
            prep_argv.extend(["--reference-map", str(args.reference_map)])
        if args.ncbi_email:
            prep_argv.extend(["--ncbi-email", args.ncbi_email])
        if args.force_download:
            prep_argv.append("--force-download")
        if args.verbose:
            prep_argv.append("--verbose")
        if args.region:
            prep_argv.extend(["--region", args.region])
        if args.keep_temp:
            prep_argv.append("--keep-temp")
        if args.reuse_alignments:
            cached_prefix = (
                args.reuse_alignments
                / "by_genotype"
                / workflow.safe_genotype_name(genotype)
                / "prep"
            )
            cached_alignment = Path(f"{cached_prefix}.aligned.fasta")
            if cached_alignment.exists():
                prep_argv.extend(["--cached-alignment", str(cached_alignment)])
                reusable, total = prep.count_reusable_sequences(
                    genotype_fasta, cached_alignment
                )
                print(
                    f"--> Reusing {reusable}/{total} cached alignments from "
                    f"{cached_alignment}; {total - reusable} to align"
                )
            else:
                print(f"--> No cached alignment for subtype {genotype}; aligning all sequences")
        with suppress():
            rc = prep.main(prep_argv)
        if rc:
            return rc

        qc_path = Path(f"{prefix}.qc.csv")
        validation_path = Path(f"{prefix}.genotype_validation.csv")
        if validation_path.exists():
            print(
                f"--> {len(_read_csv_rows(validation_path))} sequence(s) excluded: their k-mer "
                f"profile conflicts with subtype {genotype} (see {validation_path.name})"
            )
        if qc_path.exists():
            qc_st = _read_qc_stats(qc_path)
            pct = f"{qc_st['passed'] / qc_st['total'] * 100:.0f}%" if qc_st["total"] else "n/a"
            print(f"--> {qc_st['total']} sequences, {qc_st['passed']} passed QC ({pct})")

        clustering_fasta = Path(f"{prefix}.clustering.fasta")
        if variant_plan.has_duplicates:
            dropped = stages.select_variants(
                variant_plan, genotype_rows, genotype, qc_path, args.duplicate_selection,
                clustering_fasta, out_decisions=genotype_dir / "variant_decisions.csv",
            )
            if dropped:
                print(
                    f"--> {len(dropped)} same-sample variant(s) dropped in favour of a "
                    f"better sequence ({args.duplicate_selection})"
                )

        if not _fasta_has_records(clustering_fasta):
            print(f"--> No sequences left to cluster for subtype {genotype}; skipping\n")
            continue

        if args.distance in ("tn93", "both"):
            threshold = resolve_threshold(args.region, args.threshold, distance="tn93")
            tn93_csv = genotype_dir / "tn93.csv"
            links_csv = genotype_dir / "links.csv"
            clusters_csv = genotype_dir / "clusters.csv"
            stages.cluster_sequences(
                "tn93",
                clustering_fasta,
                out_distances=tn93_csv,
                out_links=links_csv,
                out_clusters=clusters_csv,
                threshold=threshold,
                tn93=args.tn93,
                ambiguities=args.ambiguities,
                ambiguity_fraction=args.ambiguity_fraction,
                min_overlap=args.min_overlap,
                extra_tn93_args=args.extra_tn93_args,
                quiet=not args.verbose,
            )
            cluster_tables.append((genotype, clusters_csv))
            link_tables.append((genotype, links_csv))
            cl_st = _read_cluster_stats(clusters_csv)
            metric = "TN93" if args.distance == "both" else "TN93"
            print(
                f"--> {metric} (threshold {threshold:.4g}): "
                f"{cl_st['n_multi']} cluster(s), {cl_st['singletons']} singleton(s), "
                f"largest: {cl_st['largest']}"
            )
        if args.distance in ("snp", "both"):
            snp_threshold = resolve_threshold(args.region, args.threshold, distance="snp")
            snp_csv = genotype_dir / "snp.csv"
            if args.distance == "snp":
                snp_links_csv = genotype_dir / "links.csv"
                snp_clusters_csv = genotype_dir / "clusters.csv"
            else:
                snp_links_csv = genotype_dir / "snp_links.csv"
                snp_clusters_csv = genotype_dir / "snp_clusters.csv"
            snp_links = stages.cluster_sequences(
                "snp",
                clustering_fasta,
                out_distances=snp_csv,
                out_links=snp_links_csv,
                out_clusters=snp_clusters_csv,
                threshold=snp_threshold,
                snp_count_threshold=args.snp_count_threshold,
            )
            if args.distance == "snp":
                cluster_tables.append((genotype, snp_clusters_csv))
                link_tables.append((genotype, snp_links_csv))
            else:
                snp_cluster_tables.append((genotype, snp_clusters_csv))
                snp_link_tables.append((genotype, snp_links_csv))
            snp_st = _read_cluster_stats(snp_clusters_csv)
            if args.snp_count_threshold is not None:
                snp_threshold_label = f"<={args.snp_count_threshold} SNPs"
            else:
                snp_threshold_label = f"threshold {snp_threshold:.4g}"
            print(
                f"--> SNP   ({snp_threshold_label}): "
                f"{snp_st['n_multi']} cluster(s), {snp_st['singletons']} singleton(s), "
                f"largest: {snp_st['largest']}"
            )
            print(f"          {_snp_count_summary(snp_links)}")
        if args.iap_model:
            iap_tables[genotype] = genotype_dir / iap.IAP_FILENAME
            summary = iap.write_pairs(
                clustering_fasta, genotype, collection_dates, iap_tables[genotype], iap_base_ids, args.iap_ambiguity
            )
            print(f"--> {iap.describe(summary, iap_tables[genotype])}")
        print()

    primary_clusters_csv = outdir / "clusters.csv"
    primary_links_csv = outdir / "links.csv"
    variants_csv = outdir / variants.VARIANTS_FILENAME
    stages.merge_tables(
        dict(cluster_tables), dict(link_tables), primary_clusters_csv, primary_links_csv, variants_csv,
        metadata_rows, args.patient_column, args.sample_column,
    )
    if args.distance == "both":
        stages.merge_tables(
            dict(snp_cluster_tables), dict(snp_link_tables),
            outdir / "clusters.snp.csv", outdir / "links.snp.csv", variants_csv,
            metadata_rows, args.patient_column, args.sample_column,
        )
    for clusters_path in [path for _, path in cluster_tables + snp_cluster_tables]:
        stages.annotate_clusters(clusters_path, variants_csv, metadata_rows, args.patient_column, args.sample_column)

    if args.iap_model:
        iap_rows = iap.merge_pairs(iap_tables, outdir / iap.IAP_FILENAME)
        print(f"IAP model: {iap_rows} dated pair(s), all subtypes, written to {outdir / iap.IAP_FILENAME}")

    if args.registry is not None:
        _apply_cluster_labels(args, outdir, primary_clusters_csv)

    iap_cluster_tables: list[tuple[str, Path]] = []
    iap_link_tables: list[tuple[str, Path]] = []
    if args.iap_model:
        def iap_table(genotype: str, kind: str) -> Path:
            return outdir / "by_genotype" / workflow.safe_genotype_name(genotype) / f"iap_{kind}.csv"

        support = stages.write_iap_support(
            primary_clusters_csv, primary_links_csv, outdir / iap.IAP_FILENAME, args.iap_min_index, outdir,
            variants_csv, metadata_rows, args.patient_column, args.sample_column,
            registry=args.registry, update_registry=args.update_registry,
            prefix=args.iap_label_prefix, label_date=args.label_date, genotype_tables=iap_table,
            allow_mismatch=args.allow_registry_mismatch,
        )
        print(iap_support.describe(support, args.iap_min_index))
        print(f"Cutoff sensitivity (descriptive; choose the cutoff beforehand): {outdir / iap_support.SENSITIVITY_FILENAME}")
        iap_cluster_tables = [(g, iap_table(g, "clusters")) for g in iap_tables]
        iap_link_tables = [(g, iap_table(g, "links")) for g in iap_tables]

    _write_sample_outputs(
        args, outdir, input_path, metadata_rows,
        genotypes=genotypes, clusters_csv=primary_clusters_csv,
    )

    plotting.render_requested_plots(
        args,
        outdir,
        metadata_rows,
        cluster_tables,
        link_tables,
        snp_cluster_tables,
        snp_link_tables,
        iap_cluster_tables,
        iap_link_tables,
    )

    provenance.write(
        outdir / "run_info.json",
        {key: str(value) if isinstance(value, Path) else value for key, value in vars(args).items() if key != "func"},
        {"engine": "hcv-cluster run"},
    )
    if args.testing_timelines:
        _generate_testing_timelines(args, outdir)
    if args.cluster_reports:  # before the progress report, which saves the snapshot that "new" is measured against
        _generate_cluster_reports(args, outdir)
    if args.generate_report:
        _generate_report(args, outdir)
    print(f"Done. Results written to: {outdir}")
    return 0


def _generate_testing_timelines(args: argparse.Namespace, outdir: Path) -> None:
    """Write testing_timelines.html and .pdf: a page for each cluster of when its people tested."""
    try:
        from . import testing_timeline

        written = testing_timeline.build_testing_timelines(
            outdir, None, None, row_ids=None if args.report_no_row_ids else args.report_row_ids, title=args.report_title,
            logo=args.report_logo, no_logo=args.report_no_logo, min_cluster_size=args.report_min_cluster_size,
        )
        print(f"Testing timelines: {written}")
        pdf = report.write_pdf(written, written.with_suffix(".pdf"))
        print(f"Testing timelines PDF: {pdf}" if pdf else "No PDF was written (Chrome or Chromium not found; HCV_CHROME names one).")
    except Exception as exc:  # the clustering is already saved: a report problem must not look like a failed run
        print(f"Warning: the testing timelines could not be written ({exc}). The clustering results are complete; "
              f"run hcv-report {outdir} --testing-timelines to try again.")


def _generate_cluster_reports(args: argparse.Namespace, outdir: Path) -> None:
    """Write cluster_report.html and .pdf: one confidential page for each cluster, marking what is new since the last report."""
    try:
        from . import cluster_report

        registry = args.registry if args.registry is not None and args.registry.is_dir() else None
        written = cluster_report.build_cluster_report(
            outdir, None, None, row_ids=None if args.report_no_row_ids else args.report_row_ids,
            title=args.report_title, logo=args.report_logo, no_logo=args.report_no_logo,
            registry=registry, min_cluster_size=args.report_min_cluster_size,
        )
        print(f"Cluster reports: {written}")
        pdf = report.write_pdf(written, written.with_suffix(".pdf"))
        print(f"Cluster reports PDF: {pdf}" if pdf else "No PDF was written (Chrome or Chromium not found; HCV_CHROME names one).")
    except Exception as exc:  # the clustering is already saved: a report problem must not look like a failed run
        print(f"Warning: the cluster reports could not be written ({exc}). The clustering results are complete; "
              f"run hcv-report {outdir} --all-clusters to try again.")


def _generate_report(args: argparse.Namespace, outdir: Path) -> None:
    """Write report.html (and report.pdf where a Chrome is installed) for the run that has just finished."""
    try:
        written = report.build_report(
            outdir, title=args.report_title or report.DEFAULT_TITLE, logo=args.report_logo, no_logo=args.report_no_logo, registry=args.registry,
            save_snapshot=bool(args.registry and args.update_registry), sequencing_status=args.sequencing_status,
            network_page=args.report_network_page, network_style=args.report_network_style,
            min_cluster_size=args.report_min_cluster_size,
        )
        print(f"Report: {written}")
        pdf = report.write_pdf(written, written.with_suffix(".pdf"))
        print(f"Report PDF: {pdf}" if pdf else "No PDF was written (Chrome or Chromium not found; HCV_CHROME names one). "
              "Open report.html in any browser and click 'Save as PDF'.")
    except Exception as exc:  # the clustering is already saved: a report problem must not look like a failed run
        print(f"Warning: the report could not be written ({exc}). The clustering results are complete; "
              f"run hcv-report {outdir} to try again.")


def command_refs(args: argparse.Namespace) -> int:
    suppress = _quiet_logging if not args.verbose else contextlib.nullcontext
    label = f"genotype {args.genotype}" if args.genotype != "all" else "all genotypes"
    print(f"Caching reference sequences for: {label}")
    prep_refs_argv = [
        "prep-refs",
        "--genotype", args.genotype,
        "--refs-dir", str(args.refs_dir),
    ]
    if args.reference_map:
        prep_refs_argv.extend(["--reference-map", str(args.reference_map)])
    if args.ncbi_email:
        prep_refs_argv.extend(["--ncbi-email", args.ncbi_email])
    if args.force_download:
        prep_refs_argv.append("--force-download")
    if args.verbose:
        prep_refs_argv.append("-v")
    with suppress():
        rc = prep.main(prep_refs_argv)
    if rc == 0:
        print(f"--> Done (stored in: {args.refs_dir})")
    return rc


def build_parser(show_advanced: bool = False) -> argparse.ArgumentParser:
    adv = lambda h: h if show_advanced else argparse.SUPPRESS  # noqa: E731

    parser = argparse.ArgumentParser(
        prog="hcv-cluster",
        description="HCV genomic clustering with genotype-aware thresholds.",
        epilog="Use --help-advanced to show all tuning options.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--version", action="version", version=f"hcv-cluster {__version__}")
    subparsers = parser.add_subparsers(dest="command")

    run_parser = subparsers.add_parser(
        "run",
        help="Run the full HCV clustering pipeline",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    run_parser.add_argument(
        "-i", "--input",
        metavar="PATH",
        required=True,
        type=Path,
        help="Input multi-FASTA of HCV consensus sequences",
    )
    run_parser.add_argument(
        "-o", "--outdir",
        metavar="PATH",
        default=None,
        type=Path,
        help="Output directory (default: results_YYYY-MM-DD, with _2, _3... if that folder exists)",
    )
    run_parser.add_argument(
        "--metadata",
        metavar="CSV",
        type=Path,
        default=None,
        help=(
            "Optional sample metadata CSV keyed by sample_id. Normalized metadata is "
            "saved as metadata.csv in the results directory."
        ),
    )
    run_parser.add_argument(
        "-t", "--threshold",
        metavar="FLOAT",
        type=float,
        default=None,
        help=(
            "Maximum distance for cluster linking. Default: region-dependent "
            "(0.045 for e1-e2, the default region, and for core-e2 with HVR1 included; "
            "0.03 for e1-e2-nohvr1 and core-e2-nohvr1; 0.015 for ns5b; 0.03 for any "
            "other region — see docs/threshold_rationale.md)."
        ),
    )
    run_parser.add_argument(
        "-d", "--distance",
        metavar="CHOICE",
        choices=("tn93", "snp", "both"),
        default="tn93",
        help="Distance metric(s). tn93: TN93 evolutionary distance (default). snp: normalized SNP fraction. both: compute both; TN93 drives primary outputs.",
    )
    run_parser.add_argument(
        "--ambiguities",
        metavar="STR",
        default="average",
        help=(
            "TN93 ambiguity handling: average (default), resolve, skip, gapmm. "
            "N is always masked to a gap before clustering regardless of this "
            "setting (neutralizes low-depth-masked positions); average then "
            "gives real IUPAC ambiguity codes (R, Y, etc.) proportional "
            "treatment. See docs/threshold_rationale.md."
        ),
    )
    run_parser.add_argument(
        "-r", "--region",
        metavar="EXPR",
        default="e1-e2",
        help=(
            "Reference-anchored region expression (default: e1-e2, i.e. full "
            "E1-through-E2 with HVR1 included — see docs/threshold_rationale.md). "
            "Individual regions: core e1 e2 p7 ns2 ns3 ns4a ns4b ns5a ns5b. "
            "Append -nohvr1 to e1-e2 or core-e2 to mask the first 81 nt of E2. "
            "Named presets: structural (=core-e2-nohvr1), envelope (=e1-e2), "
            "nonstructural (=ns2-ns5b), cds (whole coding sequence). "
            "Range syntax: first-last selects all regions from first through last "
            "(e.g. e1-e2, ns3-ns5b). "
            "Union syntax: a+b includes both (e.g. core-e2-nohvr1+ns3, e1-e2+ns5a)."
        ),
    )
    run_parser.add_argument(
        "-T", "--threads",
        metavar="INT",
        type=int,
        default=None,
        help="MAFFT alignment threads (default: from your settings, else 1)",
    )
    run_parser.add_argument(
        "-v", "--verbose",
        action="store_true",
        help="Enable verbose/debug logging",
    )
    run_parser.add_argument(
        "--help-advanced",
        action="store_true",
        help="Show all advanced tuning options and exit",
    )
    run_parser.add_argument(
        "--genotype",
        action="append",
        metavar="GENOTYPE",
        help=adv("Restrict processing to this genotype after auto-detection. May be repeated."),
    )
    run_parser.add_argument(
        "--registry",
        metavar="DIR",
        type=Path,
        default=None,
        help=(
            "Persistent cluster-label registry directory (default: the one in your settings). Clusters of two or more "
            "sequences keep their label (e.g. HCV-2608-001) across runs; singletons are never labelled. The run saves "
            "its labels to it unless --no-update-registry is given. The folder must already exist unless "
            "--new-registry says this is the first run."
        ),
    )
    run_parser.add_argument(
        "--update-registry",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "Save this run's labels to the registry (after backing it up): name new clusters, record merges and "
            "splits. On by default whenever a registry is used; --no-update-registry reads it without changing it "
            "(a practice run, or test data)."
        ),
    )
    run_parser.add_argument(
        "--no-registry",
        action="store_true",
        help="Ignore the registry in your settings: cluster names are then run-local and do not persist",
    )
    run_parser.add_argument(
        "--new-registry",
        action="store_true",
        help="The registry folder does not exist yet: create it (the first run only). Without this a missing or empty "
             "folder is refused, so a mistyped path cannot start a second registry",
    )
    run_parser.add_argument(
        "--allow-registry-mismatch",
        action="store_true",
        help=adv("Save to the registry even if this input holds few of the samples it already labels"),
    )
    run_parser.add_argument(
        "--exclude-samples",
        metavar="FILE_OR_IDS",
        default=None,
        help=(
            "Leave these samples out of the run: a file of sample IDs (one per line, or a CSV with a sample_id column), "
            "or IDs separated by commas. Each is listed in sample_audit.csv and excluded_samples.csv as excluded on request. "
            "Use a separate --registry for such runs: the registry for the full set would see the left-out "
            "samples as having disappeared."
        ),
    )
    run_parser.add_argument(
        "--generate-report",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "After clustering, write report.html and report.pdf: a progress report that also shows what "
            "changed since the last report saved to the registry. Default: from your settings, else off."
        ),
    )
    report.add_page_options(run_parser, "report-", adv)  # the same options, and help, as hcv-report
    run_parser.add_argument(
        "--testing-timelines", action="store_true",
        help="After clustering, also write testing_timelines.html and .pdf: for each cluster, each person's window between "
             "the last negative and the first positive HCV test (needs the test-date columns of the current "
             "h2seq_metadata.py; see --report-min-cluster-size)",
    )
    run_parser.add_argument(
        "--cluster-reports", action="store_true",
        help="After clustering, also write cluster_report.html and cluster_report.pdf: a confidential page for each cluster "
             "(see --report-min-cluster-size, --report-row-ids). Needs no --generate-report",
    )
    run_parser.add_argument(
        "--sequencing-status", metavar="CSV", type=Path, default=None,
        help="With --generate-report: a CSV of sample_id,status (sequenced, not_attempted, pending). Samples it lists "
             "that are not in the input count as collected but not sequenced; the input FASTA decides what was sequenced.",
    )
    run_parser.add_argument(
        "--label-prefix",
        metavar="STR",
        default=labels.DEFAULT_PREFIX,
        help=(
            "Prefix for new cluster labels, which read PREFIX-YYMM-NNN (default: HCV). Letters, digits and underscores. "
            "A registry keeps the prefix it was started with, so give each label scheme (for example a run with "
            "--exclude-samples) its own registry and prefix."
        ),
    )
    run_parser.add_argument(
        "--label-date",
        metavar="YYYY-MM-DD",
        default=None,
        help=adv("Naming date for new cluster labels (default: today); sets the YYMM part"),
    )
    run_parser.add_argument(
        "--duplicate-selection",
        choices=variants.SELECTION_MODES,
        default="region-coverage",
        help=(
            "When one FASTA ID has several distinct sequences with the same genotype, keep "
            "only the one with the best clustering-region coverage (ties: most complete), "
            "or only the most complete. Variants of different genotypes are all kept. "
            "(default: region-coverage)"
        ),
    )
    run_parser.add_argument(
        "--patient-column",
        metavar="COLUMN",
        default=None,
        help=adv(
            "Metadata column identifying the person. Clusters are then sized by distinct "
            "patients, so several sequences from one patient are not a cluster and get no "
            "persistent label. cluster_sequences and cluster_patients are always reported."
        ),
    )
    run_parser.add_argument(
        "--sample-column",
        metavar="COLUMN",
        default=None,
        help=adv(
            "Metadata column identifying the physical sample, so cluster_samples counts "
            "distinct samples (one patient can give several). Does not change cluster_size."
        ),
    )
    run_parser.add_argument(
        "--iap-model",
        action="store_true",
        help=(
            f"Run the IAP model: write {iap.IAP_FILENAME} (per subtype, and merged in the results "
            "directory) with, for every pair of sequences within a subtype, the raw SNP count, the "
            "years between their collection dates, the SNPs per year and the relatedness index. "
            "Requires --metadata with a collection date column (see --date-column) and the "
            "default e1-e2 region, the one the model is calibrated for."
        ),
    )
    run_parser.add_argument(
        "--iap-min-index",
        metavar="FLOAT",
        type=float,
        default=iap.DEFAULT_MIN_INDEX,
        help=(
            f"With --iap-model: pairs with a relatedness index of at least this are linked by the "
            f"model (default: {iap.DEFAULT_MIN_INDEX}; higher is stricter: 0.05 keeps about 95%% of truly related pairs, 0.5 about half). Writes {iap_support.LINKS_FILENAME} "
            f"(the main links with their index), {iap_support.EDGES_FILENAME} and {iap_support.CLUSTERS_FILENAME} "
            f"(clusters from the model's links alone, labelled in --registry as track 'iap') and "
            f"{iap_support.COMPARISON_FILENAME} (main against IAP clusters)."
        ),
    )
    run_parser.add_argument(
        "--iap-ambiguity",
        choices=iap.AMBIGUITY_MODES,
        default=iap.DEFAULT_AMBIGUITY,
        help=(
            "With --iap-model: how IUPAC ambiguity codes count in a pair's SNP total. average (default): the "
            "chance the two sites differ if each takes one of its bases at random (R against A is 0.5), the "
            "closest stand-in for the majority-base calls the model was fitted on; skip: ignore those sites. "
            "Gaps and N are never compared. Pairs with low coverage or many ambiguity codes are flagged "
            "in the flags column."
        ),
    )
    run_parser.add_argument(
        "--iap-label-prefix",
        metavar="STR",
        default=iap_support.DEFAULT_LABEL_PREFIX,
        help=adv(
            f"Prefix for the labels of the IAP clusters (default: {iap_support.DEFAULT_LABEL_PREFIX}). "
            "Separate from --label-prefix, so IAP and main label numbers are independent."
        ),
    )
    run_parser.add_argument(
        "--date-column",
        metavar="COLUMN",
        default=iap.DEFAULT_DATE_COLUMN,
        help=adv(
            f"Metadata column holding each sample's collection date ({iap.DATE_FORMATS}) "
            f"for --iap-model (default: {iap.DEFAULT_DATE_COLUMN})"
        ),
    )
    run_parser.add_argument(
        "--min-coverage",
        metavar="FLOAT",
        type=float,
        default=0.7,
        help=adv("Minimum non-gap non-N selected-region coverage fraction (default: 0.7)"),
    )
    run_parser.add_argument(
        "--min-identity",
        metavar="FLOAT",
        type=float,
        default=0.75,
        help=adv(
            "Minimum minimap2 gap-compressed identity for genotype pass "
            "(default: 0.75)"
        ),
    )
    run_parser.add_argument(
        "--min-query-coverage",
        metavar="FLOAT",
        type=float,
        default=0.50,
        help=adv(
            "Minimum fraction of callable (non-N) query bases aligned for genotype pass "
            "after combining compatible split alignments (default: 0.50)"
        ),
    )
    run_parser.add_argument(
        "--panel-fasta",
        metavar="PATH",
        type=Path,
        default=genotyping.DEFAULT_PANEL,
        help=adv("Reference panel FASTA for genotyping"),
    )
    run_parser.add_argument(
        "--minimap2",
        metavar="STR",
        default="minimap2",
        help=adv("minimap2 executable path/name"),
    )
    run_parser.add_argument(
        "--minimap2-preset",
        metavar="STR",
        default="asm20",
        help=adv("minimap2 preset (default: asm20)"),
    )
    run_parser.add_argument(
        "--extra-minimap2-args",
        metavar="STR",
        default="",
        help=adv("Extra minimap2 arguments as a shell string"),
    )
    run_parser.add_argument(
        "--max-secondary",
        metavar="INT",
        type=int,
        default=50,
        help=adv("Maximum secondary hits for minimap2 (default: 50)"),
    )
    run_parser.add_argument(
        "--close-hit-fraction",
        metavar="FLOAT",
        type=float,
        default=0.98,
        help=adv("Score fraction threshold for reporting close genotype hits (default: 0.98)"),
    )
    run_parser.add_argument(
        "--keep-paf",
        action="store_true",
        help=adv("Keep raw minimap2 PAF file"),
    )
    run_parser.add_argument(
        "--refs-dir",
        metavar="PATH",
        type=Path,
        default=prep.DEFAULT_REFS_DIR,
        help=adv("Directory of reference GenBank/FASTA files (default: the set bundled with the repository)"),
    )
    run_parser.add_argument(
        "--reference-map",
        metavar="PATH",
        type=Path,
        default=None,
        help=adv("JSON file extending or overriding genotype-to-accession mappings"),
    )
    run_parser.add_argument(
        "--ncbi-email",
        metavar="STR",
        default=os.environ.get("NCBI_EMAIL"),
        help=adv("Email for NCBI E-utilities"),
    )
    run_parser.add_argument(
        "--force-download",
        action="store_true",
        help=adv("Re-download cached NCBI reference records"),
    )
    run_parser.add_argument(
        "--region-strategy",
        metavar="CHOICE",
        choices=("fixed", "max-usable"),
        default="fixed",
        help=adv("Region selection strategy (default: fixed)"),
    )
    run_parser.add_argument(
        "--mafft",
        metavar="STR",
        default="mafft",
        help=adv("MAFFT executable path/name"),
    )
    run_parser.add_argument(
        "--genotype-validation",
        metavar="CHOICE",
        choices=("auto", "headers", "kmer", "none"),
        default="auto",
        help=adv("Genotype validation mode (default: auto)"),
    )
    run_parser.add_argument(
        "--genotype-validation-kmer-size",
        metavar="INT",
        type=int,
        default=15,
        help=adv("k-mer size for reference-anchor genotype validation (default: 15)"),
    )
    run_parser.add_argument(
        "--keep-temp",
        action="store_true",
        help=adv("Keep temporary MAFFT files"),
    )
    run_parser.add_argument(
        "--snp-count-threshold",
        metavar="N",
        type=int,
        default=None,
        help=(
            "Link SNP pairs on absolute differing-site count (e.g. 30) instead of "
            "p-distance. The count is reported either way; see docs/threshold_rationale.md "
            "for why an absolute count is not comparable across pairs"
        ),
    )
    run_parser.add_argument(
        "--reuse-alignments",
        metavar="RESULTS_DIR",
        type=Path,
        default=None,
        help=adv(
            "Reuse unchanged sequences from per-genotype prep.aligned.fasta files "
            "under a previous results directory; align only new or changed sequences"
        ),
    )
    run_parser.add_argument(
        "--tn93",
        metavar="STR",
        default="tn93",
        help=adv("tn93 executable path/name"),
    )
    run_parser.add_argument(
        "--ambiguity-fraction",
        metavar="FLOAT",
        type=float,
        default=None,
        help=adv("TN93 maximum resolvable ambiguity fraction (-g flag)"),
    )
    run_parser.add_argument(
        "--min-overlap",
        metavar="INT",
        type=int,
        default=None,
        help=adv("Minimum pairwise overlap passed to TN93 (-l flag)"),
    )
    run_parser.add_argument(
        "--extra-tn93-args",
        metavar="STR",
        default="",
        help=adv("Extra TN93 arguments as a shell string"),
    )
    run_parser.add_argument(
        "--dry-run",
        action="store_true",
        help=adv("Print commands without executing them"),
    )
    plotting.add_plot_arguments(run_parser, adv)
    run_parser.set_defaults(func=command_run)

    refs_parser = subparsers.add_parser(
        "refs",
        help="Download and cache reference records",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    refs_parser.add_argument(
        "--genotype",
        default="all",
        help="Genotype to prepare, or 'all' (default: all)",
    )
    refs_parser.add_argument(
        "--refs-dir",
        metavar="PATH",
        type=Path,
        default=prep.DEFAULT_REFS_DIR,
        help="Reference directory (default: the set bundled with the repository)",
    )
    refs_parser.add_argument(
        "--reference-map",
        metavar="PATH",
        type=Path,
        default=None,
    )
    refs_parser.add_argument(
        "--ncbi-email",
        metavar="STR",
        default=os.environ.get("NCBI_EMAIL"),
    )
    refs_parser.add_argument(
        "--force-download",
        action="store_true",
    )
    refs_parser.add_argument(
        "-v", "--verbose",
        action="store_true",
    )
    refs_parser.set_defaults(func=command_refs)

    # The rest only list the other entry points in --help; main() hands their arguments straight over.
    for name, text in (
        ("report", "Write the progress report, or the cluster reports, for a finished run (also hcv-report)"),
        ("init", "Set the registry location and defaults, by answering a few questions (also hcv-init)"),
        ("gui", "Start the graphical interface (also hcv-cluster-gui)"),
        ("stage", "Run one pipeline stage, as the Nextflow workflow does (also hcv-stage)"),
    ):
        subparsers.add_parser(name, help=text, add_help=False)

    return parser


def _report_main(argv: list[str]) -> int:
    return report.main(argv, prog="hcv-cluster report")


def _init_main(argv: list[str]) -> int:
    from . import config_init

    return config_init.main(argv, prog="hcv-cluster init")


def _stage_main(argv: list[str]) -> int:
    return stages.main(argv, prog="hcv-cluster stage")


def _gui_main(argv: list[str]) -> int:
    """Start the GUI: the same as hcv-cluster-gui. Extra arguments go to ``streamlit run``."""
    script = Path(__file__).with_name("streamlit_app.py")
    try:
        from streamlit.web import cli as streamlit_cli
    except ImportError:
        print("ERROR: the GUI needs streamlit, which is in the pixi environment (pixi install).", file=sys.stderr)
        return 1
    sys.argv = ["streamlit", "run", str(script), *argv]
    return int(streamlit_cli.main() or 0)


# Subcommands that hand the rest of the command line to another entry point, which keeps working under its own name.
_PASSTHROUGH = {"report": _report_main, "init": _init_main, "gui": _gui_main, "stage": _stage_main}


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] in _PASSTHROUGH:  # hcv-cluster report/init/gui/stage: the same as hcv-report, hcv-init, ...
        return _PASSTHROUGH[argv[0]](argv[1:])
    show_advanced = "--help-advanced" in argv

    parser = build_parser(show_advanced=show_advanced)

    if not argv or argv[0] in {"-h", "--help", "--help-advanced"}:
        parser.print_help()
        return 0

    if show_advanced:
        # Replace --help-advanced with --help so argparse handles it natively
        # for the active subcommand without tripping on required args.
        argv = [("--help" if a == "--help-advanced" else a) for a in argv]
        try:
            parser.parse_args(argv)
        except SystemExit as exc:
            return int(exc.code) if exc.code is not None else 0
        return 0

    args = parser.parse_args(argv)
    if not hasattr(args, "func"):
        parser.error("a subcommand is required")
    try:
        return args.func(args)
    except (RuntimeError, ValueError, prep.HcvPrepError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        print("Interrupted", file=sys.stderr)
        return 130


if __name__ == "__main__":
    raise SystemExit(main())
