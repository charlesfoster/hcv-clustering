#!/usr/bin/env python3
"""Streamlit GUI for HCV genomic clustering. Thin wrapper around cli.command_run."""

from __future__ import annotations

import contextlib
import csv
import hashlib
import io
import math
import os
import signal
import tempfile
import threading
import time
from pathlib import Path
from typing import Any

import streamlit as st

from . import cli, genotyping, iap, labels, metadata, prep, report, settings, variants, viz


REGION_PRESETS_UI = (
    ("e1-e2", "E1–E2, full (default)"),
    ("e1-e2-nohvr1", "E1–E2, HVR1 masked"),
    ("core-e2", "Core–E2, full"),
    ("core-e2-nohvr1", "Core–E2, HVR1 masked"),
    ("ns2-ns5b", "Nonstructural (NS2–NS5B)"),
    ("cds", "Whole coding sequence"),
    ("ns5b", "NS5B only"),
)


def _user_settings() -> settings.Settings:
    try:
        return settings.load()
    except ValueError as exc:
        st.error(str(exc))
        return settings.Settings()


def _registry_panel() -> dict[str, Any]:
    """Where the cluster label registry is, and whether this run saves its labels to it."""
    config = _user_settings()
    st.markdown("**Cluster label registry**")
    st.caption(
        "Remembers each cluster's name (e.g. HCV-2611-001) between runs, so a report can show what changed since the last one."
    )
    choice: dict[str, Any] = {"path": None, "update": False, "allow_mismatch": False, "new": False, "error": None}
    if st.checkbox("Do not use a registry for this run", help="Cluster names (like 1a_C0001) then change every run and cannot be compared between reports."):
        return choice
    saved = str(config.registry) if config.registry else ""
    raw = st.text_input("Registry location", value=saved, help="The folder that holds the registry (CSV files), the same every time.").strip()
    new_ok = st.checkbox(
        "This is the first run: create a new registry here",
        help="Tick only for the very first run. If the folder should already exist, leave this off so a mistyped path is caught.",
    )
    save = st.checkbox(
        "Save this run's labels to the registry",
        value=True,
        help="Leave ticked for a real run. Untick for a test (a subset, other settings): the registry is then read but not changed.",
    )
    if not raw:
        choice["error"] = "Enter the registry location, or tick 'Do not use a registry for this run'."
        st.error(choice["error"])
        return choice
    path = Path(raw).expanduser()
    try:
        is_new = labels.check_location(path, new_ok=new_ok, strict=True, need_write=save)
    except labels.RegistryError as exc:
        choice["error"] = str(exc)
        st.error(choice["error"])
        return choice
    st.success(f"A new registry will be created at {path}." if is_new else f"Registry found: {labels.describe(path)}.")
    if raw != saved and st.button("Save this as my default registry location"):
        st.success(f"Saved to {settings.save(registry=path)}.")
    with st.expander("Registry safety"):
        choice["allow_mismatch"] = st.checkbox(
            "Save even if this input holds few of the samples the registry already labels",
            help="Normally a run that contains less than half of the registry's samples is refused: it is probably the wrong data or the wrong registry.",
        )
    choice.update(path=str(path), update=save, new=is_new)
    return choice


def _scheme_panel(has_registry: bool) -> tuple[Any, str, str | None]:
    """Optional list of samples to leave out, and the prefix of this run's cluster labels."""
    upload, error = None, None
    prefix = labels.DEFAULT_PREFIX
    with st.expander("Leave samples out, or use a different label prefix (optional)"):
        st.caption(
            "A run that leaves samples out has clusters of its own, so give it its own registry (above) and a label "
            "prefix of its own. A registry keeps the prefix it was started with."
        )
        upload = st.file_uploader(
            "Samples to leave out (a text file with one sample ID per line, or a CSV with a sample_id column)",
            type=["txt", "csv", "tsv"],
            help="They are listed as excluded in sample_audit.csv, and are not clustered or counted in the report.",
        )
        if upload is not None:
            try:
                with tempfile.TemporaryDirectory() as scratch:
                    probe = Path(scratch) / "exclude.txt"
                    probe.write_bytes(upload.getvalue())
                    st.success(f"{len(variants.read_sample_list(str(probe)))} sample(s) will be left out.")
            except (ValueError, UnicodeDecodeError) as exc:
                error = str(exc)
                st.error(f"Cannot read the list of samples to leave out: {error}")
        prefix = st.text_input(
            "Cluster label prefix",
            value=labels.DEFAULT_PREFIX,
            help="New cluster labels read PREFIX-YYMM-NNN. Letters, digits and underscores.",
        ).strip()
        if not labels.PREFIX_PATTERN.fullmatch(prefix):
            error = "The label prefix must start with a letter and use only letters, digits and underscores (at most 16 characters)."
            st.error(error)
        elif upload is not None and prefix == labels.DEFAULT_PREFIX:
            st.warning("Consider a prefix other than HCV, so these labels are not mistaken for the full set's.")
        if upload is not None and not has_registry:
            st.caption("Without a registry, cluster names are run-local, so the prefix does not matter.")
    return upload, prefix, error


def _report_downloads(outdir: Path) -> None:
    pdf, html = outdir / "report.pdf", outdir / "report.html"
    if not (pdf.is_file() or html.is_file()):
        return
    st.subheader("Report")
    columns = st.columns(2)
    if pdf.is_file():
        columns[0].download_button("Download the report (PDF)", pdf.read_bytes(), file_name="h2seq_report.pdf", mime="application/pdf")
    elif html.is_file():
        st.caption("No PDF was made (Chrome or Chromium was not found). Download the HTML, open it in any browser and click 'Save as PDF' at the top.")
    if html.is_file():
        columns[1].download_button("Download the report (HTML)", html.read_bytes(), file_name="h2seq_report.html", mime="text/html")


def _region_picker() -> tuple[str, str | None]:
    if "region_expr" not in st.session_state:
        st.session_state.region_expr = "e1-e2"

    st.write("Region")
    preset_cols = st.columns(len(REGION_PRESETS_UI))
    for col, (expr, label) in zip(preset_cols, REGION_PRESETS_UI):
        if col.button(label, key=f"region_preset_{expr}", width="stretch"):
            st.session_state.region_expr = expr

    region = st.text_input(
        "Region expression",
        key="region_expr",
        help=(
            "Click a preset above, or type a custom expression: individual regions "
            "(core e1 e2 p7 ns2 ns3 ns4a ns4b ns5a ns5b), ranges (e1-e2, ns3-ns5b), "
            "or unions (e1-e2+ns3). e1-e2 (default) includes HVR1; "
            "e1-e2-nohvr1 masks its first 81 nt. Checked against known region names, not against any "
            "specific reference's annotations."
        ),
    )
    region_error = prep.validate_region_syntax(region) if region.strip() else "Region expression cannot be empty"
    if region_error:
        st.error(region_error)
    return region, region_error


def _read_csv_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _validate_metadata_upload(data: bytes) -> list[dict[str, Any]]:
    """Validate uploaded CSV bytes without writing into the selected result directory."""
    try:
        text = data.decode("utf-8-sig")
    except UnicodeDecodeError as exc:
        raise metadata.MetadataValidationError(
            "Metadata CSV must be UTF-8 encoded"
        ) from exc
    try:
        reader = csv.DictReader(io.StringIO(text))
        original_fields = reader.fieldnames
        if original_fields is None:
            raise metadata.MetadataValidationError("Metadata CSV has no header row")
        cleaned_fields = [field.strip() for field in original_fields]
        source_rows = []
        for row_number, row in enumerate(reader, start=2):
            if None in row:
                raise metadata.MetadataValidationError(
                    f"Metadata row {row_number} has more values than the header"
                )
            source_rows.append(
                {
                    cleaned: row.get(original)
                    for original, cleaned in zip(original_fields, cleaned_fields, strict=True)
                }
            )
    except csv.Error as exc:
        raise metadata.MetadataValidationError(
            f"Could not parse metadata CSV: {exc}"
        ) from exc
    return metadata.normalize_metadata_rows(
        source_rows, fieldnames=cleaned_fields
    )


def _scope_metric_file_paths(
    outdir: Path, scope: str, distance: str, metric: str
) -> tuple[Path, Path]:
    """Resolve result files for either the merged graph or a genotype graph."""
    if scope == "All genotypes":
        if metric == "iap":
            return outdir / "links.iap.csv", outdir / "clusters.iap.csv"
        if distance == "both" and metric == "snp":
            return outdir / "links.snp.csv", outdir / "clusters.snp.csv"
        return outdir / "links.csv", outdir / "clusters.csv"
    return _metric_file_paths(outdir / "by_genotype" / scope, distance, metric)


def _network_fingerprint(
    node_rows: list[dict[str, Any]], edge_rows: list[dict[str, Any]]
) -> str:
    """Identify graph topology for the session layout cache."""
    digest = hashlib.sha256()
    for row in sorted(node_rows, key=lambda item: str(item["sample_id"])):
        sample_id = str(row["sample_id"])
        genotype = str(row.get("genotype", ""))
        digest.update(f"n\0{sample_id}\0{genotype}\n".encode())
    for source, target in sorted(
        tuple(sorted((str(row["source"]), str(row["target"])))) for row in edge_rows
    ):
        digest.update(f"e\0{source}\0{target}\n".encode())
    return digest.hexdigest()


def _metadata_display_fields(node_rows: list[dict[str, Any]]) -> list[str]:
    excluded = {"sample_id", "cluster_id", "cluster_size", "source_cluster_id"}
    return [
        field
        for field in dict.fromkeys(field for row in node_rows for field in row)
        if field not in excluded
    ]


def _size_display_fields(
    fields: list[str], node_rows: list[dict[str, Any]]
) -> list[str]:
    """Return fields the renderer can size without an explicit category order."""
    result: list[str] = []
    for field in fields:
        values = [
            str(row.get(field, "")).strip()
            for row in node_rows
            if str(row.get(field, "")).strip()
            not in {"", metadata.MISSING_VALUE}
        ]
        if field.casefold().replace(" ", "_") == "age_range":
            result.append(field)
            continue
        try:
            if values and all(math.isfinite(float(value)) for value in values):
                result.append(field)
        except ValueError:
            pass
    return result


def _epidemiology_defaults(
    fields: list[str], node_rows: list[dict[str, Any]]
) -> dict[str, str | None]:
    """Choose conservative defaults only when the user requests the preset."""
    lowered = {field.casefold(): field for field in fields}
    ordered_size_fields = set(_size_display_fields(fields, node_rows))
    def first_named(*names: str) -> str | None:
        return next((lowered[name] for name in names if name in lowered), None)

    def low_cardinality(excluding: set[str]) -> str | None:
        for field in fields:
            if field in ordered_size_fields and field.casefold().replace(" ", "_") != "age_range":
                continue
            values = {
                str(row.get(field) or metadata.MISSING_VALUE)
                for row in node_rows
            }
            values.discard(metadata.MISSING_VALUE)
            if field not in excluding and 1 < len(values) <= 8:
                return field
        return None

    color = first_named("location", "prison", "facility", "subtype", "genotype")
    shape = first_named("age_range", "age range")
    if shape == color:
        shape = None
    shape = shape or low_cardinality({color} if color else set())
    outline = first_named("indigenous_status", "indigenous status", "injecting_status", "injecting status")
    if outline in {color, shape}:
        outline = low_cardinality({value for value in (color, shape) if value})
    center = first_named("injecting_status", "injecting status")
    if center in {color, shape, outline}:
        center = low_cardinality({value for value in (color, shape, outline) if value})
    return {
        "color": color,
        "symbol": shape,
        "size": None,
        "outline": outline,
        "center": center,
    }


def _safe_plot_filename(value: str) -> str:
    cleaned = "".join(character if character.isalnum() or character in "-_" else "_" for character in value)
    return cleaned.strip("_") or "network"


def _figure_svg_bytes(figure: Any) -> bytes:
    """Use the shared vector-safety check and return data for Streamlit download."""
    with tempfile.TemporaryDirectory(prefix="hcv-cluster-svg-") as temp_dir:
        svg_path = Path(temp_dir) / "network.svg"
        viz.export_figure_svg(figure, svg_path)
        return svg_path.read_bytes()


def _metric_file_paths(genotype_dir: Path, distance: str, metric: str) -> tuple[Path, Path]:
    if metric == "iap":
        return genotype_dir / "iap_links.csv", genotype_dir / "iap_clusters.csv"
    if distance == "both" and metric == "snp":
        return genotype_dir / "snp_links.csv", genotype_dir / "snp_clusters.csv"
    return genotype_dir / "links.csv", genotype_dir / "clusters.csv"


def _show_cluster_table(title: str, path: Path) -> None:
    if not path.exists():
        return
    rows = _read_csv_rows(path)
    st.subheader(title)
    st.dataframe(rows, width="stretch")
    st.download_button(
        f"Download {path.name}",
        data=path.read_bytes(),
        file_name=path.name,
        mime="text/csv",
        key=f"download_{path}",
    )


def _run_tab() -> None:
    st.header("Run clustering")

    upload_col, metadata_col = st.columns(2)
    with upload_col:
        uploaded = st.file_uploader(
            "Input multi-FASTA of HCV consensus sequences", type=["fasta", "fa", "fna"]
        )
    with metadata_col:
        uploaded_metadata = st.file_uploader(
            "Optional sample metadata CSV",
            type=["csv"],
            help=(
                "Requires a sample_id column matching FASTA identifiers. Other columns "
                "are available for composite-node encodings, small-multiple panels, and hover."
            ),
        )
    metadata_error: str | None = None
    if uploaded_metadata is not None:
        try:
            metadata_preview = _validate_metadata_upload(uploaded_metadata.getvalue())
        except metadata.MetadataValidationError as exc:
            metadata_error = str(exc)
            st.error(f"Metadata CSV is not valid: {metadata_error}")
        else:
            metadata_fields = metadata.metadata_fields(metadata_preview)
            st.success(
                f"Metadata ready: {len(metadata_preview)} sample(s), "
                f"{len(metadata_fields)} field(s)."
            )
    iap_col1, iap_col2 = st.columns(2)
    with iap_col1:
        run_iap = st.checkbox(
            "Run IAP model",
            disabled=uploaded_metadata is None or metadata_error is not None,
            help=(
                f"Write {iap.IAP_FILENAME}: for every pair of sequences within a subtype, the raw "
                "SNP count, the years between their collection dates, the SNPs per year and the "
                "relatedness index. Needs a metadata CSV with a collection date column, and the "
                "e1-e2 region the model is calibrated for."
            ),
        ) and uploaded_metadata is not None
    with iap_col2:
        date_column = st.text_input(
            "Collection date column",
            value=iap.DEFAULT_DATE_COLUMN,
            disabled=not run_iap,
            help=f"Metadata column with each sample's collection date, as {iap.DATE_FORMATS}.",
        ).strip()
    iap_col3, iap_col4 = st.columns(2)
    with iap_col3:
        iap_min_index = st.number_input(
            "IAP minimum relatedness index",
            min_value=0.0,
            max_value=1.0,
            value=iap.DEFAULT_MIN_INDEX,
            step=0.01,
            format="%.3f",
            disabled=not run_iap,
            help=(
                "Pairs with a relatedness index of at least this are linked by the IAP model. Higher is stricter: "
                "0.05 keeps about 95% of truly related pairs, 0.5 about half."
            ),
        )
    with iap_col4:
        iap_ambiguity = st.selectbox(
            "IAP ambiguity handling",
            iap.AMBIGUITY_MODES,
            index=iap.AMBIGUITY_MODES.index(iap.DEFAULT_AMBIGUITY),
            disabled=not run_iap,
            help=(
                "How IUPAC ambiguity codes count in a pair's SNP total. This is separate from the TN93 setting "
                "under Advanced. average (default): the chance the two sites differ if each takes one of its "
                "bases at random (R against A is 0.5), the closest stand-in for the majority-base calls the "
                "model was fitted on; skip: ignore those sites. Gaps and N are never compared. The relatedness "
                "index rounds a fractional SNP count to the nearest whole number."
            ),
        )
    iap_error: str | None = None
    if run_iap and metadata_error is None:
        try:
            iap.collection_dates(metadata_preview, date_column)
        except ValueError as exc:
            iap_error = str(exc)
            st.error(f"Cannot run the IAP model: {iap_error}")
    outdir = Path(
        st.text_input(
            "Output directory",
            value=str(cli.default_outdir()),
            help="A new folder named for today's date by default, so a run does not overwrite an earlier one.",
        )
    )

    registry_choice = _registry_panel()
    previous_run = labels.last_run_outdir(Path(registry_choice["path"])) if registry_choice["path"] else None
    exclude_upload, label_prefix, scheme_error = _scheme_panel(bool(registry_choice["path"]))
    reuse_alignments = st.checkbox(
        "Reuse alignments from a previous run",
        help=(
            "Unchanged samples are read from that run's alignments and only new or changed samples are aligned, "
            "which is much faster for a growing data set. Tick this for a regular update; leave it off to align every sample."
        ),
    )
    reuse_alignments_from = st.text_input(
        "Previous results directory",
        value=str(previous_run[0]) if previous_run else "",
        disabled=not reuse_alignments,
        help="Filled in from the registry's last saved run. Change it to reuse a different run's alignments.",
    ).strip()
    reuse_error: str | None = None
    if reuse_alignments:
        if previous_run and reuse_alignments_from == str(previous_run[0]):
            st.caption(f"Registry's last saved run: {previous_run[1]}.")
        if not reuse_alignments_from:
            reuse_error = "Enter the previous results directory, or untick 'Reuse alignments from a previous run'."
        elif not Path(reuse_alignments_from).expanduser().is_dir():
            reuse_error = f"No folder at {reuse_alignments_from}."
        if reuse_error:
            st.error(reuse_error)
    config = _user_settings()
    write_report = st.checkbox(
        "Generate the report after clustering",
        value=config.generate_report,
        help="Writes an A4 report (PDF and HTML) for download. When the run saves its labels to the registry, it also shows what changed since the last report.",
    )

    network_page = st.checkbox(
        "Add a page of cluster networks to the report",
        disabled=not write_report,
        help="A second page that draws every cluster once, with a row of statistics (size, dates, sex, ATSI, injecting, moves, age) for each.",
    )
    min_cluster_size = st.number_input(
        "Smallest cluster to draw on the network page",
        min_value=2,
        value=2,
        step=1,
        disabled=not (write_report and network_page),
        help="Clusters with fewer sequences than this are left off the network page. 2 draws every cluster.",
    )
    uploaded_status = st.file_uploader(
        "Optional sequencing status CSV (for the report)",
        type=["csv"],
        disabled=not write_report,
        help=(
            "Columns sample_id and status (sequenced, not_attempted, pending). Samples it lists that are not in "
            "the input FASTA are added to the report's 'samples collected' as not sequenced, pending or failed. The FASTA "
            "decides what was sequenced, so the file need not list every sample."
        ),
    )
    status_error: str | None = None
    if uploaded_status is not None and write_report:
        try:
            with tempfile.TemporaryDirectory() as scratch:
                probe = Path(scratch) / "status.csv"
                probe.write_bytes(uploaded_status.getvalue())
                st.success(f"Sequencing status ready: {len(report.read_sequencing_status(probe))} sample(s).")
        except (ValueError, UnicodeDecodeError) as exc:
            status_error = str(exc)
            st.error(f"Sequencing status CSV is not valid: {status_error}")

    region, region_error = _region_picker()

    col1, col2, col3 = st.columns(3)
    with col1:
        distance = st.selectbox("Distance metric", ("tn93", "snp", "both"), index=0)
    with col2:
        default_threshold_tn93 = cli.resolve_threshold(region, None, distance="tn93")
        default_threshold_snp = cli.resolve_threshold(region, None, distance="snp")
        default_threshold = default_threshold_snp if distance == "snp" else default_threshold_tn93
        override_threshold = st.checkbox("Override default threshold")
        if override_threshold:
            threshold = st.number_input(
                "Threshold", min_value=0.0, max_value=1.0, value=default_threshold, step=0.001, format="%.4f"
            )
        else:
            threshold = None
            provisional = not cli.region_threshold_is_evidence_based(region)
            explicit = cli.region_threshold_is_explicit(region)
            if distance == "both" and default_threshold_tn93 != default_threshold_snp:
                st.caption(
                    f"Default for '{region}': TN93 **{default_threshold_tn93:.4g}**, "
                    f"SNP **{default_threshold_snp:.4g}**"
                )
            else:
                metric_label = {"tn93": "TN93", "snp": "SNP", "both": "TN93 & SNP"}[distance]
                st.caption(f"Default for '{region}' ({metric_label}): **{default_threshold:.4g}**")
            if provisional:
                qualifier = "provisional operational cutoff" if explicit else "generic fallback"
                st.caption(f"This is a **{qualifier}**, not a cutoff validated for this exact region.")
    with col3:
        threads = st.number_input("MAFFT threads", min_value=1, value=_user_settings().threads or 1, step=1)

    snp_count_threshold = None
    if distance in ("snp", "both"):
        use_snp_count = st.checkbox(
            "Link SNP pairs by SNP count instead of p-distance",
            help=(
                "Cluster on the raw number of differing bases (e.g. \"within 30 SNPs\") "
                "rather than the proportion. The SNP count is reported either way."
            ),
        )
        if use_snp_count:
            snp_count_threshold = int(
                st.number_input("Maximum SNPs between linked samples", min_value=0, value=30, step=1)
            )
            st.warning(
                "Pairs are compared over differing numbers of sites (N and gap positions "
                "are skipped), so the same SNP count means different divergence for "
                "different pairs, and no HCV clustering threshold in the literature is "
                "defined this way. Prefer the p-distance default for anything reportable."
            )

    verbose = st.checkbox("Verbose logging")
    dry_run = st.checkbox("Dry run (preview commands only, no execution)")

    with st.expander("Advanced options"):
        genotype_filter_raw = st.text_input(
            "Restrict to genotype(s) (comma-separated, blank = auto-detect all)",
            value="",
            help=(
                "Only process these detected genotypes; sequences assigned to any other "
                "genotype are skipped. Leave blank to process every genotype the "
                "auto-detection step finds. Comma-separated, e.g. '1a,3a'."
            ),
        )
        adv_col1, adv_col2 = st.columns(2)
        with adv_col1:
            min_coverage = st.number_input(
                "Min region coverage fraction",
                value=0.7,
                step=0.05,
                format="%.2f",
                help=(
                    "Minimum fraction of the selected region that must be covered by real "
                    "bases (not alignment gaps or Ns) for a sequence to pass QC and be "
                    "included in clustering. Checked after region extraction, so masked "
                    "spans like HVR1 don't count against it."
                ),
            )
            min_identity = st.number_input(
                "Min gap-compressed identity",
                value=0.75,
                step=0.05,
                format="%.2f",
                help=(
                    "Minimum gap-compressed alignment identity to a reference of the "
                    "winning genotype. This avoids treating a long missing genome block "
                    "as thousands of nucleotide mismatches. Sequences below this fail "
                    "genotype assignment (qc_fail_reason=low_identity)."
                ),
            )
            min_query_coverage = st.number_input(
                "Min callable query coverage",
                value=0.50,
                step=0.05,
                format="%.2f",
                help=(
                    "Minimum fraction of callable (non-N) input bases that must align to "
                    "a reference of the winning genotype. Compatible, non-overlapping "
                    "split alignments are combined. N padding therefore does not lower "
                    "this value. Sequences below it fail genotype assignment "
                    "(qc_fail_reason=low_query_coverage)."
                ),
            )
            region_strategy = st.selectbox(
                "Region strategy",
                ("fixed", "max-usable"),
                index=0,
                help=(
                    "fixed (default): use the Region expression above exactly as given. "
                    "max-usable: instead of a fixed region, search for the widest "
                    "reproducible high-coverage window — useful when sequencing coverage "
                    "varies a lot between samples and a fixed region would fail too many "
                    "of them."
                ),
            )
            genotype_validation = st.selectbox(
                "Genotype validation",
                ("auto", "headers", "kmer", "none"),
                index=0,
                help=(
                    "A second sanity check that each sequence's assigned genotype is "
                    "correct, run before alignment. auto (default): use genotype tags in "
                    "FASTA headers if present (e.g. 'sample_id genotype=1a'), otherwise "
                    "fall back to comparing k-mers against reference sequences. headers: "
                    "require header tags and error if missing. kmer: validate by k-mer "
                    "comparison. none: skip this check entirely."
                ),
            )
            ambiguities = st.selectbox(
                "TN93 ambiguity handling",
                ("average", "resolve", "skip", "gapmm"),
                index=0,
                help=(
                    "How tn93 handles real IUPAC ambiguity codes (R, Y, W, S, K, M) "
                    "when computing distance. N is always masked to a gap before "
                    "clustering regardless of this setting, so low-depth-masked "
                    "positions can't distort distances (see "
                    "docs/threshold_rationale.md). average (default): proportional "
                    "treatment over the possible resolutions — e.g. R-A counts as "
                    "0.5 A-A + 0.5 G-A. resolve: pick the interpretation that "
                    "minimizes distance. skip: exclude ambiguous positions from the "
                    "comparison. gapmm: an alternative gap-aware handling mode — see "
                    "the tn93 tool's own documentation."
                ),
            )
        with adv_col2:
            refs_dir = Path(
                st.text_input(
                    "References cache dir",
                    value=str(prep.DEFAULT_REFS_DIR),
                    help="Directory where downloaded GenBank/FASTA reference records are cached and reused across runs, so they aren't re-downloaded every time.",
                )
            )
            panel_fasta = Path(
                st.text_input(
                    "Genotyping panel FASTA",
                    value=str(genotyping.DEFAULT_PANEL),
                    help="Reference panel used for the initial competitive-alignment genotyping step (minimap2 against every sequence in this file).",
                )
            )
            minimap2_exe = st.text_input(
                "minimap2 executable",
                value="minimap2",
                help="Path or command name for minimap2, if it isn't on your PATH under the default name.",
            )
            mafft_exe = st.text_input(
                "mafft executable",
                value="mafft",
                help="Path or command name for MAFFT, if it isn't on your PATH under the default name.",
            )
            tn93_exe = st.text_input(
                "tn93 executable",
                value="tn93",
                help="Path or command name for the tn93 tool, if it isn't on your PATH under the default name.",
            )
            ncbi_email = st.text_input(
                "NCBI email (for reference downloads)",
                value="",
                help="Email address sent to NCBI's E-utilities when downloading reference GenBank records — required by NCBI's usage policy, not used for anything else.",
            )
        force_download = st.checkbox(
            "Force re-download of cached reference records",
            help="Re-download reference GenBank/FASTA records even if already cached locally in the References cache dir.",
        )
        keep_temp = st.checkbox(
            "Keep temporary MAFFT files",
            help="Keep MAFFT's intermediate alignment files after the run instead of deleting them — useful for debugging alignment issues.",
        )
        keep_paf = st.checkbox(
            "Keep raw minimap2 PAF file",
            help="Keep the raw minimap2 PAF alignment file from the genotyping step instead of deleting it — useful for debugging genotype assignment.",
        )

    if run_iap:
        try:
            iap.check_region(region, region_strategy)
        except ValueError as exc:
            iap_error = str(exc)
            st.error(f"Cannot run the IAP model: {iap_error}")

    run_clicked = st.button(
        "Run pipeline",
        type="primary",
        disabled=uploaded is None
        or region_error is not None
        or metadata_error is not None
        or iap_error is not None
        or reuse_error is not None
        or status_error is not None
        or scheme_error is not None
        or registry_choice["error"] is not None,
    )

    if run_clicked:
        if uploaded is None:
            st.error("Upload an input FASTA first.")
        elif region_error is not None:
            st.error(region_error)
        elif metadata_error is not None:
            st.error(f"Correct the metadata CSV before running: {metadata_error}")
        else:
            outdir.mkdir(parents=True, exist_ok=True)
            input_path = outdir / "input.fasta"
            input_path.write_bytes(uploaded.getvalue())
            metadata_path = None
            if uploaded_metadata is not None:
                metadata_path = outdir / "input_metadata.csv"
                metadata_path.write_bytes(uploaded_metadata.getvalue())

            genotype_filter = [g.strip() for g in genotype_filter_raw.split(",") if g.strip()] or None

            argv = [
                "run",
                "--input", str(input_path),
                "--outdir", str(outdir),
                "--distance", distance,
                "--region", region,
                "--threads", str(threads),
                "--min-coverage", str(min_coverage),
                "--min-identity", str(min_identity),
                "--min-query-coverage", str(min_query_coverage),
                "--region-strategy", region_strategy,
                "--genotype-validation", genotype_validation,
                "--ambiguities", ambiguities,
                "--refs-dir", str(refs_dir),
                "--panel-fasta", str(panel_fasta),
                "--minimap2", minimap2_exe,
                "--mafft", mafft_exe,
                "--tn93", tn93_exe,
            ]
            if threshold is not None:
                argv.extend(["--threshold", str(threshold)])
            if registry_choice["path"]:
                argv.extend(["--registry", registry_choice["path"],
                             "--update-registry" if registry_choice["update"] else "--no-update-registry"])
                if registry_choice["new"]:
                    argv.append("--new-registry")
                if registry_choice["allow_mismatch"]:
                    argv.append("--allow-registry-mismatch")
            else:
                argv.append("--no-registry")  # the user chose none: ignore any registry in the settings file
            if label_prefix != labels.DEFAULT_PREFIX:
                argv.extend(["--label-prefix", label_prefix])
            if exclude_upload is not None:
                exclude_path = outdir / "input_exclude_samples.txt"
                exclude_path.write_bytes(exclude_upload.getvalue())
                argv.extend(["--exclude-samples", str(exclude_path)])
            argv.append("--generate-report" if write_report else "--no-generate-report")
            if write_report and network_page:
                argv.extend(["--report-network-page", "--report-min-cluster-size", str(int(min_cluster_size))])
            if write_report and uploaded_status is not None:
                status_path = outdir / "input_sequencing_status.csv"
                status_path.write_bytes(uploaded_status.getvalue())
                argv.extend(["--sequencing-status", str(status_path)])
            if verbose:
                argv.append("--verbose")
            if dry_run:
                argv.append("--dry-run")
            if genotype_filter:
                for genotype in genotype_filter:
                    argv.extend(["--genotype", genotype])
            if ncbi_email:
                argv.extend(["--ncbi-email", ncbi_email])
            if force_download:
                argv.append("--force-download")
            if keep_temp:
                argv.append("--keep-temp")
            if reuse_alignments:
                argv.extend(["--reuse-alignments", reuse_alignments_from])
            if snp_count_threshold is not None:
                argv.extend(["--snp-count-threshold", str(snp_count_threshold)])
            if keep_paf:
                argv.append("--keep-paf")
            if metadata_path is not None:
                argv.extend(["--metadata", str(metadata_path)])
            if run_iap:
                argv.extend(
                    [
                        "--iap-model",
                        "--date-column", date_column,
                        "--iap-min-index", str(iap_min_index),
                        "--iap-ambiguity", iap_ambiguity,
                    ]
                )
            parser = cli.build_parser()
            args = parser.parse_args(argv)

            log_buffer = io.StringIO()
            with st.spinner("Running pipeline..."):
                try:
                    with contextlib.redirect_stdout(log_buffer):
                        rc = args.func(args)
                except (RuntimeError, ValueError, prep.HcvPrepError) as exc:
                    rc = 1
                    log_buffer.write(f"ERROR: {exc}\n")

            with st.expander("Run log", expanded=rc != 0):
                st.code(log_buffer.getvalue() or "(no output)")

            if rc != 0:
                st.error(f"Pipeline failed (exit code {rc}). See run log above.")
            elif dry_run:
                st.info("Dry run complete — no files were written. See the commands above.")
            else:
                st.success(f"Done. Results written to: {outdir}")
                st.session_state.last_run = {"outdir": str(outdir), "distance": distance}

    if "last_run" in st.session_state:
        _render_results(Path(st.session_state.last_run["outdir"]), st.session_state.last_run["distance"])


def _render_results(outdir: Path, distance: str) -> None:
    _report_downloads(outdir)
    st.subheader("Results")
    st.caption("clusters.csv + links.csv together are a MicrobeTrace-ready node/edge pair spanning all genotypes.")
    _show_cluster_table("Merged clusters (primary metric)", outdir / "clusters.csv")
    _show_cluster_table("Merged links (primary metric)", outdir / "links.csv")
    if distance == "both":
        _show_cluster_table("Merged clusters (SNP)", outdir / "clusters.snp.csv")
        _show_cluster_table("Merged links (SNP)", outdir / "links.snp.csv")
    has_iap = (outdir / "clusters.iap.csv").exists()
    if has_iap:
        _show_cluster_table("IAP clusters (relatedness index alone)", outdir / "clusters.iap.csv")
        _show_cluster_table("Main vs IAP clusters", outdir / "clusters.comparison.csv")
        _show_cluster_table("Main links with their relatedness index", outdir / "links.iap_information.csv")
        _show_cluster_table("IAP links", outdir / "links.iap.csv")

    by_genotype_dir = outdir / "by_genotype"
    genotypes = sorted(p.name for p in by_genotype_dir.iterdir() if p.is_dir()) if by_genotype_dir.exists() else []
    has_merged_network = (outdir / "clusters.csv").exists() and (outdir / "links.csv").exists()
    # Preserve the original genotype-first GUI experience while making the merged
    # presentation available from the same selector.
    scopes = genotypes + (["All genotypes"] if has_merged_network else [])
    if not scopes:
        return

    st.subheader("Cluster network")
    st.caption(
        "The all-genotype view combines already-computed networks for presentation only. "
        "Clustering and genetic-distance comparisons remain genotype-stratified; no "
        "cross-genotype links are created."
    )
    col_scope, col_metric = st.columns(2)
    with col_scope:
        if st.session_state.get("view_scope") not in scopes:
            st.session_state.view_scope = scopes[0]
        selected_scope = st.selectbox("Network scope", scopes, key="view_scope")
    with col_metric:
        # The IAP clusters are an alternative to the main ones, so it is one more choice here.
        metrics = (["tn93", "snp"] if distance == "both" else [distance]) + (["iap"] if has_iap else [])
        if len(metrics) > 1:
            metric = st.selectbox(
                "Clusters shown",
                metrics,
                format_func=lambda m: {"tn93": "TN93", "snp": "SNP", "iap": "IAP model"}[m]
                + (" (main)" if m == metrics[0] else ""),
                key="view_metric",
                help="Main clusters come from the genetic distance; IAP clusters from the relatedness index alone.",
            )
        else:
            metric = metrics[0]
            st.write(f"Distance metric: **{metric.upper()}**")

    selected_layout = "Spring layout"
    if selected_scope == "All genotypes":
        selected_layout = st.selectbox(
            "Combined layout",
            ("Packed clusters", "Grouped by genotype"),
            help=(
                "Both options lay out each connected cluster independently. Grouped mode "
                "places genotype networks in separate spatial regions."
            ),
            key="view_combined_layout",
        )

    if st.button("View / update network"):
        st.session_state.cluster_view = {
            "outdir": str(outdir),
            "scope": selected_scope,
            "metric": metric,
            "layout": selected_layout,
        }

    view = st.session_state.get("cluster_view")
    if not view or view["outdir"] != str(outdir):
        return

    # Old Streamlit sessions may still contain the pre-metadata genotype-only state.
    scope = view.get("scope", view.get("genotype"))
    if scope not in scopes:
        st.info("Choose an available network scope and click View / update network.")
        return
    layout_label = view.get("layout", "Spring layout")
    links_path, clusters_path = _scope_metric_file_paths(outdir, scope, distance, view["metric"])
    if not (links_path.exists() and clusters_path.exists()):
        st.error(f"No {view['metric'].upper()} result files found for {scope}.")
        return

    node_rows = _read_csv_rows(clusters_path)
    edge_rows = _read_csv_rows(links_path)
    if not node_rows:
        st.info("No sequences passed QC for this network scope.")
        return
    if view["metric"] == "iap":
        # The IAP clusters have their own labels (registry track 'iap'), in their merged table.
        node_rows = viz.apply_persistent_labels(
            node_rows, viz.persistent_label_map(_read_csv_rows(outdir / "clusters.iap.csv"))
        )
    elif not (distance == "both" and view["metric"] == "snp"):
        # Persistent labels belong to the primary metric's merged table; per-genotype
        # tables borrow them from it.
        node_rows = viz.apply_persistent_labels(
            node_rows, viz.persistent_label_map(_read_csv_rows(outdir / "clusters.csv"))
        )
    else:
        node_rows = viz.apply_persistent_labels(node_rows)

    if scope != "All genotypes":
        for row in node_rows:
            row.setdefault("genotype", scope)

    metadata_rows: list[dict[str, Any]] = []
    metadata_path = outdir / "metadata.csv"
    if metadata_path.exists():
        try:
            metadata_rows = metadata.load_metadata_csv(metadata_path)
            node_rows, join_report = metadata.join_metadata(node_rows, metadata_rows)
        except metadata.MetadataValidationError as exc:
            st.error(
                f"Could not apply saved metadata ({metadata_path}): {exc}. "
                "Correct the source CSV and rerun clustering."
            )
            return
        if join_report.missing_metadata_sample_ids:
            preview = ", ".join(join_report.missing_metadata_sample_ids[:8])
            suffix = "…" if len(join_report.missing_metadata_sample_ids) > 8 else ""
            st.warning(
                f"{len(join_report.missing_metadata_sample_ids)} plotted sample(s) have no "
                f"metadata and are shown as {metadata.MISSING_VALUE}: {preview}{suffix}"
            )
        if scope == "All genotypes" and join_report.unknown_metadata_sample_ids:
            preview = ", ".join(join_report.unknown_metadata_sample_ids[:8])
            suffix = "…" if len(join_report.unknown_metadata_sample_ids) > 8 else ""
            st.info(
                f"{len(join_report.unknown_metadata_sample_ids)} metadata sample(s) are not "
                f"in this plotted result (for example, they may have failed QC): {preview}{suffix}"
            )

    n_multi = len({row["cluster_id"] for row in node_rows if int(row["cluster_size"]) > 1})
    n_singleton = sum(1 for row in node_rows if int(row["cluster_size"]) == 1)

    filter_col, label_col = st.columns(2)
    with filter_col:
        hide_singletons = st.checkbox("Hide singletons", key="hide_singletons")
    with label_col:
        show_cluster_labels = st.checkbox(
            "Show cluster ID labels",
            key="show_cluster_labels",
            help=(
                "Place one editable text label beside each multi-member cluster. Sample names "
                "remain available only on hover."
            ),
        )
    plot_node_rows, plot_edge_rows = (
        viz.filter_singletons(node_rows, edge_rows) if hide_singletons else (node_rows, edge_rows)
    )
    if not plot_node_rows:
        st.info("No multi-member clusters for this scope/metric.")
        return

    fields = _metadata_display_fields(plot_node_rows)
    st.markdown("#### Node appearance and hover")
    mode_col, spacing_col = st.columns(2)
    with mode_col:
        display_mode = st.radio(
            "Display mode",
            ("Composite nodes", "Small multiples"),
            horizontal=True,
            key="network_display_mode",
            help=(
                "Composite nodes encode several fields on each node. Small multiples repeat "
                "the same fixed network layout and colour it by up to four fields."
            ),
        )
    with spacing_col:
        spacing_label = st.selectbox(
            "Node spacing",
            ("Normal", "Expanded", "Compact"),
            key="network_node_spacing",
            help="Collision-aware spacing separates nodes that would otherwise overlap.",
        )
    node_spacing = spacing_label.casefold()

    size_fields = _size_display_fields(fields, plot_node_rows)
    channel_keys = {
        "color": "network_color_by",
        "symbol": "network_symbol_by",
        "size": "network_size_by",
        "outline": "network_outline_by",
        "center": "network_center_by",
    }
    color_by = symbol_by = size_by = outline_by = center_by = None
    small_multiple_fields: list[str] = []
    if display_mode == "Composite nodes":
        preset_col, reset_col, preset_help_col = st.columns([1, 1, 2])
        with preset_col:
            apply_epidemiology = st.button(
                "Apply epidemiology view",
                help=(
                    "Use location as fill, age range as shape, indigenous status as the "
                    "outline, and injecting status as the centre mark when available."
                ),
            )
        with reset_col:
            reset_cluster = st.button(
                "Reset to cluster view",
                help="Restore cluster colours and remove all metadata encodings.",
            )
        with preset_help_col:
            st.caption(
                "Node size is retained as an optional advanced channel, but is no longer "
                "used by the epidemiology preset because size differences are harder to read."
            )
        if reset_cluster:
            for key in channel_keys.values():
                st.session_state[key] = None
        elif apply_epidemiology:
            defaults = _epidemiology_defaults(fields, plot_node_rows)
            for channel, key in channel_keys.items():
                st.session_state[key] = defaults[channel]
        for channel, key in channel_keys.items():
            options = size_fields if channel == "size" else fields
            if st.session_state.get(key) not in [None, *options]:
                st.session_state[key] = None

        appearance_columns = st.columns(5)
        with appearance_columns[0]:
            color_by = st.selectbox(
                "Node colour",
                [None, *fields],
                format_func=lambda value: "Cluster (default)" if value is None else value,
                key=channel_keys["color"],
            )
        with appearance_columns[1]:
            symbol_by = st.selectbox(
                "Node shape",
                [None, *fields],
                format_func=lambda value: "None" if value is None else value,
                key=channel_keys["symbol"],
            )
        with appearance_columns[2]:
            outline_by = st.selectbox(
                "Node outline",
                [None, *fields],
                format_func=lambda value: "None" if value is None else value,
                key=channel_keys["outline"],
            )
        with appearance_columns[3]:
            center_by = st.selectbox(
                "Centre mark",
                [None, *fields],
                format_func=lambda value: "None" if value is None else value,
                key=channel_keys["center"],
                help="Best for a binary or low-cardinality field such as injecting status.",
            )
        with appearance_columns[4]:
            size_by = st.selectbox(
                "Node size (advanced)",
                [None, *size_fields],
                format_func=lambda value: "None" if value is None else value,
                key=channel_keys["size"],
                help="Only numeric fields and age_range are offered.",
            )
    else:
        lowered_fields = {field.casefold().replace(" ", "_"): field for field in fields}
        preferred = [
            lowered_fields[name]
            for name in ("location", "age_range", "injecting_status", "indigenous_status")
            if name in lowered_fields
        ]
        default_panels = list(dict.fromkeys(preferred))[:4] or fields[:4]
        panel_key = "network_small_multiple_fields"
        current_panels = [
            field for field in st.session_state.get(panel_key, default_panels) if field in fields
        ]
        st.session_state[panel_key] = current_panels or default_panels
        small_multiple_fields = st.multiselect(
            "Panel metadata fields (maximum four)",
            fields,
            key=panel_key,
            help="Every panel uses the same node positions and colour-encodes one field.",
        )
        if len(small_multiple_fields) > 4:
            st.error("Choose no more than four small-multiple fields.")
            return

    hover_key = "network_hover_fields"
    if hover_key not in st.session_state:
        st.session_state[hover_key] = fields.copy()
    else:
        st.session_state[hover_key] = [
            field for field in st.session_state[hover_key] if field in fields
        ]
    hover_fields = st.multiselect(
        "Additional hover fields",
        fields,
        key=hover_key,
        help="Sample ID, cluster ID, and cluster size are always included.",
    )

    if display_mode == "Composite nodes":
        encoding_warnings = viz.get_encoding_warnings(
            plot_node_rows,
            color_by=color_by,
            symbol_by=symbol_by,
            size_by=size_by,
            outline_by=outline_by,
            center_by=center_by,
        )
    else:
        encoding_warnings = [
            warning
            for field in small_multiple_fields
            for warning in viz.get_encoding_warnings(
                plot_node_rows, color_by=field
            )
        ]
    for warning in dict.fromkeys(encoding_warnings):
        st.warning(warning)

    # Build maps from the complete saved metadata/root-node universe, not only the
    # currently selected genotype. This keeps (for example) Prison A the same colour
    # while users switch repeatedly between combined and per-genotype views.
    metadata_field_names = set(metadata.metadata_fields(metadata_rows))
    all_genotype_rows = (
        viz.apply_persistent_labels(_read_csv_rows(outdir / "clusters.csv"))
        if (outdir / "clusters.csv").exists()
        else []
    )
    encoding_maps: dict[str, dict[str, str]] = {}
    mapped_channels = [
        ("color", color_by),
        ("symbol", symbol_by),
        ("outline", outline_by),
        ("center", center_by),
    ]
    mapped_channels.extend(("color", field) for field in small_multiple_fields)
    for channel, field in mapped_channels:
        if field is None:
            continue
        values = [row.get(field) for row in plot_node_rows]
        if field in metadata_field_names:
            values.extend(row.get(field) for row in metadata_rows)
        if field == "genotype":
            values.extend(row.get("genotype") for row in all_genotype_rows)
        encoding_maps[f"{channel}:{field}"] = viz.build_category_mapping(
            values, channel=channel
        )

    if scope == "All genotypes":
        layout_mode = "components"
        group_by = "genotype" if layout_label == "Grouped by genotype" else None
    else:
        layout_mode = "spring"
        group_by = None
    cache_key = (
        str(outdir.resolve()),
        scope,
        view["metric"],
        layout_label,
        hide_singletons,
        node_spacing,
        _network_fingerprint(plot_node_rows, plot_edge_rows),
    )
    layout_cache = st.session_state.setdefault("network_layout_cache", {})
    if cache_key not in layout_cache:
        layout_cache[cache_key] = viz.compute_network_layout(
            plot_node_rows,
            plot_edge_rows,
            mode=layout_mode,
            group_by=group_by,
            node_spacing=node_spacing,
        )
        # Avoid retaining layouts for an unbounded number of result directories.
        if len(layout_cache) > 24:
            oldest_key = next(iter(layout_cache))
            if oldest_key != cache_key:
                layout_cache.pop(oldest_key)

    with st.spinner("Building network..."):
        try:
            if display_mode == "Small multiples":
                fig = viz.build_small_multiples_figure(
                    plot_node_rows,
                    plot_edge_rows,
                    small_multiple_fields,
                    positions=layout_cache[cache_key],
                    hover_fields=hover_fields,
                    encoding_maps=encoding_maps,
                    show_cluster_labels=show_cluster_labels,
                )
            else:
                fig = viz.build_network_figure(
                    plot_node_rows,
                    plot_edge_rows,
                    positions=layout_cache[cache_key],
                    group_by=group_by,
                    color_by=color_by,
                    symbol_by=symbol_by,
                    size_by=size_by,
                    outline_by=outline_by,
                    center_by=center_by,
                    hover_fields=hover_fields,
                    encoding_maps=encoding_maps,
                    show_cluster_labels=show_cluster_labels,
                )
        except ValueError as exc:
            st.error(f"Cannot apply the selected network appearance: {exc}")
            return
    st.plotly_chart(fig, width="stretch")

    scope_filename = "all_genotypes" if scope == "All genotypes" else scope
    mode_suffix = "_small_multiples" if display_mode == "Small multiples" else ""
    filename_base = _safe_plot_filename(
        f"{scope_filename}_{view['metric']}_network{mode_suffix}"
    )
    download_columns = st.columns(2)
    try:
        png_bytes = fig.to_image(format="png", scale=2)
    except Exception as exc:
        st.caption(f"PNG export unavailable ({exc}); use the camera icon in the plot toolbar instead.")
    else:
        with download_columns[0]:
            st.download_button(
                "Save image (PNG)",
                data=png_bytes,
                file_name=f"{filename_base}.png",
                mime="image/png",
            )
    try:
        svg_bytes = _figure_svg_bytes(fig)
    except Exception as exc:
        st.caption(f"SVG export unavailable ({exc}).")
    else:
        with download_columns[1]:
            st.download_button(
                "Save editable vector (SVG)",
                data=svg_bytes,
                file_name=f"{filename_base}.svg",
                mime="image/svg+xml",
            )

    scope_label = "All genotypes" if scope == "All genotypes" else f"Genotype {scope}"
    st.caption(
        f"{scope_label} ({view['metric'].upper()}): "
        f"{len(node_rows)} sequence(s), {n_multi} cluster(s), {n_singleton} singleton(s)"
    )


def _refs_tab() -> None:
    st.header("Cache reference sequences")
    st.caption("Downloads and caches GenBank reference records used for alignment. Run once before the first clustering run.")

    genotype = st.text_input("Genotype to prepare, or 'all'", value="all")
    refs_dir = Path(st.text_input("References cache dir", value=str(prep.DEFAULT_REFS_DIR), key="refs_tab_dir"))
    ncbi_email = st.text_input("NCBI email", value="", key="refs_tab_email")
    force_download = st.checkbox("Force re-download", key="refs_tab_force")
    verbose = st.checkbox("Verbose logging", key="refs_tab_verbose")

    if not st.button("Cache references"):
        return

    argv = ["refs", "--genotype", genotype, "--refs-dir", str(refs_dir)]
    if ncbi_email:
        argv.extend(["--ncbi-email", ncbi_email])
    if force_download:
        argv.append("--force-download")
    if verbose:
        argv.append("--verbose")

    parser = cli.build_parser()
    args = parser.parse_args(argv)

    log_buffer = io.StringIO()
    with st.spinner("Caching references..."):
        try:
            with contextlib.redirect_stdout(log_buffer):
                rc = args.func(args)
        except (RuntimeError, ValueError, prep.HcvPrepError) as exc:
            rc = 1
            log_buffer.write(f"ERROR: {exc}\n")

    st.code(log_buffer.getvalue() or "(no output)")
    if rc == 0:
        st.success(f"References cached in: {refs_dir}")
    else:
        st.error(f"Failed (exit code {rc}).")


def _shutdown_server() -> None:
    def _terminate() -> None:
        time.sleep(0.75)
        os.kill(os.getpid(), signal.SIGTERM)

    threading.Thread(target=_terminate, daemon=True).start()


def _server_sidebar() -> None:
    with st.sidebar:
        st.header("Server")
        if not st.session_state.get("confirm_exit"):
            if st.button("Exit"):
                st.session_state.confirm_exit = True
                st.rerun()
        else:
            st.warning("Shut down the GUI server? This closes the app for all users.")
            col_yes, col_no = st.columns(2)
            if col_yes.button("Yes, shut down", type="primary"):
                st.info("Shutting down — you can close this browser tab.")
                _shutdown_server()
                st.stop()
            if col_no.button("Cancel"):
                st.session_state.confirm_exit = False
                st.rerun()


def main() -> None:
    """Build the page. Called on every Streamlit rerun by streamlit_app.py."""
    st.set_page_config(page_title="HCV Clustering", layout="wide")
    st.title("HCV Genomic Clustering")
    _server_sidebar()

    run_tab, refs_tab = st.tabs(["Run clustering", "Cache references"])
    with run_tab:
        _run_tab()
    with refs_tab:
        _refs_tab()
