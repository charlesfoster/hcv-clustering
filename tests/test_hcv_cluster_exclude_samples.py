"""--exclude-samples: a list of IDs left out of a run, shown as excluded, and kept apart from the registry for the full set."""
import csv
import shutil
from pathlib import Path

import pytest

from hcv_cluster import audit, cli, labels, prep, variants

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "assets" / "test" / "example.fasta"


def test_the_list_is_read_from_a_file_or_the_command_line(tmp_path: Path) -> None:
    plain, table = tmp_path / "ids.txt", tmp_path / "ids.csv"
    plain.write_text("# residuals\nH001\n\nH002_1a\n")  # a tag is dropped, as on the FASTA's IDs
    table.write_text("cohort,sample_id\nresidual,H003\nresidual,H004\n")
    assert variants.read_sample_list(str(plain)) == ["H001", "H002"]
    assert variants.read_sample_list(str(table)) == ["H003", "H004"]
    assert variants.read_sample_list("H005, H006,H005") == ["H005", "H006"]
    with pytest.raises(ValueError, match="no such file"):
        variants.read_sample_list(str(tmp_path / "typo.txt"))  # a mistyped path is not an ID


def test_excluded_samples_are_removed_audited_and_kept_out_of_the_metadata_tables(tmp_path: Path) -> None:
    records = [prep.FastaRecord(h, "ACGT") for h in ("A", "B", "B", "C")]
    plan = variants.resolve_duplicate_ids(records, ["B", "Z"])  # both copies of B go, including the repeat
    assert [r.header for r in plan.records] == ["A", "C"] and plan.has_duplicates
    assert {v.sample_id for v in plan.excluded_samples()} == {"B"} and not plan.mixed_sample_ids()
    audits = audit.build_audit(records, plan, [], min_query_coverage=0.5, min_identity=0.75, min_coverage=0.7)
    rows = {(a.input_record): a.as_row() for a in audits}
    assert rows[2]["input_status"] == rows[3]["input_status"] == "fail" and "Excluded on request" in rows[2]["input_reason"]
    assert rows[2]["genotyping_status"] == "not_run"
    audit.write_metadata_tables(audits, [{"sample_id": s} for s in "ABC"], tmp_path / "all.csv", tmp_path / "surviving.csv")
    with (tmp_path / "all.csv").open() as handle:
        assert [r["sample_id"] for r in csv.DictReader(handle)] == ["A", "C"]  # B is only in the audit
    out = variants.write_excluded_csv(plan, tmp_path / variants.EXCLUDED_FILENAME)
    assert out.read_text().splitlines()[1:] == ["B,2,listed in --exclude-samples", "B,3,listed in --exclude-samples"]


def test_a_registry_for_the_full_set_refuses_a_run_that_leaves_samples_out() -> None:
    registry = labels.Registry()
    registry.check_definition("tn93", {"metric": "tn93", "region": "e1-e2"})
    with pytest.raises(labels.RegistryError, match="separate registry"):
        registry.check_definition("tn93", {"metric": "tn93", "region": "e1-e2", "sample_exclusion": True})
    other = labels.Registry()
    other.check_definition("tn93", {"metric": "tn93", "sample_exclusion": True})
    with pytest.raises(labels.RegistryError, match="separate registry"):
        other.check_definition("tn93", {"metric": "tn93"})
    with pytest.raises(labels.RegistryError, match="was created with"):  # any other change is still a different definition
        other.check_definition("tn93", {"metric": "snp", "sample_exclusion": True})


def test_a_run_leaves_the_listed_samples_out_and_uses_its_own_registry(tmp_path: Path, capsys: pytest.CaptureFixture) -> None:
    if shutil.which("tn93") is None:
        pytest.skip("needs the clustering tools (pixi run -e nf test)")
    out, registry = tmp_path / "out", tmp_path / "reg"
    base = ["run", "-i", str(FIXTURE), "--registry", str(registry), "--update-registry"]
    assert cli.main([*base, "-o", str(out), "--exclude-samples", "clusterA_1,clusterA_2,nobody"]) == 0
    text = capsys.readouterr().out
    assert "2 sample(s) (3 record(s)) left out" in text and "1 listed sample(s) are not in the input" in text
    with (out / "sample_audit.csv").open() as handle:
        audited = {r["sample_id"]: r for r in csv.DictReader(handle)}
    assert audited["clusterA_1"]["failed_stage"] == audited["clusterA_2"]["failed_stage"] == "input"
    assert audited["clusterA_3"]["overall_status"] == "pass"
    assert (out / variants.EXCLUDED_FILENAME).read_text().count("clusterA_") == 3
    with (out / "clusters.csv").open() as handle:
        assert not {"clusterA_1", "clusterA_2"} & {r["sample_id"] for r in csv.DictReader(handle)}
    # the same registry will not take a run that includes them, or the reverse
    assert cli.main([*base, "-o", str(tmp_path / "full")]) == 1 and "separate registry" in capsys.readouterr().err
    assert cli.main([*base, "-o", str(tmp_path / "wrong"), "--exclude-samples", "nobody"]) == 1
    assert "none of them is in the input" in capsys.readouterr().err


def test_a_registry_keeps_its_label_prefix_so_two_schemes_stay_apart(tmp_path: Path) -> None:
    reg = tmp_path / "reg"
    members = {("1a", f"s{i}"): "1a_C0001" for i in range(12)}
    kwargs = dict(run_date="2026-12-04", outdir="out", commit=True)
    _result, table, _registry = labels.label_run(reg, "tn93", {"metric": "tn93"}, members, run_id="r1", prefix="HCVX", **kwargs)
    assert {row["label"] for row in table} == {"HCVX-2612-001"}
    with pytest.raises(labels.RegistryError, match="--label-prefix HCVX"):  # a forgotten prefix would mix the schemes
        labels.label_run(reg, "tn93", {"metric": "tn93"}, members, run_id="r2", prefix="HCV", **kwargs)
    for bad in ("HCV-X", "1HCV", "", "A" * 17):
        with pytest.raises(ValueError, match="label prefix"):
            labels.Registry().check_prefix("tn93", bad)
