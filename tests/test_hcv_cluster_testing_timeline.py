"""Testing timelines: the window between a person's last negative and first positive HCV test, for each cluster."""
import csv
import datetime
from pathlib import Path

import pytest

from hcv_cluster import report, testing_timeline
from hcv_cluster.testing_timeline import _person, parse_tests


@pytest.fixture(autouse=True)
def _no_logo(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(report, "DEFAULT_LOGO", None)


def d(text: str) -> datetime.date:
    return datetime.date.fromisoformat(text)


def person(tests: str = "", positive: str = "", last_negative: str = "", sampled: str = "2026-02-01"):
    row = {"sample_id": "P", "previous_tests": tests, "positive_test_date": positive, "last_negative_date": last_negative}
    return _person(row, d(sampled) if sampled else None)


def test_the_window_runs_from_the_last_negative_to_the_sample() -> None:
    assert parse_tests("2025-01-02|Negative|HCV RNA;nonsense|Positive|HCV Ab") == [(d("2025-01-02"), "Negative", "HCV RNA")]  # a bad date is skipped
    p = person("2024-01-01|Positive|HCV Ab;2024-06-01|Negative|HCV RNA", positive="2026-01-01", last_negative="2025-06-01")
    assert (p.start, p.end, p.days) == (d("2025-06-01"), d("2026-02-01"), 245)  # to the sample, not the positive test
    assert p.negatives == [d("2024-06-01"), d("2025-06-01")] and p.positives == [d("2024-01-01"), d("2026-01-01")]
    p = person("2025-03-01|Positive|HCV Ab", positive="2026-01-01", last_negative="2025-01-01")
    assert (p.start, p.end) == (d("2025-01-01"), d("2026-02-01"))  # a positive in between does not end it
    assert person(positive="2026-01-01").start is None and person(positive="2026-01-01").days is None  # no negative, no window
    assert person(positive="2026-02-01", last_negative="2026-02-01").days == 0  # negative on the day of the positive test and sample
    p = person("2025-09-01|Negative|HCV RNA", positive="2026-01-01", last_negative="2025-03-01")
    assert p.start == d("2025-09-01")  # the last negative field can be older than a later negative test
    p = person("2025-09-01|Negative|HCV RNA", positive="2026-01-01", last_negative="2026-03-01")
    assert p.start == d("2025-09-01")  # a date after the positive test and the sample cannot start the window
    p = person("2025-09-01|Negative|HCV RNA", positive="2026-01-01", sampled="")
    assert (p.start, p.end) == (d("2025-09-01"), d("2026-01-01"))  # no sample date: to the positive test


def _run(tmp_path: Path, with_tests: bool = True, name: str = "run") -> Path:
    fields = ["sample_id", "cluster_id", "cluster_label", "cluster_size", "sample_collection_date"]
    if with_tests:
        fields += ["positive_test_date", "last_negative_date", "previous_tests"]
    people = [
        ("SMP-A1", "5-Mar-26", "2026-03-01", "2025-09-01", "2024-01-01|Positive|HCV Ab;2025-09-01|Negative|HCV RNA"),
        ("SMP-A2", "9-Mar-26", "2026-03-05", "", ""),
        ("SMP-A3", "2-Apr-26", "2026-03-30", "2026-01-10", "2026-01-10|Negative|HCV RNA"),
        ("SMP-S1", "1-Jun-26", "2026-05-28", "", ""),
    ]
    rows = [{"sample_id": s, "cluster_id": "1a_C0001" if s != "SMP-S1" else "1a_C0002", "cluster_label": "HCV-0001" if s != "SMP-S1" else "",
             "cluster_size": 3 if s != "SMP-S1" else 1, "sample_collection_date": date,
             **({"positive_test_date": pos, "last_negative_date": neg, "previous_tests": tests} if with_tests else {})}
            for s, date, pos, neg, tests in people]
    run = tmp_path / name
    run.mkdir()
    with (run / "metadata.surviving_samples.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    return run


def test_a_page_for_each_cluster_with_anonymous_rows_unless_asked(tmp_path: Path) -> None:
    run = _run(tmp_path)
    page = testing_timeline.build_testing_timelines(run).read_text()
    assert page.count("class='page'") == 1 and "HCV-0001" in page and "CONFIDENTIAL" in page
    assert ">S01<" in page and ">S03<" in page and "SMP-A1" not in page
    assert "185 d" in page  # S01's window: 2025-09-01 to its sample on 5 March 2026
    original = testing_timeline.build_testing_timelines(run, row_ids="original", out=tmp_path / "o.html").read_text()
    assert "SMP-A1" in original
    bare = testing_timeline.build_testing_timelines(run, row_ids=None, out=tmp_path / "b.html").read_text()
    assert ">S01<" not in bare and "SMP-A1" not in bare
    with pytest.raises(ValueError, match="no cluster of two or more sequences named HCV-9999"):
        testing_timeline.build_testing_timelines(run, ["HCV-9999"])
    with pytest.raises(ValueError, match="h2seq_metadata.py"):  # metadata built before the test dates were added
        testing_timeline.build_testing_timelines(_run(tmp_path, with_tests=False, name="old"))


def test_the_command_writes_the_timelines_in_place_of_the_progress_report(tmp_path: Path) -> None:
    run = _run(tmp_path)
    assert report.main([str(run), "--testing-timelines"]) == 0
    assert (run / "testing_timelines.html").is_file() and not (run / "report.html").exists()
    with pytest.raises(SystemExit):
        report.main([str(run), "--testing-timelines", "--network-page"])
