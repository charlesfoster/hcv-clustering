import csv
import importlib.util
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "h2seq_metadata" / "h2seq_metadata.py"
spec = importlib.util.spec_from_file_location("h2seq_metadata", SCRIPT)
h2seq_metadata = importlib.util.module_from_spec(spec)
sys.modules["h2seq_metadata"] = h2seq_metadata
spec.loader.exec_module(h2seq_metadata)


def test_previous_centre_is_the_other_centre_left_most_recently_and_only_for_someone_who_moved(tmp_path: Path) -> None:
    header = [h2seq_metadata.COL_FIRST, h2seq_metadata.COL_LAST, h2seq_metadata.COL_DOB, h2seq_metadata.COL_SEX,
              h2seq_metadata.COL_INTERVIEW, h2seq_metadata.COL_CENTRE, h2seq_metadata.COL_MOVED,
              "Previous 1 centre", "Previous 1 area", "Previous 1 unit", "Date in:", "Date out:",
              "Previous 2 centre", "Previous 2 area", "Previous 2 unit", "Date in:", "Date out:"]
    base = ["Ann", "Lee", "01/02/1990", "Female", "05/03/2026", "MNC"]
    rows = [
        base + ["Yes", "CES", "", "", "01/01/2026", "01/02/2026", "WEL", "", "", "01/02/2026", "01/05/2026"],  # WEL was left last
        base + ["Yes", "CES", "", "", "", "", "", "", "", "", ""],  # no dates: the first listed
        base + ["No", "CES", "", "", "01/01/2026", "01/02/2026", "", "", "", "", ""],  # did not move: blank
        base + ["Yes", "MNC", "", "", "01/03/2026", "01/04/2026", "WEL", "", "", "01/01/2026", "01/02/2026"],  # a unit of this centre is skipped
        base + ["Yes", "MNC", "", "", "01/03/2026", "01/04/2026", "mnc", "", "", "01/01/2026", "01/02/2026"],  # only this centre: blank
    ]
    path = tmp_path / "export.csv"
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)
    records, skipped, _warnings = h2seq_metadata.read_export(path, "utf-8-sig")
    assert skipped == 0
    assert [r["previous_centre"] for r in records] == ["WEL", "CES", "", "WEL", ""]
