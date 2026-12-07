"""The command line: one hcv-cluster command with subcommands, and report options defined once."""
import argparse
from pathlib import Path

import pytest

from hcv_cluster import cli, report

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "assets" / "test" / "example.fasta"


def _flags(parser: argparse.ArgumentParser) -> set[str]:
    return {flag for action in parser._actions for flag in action.option_strings}


def test_run_has_every_report_page_option_under_the_report_prefix() -> None:
    probe = argparse.ArgumentParser()
    report.add_page_options(probe)
    run = cli.build_parser(show_advanced=True)._subparsers._group_actions[0].choices["run"]
    missing = [f for f in _flags(probe) if f.startswith("--") and f != "--help" and f"--report-{f[2:]}" not in _flags(run)]
    assert not missing  # a page option added to hcv-report reaches hcv-cluster run with it


def test_subcommands_reach_the_other_entry_points(tmp_path: Path, capsys: pytest.CaptureFixture) -> None:
    for command in ("report", "init", "stage"):
        with pytest.raises(SystemExit) as stop:
            cli.main([command, "--help"])
        assert stop.value.code == 0 and f"hcv-cluster {command}" in capsys.readouterr().out  # usage names the command typed
    assert (Path(cli.__file__).with_name("streamlit_app.py")).is_file()  # what `hcv-cluster gui` starts
    assert {"report", "init", "gui", "stage"} <= set(cli._PASSTHROUGH)


def test_a_registry_flag_saves_by_default_and_a_missing_folder_is_refused_unless_new(tmp_path: Path, capsys: pytest.CaptureFixture) -> None:
    registry = tmp_path / "reg"
    parse = lambda *extra: cli.build_parser().parse_args(["run", "-i", str(FIXTURE), "--registry", str(registry), *extra])  # noqa: E731
    for extra, saves in (((), True), (("--no-update-registry",), False)):
        args = parse(*extra)
        cli._resolve_lab_defaults(args)
        assert args.update_registry is saves
    out = tmp_path / "out"
    assert cli.main(["run", "-i", str(FIXTURE), "--registry", str(registry), "-o", str(out)]) == 1  # a typo does not start a registry
    assert "no registry at" in capsys.readouterr().err and not registry.exists() and not out.exists()
