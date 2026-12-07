# The command line, and what stays the same

Scripts and SOPs call hcv-cluster, so its interface changes slowly and with warning. This page says what you can rely on.
See [RELEASING.md](RELEASING.md) for how version numbers are chosen and [../CHANGELOG.md](../CHANGELOG.md) for what changed.

## The commands

One command, `hcv-cluster`, with subcommands. Each older name still works and is the same thing:

| Subcommand | Older name | What it does |
|---|---|---|
| `hcv-cluster run` | | Cluster a FASTA; optionally write the progress report (`--generate-report`), the cluster reports (`--cluster-reports`) and the testing timelines (`--testing-timelines`) |
| `hcv-cluster report RUN_DIR` | `hcv-report` | Write the progress report (add `--network-page`), the cluster reports (`--cluster LABEL`, `--all-clusters`) or the testing timelines (`--testing-timelines`) for a finished run |
| `hcv-cluster init` | `hcv-init` | Set the registry location and defaults |
| `hcv-cluster gui` | `hcv-cluster-gui` | Start the graphical interface |
| `hcv-cluster refs` | | Download and cache reference records |
| `hcv-cluster stage` | `hcv-stage` | One pipeline stage at a time (for workflow engines) |

`hcv-cluster run` and `hcv-cluster report` take the same report options, defined once: `--network-page`, `--network-style`,
`--min-cluster-size`, `--row-ids`, `--no-row-ids`, `--title`, `--logo`, `--no-logo`. On `run` each has the prefix `--report-`
(`--report-network-page`), because `run` has other options of its own. The report and cluster reports a run writes are the same
as those `hcv-cluster report` writes afterwards.

## What is stable

These change only as described under "Changing something", and never within a PATCH release:

- **Command and option names**, their meaning and their default values. This includes advanced options, but not the options
  of `hcv-stage`, which belong to the workflows that call it and may change in any MINOR release (the Nextflow workflow here is kept in step).
- **Output file names**, and the **names of columns** in output CSVs. Columns are added, not renamed or removed; read a column by name, not
  by its position. Cluster tables keep `sample_id`, `cluster_id`, `cluster_size`, `cluster_label` and the others they have now.
- **Exit codes**: 0 on success, 1 on an error with a message (`ERROR: ...` on stderr), 2 for a command-line usage error, 130 when interrupted.
- **Label registries** written by one version stay readable by later ones. A change that would alter which sequences cluster
  together is **results-affecting** and is called out as such in the changelog (see RELEASING.md).

## What is not

- The look of the HTML and PDF reports (layout, colours, wording). Their numbers follow the definitions in the README.
- The text of messages, warnings and progress lines on stdout and stderr. Parse the output files, not the messages.
- The names of the pixi tasks (`pixi run hcv-cluster` and so on) and the contents of `run_info.json` beyond the fields documented in the README.

## Changing something

- A new option, subcommand, output file or column is a MINOR release and is added without changing anything that exists.
- When an option or subcommand has to be renamed or removed, the change is listed under "Changed" or "Removed" in the changelog,
  and the old name keeps working, with a warning that names the new one, wherever that is practical. While the version is 0.x a change
  can take effect in the release that announces it; from 1.0.0 an old name keeps working for at least one MINOR release and is removed
  only in a MAJOR release.
- Anything that changes a default in a way that changes results is **results-affecting**, as RELEASING.md describes.

Changed in 0.4.0 (see the changelog): `hcv-cluster run --registry DIR` now saves its labels by default and needs `--new-registry` for a registry that does not exist yet, as the GUI and a registry in the settings already did.
