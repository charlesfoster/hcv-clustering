# Changelog

All notable changes to hcv-cluster. The format follows [Keep a Changelog](https://keepachangelog.com/);
see [docs/RELEASING.md](docs/RELEASING.md) for what each kind of version bump means. Anything that can
change which sequences cluster together for the same input is called out as **results-affecting**.

## [0.4.0] - 2026-12-07

### Changed
- **Results-affecting for the IAP model (and the report's dates), for samples whose REDCap row has one:** `h2seq_metadata.py` now takes `sample_collection_date` from REDCap's "Date of specimen collection (specimen used for sequencing)" and falls back to the interview date where that is blank (it warns how many rows fall back). The sample ID still uses the interview date, so IDs do not change. For the current export 9 of 161 rows have a specimen date, and in 2 of them it differs from the interview date.
- **`hcv-cluster run --registry DIR` now behaves like a registry in the settings:** it saves the run's labels by default (`--no-update-registry` reads the registry without changing it), and a folder that does not exist yet, or is empty, is refused unless `--new-registry` says this is the first run, so a mistyped path cannot start a second registry. Before, `--registry DIR` saved only with `--update-registry` and created a missing folder without asking. The GUI, which already worked this way, now passes `--new-registry` when you tick the first-run box. Help text for `--registry` in `run` and `hcv-report` says which is which.

### Added
- **Testing timelines** (`hcv-cluster report RUN_DIR --testing-timelines`, `hcv-cluster run --testing-timelines`): a confidential page for each cluster with a row per person on a calendar axis, showing the window between their last negative and first positive HCV test (a documented treatment completion counts as a negative), their earlier negative and positive tests, and the sequenced sample. `testing_timelines.html`/`.pdf`.
- **`h2seq_metadata.py` writes test dates:** `positive_test_date`, `last_negative_date` and `previous_tests` (`date|result|test type;...`) from the REDCap export, and `sample_collection_date_source` (`specimen` or `interview`). Residual sheets without them still work.
- **`--exclude-samples FILE_OR_IDS`** (`hcv-cluster run`; `hcv-stage resolve-ids --exclude-samples`): leave samples out of a run, given as a file of IDs or as comma-separated IDs. They are audited as excluded on request (`sample_audit.csv`, new `excluded_samples.csv`), left out of the metadata tables, and not counted in the report, which says how many were left out. A registry is marked as being for full-set or exclusion runs (`hcv-stage label --sample-exclusion`) and refuses the other kind, so a registry for the full set is never shrunk by an exclusion run. Registries made before this are unaffected.
- **`--label-prefix` is now a main option** (it was an advanced one, `hcv-cluster run --label-prefix`, and is in the GUI under "Leave samples out, or use a different label prefix", beside an upload for `--exclude-samples`). Its value is checked (letters, digits, underscores; labels read `PREFIX-YYMM-NNN`), and a registry now keeps the prefix its labels already have: a run with another is refused, so two label schemes, such as a full set and a run with `--exclude-samples`, stay apart in two registries.
- **Run the commands from any folder** (`bin/install-commands`, `bin/hcv-cluster`): links `hcv-cluster`, `hcv-report`, `hcv-init`, `hcv-cluster-gui` and `hcv-stage` onto your `PATH` with the environment managed by pixi; updating is `git pull`.
- `hcv-cluster --version` and `hcv-report --version`.
- **One command, `hcv-cluster`, with subcommands** `run`, `report`, `init`, `gui`, `refs` and `stage`; `hcv-report`, `hcv-init`, `hcv-cluster-gui` and `hcv-stage` are the same and keep working.
- **`hcv-cluster run --cluster-reports`** writes the cluster reports (`cluster_report.html`/`.pdf`) at the end of a run, marking the sequences new since the last saved report. It needs no `--generate-report`.
- **Report options are defined once** for `hcv-report` and `hcv-cluster run`. `run` gains `--report-no-logo`, `--report-row-ids` and `--report-no-row-ids`.
- **[docs/CLI_STABILITY.md](docs/CLI_STABILITY.md)**: what stays the same between versions (command and option names, output file and column names, exit codes) and how a rename is handled (listed in the changelog; the old name keeps working with a warning where practical).

### Fixed
- A page shrunk to fit one sheet (the cluster reports and the report's pages) could still push its footer onto a second sheet when it was shrunk by a modest amount (a cluster of about 40 sequences), because the printed layout is slightly taller than the screen's. The target height now has a 3% margin.

## [0.3.0] - 2026-12-02

### Added
- **Cluster networks page** in the report, opt-in (`hcv-report --network-page`, `hcv-cluster run --report-network-page`, a tick box in the GUI): a second page draws every cluster of 2+ sequences once, sized by its number of sequences, over a heatmap with a row of statistics for each cluster (sequences, sites, first and last sample, and the share male, ATSI, injecting in the last 6 months and moved, with the median age). `--network-style panels` / `--report-network-style panels` gives four maps (location, age, sex, injecting) instead. It is left out when the run has no links.
- **`--min-cluster-size N`** (`hcv-report`; `--report-min-cluster-size` on `hcv-cluster run`; a box in the GUI): draw only clusters of at least N sequences on the network page and in the cluster reports (default 2, every cluster).
- **`previous_centre`** column in `h2seq_metadata.py`'s output: for someone who moved centre in the last 6 months, the other centre they left most recently (REDCap's previous locations include moves between units, which are skipped); blank otherwise. Metadata built without it still works; the cluster report then leaves the prior-location column out.
- **Cluster reports** (`hcv-report RUN_DIR --cluster LABEL`, `--all-clusters`, `--row-ids anonymous|original`, `--no-row-ids`): one confidential page per cluster, written without the progress report and always on a single A4 page, with a heatmap of short epidemiological cells for each sequence (age band, sex M/F/U, ATSI Y/N, whether and from where the person moved in the last 6 months), a timeline with a row for each location, a network and a shaded sample-similarity matrix.

## [0.2.0] - 2026-11-12

First versioned release, and the first that can run as a Nextflow pipeline.

### Added
- **Metadata and FASTA helper scripts** (`scripts/h2seq_metadata/`, standard library only): `h2seq_metadata.py` turns a REDCap export (plus the residual metadata) into the metadata file, building each sample ID from name initials, date of birth, sex and interview date; `residual_metadata.py` reformats the residual sheet; `update_master_fasta.py` adds an h2seq run's consensuses to a master FASTA, with an all-N record for a sample that gave none.
- **IAP model** (`--iap-model`, **Run IAP model** in the GUI, `--iap_model` in Nextflow, `hcv-stage iap-pairs`):
  `iap_pairs.csv` with the raw SNP count, years between collection dates, SNPs per year and relatedness index
  (a negative-binomial model, ported from the R notebook) for every dated pair within a subtype, plus a `subtype` column and a `note` column explaining empty values (`too_far_apart`, `same_day`). One table per subtype (`by_genotype/<subtype>/`) and a merged one. Needs a metadata collection date column (`--date-column`, default `sample_collection_date`; dates as `d/m/yyyy`, `yyyy-mm-dd` or `d-Mon-yy`), and
  aborts for any region but the E1-E2 (HVR1 included) the model is calibrated for.
- **IAP ambiguity codes and flags:** a site where either sequence carries an IUPAC ambiguity code is counted as the chance the two
  differ (`--iap-ambiguity average`, the default, or **IAP ambiguity handling** in the GUI; `skip` ignores such sites), the closest stand-in for the majority-base calls the
  model was fitted on. `iap_pairs.csv` gains `compared_sites`, `ambiguous_sites` and `flags` (`low_coverage`: the pair compares
  under 95% of the most complete sequence's sites; `noisy`: a sequence has 10 or more ambiguity codes), carried into the IAP link tables.
- **IAP cutoff sensitivity** (`iap_sensitivity.csv`): nodes, links and clusters at a fixed set of minimum indices (0.5, 0.25,
  0.1, 0.05, 0.01 and the one used), at a fixed 57-SNP threshold and for the main clustering. Descriptive and fixed on purpose: the
  cutoffs cannot be chosen, every run writes every row and nothing is ranked or tested, so it cannot be used to tune the result.
- **IAP clusters** (`--iap-min-index`, default 0.5): a second clustering from the relatedness index alone
  (`clusters.iap.csv`, `links.iap.csv`), the main links annotated with the index (`links.iap_information.csv`),
  and `clusters.comparison.csv` (identical / contained / split / absent, in both directions). The IAP clusters
  have their own label track (`iap`) and prefix (`--iap-label-prefix`, default `HCV_IAP`) in the same registry and their own network plots (`iap_network.*`); the GUI
  viewer switches between main and IAP clusters.
- **Subtype and repeat tags on FASTA IDs are dropped** (`S_1a`, `S_3a_TR2` become `S`) when the input is read, with a note saying how many; two tagged records of one sample are then handled as a mixed infection.
- **Dated output folders and alignment reuse from the registry:** `--outdir` now defaults to `results_YYYY-MM-DD` (`_2`, `_3`... if it exists, in the GUI too), so a run does not overwrite an earlier one. The registry records each run's absolute output folder, and the GUI's **Reuse alignments from a previous run** box fills in the last saved run's folder from it.
- **Samples collected but not sequenced** (`--sequencing-status CSV` on `hcv-report` and `hcv-cluster run`, an upload in the GUI): the report's funnel counts, as collected, the samples the sheet lists that are not in the input FASTA, and notes how many are not sequenced or pending (statuses `sequenced`, `not_attempted`, `pending`; a sample marked `sequenced` that is not in the FASTA is named in a warning). The FASTA decides what was sequenced, so the sheet need not be complete or consistent, and subtype or repeat tags on its IDs (`_1a`, `_3a_TR2`) are dropped; the snapshot stores the collected count for the next report.
- **Progress report** (`hcv-report RUN_DIR`): a standalone command, run when a report is wanted (or at the
  end of a run with `--generate-report`; off unless asked for). Writes `report.html`, an A4 summary of a finished run: the sequence funnel, cluster
  statistics, age, sex, Indigenous status, injecting and diagnosis breakdowns from the metadata, collection months,
  a by-location table, a map of the five largest clusters and registry changes since the last report.
  `--since PREV_RUN_DIR` flags new and grown clusters and new sequences relative to the run behind the last report.
  The time charts show the last 36 months by default (`--chart-months`, `--chart-from`); the largest-clusters
  table shows each cluster's first and last sample and whether it is active, and `--active-only` limits the map,
  timelines and table to active clusters. Counts only: no sample identifiers.
- **Report on demand after a run** (`--generate-report`, a tick box in the GUI): writes `report.html` and, where Chrome
  or Chromium is installed, `report.pdf`, with download buttons in the GUI; the HTML has its own Save as PDF button,
  so any browser can make the PDF. A report that fails never fails the run.
  The H2Seq logo and title are the defaults. A run that saves its labels also saves what the report showed in the registry
  (`last_report.json`), so the next report shows growth since it with no `--since` and no old folder to remember.
- **Lab settings** (`~/.hcv-cluster/config.toml`): `registry`, `generate_report` and `threads` apply to the
  command line and the GUI. `hcv-init` writes the file by asking questions. The GUI shows the registry location, a tick box to save the run's
  labels and one to run without a registry, and blocks a run until the registry location is right.
- **Registry safety:** a registry named in the settings must already exist (or be declared new with `--new-registry`);
  a folder that is not a registry, or whose files are damaged, is refused; saving is refused when the input holds fewer
  than half of the samples the registry labels (`--allow-registry-mismatch`); every save is preceded by a backup
  in `backups/<run id>/`. `--update-registry` can now be turned off with `--no-update-registry`.
- **Nextflow workflow** (`main.nf`, `workflows/`, `modules/`) with a reusable `HCV_CLUSTER` subworkflow, a
  Docker image built from `pixi.lock`, `-resume`, alignment reuse (`--reuse_alignments`) and network plots.
  Its tables are identical to `hcv-cluster run` (guarded by `tests/test_nextflow_parity.py`).
- **Sample audit** (`sample_audit.csv`): one row per input record with pass/fail and the reason at every
  stage (input, genotyping, subtype, genotype validation, region QC, variant selection, clustering), plus
  `metadata.all_samples.csv`, `metadata.surviving_samples.csv` and `surviving_samples.fasta`
  (headers suffixed `|genotype|cluster`).
- **Persistent cluster labels** (`--registry`, `--update-registry`): labels such as `HCV-2610-001` survive
  between runs, merges keep the oldest label, splits are recorded, singletons are never labelled. Several
  clustering methods can be tracked in one registry.
- **Cluster sizes by patient** (`--patient-column`); `cluster_sequences`, `cluster_samples` (`--sample-column`) and `cluster_patients` columns.
- **Mixed-infection handling**: repeated FASTA IDs are resolved into variants instead of failing.
- **`run_info.json`** with every run: pipeline version and commit, tool versions, reference data, parameters.
- `hcv-stage` commands (`resolve-ids`, `plan-genotypes`, `select-variants`, `cluster`, `merge`, `label`,
  `audit`, `plot`, `iap-check`, `iap-pairs`, `iap-merge`, `iap-support`, `provenance`) so any workflow engine can run the pipeline step by step.
- Region-specific default thresholds with a documented evidence basis (`docs/threshold_rationale.md`),
  HVR1-masked regions, and an absolute SNP-count linking option.
- Reference records for all 84 catalogued subtypes ship with the package; no network access is needed.

### Changed
- The pixi tasks are now just `hcv-cluster`, `hcv-report`, `hcv-init`, `hcv-cluster-gui` and `test`. `hcv-stage`, `hcv-workflow`
  and `hcv-nextflow` are gone: run `pixi run python -m hcv_cluster.stages` or `.workflow`, and
  `pixi run -e nf nextflow run main.nf`. The `hcv-stage` and `hcv-workflow` commands of a pip install are unchanged.
- **Results-affecting:** default threshold is now chosen by region and distance metric (0.045 for the default
  `e1-e2`), not by genotype; default region is `e1-e2`; TN93 ambiguity handling defaults to `average`;
  minimap2 preset `asm20`.
- A sequence whose k-mer profile conflicts with its assigned subtype is excluded (and audited) instead of
  aborting the whole run.
- Same-sample variants of one genotype compete only if they passed region QC.
- Tools updated: TN93 1.1, minimap2 2.31, biopython 1.88 (outputs verified identical to the previous
  versions on real and synthetic data).
- Added `numpy` and `scipy` (the IAP relatedness index). The container lock also moves `libgcc`/`libgfortran`
  from 15 to 16, which scipy needs; no scientific tool version changed.
- Code reorganised into the `hcv_cluster` package (`python -m hcv_cluster`); the old flat scripts and their
  import names are gone.

### Fixed
- A FASTA header with a description after the ID (`>S1 1a_EF407457.1`, as h2seq writes) made every such sequence fail at region QC ("no region QC result"), and put the whole header in the cluster and link tables where it did not match the metadata. A sequence is now identified by the first word of its header in everything written after prep, so a header with a description gives the same results as one with the ID alone.
- The layout of a small connected component in a network plot depended on Python's per-process hash seed, so
  the same data could be laid out differently in two runs (nodes swapped or mirrored). It is now deterministic.
- With `--plot_network`, the Nextflow workflow replaced each `by_genotype/<subtype>` folder with one holding
  only the plots; it now publishes just the plot files.
- A subtype without a reference genome no longer stops the run; it is skipped and audited.
- Reference cache files are no longer rewritten on every run, so a read-only reference directory works.
