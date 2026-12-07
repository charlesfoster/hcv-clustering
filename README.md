# HCV Clustering Workflow

End-to-end HCV genomic clustering for transmission surveillance. Given a multi-FASTA of consensus sequences, the workflow assigns genotypes, extracts a homologous aligned region per genotype, computes pairwise distances, and defines clusters of likely recent transmission using a threshold-based connected-component approach.

---

## Requirements

[Pixi](https://pixi.sh) is required to manage dependencies. Install it with:

```bash
curl -fsSL https://pixi.sh/install.sh | bash
```

Or via Homebrew on macOS:

```bash
brew install pixi
```

Restart your terminal after installation, then verify with `pixi --version`.

### Supported platforms

Linux (x86-64 and arm64) and macOS (Apple silicon and Intel). The alignment,
genotyping and distance tools (MAFFT, minimap2, TN93) have no native Windows
builds in conda-forge or bioconda, so Windows is not supported directly — run
the workflow under [WSL2](https://learn.microsoft.com/windows/wsl/install),
where it resolves as ordinary Linux. The Streamlit GUI is reachable from a
Windows browser at `localhost` when started inside WSL2.

## Setup

Get the code:

```bash
git clone https://github.com/charlesfoster/hcv-clustering.git
cd hcv-clustering
```

Then install all dependencies into an isolated environment:

```bash
pixi install
```

Every command below is run from inside the `hcv-clustering` directory, as `pixi run <command>`.

### The commands

`hcv-cluster` is one command with subcommands: `run`, `report`, `init`, `gui`, `refs` and `stage`. The older names (`hcv-report`, `hcv-init`, `hcv-cluster-gui`, `hcv-stage`) do the same and keep working. The report options are shared between `run` (with a `report-` prefix) and `report`, so the progress report, its optional network page and the per-cluster reports can be written at the end of a run (`--generate-report --report-network-page --cluster-reports`) or later (`hcv-cluster report RUN_DIR --network-page`, `hcv-cluster report RUN_DIR --all-clusters`). [docs/CLI_STABILITY.md](docs/CLI_STABILITY.md) says what stays the same between versions and how renames are handled.

### Optional: run it from any folder

To use `hcv-cluster`, `hcv-report`, `hcv-init`, `hcv-cluster-gui` and `hcv-stage` from anywhere, without `cd` or `pixi run`, put them on your `PATH` once:

```bash
bin/install-commands          # links them into ~/.local/bin (give another folder as the argument)
export PATH="$HOME/.local/bin:$PATH"   # if that folder is not already on your PATH (add to ~/.zshrc or ~/.bashrc)
hcv-cluster --help
```

The commands are links to one launcher in this checkout, which runs the code in this folder inside its pixi environment. The environment is set up on first use and again whenever `pixi.toml` or `pixi.lock` changes, so **updating is `git pull`** (or `git checkout vX.Y.Z`). Keep the checkout where it is: the links point to it. Pixi must be installed.

---

## Quick start

### Step 1 — Reference sequences (nothing to do)

The GenBank reference records used for alignment coordinates ship with the repository (`hcv_cluster/data/genbank`), so the first run needs no network access. `pixi run hcv-cluster refs` is only needed if you add a subtype with `--reference-map` and want to download it ahead of time, or force a re-download with `--force-download`.

### Step 2 — Run the clustering pipeline

```bash
pixi run hcv-cluster run -i samples.fasta
```

Genotypes are detected automatically. The default analysis uses full `e1-e2` (HVR1 included) at a deliberately inclusive threshold of 0.045 (TN93 and SNP), the project's choice, which is provisional for this exact region. HVR1-masked regions use 0.03 (`e1-e2-nohvr1`, `core-e2-nohvr1`), `core-e2` uses 0.045 and `ns5b` 0.015. See [`docs/threshold_rationale.md`](docs/threshold_rationale.md) for the evidence and limitations. Results are written to a new `results_YYYY-MM-DD/` folder by default (with `_2`, `_3`... added if that folder already exists), so a run never overwrites an earlier one.

For recurring runs against a growing input FASTA, write to a new output
directory while reusing reference-anchored alignments from an earlier results
directory:

```bash
pixi run hcv-cluster run -i samples.fasta -o results_new \
  --reuse-alignments results_previous
```

Unchanged samples are read from each genotype's existing
`results_previous/by_genotype/<genotype>/prep.aligned.fasta`; only new or
changed sequences are sent to MAFFT. Region extraction and clustering outputs
are rebuilt in `results_new` so the selected settings and new cluster
connections are applied consistently.

A sample counts as unchanged when its input sequence matches the fingerprint
recorded in the sidecar `prep.aligned.fasta.meta.json` written alongside each
alignment. The run reports what the cache achieved, so a cache that is not
helping is visible rather than silent:

```
--> Reusing 812/840 cached alignments from results_previous/...; 28 to align
```

An alignment produced before the sidecar existed cannot be matched against, and
every sequence is realigned (with a warning). Re-run once to write one.

### Reporting differences as whole SNPs

Every SNP-distance run reports the absolute number of differing bases alongside
the p-distance. `snp.csv` and the SNP `links.csv` both carry `snp_count` and
`comparable_sites`, and each subtype prints a plain-English summary:

```
--> SNP   (threshold 0.03): 4 cluster(s), 11 singleton(s), largest: 6
          linked pairs differ by 0-62 SNPs (median 9) over 2098-2157 comparable sites
```

To cluster on that number directly — "link anything within 30 SNPs" — use:

```bash
pixi run hcv-cluster run -i samples.fasta --distance snp --snp-count-threshold 30
```

This is offered because people reason in whole SNPs, but it is **not** the
default and is not evidence-based. `comparable_sites` differs between pairs
(N and gap positions are skipped), so the same count means different divergence
for different pairs, and no HCV clustering threshold in the literature is
defined this way. See [`docs/threshold_rationale.md`](docs/threshold_rationale.md).

Common options:

```bash
pixi run hcv-cluster run \
  -i samples.fasta \
  -o my_results \
  -t 0.03 \
  -d both \
  -r e1-e2 \
  -T 4
```

| Short | Long | Default | Description |
|-------|------|---------|-------------|
| `-i` | `--input` | required | Input multi-FASTA |
| `-o` | `--outdir` | `results_YYYY-MM-DD` | Output directory (a numbered suffix is added if it exists) |
| `-t` | `--threshold` | region-dependent | Maximum distance for cluster linking |
| `-d` | `--distance` | `tn93` | `tn93`, `snp`, or `both` |
| `-r` | `--region` | `e1-e2` | Genomic region expression (see below) |
| `-T` | `--threads` | `1` | MAFFT alignment threads |
| `-v` | `--verbose` | off | Debug logging |

For all advanced tuning options (minimap2/MAFFT/TN93 settings, QC thresholds, etc.):

```bash
pixi run hcv-cluster run --help-advanced
```

To also save cluster network plots (per genotype, and per metric if `--distance both`):

```bash
pixi run hcv-cluster run -i samples.fasta --plot-network png --plot-hide-singletons
```

`--plot-network` accepts `png` (static image), `html` (interactive, opens in a browser and works offline), `svg` (editable vector image), `both` (PNG + HTML, retained for backward compatibility), or `all` (PNG + HTML + SVG). Per-genotype files are written alongside the other outputs as `by_genotype/<genotype>/network.*` (and `snp_network.*` for the SNP metric under `--distance both`). `--plot-hide-singletons` restricts plots to sequences that fall in a multi-member cluster.

Plot scope is independent of the file format:

```bash
# Keep the default per-genotype plots and also create one combined plot.
pixi run hcv-cluster run -i samples.fasta \
  --plot-network all \
  --plot-scope both \
  --plot-combined-layout by-genotype
```

`--plot-scope` accepts `per-genotype` (the default), `combined`, or `both`. A combined plot is a **presentation-only union** of the genotype networks: distances and clusters are still calculated separately within each genotype, and the workflow never creates cross-genotype links. `--plot-combined-layout packed` packs disconnected clusters together; `by-genotype` places those packed clusters in genotype-specific regions.

### Repeated FASTA IDs and mixed infections

The same sample ID may appear on several FASTA records, for example when a mixed infection yields more than one consensus sequence:

- **Identical sequences** under one ID are exact repeats; only the first is kept.
- **Distinct sequences** under one ID are renamed `ID__v1`, `ID__v2`, ... in input order, so every step keeps a unique key.
- Variants assigned **different genotypes** are all kept, each in its own genotype network.
- Variants sharing a **genotype** are reduced to one per sample, so a person never appears twice in one network. `--duplicate-selection region-coverage` (the default) keeps the variant with the best coverage of the clustering region, falling back to the most complete sequence (most unambiguous A/C/G/T bases) when coverage ties; `--duplicate-selection completeness` keeps the most complete sequence.

Cluster tables carry `base_sample_id` (the original ID) and `mixed_infection` (`true` when a sample had more than one distinct sequence). Metadata is joined on `base_sample_id`, so a single metadata row per person applies to every variant, and both fields can be used for plot encodings or hover. `sequence_variants.csv` records each repeated record's new name, genotype, completeness, region coverage, and whether it was kept or why it was dropped.

### Leaving samples out

`--exclude-samples` leaves samples out of a run, for example the residual samples in a lab's collection, or samples from another study:

```bash
hcv-cluster run -i all.fasta --metadata meta.csv --registry ~/registries/no_residuals --new-registry --label-prefix HCVX \
  --exclude-samples exclude.txt            # or: --exclude-samples H001,H002,H003
```

The argument is a file with one sample ID per line (a CSV with a `sample_id` column also works; blank lines and `#` comments are ignored) or IDs separated by commas. IDs are matched to the FASTA headers as written, after any subtype tag (`_1a`) is dropped. The run stops if none of the listed IDs is in the input. IDs in the list but not in the input are reported and ignored.

- The excluded samples are not genotyped, clustered or counted. They are listed in `sample_audit.csv` (failed at `input`, with the reason) and in `excluded_samples.csv`, and left out of the metadata tables and the report. The report says how many were left out, and ignores them in `--sequencing-status`.
- **Use a separate registry for such runs.** A registry for the full set would see the left-out samples as having disappeared and shrink or split its clusters. A registry is therefore marked as being for either full-set or exclusion runs, and refuses the other kind. The list itself may change between runs of the same registry (for example, as more residual samples are sequenced).
- Cluster labels from an exclusion registry are not comparable with labels from the full set. Give such a run its own label prefix as well (`--label-prefix HCVX`, labels read `HCVX-2612-001`) so the two schemes cannot be mistaken for each other. A prefix is letters, digits and underscores, and a registry keeps the prefix it was started with: a later run with a different one is refused, so the schemes cannot mix. The GUI has both in "Leave samples out, or use a different label prefix".

### Sample metadata and plot appearance

Supply an optional UTF-8 CSV keyed by the exact FASTA sample identifier:

```csv
sample_id,age,location,indigenous_status,injecting_status,subtype
sample_001,27,Prison A,yes,current,1a
sample_002,44,Prison B,no,former,1a
sample_003,68,Prison A,yes,never,3a
```

```bash
pixi run hcv-cluster run -i samples.fasta \
  --metadata sample_metadata.csv \
  --plot-network all \
  --plot-scope both \
  --plot-color-by location \
  --plot-symbol-by age_range \
  --plot-outline-by indigenous_status \
  --plot-center-by injecting_status \
  --plot-node-spacing expanded \
  --plot-hover-field subtype
```

`sample_id` is required, must be unique, and must match FASTA identifiers. All other columns are retained as arbitrary plotting metadata, so future fields do not require a schema change. Blank values and plotted samples without a metadata row appear as `(missing)`; rows that do not appear in the plotted results are reported. Duplicate/blank identifiers, malformed ages, invalid headers, and reserved clustering-output column names are rejected with an actionable error. Metadata changes presentation only and cannot change distances, links, or cluster membership. A normalized copy is saved as `metadata.csv` in the result directory for later GUI rendering.

When an `age` column is supplied, the workflow validates it as a non-negative whole number and derives the ordered `age_range` categories `0–30`, `31–60`, and `61+`. You may instead supply `age_range` directly; both ASCII forms (`0-30`, `31-60`) and en-dash forms are accepted and normalized. If both columns are present, they must agree.

Colour, shape, outline, and a small centre mark are independent channels and can be used simultaneously through `--plot-color-by`, `--plot-symbol-by`, `--plot-outline-by`, and `--plot-center-by`. The recommended epidemiological mapping is location by colour, `age_range` by shape, indigenous status by outline, and injecting status by centre mark. These channels retain a common node footprint and are easier to distinguish than small changes in node area. Node size remains available through the advanced `--plot-size-by` channel for numeric or intrinsically ordered data; for another categorical field, repeat `--plot-size-order VALUE` from smallest to largest. Shape, outline, and centre marks work best for small numbers of categories. Repeat `--plot-hover-field FIELD` to select several hover fields. Sample ID and cluster details are always included in interactive hover text, while static PNG/SVG files deliberately do not draw sample-name labels.

For a clearer publication view, repeat the same fixed network in up to four colour panels:

```bash
pixi run hcv-cluster run -i samples.fasta \
  --metadata sample_metadata.csv \
  --plot-network svg \
  --plot-scope combined \
  --plot-small-multiple-field location \
  --plot-small-multiple-field age_range \
  --plot-small-multiple-field injecting_status \
  --plot-small-multiple-field indigenous_status
```

Each small-multiple panel has identical node positions, so topology can be compared directly while colour carries only one meaning per panel. Small multiples cannot be combined with composite node-encoding flags. `--plot-node-spacing` accepts `compact`, `normal` (default), or `expanded`; it applies deterministic collision removal before components are packed.

### Cluster sizes by patient

Several sequences from one person (a re-test, a serial sample) are not evidence of transmission. If your metadata has a column identifying the person, name it with `--patient-column`:

```bash
pixi run hcv-cluster run -i samples.fasta --metadata metadata.csv --patient-column patient_id
```

`cluster_size` is then the number of distinct **patients**, so a cluster whose sequences all come from one person behaves like a singleton: it is not drawn as a cluster, gets no persistent label, and the sample audit says why. `clusters.csv` always reports `cluster_sequences`, `cluster_samples` and `cluster_patients` as well, with or without this option. `--sample-column` names a column identifying the physical sample (one patient can give several), so that `cluster_samples` counts distinct samples. A sample with no patient value counts as its own patient. Clustering itself is unchanged: sequences are still linked by distance, and only the counting differs.

### IAP model: relatedness from SNPs and time

`--iap-model` (or **Run IAP model** in the GUI) runs the IAP relatedness model and writes its results to `iap_pairs.csv`. It is calibrated for the full E1-E2 region (HVR1 included), so the run aborts at once with any other `--region` (including `e1-e2-nohvr1`) or with `--region-strategy max-usable`. It needs `--metadata` with a column of collection dates (`sample_collection_date` by default; name another with `--date-column`), written `d/m/yyyy`, `yyyy-mm-dd` or `d-Mon-yy` (e.g. `5-Mar-24`; a two-digit year of 69 or more is 19xx, otherwise 20xx):

```bash
pixi run hcv-cluster run -i samples.fasta --metadata metadata.csv --iap-model
```

| column | meaning |
| --- | --- |
| `seqid_1`, `seqid_2` | the two sequences |
| `raw_dist` | number of nucleotides that differ between them. Whole numbers unless ambiguity codes are counted by chance (see below) |
| `time_diff_years` | years between the two collection dates, e.g. 1/7/1995 to 1/12/1997 is 29 months = 2.416667 |
| `snp_rate` | `raw_dist / time_diff_years` (empty when both were collected on the same day) |
| `subtype` | the subtype both sequences belong to (e.g. `1a`) |
| `relatedness_index` | chance that two sequences from one transmission chain, collected this far apart, would differ at *more* sites than `raw_dist` (low = unlikely to be related); empty when the pair is more than about 22 years apart |
| `note` | why a value is empty: `too_far_apart` (no `relatedness_index`, the pair is more than about 22 years apart) or `same_day` (no `snp_rate`, the samples were collected on the same day); otherwise empty |

The index is `1 - CDF` of a negative binomial whose mean is `4.417 * years + 9.634` and whose variance is `10.383²` (parameters in `hcv_cluster/iap.py`). Same-day pairs get an index (the model expects about 9.6 differences at 0 years) but no `snp_rate`.

Three more columns say how far to trust a pair's count: `compared_sites` (sites where both sequences have a base or a code), `ambiguous_sites` (of those, sites where either carries an IUPAC ambiguity code) and `flags`.

**Ambiguity codes.** The model was fitted on majority-base calls (no ambiguity codes), so a site where either sequence carries a code is counted, by default, as the chance that the two differ if each takes one of its possible bases at random (R against A is 0.5). That is the expected difference between majority-base calls when the majority is unknown, and it matches how `--ambiguities average` treats them for TN93. `--iap-ambiguity skip` (**IAP ambiguity handling** in the GUI) ignores those sites instead, which hides differences wherever a sequence is mixed. Gaps and `N` are never compared. The model needs a whole number, so a fractional `raw_dist` is rounded to the nearest for `relatedness_index` only.

**Flags.** `low_coverage`: the pair compares under 95% of the sites of the most complete sequence in its subtype, so the count is low and the pair looks more related than it is. `noisy`: a sequence has 10 or more ambiguity codes in the region, as a mixed or poor sample does. Flagged pairs are kept, not removed: the flags are carried into `links.iap.csv` and `links.iap_information.csv`, and the run says how many of the model's links involve one. Removing them would discard links that a coverage correction would often keep, so filter on `flags` yourself if a stricter set is wanted.

Each subtype's table is written to `by_genotype/<subtype>/iap_pairs.csv`, and `iap_pairs.csv` in the results directory is all of them concatenated (in subtype order).

There is one row for every pair of sequences within a subtype, whatever their distance; pairs are never made across subtypes. Sequences without a collection date are left out (the number is reported). The time difference is whole calendar months over 12, with the day of the month added as a fraction of its month. `raw_dist` counts only sites where both sequences have a base, so, as in the clustering, **insertions, deletions and N positions add nothing to it**. The file grows with the square of the number of sequences in a subtype.

**IAP clusters, and how they compare with the main ones.** The model also gives a second, independent clustering. `--iap-min-index` (default 0.5; **IAP minimum relatedness index** in the GUI, `--iap_min_index` in Nextflow) links every pair of dated sequences within a subtype whose `relatedness_index` is at least that value, whatever its genetic distance, and the IAP clusters are the connected components of those links. Higher is stricter, and the value is the share of truly related pairs the cutoff gives up: 0.05 keeps about 95% of them, 0.5 about half. The main clusters (TN93, or SNP) are unchanged, and these files are added:

| file | contents |
| --- | --- |
| `clusters.iap.csv` | the IAP clusters, in the format of `clusters.csv` (all sequences; one with no collection date or no IAP link is a singleton). IDs look like `1a_IAP0001` so they cannot be mistaken for main ones (`1a_C0001`). With `--registry` they carry `cluster_label` too |
| `links.iap.csv` | every IAP link, with `raw_dist`, `time_diff_years`, `relatedness_index`, the main `distance` and `in_main` (`FALSE` for a pair only the model links) |
| `links.iap_information.csv` | every main link, plus `raw_dist`, `time_diff_years`, `relatedness_index`, `supported` (`TRUE`/`FALSE`) and `note`. A link the model cannot judge is `FALSE`, and `note` says why: `too_far_apart`, or `no_collection_date` when a sequence has no date |
| `clusters.comparison.csv` | one row per cluster of two or more sequences in either set (`set` = `main` or `iap`), saying how the other set sees its members: `identical` (`concordant` = `TRUE`), `contained` (all in one larger cluster of the other set), `split` (divided between clusters or left out) or `not_clustered_in_other`, with the `counterparts` (`id(shared sequences)`) and how many members are unclustered there |
| `by_genotype/<subtype>/iap_clusters.csv`, `iap_links.csv` | the same per subtype (what the network plots read) |

To find discordance, read `clusters.comparison.csv` for the clusters, `links.iap.csv` with `in_main = FALSE` for links only the model makes, and `links.iap_information.csv` with `supported = FALSE` for main links the model rejects. With `--distance both` the main side is TN93.

**How much the clusters depend on the cutoff.** `iap_sensitivity.csv` lists, for a fixed set of minimum indices (0.5, 0.25, 0.1, 0.05 and 0.01, plus the one this run used), a fixed threshold of 57 SNPs and the run's main clustering, how many nodes, links and clusters each gives, the largest cluster, and how many of the links involve a flagged pair. It is descriptive and built so that it cannot be used to tune the answer: the set of cutoffs is fixed in the code and cannot be changed, every run writes every row, no row is ranked or marked best, and nothing is tested. Choose the cutoff for a run beforehand, from what the clusters are for (a low value keeps nearly every truly related pair and gives larger clusters; a high one keeps the closest pairs for prioritising follow-up), and use the table to report how much the result depends on that choice, whatever it shows. Do not pick the cutoff that gives the clusters you expected after looking at it.

**Labels.** The IAP clusters have their own label track, `iap`, in the same `--registry`: its own membership, merges and splits, and its own label prefix (`--iap-label-prefix`, default `HCV_IAP`, so `HCV_IAP-2610-001`), which keeps its numbering independent of the main labels (`HCV-2610-001`). The track is tied to its minimum index and model parameters, so a different `--iap-min-index` is refused for that registry (use another registry, as for a different threshold). `cluster_labels.iap.csv` and `label_changes.iap.csv` report the IAP labels.

**Plots.** With `--plot-network`, the IAP clusters are plotted alongside the main ones as `iap_network.*` (overall and per subtype), and in the GUI **Clusters shown** switches the network between the main clusters and **IAP model**.

### Progress report

`hcv-report RUN_DIR` (or `pixi run hcv-report RUN_DIR`) writes `RUN_DIR/report.html`: an A4 summary for a regular update. It is a standalone command, run on demand against the output folder of a finished run; `hcv-cluster run --generate-report` (or the tick box in the GUI, or `generate_report = true` in your settings) runs it for you at the end of a run, and never off by surprise: it is off unless asked for. Open the HTML in any browser and click its **Save as PDF** button (it opens the browser's print window; choose "Save as PDF"), or let `--pdf` / `--generate-report` make the PDF directly where Chrome or Chromium is installed. It reads files the run already wrote (`sample_audit.csv`, `metadata.surviving_samples.csv`, `links.csv`, and where present `label_changes.csv` and `run_info.json`). It has two bands:

- **Sequence information:** the funnel (samples collected, sequenced, passed QC and genotyped, in a cluster; give `--sequencing-status CSV`, with columns `sample_id` and `status` (`sequenced`, `not_attempted`, `pending`), to count samples collected but never sequenced: the input FASTA decides what was sequenced, and the list only adds the samples it lists that are not in the FASTA, so it need not list every sample, and a subtype or repeat tag on its IDs (`_1a`, `_3a_TR2`) is dropped before matching; pass or fail is decided during clustering, so a sample with sequencing attempted, even an all-N consensus, belongs in the FASTA, and one marked `sequenced` that is not there is counted and named in a warning (the old words Pass, Borderline and Fail are read as `sequenced`); the GUI has an upload for it beside the report tick box); sequences by collection month (a column named `sample_collection_date`, `collection_date` or `DOC`, or one named with `--date-column`); and who is in the data, from metadata columns recognised by name: age bands with the median, sex (`sex` or `gender`), Indigenous status (`indigenous_status`, pooled to Aboriginal and/or Torres Strait Islander versus neither), injecting drug use in recency bins (`injecting_status`) and how diagnosed (`how_diagnosed` or `reason_for_test`), each with the share of the group found in a cluster. Missing values are shown as "Not recorded", and demographic groups under `--min-cell` sequences (default 5) are pooled. Each column has an option to name a differently titled column (`--injecting-column`, `--indigenous-column` and so on).
- **Cluster information:** cluster statistics; a by-location table with every location (a column named `location`, `site` or `setting`, or one named with `--location-column`), where a cluster counts at every location it includes; a map of the five largest clusters coloured by location and drawn without a browser, so it works in the container; cluster timelines (a row per mapped cluster, a dot per sequence by collection date); and a table of those clusters by persistent label, keyed a to e to match the map, with each cluster's first and last sample and a dot showing whether it is active (a sample in the last `--active-months`, default 6, counted back from the latest sample in the data).

The two time charts show the whole study, up to the last 36 months; older sequences are left off (the caption says how many) and clusters that continue earlier get an arrow. `--chart-months N` or `--chart-from YYYY-MM-DD` set the window. The map, timelines and table show the largest clusters of all time, even if inactive; `--active-only` limits them to active clusters.

**Page two: cluster networks (opt-in).** With `--network-page` (`--report-network-page` on `hcv-cluster run`, or the tick box in the GUI), and when the run has links, a second page draws every cluster of two or more sequences once, sized by its number of sequences and coloured by location, with its number beside it. Under the map is a heatmap with a row for each cluster (labelled like `HCV-2612-021 (21)`, the number being the one on the map), largest first, whose columns are the cluster's sequences, sites, first and last sample, the share of members who are male, ATSI, injected in the last 6 months and moved centre, and the median age. Shares are of the members with the answer recorded; a dash means none is. `--min-cluster-size N` (`--report-min-cluster-size` on `hcv-cluster run`, or the box in the GUI) leaves out clusters with fewer than N sequences. `--network-style panels` (`--report-network-style` on `hcv-cluster run`) gives four maps instead, coloured by location, age, sex and injecting drug use. No sample identifiers are drawn.

**Cluster reports.** `hcv-report RUN_DIR --cluster HCV-2611-001` (repeat `--cluster`, or use `--all-clusters`) writes `RUN_DIR/cluster_report.html`, one page per cluster, on its own: the progress report is not written again (`--pdf` adds a PDF). Each cluster stays on a single A4 page: the heatmap rows tighten for a large cluster and, if needed, the page shrinks to fit (down to half size, which holds a cluster of 60 or so). `--min-cluster-size 3` writes pages only for clusters of 3 or more sequences. Each page has a heatmap with a row for every sequence in order of collection date and a short, coloured cell for each of collection date, location, whether the person moved centre in the last 6 months and where they were before (`previous_centre`), age band, sex (M/F/U), ATSI (Aboriginal and/or Torres Strait Islander, Y/N), injecting drug use, how diagnosed and (when there is an earlier report to compare with) whether the sequence is new; a timeline with a row for each location; then a network of the cluster and a shaded "Sample similarity" matrix with a colour scale and no numbers (built from `iap_pairs.csv` when the IAP model ran; otherwise only the linked pairs are known and the rest are grey). The pages hold patient-level data and are marked **confidential**; nothing is suppressed. `--row-ids anonymous` (the default) labels the rows S01, S02... (meaningful only on that page), `--row-ids original` uses the sample IDs, which encode initials and date of birth, and `--no-row-ids` leaves the labels out.

**Since the last report.** The funnel shows the sequences added, the largest clusters show their change (`+2`, or NEW), new sequences are circled on the map and timelines, and the headline figures count new and grown clusters; clusters are matched by persistent label. The comparison is with the last report saved to the registry: `hcv-report RUN_DIR --registry DIR --save-snapshot` (or any run that saves its labels with `--generate-report`) stores what the report showed in the registry's `last_report.json`, and the next report with `--registry` compares with it, so no old output folder has to be kept or remembered. `--since PREV_RUN_DIR` compares with a particular earlier run folder instead.

The report reads the metadata the run itself used, through the `metadata.surviving_samples.csv` the run writes, so it needs no separate metadata argument and always matches the clustering. It shows counts only, with no sample identifiers. The heading and logo are the H2Seq ones, bundled with the package; `--title`, `--logo FILE` and `--no-logo` change them, `--report-date` sets the date on the page (default: today), `--out` writes it elsewhere and `--pdf` also writes a PDF (it needs Chrome or Chromium, found automatically or named in `HCV_CHROME`). Sections whose data are missing (no metadata, dates, locations or registry) are left out.

**Testing timelines.** `hcv-cluster report RUN_DIR --testing-timelines` (or `hcv-cluster run --testing-timelines`; `--cluster LABEL` for chosen clusters, `--min-cluster-size N`, `--row-ids`, `--pdf` as for the cluster reports) writes `RUN_DIR/testing_timelines.html`, a confidential page for each cluster showing when each person tested. One row per person, in the cluster report's order and with its anonymous labels, on one calendar axis: a **window** bar from the person's last negative test (or the documented treatment completion, counted as a negative) to the sequenced sample, with its length in days at the right (no earlier negative means no bar and no number), which bounds when the infection can have been acquired; a white open circle for every negative test; a light grey circle for each earlier infection (a positive test followed by a negative one); and a red circle for the sample. Positive tests after the last negative are not drawn. It needs the `positive_test_date`, `last_negative_date` and `previous_tests` (`date|result|test type;...`, oldest first) columns that the current `h2seq_metadata.py` writes from the REDCap export; people without them (residual samples) get a row with no window. The window is a bound, not an estimate of the date of infection.

### GUI

A Streamlit GUI wraps the same pipeline for users who prefer not to use the command line:

```bash
pixi run hcv-cluster-gui
```

This opens a browser tab where you can upload an input FASTA, set the common options (threshold, distance metric, region, threads), cache reference sequences, and browse/download the resulting cluster tables. It calls the same code as `hcv-cluster` — nothing is duplicated or reimplemented, so both stay in sync automatically.

The FASTA uploader has an optional metadata CSV uploader beside it. The GUI validates the metadata before the run and uses the same `--metadata` pipeline path as the CLI.

After a run, choose **All genotypes** or an individual genotype (and a metric, if `--distance both`) and click **View / update network**. The all-genotype view can either pack all disconnected clusters together or group them spatially by genotype. This toggle changes only the display: clustering remains genotype-stratified and there are no cross-genotype distance comparisons or links.

The displayed metadata can then be changed repeatedly without rerunning clustering. **Composite nodes** provides independent dropdowns for colour, shape, outline, centre mark, and optional advanced size. **Apply epidemiology view** maps location to fill colour, age range to shape, indigenous status to outline, and injecting status to a centre mark when those fields are available; **Reset to cluster view** restores the familiar cluster colours. **Small multiples** shows up to four copies of the same network at once, using identical positions and one colour-coded metadata field per panel. Additional fields can always be selected for hover.

The **Node spacing** selector offers compact, normal, and expanded collision-aware layouts. Positions are cached for the selected graph, layout, singleton setting, and spacing, so changing metadata does not make nodes jump around. Sample ID and cluster details always remain in hover. High-cardinality encodings produce readability warnings rather than silently changing the data.

Tick **Hide singletons** to restrict the plot (and its stats) to sequences in a multi-member cluster. **Show cluster ID labels** adds one text label beside each multi-member cluster (rather than one per node); singleton IDs are omitted to avoid clutter. These labels are retained as editable text in SVG exports and are repeated in each small-multiple panel. **Save image (PNG)** downloads a raster copy, while **Save editable vector (SVG)** downloads an Illustrator-editable vector containing paths and text rather than a flattened bitmap. Plotly's SVG grouping is preserved, although it is not a hand-authored Illustrator layer hierarchy. Sample names remain hover-only and are therefore not printed as labels in either static format. Use the **Exit** button in the sidebar to shut the server down cleanly from the browser instead of returning to the terminal.

---

## Running with Nextflow

The same pipeline runs as a Nextflow workflow, for servers, HPC clusters, or embedding in a larger pipeline. Nextflow only wires files together: every scientific decision (thresholds, regions, supported subtypes, sample bookkeeping) is made by the same Python code that `hcv-cluster run` uses, so the two give identical tables. `tests/test_nextflow_parity.py` checks this (`pixi run -e nf test`).

```bash
# Local, tools from the pixi environment
pixi run -e nf nextflow run main.nf --input samples.fasta --outdir results

# In a container built from pixi.lock (identical tool versions)
docker build -t hcv-cluster .
nextflow run main.nf -profile docker --input samples.fasta --outdir results

# Quick check that an installation works (uses a small synthetic data set)
nextflow run main.nf -profile test,docker --outdir test_results
```

Parameters mirror the CLI flags with underscores (`--distance both`, `--region core-e2`, `--min_coverage 0.8`, `--genotype 1a`, `--registry label_registry --update_registry true`); see `nextflow.config` for the full list. Reference records ship in `hcv_cluster/data/genbank`, so no network access is needed. Use `-resume` to skip steps whose inputs have not changed, and `--reuse_alignments <previous outdir>` to re-align only new or changed sequences (the same behaviour as `--reuse-alignments` on the CLI). Profiles: `standard` (tools on `PATH`), `docker`, `singularity`, `slurm`.

The IAP model input is `--iap_model true` (with `--metadata`, and `--date_column` if your dates are not in `sample_collection_date`, and `--iap_min_index`). Network plots use the same options as the CLI with underscores: `--plot_network html --plot_scope both --plot_color_by location`, where the colour field is a column of your `--metadata` CSV. Interactive HTML works everywhere, including the container; PNG and SVG additionally need a local Chrome, which the container does not include, so they are skipped there with a warning.

Releases and versioning are described in [docs/RELEASING.md](docs/RELEASING.md) and [CHANGELOG.md](CHANGELOG.md).

To use the clustering inside another Nextflow pipeline, include the workflow rather than running `main.nf` (a complete example is in `examples/embed/`; also load `conf/hcv_cluster.config` for the parameter defaults):

```groovy
include { HCV_CLUSTER } from './hcv-cluster/workflows/hcv_cluster.nf'
HCV_CLUSTER(fasta_channel, metadata_channel)   // metadata: a CSV, or assets/NO_FILE
```

The stages are also available as `pixi run python -m hcv_cluster.stages <stage>` (or the `hcv-stage` command in a pip install) (`resolve-ids`, `plan-genotypes`, `select-variants`, `cluster`, `merge`, `label`, `audit`, `plot`, `iap-check`, `iap-pairs`, `iap-merge`, `iap-support`), alongside `python -m hcv_cluster.genotyping` and `python -m hcv_cluster.prep prep-align`, for running steps by hand or from another workflow engine.

**Persistent labels in a workflow.** A process cannot modify its input directory, so the `LABEL` step reads the registry and, only with `--update_registry true`, publishes the updated files back to the `--registry` directory. Run labelling-enabled pipelines one at a time against a given registry. The platform that launches runs is responsible for serialising them and for keeping the registry directory backed up.

**Environments.** `pixi.toml` pins the scientific tools once, in the `core` feature, and three environments share that pin: `default` (development, tests, GUI), `nf` (adds Nextflow) and `pipeline` (only what the container installs). Bump tool versions deliberately, then re-check results; do not let re-locking move them. TN93 1.1 adds exact speed-ups for large data sets that give identical links to the default mode (checked on 3,000 sequences); enable them with `--extra-tn93-args "-S"` (or `--extra_tn93_args '-S'` in Nextflow).

---

## Region expressions

The `-r/--region` argument accepts a flexible expression describing which part of the genome to extract and align. The default `e1-e2` retains full E1 and E2, including HVR1. Use `e1-e2-nohvr1` to retain all of E1 and E2 except the first 81 nt of E2. The E1–E2 threshold of 0.045 is a deliberately inclusive project choice (more sequences link, so clusters are larger and more numerous than at 0.03) rather than a cutoff validated for this exact full-length region; sensitivity analysis remains recommended.

**Individual regions** (in genome order):

| Name | Description |
|------|-------------|
| `core` | Core/capsid protein |
| `e1` | Envelope glycoprotein 1 |
| `e2` | Envelope glycoprotein 2 |
| `p7` | Ion channel |
| `ns2` | NS2 protease |
| `ns3` | NS3 helicase/protease |
| `ns4a` | NS4A cofactor |
| `ns4b` | NS4B membrane protein |
| `ns5a` | NS5A replication complex |
| `ns5b` | NS5B RNA-dependent RNA polymerase |

**Named HVR1 variants** (each is its own top-level region name):

| Name | Description | Default threshold |
|------|-------------|-------------------|
| `e1-e2` | E1 through E2, **HVR1 included** — the default region | 0.045 (provisional) |
| `e1-e2-nohvr1` | E1 through E2, **HVR1 masked** | 0.03 (provisional) |
| `core-e2-nohvr1` | Core through E2, **HVR1 masked** | 0.03 |
| `core-e2` | Core through E2, **HVR1 included**, contiguous | 0.045 |

**Named presets:**

| Preset | Equivalent | Description |
|--------|-----------|-------------|
| `structural` | `core-e2-nohvr1` | Core through end of E2, HVR1 masked |
| `envelope` | `e1-e2` | Both envelope glycoproteins (default region) |
| `nonstructural` | `ns2-ns5b` | NS2 through NS5B |
| `cds` | — | Whole coding sequence (polyprotein) |

**Range syntax** — `first-last` selects all regions from `first` through `last` (inclusive):

```
e1-e2          E1 + E2
ns3-ns5b       NS3 through NS5B
core-ns5b      Entire polyprotein by region boundaries
```

**Union syntax** — `a+b` includes both expressions independently:

```
core-e2-nohvr1+ns3        Default structural region plus NS3
e1-e2+ns5a                Envelope glycoproteins plus NS5A
core-e2-nohvr1+ns3+ns5b   Three separate segments
```

Ranges and unions can be combined. Overlapping or adjacent segments are merged automatically.

---

## Outputs

```
results/
  genotypes.csv                         genotype assignment for every input sequence
  genotype_fastas/
    hcv_1a.fasta                        raw sequences for each detected passing genotype
    hcv_3a.fasta
  by_genotype/
    1a/
      prep.clustering.fasta             aligned, region-trimmed sequences (input to distance step)
      prep.aligned.fasta                full reference-anchored alignment including reference
      prep.aligned.fasta.meta.json      input fingerprints enabling --reuse-alignments
      prep.qc.csv                       per-sequence QC metrics (coverage, N-fraction, pass/fail)
      tn93.csv                          pairwise TN93 distances (if --distance tn93 or both)
      snp.csv                           pairwise SNP distances + snp_count (if --distance snp or both)
      links.csv                         pairs within threshold (primary metric)
      clusters.csv                      cluster membership for this genotype
      snp_links.csv                     SNP-based pairs (if --distance both)
      snp_clusters.csv                  SNP-based clusters (if --distance both)
      iap_pairs.csv                     this subtype's IAP pairs (if --iap-model)
      iap_clusters.csv, iap_links.csv   this subtype's IAP clusters and links (if --iap-model)
    3a/
      ...
  sample_audit.csv                      one row per input FASTA record: overall pass/fail, the stage that excluded it, and why
  metadata.all_samples.csv              pipeline columns (genotype, status, cluster) + your metadata, every analysed sequence
  metadata.surviving_samples.csv        the same, surviving sequences only
  surviving_samples.fasta               original sequences of survivors; headers suffixed |genotype|cluster_id
  clusters.csv                          merged cluster table, all genotypes, genotype-qualified IDs (+ cluster_label with --registry)
  cluster_labels.csv                    labels present in this run (with --registry)
  label_changes.csv                     labels created, merged or split by this run (with --registry)
  iap_pairs.csv                         SNPs, years apart and SNPs/year for every dated pair within a subtype, all subtypes (with --iap-model)
  clusters.iap.csv, links.iap.csv       IAP-only clusters and links (with --iap-model)
  links.iap_information.csv             links.csv plus relatedness_index and supported (with --iap-model)
  clusters.comparison.csv               main against IAP clusters: identical, contained, split, absent (with --iap-model)
  cluster_labels.iap.csv                IAP labels present in this run (with --iap-model and --registry)
  sequence_variants.csv                 repeated FASTA IDs: renames and keep/drop decisions (only if present)
  input.variants_resolved.fasta         input with repeated IDs resolved (only if present)
  clusters.snp.csv                      merged SNP clusters (if --distance both)
  links.csv                             merged edge list, all genotypes (source, target, distance)
  links.snp.csv                         merged SNP edge list, with snp_count (if --distance both)
```

Cluster IDs in `clusters.csv` are genotype-qualified (e.g. `1a_C0001`, `3a_C0001`) so per-genotype component numbers remain unique after merging. `links.csv` is a plain concatenation of every genotype's edges — sample IDs already match `clusters.csv` directly, since distances are never computed across genotypes (see below), so there's nothing to merge conflict on.

### Persistent cluster labels

Run-local IDs such as `1a_C0001` are renumbered whenever samples are added. For labels that survive between runs (and can anchor reports), point every run at a registry directory:

```bash
pixi run hcv-cluster run -i samples.fasta -o results --registry label_registry --new-registry   # --new-registry on the first run only
```

Network plots and the GUI name clusters by their persistent label (singletons and `UNASSIGNED` clusters keep their run-local ID).

#### Lab settings and registry safety

A registry is only useful if every run uses the same one, so a lab can set it once. `pixi run hcv-init` (or `hcv-cluster init`) asks a few questions (Enter accepts the answer shown in brackets, which for the registry is `~/.hcv-cluster/label_registry`; typing `browse` at that question opens a folder picker and `none` means no registry; folders that do not exist are created) and writes `~/.hcv-cluster/config.toml` (or the file named in `HCV_CLUSTER_CONFIG`); it can also be written by hand:

```toml
registry = "/shared/hcv/cluster_registry"   # the one registry for real runs
generate_report = true                      # the GUI's "Generate the report" box starts ticked (and `hcv-cluster run` writes it unless --no-generate-report)
threads = 12                                # MAFFT threads
```

With a registry in the settings (or `--registry DIR`), `hcv-cluster run` uses it and saves to it by default (`--no-update-registry` for an exploratory run, `--no-registry` to ignore it). The GUI reads the same file: its run tab shows the registry location, a tick box to save this run's labels (untick it for a test, so the registry is read but not changed) and one to run without a registry, and it cannot start a run until the location is right; "Save this as my default registry location" writes the settings file. The registry location is never guessed:

- a missing or empty folder is an error unless the run says it is the first (`--new-registry`, or the tick box in the GUI), so a mistyped path or an unmounted drive cannot quietly start a second registry whose labels restart at 001;
- a folder that holds other files, or whose registry files are missing or damaged, is refused, and registry files are never written among other files;
- a run that contains fewer than half of the samples the registry already labels is refused when it would save (`--allow-registry-mismatch` overrides), because it is probably the wrong data or the wrong registry; an unsaved run only warns;
- every save first copies the registry to `backups/<run id>/` inside it (the newest 20 are kept), so a bad run can be undone by copying the files back.

With `--no-update-registry` the registry is only read: known clusters show their saved label, and clusters that would be newly named show `UNASSIGNED`. Use that for exploratory runs; only commit runs you want reports to be based on.

Labels look like `HCV-2608-001`: the prefix (`--label-prefix`), the **year and month the label was created** (YYMM — *not* when the outbreak began or samples were collected), and a counter within that month. Rules:

- A cluster keeps its label as it grows, even though its run-local ID changes.
- Singletons are never labelled; a sequence gets a label only once it is within threshold of another sequence.
- If clusters join, the **oldest** label survives and the others are retired with `merged_into` recorded.
- If a cluster falls apart (samples removed, QC changed), the largest piece keeps the label and the other pieces get new labels with `split_from` recorded.
- Labels are only valid for the clustering that created them. The registry records the metric, region and threshold, and refuses a run that uses different ones — use a separate registry directory for a different definition.
- Samples are tracked by FASTA ID (original ID for mixed-infection variants) and genotype. Samples missing from a later run keep their membership.

Registry files (plain CSV, which diff well; but see below): `labels.csv`, `membership.csv`, `events.csv` (append-only history of every create/join/merge/split), `runs.csv`, `tracks.csv`. Registries contain sample IDs, so give them the same access controls as the input data, and keep them out of any shared or public git repository if the IDs identify people. The registry tracks the primary distance metric (TN93 unless `--distance snp`). Other clustering methods can be tracked as separate *tracks* in the same registry, sharing one label numbering, through `hcv_cluster_labels.assign_labels`.

### Sample audit

`sample_audit.csv` accounts for every record in the input FASTA, so a missing sample can always be traced. Each row has `overall_status` (`pass`/`fail`), `failed_stage` and `overall_reason`, followed by a `<stage>_status` / `<stage>_reason` pair for each stage, in the order a sequence meets them:

| Stage | Fails when |
|---|---|
| `input` | exact repeat of an earlier record with the same FASTA ID (the first copy is analysed), or a sample listed in `--exclude-samples` |
| `genotyping` | no panel alignment, or callable query coverage / identity below `--min-query-coverage` / `--min-identity` |
| `subtype` | subtype excluded by `--genotype`, or no reference genome configured for it |
| `genotype_validation` | the k-mer check finds the sequence closer to a different subtype than the one assigned (only that sample is excluded; a mismatching `genotype=` header tag is still a hard error) |
| `region_qc` | clustering-region coverage below `--min-coverage` |
| `variant_selection` | a different same-genotype variant of the same sample was kept (only variants that passed `region_qc` compete; see repeated FASTA IDs) |
| `clustering` | survivor missing from the cluster table (should not happen) |

A failed stage sets every later stage to `not_run`. Singletons count as survivors: they passed every stage and simply have no sequence within the threshold. The audit is also written when a run stops early (e.g. nothing passes genotyping). The input metadata is split into `metadata.all_samples.csv` and `metadata.surviving_samples.csv`; `metadata.csv` remains the normalized copy of the file you supplied, which the GUI reloads.

### MicrobeTrace

The top-level `clusters.csv` (nodes) and `links.csv` (edges) can be dragged into MicrobeTrace together for a single network spanning all genotypes — color nodes by the `genotype` column to keep each genotype's disconnected components visually distinct. Per-genotype `by_genotype/<gt>/clusters.csv` + `by_genotype/<gt>/links.csv` work the same way if you only want one genotype's network. Swap in `clusters.snp.csv`/`links.snp.csv` (or the per-genotype `snp_clusters.csv`/`snp_links.csv`) for the SNP-based network when `--distance both`.

---

## Why sequences are stratified by genotype

Distances and clusters are computed **separately for each genotype**. Mixing genotypes before distance calculation produces biologically meaningless results. See [`docs/subtype_stratification.md`](docs/subtype_stratification.md) for a full explanation.

---

## Advanced: stage-by-stage commands

The `hcv_cluster.workflow` module (the `hcv-workflow` command in a pip install) exposes each pipeline stage independently for debugging or custom pipelines.

**Assign genotypes:**

```bash
pixi run python -m hcv_cluster.workflow genotype \
  --input samples.fasta \
  --output-csv results/genotypes.csv \
  --outdir results
```

Competitive genotyping uses minimap2's `asm20` preset so divergent envelope-region
sequence remains detectable. Query coverage is calculated over callable (non-`N`)
bases after combining compatible, non-overlapping, collinear segments to the same
reference; leading, trailing, and internal `N` padding therefore does not lower the
coverage fraction. Segments on different strands, overlapping query spans,
rearranged target spans, or strongly discordant query/target gaps are not combined.

Genotype assignment uses the highest-scoring reference. Coverage QC then uses the
broadest compatible passing alignment to a reference of that winning genotype,
recorded in `coverage_ref`. Identity QC uses minimap2's gap-compressed divergence
(`de`) so a long absent genome block counts as one gap event rather than thousands
of nucleotide mismatches; `block_identity` retains the conventional PAF
matches/alignment-block value for audit. `genotypes.csv` also records the old
whole-query coordinate-span coverage as `query_span_coverage`, the number of
combined segments in `alignment_segment_count`, and the input sequence's
`non_n_bases` and `non_n_fraction`.

**Prepare a genotype-specific clustering FASTA:**

```bash
pixi run python -m hcv_cluster.workflow prep \
  --input samples.fasta \
  --genotype 1a \
  --out-prefix results/hcv_1a
```

**Pre-cache reference records:**

```bash
pixi run python -m hcv_cluster.workflow prep-refs --genotype all
```

**Run TN93 on an aligned FASTA:**

```bash
pixi run python -m hcv_cluster.workflow tn93 \
  --input results/hcv_1a.clustering.fasta \
  --output results/tn93.csv \
  --tn93-threshold 1.0
```

**Create linked pairs from a distance table:**

```bash
pixi run python -m hcv_cluster.workflow link \
  --distances results/tn93.csv \
  --output results/links.csv \
  --threshold 0.03
```

**Build clusters from linked pairs:**

```bash
pixi run python -m hcv_cluster.workflow cluster \
  --links results/links.csv \
  --nodes-fasta results/hcv_1a.clustering.fasta \
  --output results/clusters.csv
```

---

## Code layout

```
hcv_cluster/            the Python package (also pip-installable: pyproject.toml)
  cli.py                hcv-cluster run / refs         (python -m hcv_cluster)
  stages.py             file-in/file-out stages shared by the CLI and Nextflow
  genotyping.py         minimap2 subtype assignment
  prep.py               MAFFT alignment and region extraction
  methods.py            region thresholds, SNP distance
  iap.py iap_support.py the IAP model: pairwise table and relatedness index; supported links and clusters
  plotting.py           network plots (CLI flags and the plot stage)
  report.py             the standalone HTML progress report (hcv-report)
  variants.py audit.py labels.py metadata.py viz.py gui.py workflow.py
  data/                 genotype panel, ICTV table, bundled GenBank references
streamlit_app.py        GUI entry point
main.nf workflows/ modules/ conf/ nextflow.config Dockerfile    the Nextflow workflow
```

## Tests

```bash
pixi run test            # unit and stage-chain tests
pixi run -e nf test      # also runs the CLI-vs-Nextflow parity test
```
