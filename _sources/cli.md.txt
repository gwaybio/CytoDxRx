# Command line

`cytodxrx` is a thin command-line wrapper over the library, with one subcommand per step.

```bash
cytodxrx --version
```

## `inspect`

Read only the platemaps named in an experiment file, grade every position effect, and write `inspection.json`.

```bash
cytodxrx inspect experiment.yaml [--output PATH]
```

- `--output PATH`: where to write the JSON summary (default: `inspection.json` next to `experiment.yaml`).

## `discover`

Test the well-level profiles for each artifact, fit corrections, and write a new run folder `<output-dir>/<run_id>/` containing `correction_plan.yaml`, `corrections/*.parquet`, `inspection.json`, and `report.html`.

```bash
cytodxrx discover experiment.yaml [--output-dir DIR] [--include ARTIFACT]... [--exclude ARTIFACT]...
```

- `--output-dir DIR`: parent folder for run directories (default: `cytodxrx/` next to `experiment.yaml`).
- `--include ARTIFACT`: propose an identifiable correction even if its detection test does not find it (repeatable; e.g. `--include tilt`).
- `--exclude ARTIFACT`: skip testing and fitting this correction (repeatable; e.g. `--exclude cell_count`).

Valid artifact names are `control_column_offset`, `control_interior_offset`, `cell_count`, and `tilt`.

## `apply`

Verify a reviewed correction plan and its table checksums, then add the approved corrections to well-level or single-cell profiles.

```bash
cytodxrx apply correction_plan.yaml PROFILES [PROFILES ...] --output PATH
```

- `PROFILES`: one or more `.parquet`, `.csv`, or `.csv.gz` profile files.
- `--output PATH`: required destination (`.parquet`, `.csv`, or `.csv.gz`). Must not overwrite any input file.
  When a single `.parquet` input is written to a `.parquet` output, rows are processed in batches so files larger than memory work.
- Writes `<output>.provenance.json` next to `--output`, recording the plan path, plan SHA-256, `run_id`, software versions, applied tables, and row count.
