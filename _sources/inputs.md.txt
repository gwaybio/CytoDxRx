# Inputs and outputs

This page is the input contract.
CytoDxRx requires these inputs rather than processing raw data itself.

## Inputs

### Well-level profiles

One table of well-level profiles, with one row per well per plate, un-normalized, after cell quality control.
The table can be split into one file per plate or pooled into one file, as Parquet (`.parquet`) or CSV (`.csv`, `.csv.gz`).

| Column             | Meaning                                               |
| ------------------ | ----------------------------------------------------- |
| `Metadata_Plate`   | the plate barcode                                     |
| `Metadata_Well`    | the well name, such as `A01` or `P24`                 |
| other `Metadata_*` | kept as they are                                      |
| everything else    | numeric features, which keep their CellProfiler names |

### Platemaps

A platemap says what is in each well.
A barcode-to-platemap table links each plate to its platemap.
A **plate layout** is a set of plates that share the same arrangement: every well has the same role and the same compound.
Plate layouts are found from these contents, so platemaps with different names can give one plate layout.
A compound is known by its identifier alone; CytoDxRx does not read doses, so wells with one compound at several doses count as the same compound.

A platemap needs a well column and a compound identifier column.
A solvent column is optional.
The column names are parameters.
A platemap may also have a role column that sets each well's role explicitly.
In CSV files only a blank cell is missing: text such as `NA` is read as a value.
Platemap names in the barcode table may omit the `.csv` extension.
`control_values` uses exact, case-sensitive matching (so `DMSO` does not match `dmso`).
Plate names are used as given, so they must match the profiles exactly.

### Plate format

The number of rows and columns of the plate, for example 8 by 12 (96 wells) or 16 by 24 (384 wells).
Well names have a row letter and a column number, as in `A01`.

### Optional inputs

- A cell count per well, which enables the cell-density correction.
- Labels for validation, for example a mechanism of action for each compound.

### The experiment file

A small YAML file says where the inputs are and how to read them; paths are relative to the file:

```yaml
cytodxrx_experiment: 1
plate_format: 384                  # or [16, 24]
barcode_file: barcode_platemap.csv
platemap_dir: platemaps
barcode_columns: {plate: Plate_Barcode, platemap: File_Name}
platemap_columns:
  well: Well_Position
  compound: Batch_Id
  solvent: Solvent                 # optional
  role: null                       # optional
  control_values: []               # optional, such as [DMSO]
label_column: null                 # optional, a platemap column such as Pathway
profiles: profiles/*.parquet       # needed by discover: a file, a list or a glob
cell_count_column: null            # optional, a column of the profiles
cell_count_adjustment: none        # optional: none (default), technical or observed
biology_columns: [cell_type]       # optional, platemap columns that are biology
```

Unknown keys are an error, so a typo cannot silently change a run.
`biology_columns` names the platemap columns that hold biology of interest besides the compound, such as a cell type; CytoDxRx never corrects a technical artifact that sits at the same positions as that biology (see [technical artifacts](artifacts.md)).
Leave it out to let `inspect` infer it from the columns that differ among the control wells, or write `[]` for none.
`cytodxrx inspect experiment.yaml` reads only the platemaps and writes `inspection.json`.

## The design table

CytoDxRx builds one table from the platemaps, with one row per well of every plate.
Every well has exactly one role:

| Role       | Meaning                                                                                                    |
| ---------- | ---------------------------------------------------------------------------------------------------------- |
| `compound` | the well has a compound                                                                                    |
| `control`  | the well has no compound but has a solvent, or its compound is a control value, or the role column says so |
| `empty`    | the well has neither                                                                                       |

If the platemap has a role column, it decides.
Otherwise the role follows from the compound and solvent columns:
a well with a compound is a `compound` well, unless the compound column holds a control value such as `DMSO`, which marks a `control`;
a well with no compound is a `control` if it has a solvent and `empty` if it has not.
Some platemaps list the vehicle as a treatment and have no solvent column, so the control values are a parameter.
Without a solvent column, a well with no compound cannot be told from an empty well and is `empty`.
Mark the controls with a control value or with the role column.
A well that a platemap does not list is `empty`, so a platemap of the interior wells of a plate is fine.
Platemaps that contradict themselves, for example a control well with a compound, are an error that names the wells.

## Recommended feature hygiene before CytoDxRx

CytoDxRx fits corrections across a **multi-plate, multi-layout** screen, so every plate in `experiment.yaml` should share the same feature columns.
Before running `cytodxrx discover`, apply a lightweight hygiene filter **once across all plates concatenated** (not independently per plate), for example with `pycytominer.feature_select`:

- `drop_na_columns`: remove columns with missing values;
- `blocklist`: remove pycytominer's precompiled list of noisy CellProfiler features (`blocklist_features.txt`);
- `frequency_threshold`: remove near-constant features that would otherwise produce zero-MAD or unstable plate scales.

Defer statistical feature selection (`variance_threshold`, `correlation_threshold`) until **after** CytoDxRx and plate normalization so plate gradients do not inflate variance or induce spurious feature-feature correlations.
Non-morphology columns (such as pixel coordinates, object numbers, or parent IDs) should be prefixed with `Metadata_`, dropped upstream, or excluded directly in `experiment.yaml` via `features` / `exclude_features` (glob patterns such as `["*_Location_*", "*_AreaShape_Center_*", "*ObjectNumber"]`) so CytoDxRx leaves them untouched during both `discover` and `apply`.
Keep well cell counts prefixed as `Metadata_Cell_Count` so `feature_select` preserves them.

## Outputs

- **Correction tables** (`.parquet`), keyed on plate and well: one shift per well and feature, in original units.
- **Corrected profiles**, in the original units.
  `cytodxrx apply` writes a `<output>.provenance.json` sidecar alongside the output (recording the plan checksum, `run_id`, and applied tables); the Python API returns the provenance record so callers can write it with `write_provenance` or `publish_with_provenance`.
- **The correction plan file**, which records what was found and what a person approved.
- **A report** for the person who reviews the correction plan.
