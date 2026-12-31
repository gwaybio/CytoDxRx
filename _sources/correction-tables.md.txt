# Correction tables

`cytodxrx discover` writes one correction table for each artifact it fitted, in its run folder, `<output-dir>/<run_id>/corrections/<artifact>.parquet`.
A table holds the shift of every well and feature: the constant that `apply` **adds** to that feature, in its original units, in every row of that well (the well's median or each of its cells).

| Column                                 | Holds                                                       |
| -------------------------------------- | ----------------------------------------------------------- |
| `Metadata_Plate`                       | the plate, as in the profiles                               |
| `Metadata_Well`                        | the well, in canonical form such as `A01`                   |
| `Metadata_cytodxrx_run_id`             | the `discover` run that fitted the table                    |
| `Metadata_cytodxrx_technical_artifact` | the artifact it corrects, such as `tilt`                    |
| one column per corrected feature       | the shift, float32, named as the feature is in the profiles |

Every column that does not start with `Metadata_` is a feature.
A feature that is not a column of a table is not shifted by it: it was left out of the fit, such as a feature with a missing value.
Each table has one row per well of the profiles; an empty well has a shift of 0.

The parquet file also carries a record under the key `cytodxrx_correction_table` of its metadata:

```json
{"format_version": 1, "software_version": "0.1.0", "run_id": "20261217T153045Z-1a2b3c4d",
 "technical_artifact": "tilt", "units": "original", "operation": "add"}
```

`read_correction_table` refuses a file without that record, of another format version, or whose record and rows name different runs or artifacts.
`apply` also checks that each approved table comes from the plan's run and is of the entry's artifact, besides its checksum.

## Shifts as covariates

A table can be used instead of applied: the shift of a well is how much CytoDxRx estimates its position moved it.
`stack_correction_tables` stacks the tables of several artifacts or runs into one, with every feature of any table and 0 where a table does not shift a feature:

```python
import glob

from cytodxrx.correction_table import read_correction_table, stack_correction_tables

tables = [
    read_correction_table(path) for path in glob.glob("out/*/corrections/*.parquet")
]
shifts = stack_correction_tables(tables)

# the tilt shift of every well, to join on the profiles by plate and well
tilt = shifts[shifts["Metadata_cytodxrx_technical_artifact"] == "tilt"]
```

## Versions

`format_version` is the version of this format.
A change that an older CytoDxRx could not read raises it by one.
