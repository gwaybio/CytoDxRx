# Single cells and large files

Every correction is a constant per well and feature, so the same constants apply to every cell of a well.
After `apply`, the median of a well's corrected cells equals its corrected well profile.

`cytodxrx apply` takes single-cell profiles the same way as well profiles: any table keyed on `Metadata_Plate` and `Metadata_Well`.
Fit the corrections on well-level profiles (`discover`), then apply the plan to the cells.

When the input and the output are both one parquet file, `apply` reads and writes it in batches of 100,000 rows, so a single-cell file larger than memory can be corrected:

```bash
# the plan of the newest run in out/ (run folders sort by time)
plan=$(ls out/*/correction_plan.yaml | tail -n 1)
cytodxrx apply "$plan" cells.parquet --output cells_corrected.parquet
```

From Python, `cytodxrx.plan.apply.apply_correction_plan_to_parquet` does the same with a chosen batch size.
The output keeps every column and its type; only the corrected features change.
A cell whose plate and well have no correction (a well that was not in the well-level profiles) is an error, so cells are never left uncorrected silently.
