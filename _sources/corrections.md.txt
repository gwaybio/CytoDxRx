# Corrections

CytoDxRx corrects four technical artifacts, always in this order:

| Order | Technical artifact        | Units        | What the correction does                                                                                                                                                   |
| ----- | ------------------------- | ------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| 1     | `control_column_offset`   | original     | maps the controls of each control column onto the plate's pooled controls of the same kind of cells, keeping ranks                                                         |
| 2     | `control_interior_offset` | original     | moves the outer wells of each plate by its offset from the same control on the same kind of cells among the plate's compounds, shrunk toward the experiment's other plates |
| 3     | `cell_count`              | plate-scaled | removes one slope per feature against the log cell count, fitted on the control wells; off by default                                                                      |
| 4     | `tilt`                    | plate-scaled | removes a shared row-plus-column map scaled by one amplitude per plate layout, shrunk toward the others                                                                    |

A correction is proposed only when its test finds the artifact and the design can separate it from biology ([identifiability](artifacts.md)).
The control-to-interior offset, for example, can be separated only when controls also sit in the compound columns; when the controls sit only in their own columns, mapping them onto the compounds could remove the difference between compound and vehicle, so it is not proposed (pccma's mapping onto the compounds is an option, `reference: compounds`, that rests on the assumption that most compounds do nothing).
Two safeguards keep biology out, and they are separate:

- **The design gate** (inspect): a correction is proposed only when the design can separate it from biology.
- **Fitting within kinds**: each correction compares only wells of the same kind of cells (from the `biology_columns` of the experiment file) and, for controls, of the same control. The control-column offset matches within control and kind; the control-to-interior offset compares the same control on the same kind, plate by plate, and shrinks each plate's offset toward the experiment's other plates (not a layout's, which are often only two), so that the noise of a few interior controls moves a plate less; the cell-count slope is fitted within plate, column, control and kind; the technical count map is one map fitted over all wells after their log counts are centered within plate, kind and control (so a kind or control that sits at its own positions does not shape it); the tilt's compound profiles are formed per kind, never averaging two kinds, and centered within layout (or plate) and kind before one map is fitted and tested.

The one exception is the pccma option of the control-to-interior offset, `reference: compounds`, which maps the outer columns onto all compound wells of a layout, whatever their kind; it assumes that most compounds do nothing and that the kinds of cells do not differ, and discover never uses it.
The two control-column offsets are fitted plate by plate (`reference: compounds`: layout by layout), so they are graded on each platemap alone.

Every correction is a constant per well and feature that is added to the profiles, in their original units.
The plate-scaled corrections work on values centered on each plate's control median and divided by 1.4826 times the control MAD, with one scale fitted after the two control-column corrections; their shifts are multiplied back by that scale.
Features that do not vary in the controls of every plate are left out of the plate-scaled corrections, and features with a value that is not finite are left out of all of them.

The methods follow the pccma neuroblastoma pipeline (steps E3a, E3 and 7), and CytoDxRx reproduces its correction tables.
The tilt can also be fitted the way the cardiac fibrosis screen fitted it: least squares with a winsorized refit, one least-squares amplitude, replicates averaged per plate layout and well, compound wells with at least 50 cells, and the full map applied to control wells (see `cytodxrx.corrections.tilt`).
With those options CytoDxRx reproduces that screen's fit from its well medians.
It does not implement the fit of the cardiac validation plates, which adds one effect per group of wells and a ridge penalty for designs where each compound sits on one plate.

Two tests check both reproductions on the original data when it is available (`uv run pytest -m equivalence`, with `CYTODXRX_PCCMA_DIR` and `CYTODXRX_CARDIAC_DIR` set); without the data they are skipped.

## The cell count is off by default

A compound well's cell count is partly technical (plating, position) and partly the compound's own effect, such as toxicity or slowed growth, which is biology.
Adjusting for it can remove that biology, so `discover` tests for the effect and reports it, but fits nothing unless the experiment file sets `cell_count_adjustment`:

| `cell_count_adjustment` | What is adjusted                                                                                                                           | Flaw                                                                                                                       |
| ----------------------- | ------------------------------------------------------------------------------------------------------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------- |
| `none` (default)        | nothing; the effect is tested and reported, and the entry cannot be approved                                                               | count-driven signal stays in the profiles                                                                                  |
| `technical`             | every well, by the log count its plate and position predict (a row-plus-column map of the plate-centered log counts), not by its own count | overlaps with the tilt; where compounds always sit at the same positions (one plate layout), the count map is tied to them |
| `observed`              | every well, by its own log count (pccma step 7)                                                                                            | removes the part of a compound's effect that works through cell number                                                     |

Approving the entry in the plan is not enough to adjust the cell count: the mode must be set first, so the choice is written down in the experiment file and recorded in the plan.
Seal et al. (2026) and Rezvani et al. (2022), cited in `CITATION.cff`, both treat a very low cell count as a compound effect to flag or filter rather than to adjust.

## Detection

Each correction has a permutation test, and a correction is applied before the next one is fitted only when its test finds the artifact (p below 0.01, with 199 shuffles):

| Technical artifact        | Statistic                                                                                                           | Shuffled                                                           |
| ------------------------- | ------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------ |
| `control_column_offset`   | share of the within-plate variance of the control wells of one kind that lies between control columns               | columns, within each plate and kind                                |
| `control_interior_offset` | share of the within-plate variance that lies between the outer columns and their interior reference                 | the two labels, within plate, control and kind                     |
| `cell_count`              | squared correlation between the log cell count and each feature of the control wells, within plate, column and kind | counts, within each plate, column and kind                         |
| `tilt`                    | correlation between each held-out plate layout's compound profiles and the row-plus-column map of the other layouts | positions within every layout at once, rebuilding every prediction |

The tilt test holds out whole plate layouts, so replicate plates of a layout cannot leak their compounds into the prediction; it needs at least two layouts.
The numbers that decide are in `cytodxrx.decision_rules`.

## Validation

`cytodxrx.simulation` plants each artifact with a known size in a design like the neuroblastoma screens.
The tests check that each detector finds its artifact when it is planted, that false findings stay near the significance level when nothing is planted, that the fits recover what was planted, and that a corrected experiment no longer shows the artifact.

A planted tilt is also found by the control-column test, because the column part of a tilt makes the two control columns differ; the corrections overlap there, and the order decides which removes it.
