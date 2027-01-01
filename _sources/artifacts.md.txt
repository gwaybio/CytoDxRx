# Technical artifacts

A **technical artifact** is a technical effect on well profiles that is not biology.
This page names the technical artifacts CytoDxRx is built around.
Each technical artifact is added only when it has a detector, a fit and a validation.
See [corrections](corrections.md) for the four artifacts currently implemented.
The literature behind the names is in the `references` of [CITATION.cff](https://github.com/WayScience/CytoDxRx/blob/main/CITATION.cff), where each `scope` says what the paper supports.
Tilt, control-column offset, parity, quadrant and local spatial have no published reference there and are CytoDxRx's own names.

## Position effects

A position effect is a function of where a well sits on the plate.

| Technical artifact                                     | What it is                                                                                                                                |
| ------------------------------------------------------ | ----------------------------------------------------------------------------------------------------------------------------------------- |
| tilt (`tilt`)                                          | a smooth additive map, a row part plus a column part, shared by the plates of an experiment, with its own amplitude for each plate layout |
| control-column offset (`control_column_offset`)        | the control columns of a plate differ from each other                                                                                     |
| control-to-interior offset (`control_interior_offset`) | the control columns differ from the interior of the plate                                                                                 |
| parity (`row_parity`, `column_parity`)                 | an alternating pattern across rows or across columns                                                                                      |
| edge (`edge`)                                          | the outer ring of wells differs, for example from evaporation                                                                             |
| row or column effect (`row_effect`, `column_effect`)   | one row or column is shifted on its own                                                                                                   |
| quadrant (`quadrant`)                                  | the four quadrants of the plate differ                                                                                                    |
| local spatial (`local_spatial`)                        | a smooth patch that is not a row-plus-column map                                                                                          |

## Covariate effects

A covariate effect is driven by a measured quantity.
The first one is the cell count of the well, a proxy for confluence.

## Identifiability

CytoDxRx corrects a technical artifact only if the plate design gives a way to estimate it that cannot also be the biology of interest.
If that biology sits at the same positions as the technical factor, a correction could remove it, so the artifact is not corrected.

What counts as biology depends on the hypothesis, which the platemap cannot tell.
The compound is always biology.
Other biology, such as a cell type, is named in the experiment file (`biology_columns`).
When the experiment file does not name any, `inspect` falls back to the platemap columns that differ among the control wells, and says that it did; `biology_columns: []` states that there are none.

Every position effect compares groups of well positions, such as the rows, or the outer ring against the interior.
Two groups can be compared without biology in one of two ways:

- **by design**: the same biology sits in both groups (the same control, or the same compound, on the same kind of cells), so their difference is technical;
- **under an assumption**: both groups hold compounds on the same kind of cells, and which compounds sit where changes between plate layouts, so compound effects are not tied to positions.
  This assumes that compounds are placed independently of what they do.

Groups linked directly or through other groups can all be compared.
A position effect is **by design** when all of its groups are linked by the same biology, **under an assumption** when they are linked once compound placement is counted, and **not identifiable** otherwise, for example when a cell type always sits in its own columns, or compounds always sit in other columns than the controls.
CytoDxRx does not correct an artifact that is not identifiable, and a person cannot approve one.

| Design                                                      | What follows                                                                                                                                                                              |
| ----------------------------------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| One plate layout, one compound per well                     | Each compound is tied to its position, so nothing that needs the compound wells can be separated; comparisons through the controls (for example rows, when controls sit in every row) can |
| Several plate layouts with compounds at different positions | The compound columns can be compared under the assumption of independent placement                                                                                                        |
| Controls only in their own columns                          | The control columns can never be compared with the compound columns: the control always sits there and the compounds never do (`control_interior_offset` is not identifiable)             |
| Two cell types in their own control columns                 | The control columns cannot be lined up (`control_column_offset` is not identifiable)                                                                                                      |
| A compound repeated across columns                          | Those columns are compared by design through it                                                                                                                                           |

The grades are for the whole experiment.

`inspect` also reports what can weaken an assumption:

- **Controls that differ.** A platemap column that takes more than one value among the control wells, such as a cell type.
  Columns that only repeat the position of a well are skipped.
- **Compounds placed in library order.** Within each plate layout, the rank of a compound identifier (in natural order, so `X-9` comes before `X-10`) is correlated with the position of its well, row by row and column by column.
- **Labels that follow position.** When the compounds have labels, such as a pathway, a permutation test asks whether a label goes with a row or a column (labels are shuffled among the compound wells of each plate layout).

These checks can find evidence against independent placement; they cannot show that placement is independent.

## Fitting several technical artifacts

Some technical artifacts share a basis, for example the column part of a tilt and a control-column offset.
They are tested and fitted in a fixed order, each on the profiles left by the corrections before it, and a correction is applied before the next one only when its test finds the artifact; see [corrections](corrections.md).
The order and the units are fixed by the package, not chosen per run.
