# Invariants

These are statements the package is meant to keep true.
Each one is written down before its code, so it can be reviewed and then checked.
They are checked in one of three ways, and the docs say which:

- **formally proved**: a proof covers every input.
  Nothing is proved yet.
- **bounded symbolic check**: the inputs are limited to a stated bound, and a tool finished searching every path within it and found no counterexample.
  A run that hits its time limit is inconclusive and does not count.
  It says nothing beyond the bound, so it is not a proof.
- **property test**: a test runs many generated inputs, with a tolerance for floating-point numbers.

| Area            | Invariant                                                                                                                                                                                  |
| --------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| plate geometry  | a well name and its row and column are the same information: converting one way and back returns the original, for every well of every plate format                                        |
| design table    | every well of every plate has exactly one role; a compound well never holds a control value as its compound, and a control well never holds any other compound                             |
| plate layout    | two plates share a plate layout exactly when every well has the same role and compound, whatever the order of the rows of the design table                                                 |
| identifiability | a grade is always one of the three; adding control wells of a kind already on the plate, with every compound well unchanged, never lowers a grade                                          |
| correction      | a correction is a constant per well and feature, so the median of the corrected cells of a well equals the corrected well profile                                                          |
| correction      | the weight used to shrink a plate layout's amplitude toward the shared value is between 0 and 1, so the shrunk amplitude lies between the plate layout's own estimate and the shared value |
| ordering        | the order in which technical artifacts are fitted is fixed and respects their dependencies                                                                                                 |
| correction plan | `apply` uses only approved entries, never a proposed or rejected one                                                                                                                       |
| correction plan | reading a correction plan file and writing it again returns the same correction plan                                                                                                       |
| tables          | a correction table is keyed on plate and well, and applying it to a table it does not cover is an error                                                                                    |

Six rows are checked with Hypothesis property tests:
plate geometry (`tests/test_plate.py`), design table (`tests/test_design.py`), plate layout (`tests/test_plate_layout.py`), identifiability (`tests/test_position_effect_identifiability.py`), cell-median correction (`tests/test_correction_table.py`), and shrinkage weight (`tests/test_position_map.py`).
