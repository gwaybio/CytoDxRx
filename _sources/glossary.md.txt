# Glossary

- **technical artifact**: a technical effect on well profiles that is not biology.
- **position effect**: a technical artifact that is a function of well position.
  **Tilt** is one type (a smooth additive row-plus-column map with an amplitude for each plate layout); others include control-column offsets, parity patterns and edge effects.
- **covariate effect**: a technical artifact driven by a measured covariate, such as cell count or confluence.
- **platemap**: the file that says what is in each well.
  A barcode-to-platemap table links plates to platemaps.
  A **plate layout** is a set of plates sharing the same arrangement.
- **identifiability grade**: whether a technical artifact can be separated from biology in a design: by design, under an assumption, or not at all.
- **correction plan file**: the proposed corrections with their evidence; a person approves entries before anything is applied.
- **correction table**: the constant that a correction adds to every well and feature, keyed on plate and well, in original units.
- **plate-scaled units**: values centered on the median of a plate's control wells and divided by 1.4826 times their MAD; the units in which the cell-count and tilt corrections are fitted.
- **plate layout**: a set of plates whose wells hold the same role and compound at every position.
