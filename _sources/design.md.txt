# Plate design

CytoDxRx can only correct what the plate layout lets it tell apart from biology (see [concepts](concepts.md)).
Beyond that, each test needs enough of the right control wells to find an artifact of a given size.
This page measures how many, on simulated screens [calibrated](calibration.md) to three real ones (CPJUMP1 A549, pccma CHP-134 and the cardiac fibrosis screen), and turns the result into design minimums that `cytodxrx inspect` checks.

## The study

`cytodxrx.design_study` simulates 384-well screens of four plate layouts of two plates each, with the outer columns empty.
The **base** design has DMSO in columns 2 and 23 and 16 more DMSO wells scattered among the compounds of each layout.
Each other design changes one thing: the number of DMSO wells among the compounds (0, 4, 8 or 32), where they go (filling one column, or along the top and bottom rows), the control columns (none, or four), or the plates per layout (3 or 4).

For each design and calibrated screen, CytoDxRx ran every test on:

- **null** screens with no artifact: 1,000 for the base design and 200 for each other, 36,000 in all;
- **power** screens with one artifact of one size: 60 for each of three sizes per artifact.

## False positives

With nothing planted, a test should find its artifact in at most 1% of screens, the significance level.
With 199 shuffles the smallest p-value is 1/200, so a test that is exact fires in 0.5% of screens.

On the 3,000 null screens of the base design, the tilt test fired in 0.3%, the cell-count test in 0.5%, the control-to-interior test in 0.6% and the control-column test in 0.8% (95% interval 0.5 to 1.2%): slightly above the 0.5% of an exact test, below the level.
Over all 36,000 null screens, a test fired in 0.48% of them.

## Power by design

The share of screens in which each test found its artifact, at one size per artifact (in units of the well noise; for the cell count, per unit of log count), averaged over the three screens; "any test fired" is the share of null screens in which any of the four tests fired, the highest over the screens.

```{csv-table}
:file: _static/design_table.csv
:header-rows: 1
```

What it shows:

- **The control-to-interior offset needs DMSO among the compounds.** Without them it cannot be tested; with 4 per layout, an offset of half the noise is found in 70% of screens, with 8 in 87%, with 16 in 98%.
- **The interior DMSO wells must not fill a column.** A column that holds only DMSO on every plate is a control column, so the offset between it and the compounds is the control-column question, and the interior offset again cannot be tested. Along the top and bottom rows they work as well as scattered (97%).
- **The cell-count test needs many control wells.** It fits the slope within the control wells, so a plate whose only controls are 16 among the compounds finds a slope of one noise unit per log count in 22 to 68% of screens, against 98 to 100% with two control columns more.
- **Without control columns there is no control-column offset to test.**
- **The tilt test does not depend on these choices** but on the screen: a tilt of 0.1 is found in 10 to 25% of CPJUMP1-like screens and in 97 to 100% of CHP-134-like ones, because it is fitted from compounds, and how much they vary sets how well it can be seen. More replicate plates per layout help every test a little.

## Design minimums

The smallest design that met 80% power at these sizes was chosen on the even-numbered screens and checked on the odd ones:

- **At least 16 control wells among the compounds of each plate layout** (`MIN_INTERIOR_CONTROLS_PER_LAYOUT`), scattered or along edge rows. The smallest count that passed on the even screens, 4 or 8, fell short on the odd ones (63 to 77%); 16 passed on both halves on every screen (90 to 100%).
- **At least 48 control wells per plate for the cell-count test** (`MIN_CONTROL_WELLS_FOR_CELL_COUNT`): the base design's two control columns and 16 among the compounds. The study tested 16 and 48 control wells, not counts between them.

`cytodxrx inspect` lists the plate layouts and plates below these minimums under `limitations.design_minimums`. They are recommendations, not rules: a design below them is still tested and graded, but a test that finds nothing on it has a lower chance of finding an artifact that is there.

## Rerun

```bash
uv run python docs/make_design_study.py
```

It rewrites `docs/_static/design_study.parquet`, `design_null.csv`, `design_power.csv` and `design_table.csv`; with `--summarize` it redoes only the summaries.
