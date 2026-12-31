# Calibration

The [benchmark](benchmark.md) draws screens with sizes chosen by hand.
Calibration fits those sizes to real screens instead, so that a simulated screen looks like one that was imaged.
The error rates measured on simulated screens are only as good as the simulator; Kapur et al. (2026), [Detecting microplate batch effects during closed-loop experiments in AI self-driving laboratories](https://arxiv.org/abs/2612.29045), likewise calibrate the thresholds of their batch-effect checks on simulated plates.

## What is fitted

`cytodxrx.calibration.fit_simulation_parameters` measures, on a screen's well-level profiles, every quantity that `cytodxrx.simulation.simulate_profiles` draws, in units of the noise of the control wells:

- **features**: the effective number of independent features of the noise (the participation ratio of its correlations). Real profiles of hundreds of features have 6 to 9.
- **active share** and **effect size**: compounds whose replicate means stand above a null of control wells laid out like the replicates, and the size of their effects.
- **compound noise** and **noise growth**: the noise of compound replicates against that of controls, and how much it grows with the compound's effect.
- **log count SD** and **cell count**: the spread of the control wells' log cell counts within plates, and of the features' slopes on them.
- **plate scale SD**: how much the plates' noise differs, on a log scale.
- **tilt**, **control column** and **control interior**: the size of each artifact, less what the noise and the tilt contribute.

Not fitted: the mean of the compound effects (hits sharing a direction), the plate centers, and the drift along the imaging order, which is a stress option of the simulator.

`cytodxrx.calibration.calibrate_to_screen` then corrects the fit by simulation: it simulates the screen's design with the fitted parameters, fits the simulations the same way, and moves each parameter away from what the refits got wrong. This removes, to first order, what the fit misses, such as weak active compounds that stay below the null.

## The fitted screens

Four screens, each calibrated on half of its plates (whole replicate sets: alternate plate layouts, or alternate plates for a screen of one layout):

- the cardiac fibrosis screen (44 plates, 96 wells);
- the CPJUMP1 A549 compound plates (4 plates, 384 wells, public);
- the pccma neuroblastoma screens CHP-134 and SK-N-AS (384 wells).

```{csv-table}
:file: _static/calibration_parameters.csv
:header-rows: 1
```

What the parameters show:

- **The effective number of features is small.** Profiles of hundreds of features carry 6 to 9 independent ones in their noise; the benchmark's 30 independent features make detection easier than it is.
- **Most compounds are active.** On every screen, from half to all compounds stand above the null of controls. Hit rates this high are where Mpindi et al. found plate-median methods fail.
- **The artifacts differ by screen.** The pccma screens have control-column offsets of more than 3 noise units, and SK-N-AS a cell-count slope of 6 per unit of log count. The cardiac screen has a tilt of 0.55 and no control-column offset to measure (its control columns hold different cells). CPJUMP1 has none that can be measured: its DMSO wells sit among the compounds, and one layout leaves the tilt untestable.
- **No screen has a measurable shared control-to-interior offset.** Only plate-specific ones, which the simulator does not draw.

## Does the simulator reproduce them?

Each screen's second half is held out. Its design is simulated three times with the parameters of the first half, and the simulations are fitted the same way as the real second half (`docs/_static/calibration.csv` holds every fit). Where the simulator reproduces the screen, the fits agree:

- **CPJUMP1 and CHP-134: mostly.** The features, effect sizes, compound noise, counts and control-column offsets of the simulations agree with the real halves. Some differ a little: for CPJUMP1 the plate-scale spread (0.05 to 0.18 simulated, 0.16 to 0.26 real); for CHP-134 the share of active compounds (0.55 to 0.57 against 0.45 to 0.49) and the cell-count slope (0.29 to 0.51 against 0.51 to 0.70).
- **The cardiac screen: in part.** The share and size of effects, features, counts, plate scales and the cell-count slope agree; the tilt is slightly larger in the simulations (0.77 to 1.10 against 0.63 to 0.70), and the noise growth is not reproduced (0.05 to 0.09 against 1.1 to 2.0): the simulator's noise grows with the effect feature by feature, which does not match how the noise of the cardiac screen's compounds grows.
- **SK-N-AS: no.** Its cell-count slope dominates its features; simulated, the effective features (3 to 5 against 6) and the share of active compounds (0.09 to 0.53 against 0.57 to 0.66) vary from one simulation to the next. The simulator draws each feature's count slope independently, while in SK-N-AS the count moves many features together.

So the calibrated simulator stands in for CPJUMP1-like and CHP-134-like screens, and for the cardiac screen except for how its compound noise grows; a screen dominated by cell count, like SK-N-AS, needs a simulator whose count effect is shared across features.

## Rerun

With the screens' data (see `tests/large_data.py`):

```bash
CYTODXRX_LARGE_DATA=1 CYTODXRX_CARDIAC_DIR=... CYTODXRX_PCCMA_DIR=... uv run python docs/make_calibration.py
```

It rewrites `docs/_static/calibration.csv` and `docs/_static/calibration_parameters.csv`.
