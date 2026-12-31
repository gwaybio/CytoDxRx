# Benchmark

The unit and integration tests check that each piece works.
The benchmark sets the baseline: on simulated screens with known hits and known artifacts, how much of each artifact CytoDxRx removes, how well hits are still found, and how often it corrects something that is not there.
It follows Mpindi et al. (2015), [Impact of normalization methods on high-throughput screening data with high hit rates and drug testing with dose–response data](https://doi.org/10.1093/bioinformatics/btv455), which motivates sweeping the hit rate.

## The design of Mpindi et al.

Mpindi et al. simulated 384-well plates (306 drugs, 16 negative and 8 positive controls) with the controls either on the plate edge or scattered across it.
Inactive wells and hits were drawn from two normal distributions, with the hits all inhibiting, and the hit rate rose from 5% to 42%.
They compared the B-score (median polish) and a Loess fit by plate quality (Z′ factor and SSMD).
In their simulation the B-score held up only below a 20% hit rate, because median polish takes a row or column full of hits for a position effect; that 20% is a result of their design, not a general cutoff.
They recommend scattered controls.

This benchmark adopts the simulated plates with known hits, the sweep of hit rates up to 50%, hits that share a direction, scattered controls, and the B-score as the reference.
It differs in three ways: it plants known artifacts (Mpindi et al. planted none), it scores against the truth rather than by Z′ factor, and it has many features per well, as image-based profiles do.

## What is simulated

`cytodxrx.simulation` draws screens of eight 96-well plates: four plate layouts of 56 compounds, each on two replicate plates, with DMSO in columns 2 and 11 and in 8 wells among the compounds of each layout.
Each well has 30 features: noise with standard deviation 1, the compound's effect, and the planted artifacts; each plate then gets its own level and scale.
A compound is active with a chance equal to the hit rate, in one of two hit models:

- **random direction**: effects with mean 0 and standard deviation 1 per feature.
- **shared direction**: effects with mean 1 and standard deviation 0.5, like the inhibitors of Mpindi et al.

The sweep crosses both hit models, hit rates of 5, 10, 20, 35 and 50%, ten artifact settings (none, each of the four artifacts at two sizes, and all four together; sizes in units of the well noise) and ten seeds: 1,000 screens.
Each screen is drawn twice with the same seed, with and without its artifacts, so the noise and the hits are the same and the difference is the artifact alone.

## Methods and scores

Every method ends in robust z-scores per plate:

- **no correction**: each plate centered on the median of its control wells and divided by 1.4826 times their MAD.
- **CytoDxRx**: `run_corrections` with its defaults (the cell count is tested but not adjusted), then as no correction.
- **CytoDxRx, observed count**: as CytoDxRx, with the cell count adjusted by each well's own count.
- **B-score**: median polish of each plate's rows and columns, with the residuals divided by 1.4826 times their MAD.

The scores (`cytodxrx.benchmark`):

- **artifact left**: the variance of the output with the artifact minus the output without it, over the variance of the planted artifact. 0 removes it all.
  It can exceed 1: scaling on the controls spreads an artifact of the controls to every well, and an artifact that widens the spread also changes the scale.
- **hit-calling AUC**: how well the root mean square of a compound's mean z-scores ranks active compounds above inactive ones.
- **sensitivity and specificity** at a fixed threshold: a hit has a root mean square above 1.
- **found**: whether CytoDxRx's test found each artifact; when it was not planted, a false correction.

## Results

![Hit-calling AUC and specificity against hit rate](_static/benchmark.png)

The share of each artifact left, and how often CytoDxRx found each artifact, at a 50% hit rate with hits that share a direction (means of ten screens):

```{csv-table}
:file: _static/benchmark_table.csv
:header-rows: 1
```

What the benchmark shows:

- **No false corrections in this sweep.** With nothing planted, no test found anything in 400 tests (100 screens, four tests each), up to a 50% hit rate. That is a result of these simulated screens, not a guarantee; each test is meant to find an artifact that is not there in about 1% of screens, its significance level.
- **The tilt is removed at any hit rate.** For a tilt as large as the noise, the share left falls from 0.61 to 0.19 and specificity rises from 0.32 to 0.92; the hit rate barely matters, because the tilt is estimated from where each compound's replicates sit, not from medians of the plate.
- **The control-to-interior offset is removed.** Each plate's outer controls are compared with the same control among its compounds, and each plate's offset is shrunk toward the experiment's other plates. The share left falls from 1.33 to 0.30 at size 1 and from 0.74 to 0.11 at size 2, and specificity rises from 0.64 to 0.88 and from 0.05 to 0.87. Both sizes are found in every screen.
- **The B-score fails at high hit rates, as Mpindi et al. found.** It removes every row and column artifact (they are its model), but with hits that share a direction its AUC falls from 0.99 at 5% to 0.79 at 50%, and its specificity at the fixed threshold is about 0.7 even without artifacts, because median polish shrinks the spread of its residuals. With hits in random directions it holds up.
- **The cell count is only removed when asked.** By default it is tested and reported (found in 92 to 100% of screens), not adjusted; adjusting by the observed count lowers the share left at size 1 from 1.71 to 0.77.
- **A tilt is also found as a control-column offset and a control-to-interior offset**, because the tilt's column levels make the control columns differ from each other and from the interior. That is the same technical effect seen from the controls, and correcting it there helps: with all four artifacts, specificity is 0.94.

Weaknesses it finds:

- **A small control-column offset is not helped.** Control-column alignment maps each control column onto the plate's pooled controls, so half of a plate-specific offset of one column stays in all of that plate's controls; the control-to-interior offset then removes it only as far as eight interior controls per plate support. So at size 1 the correction makes it worse: at a 50% hit rate with hits that share a direction (the table above), the share left is 1.92 against 1.80 without correction, and averaged over hit rates 1.81 against 1.70, with specificity 0.95 against 0.97 (AUC 0.99 for both). At size 2 the share left falls from 0.93 to 0.71.
- **Shrinkage halves, but does not remove, the noise of a few interior controls.** The plate-to-plate variance is estimated from few wells per plate and is often above 0, so a plate without an offset still moves by about half its own noise (`tests/test_corrections.py`).
- **Cell count is found in 4 of 100 screens with a planted tilt of 0.5**, where the simulated counts are pure noise. That is above the 1% significance level, though 4 of 100 can happen by chance (a chance of about 2%).

The control-to-interior offset was matched layout by layout until this benchmark showed that pooling a layout's replicate plates, which differ in level and scale, made it worse than no correction (share left 0.74 to 1.34 at size 2, and never found at size 1).

## On real profiles

The simulation plants artifacts on noise. To check that the control-to-interior offset is also recovered on real profiles, `tests/test_large_data.py` plants one on four public CPJUMP1 A549 plates ([Chandrasekaran et al., 2024](https://doi.org/10.1038/s41592-024-02241-6), from the [Cell Painting Gallery](https://github.com/broadinstitute/cellpainting-gallery#datasets)) (BR00117015, BR00117016, BR00117017 and BR00117019, one platemap, with each file's SHA-256 pinned):

- Column 17 keeps only its five DMSO wells per plate; its eleven compound wells are left out, so it is a column without compounds whose control also sits among the compounds (59 interior DMSO wells per plate).
- Its DMSO wells are moved by 2 spreads of the plate's interior DMSO, in every feature.
- After discover and apply with the defaults, the outer wells are 0.53 spreads (root mean square) from where they were before the offset: 2 without correction, and 0.63 when each plate's own median difference of outer and interior DMSO is subtracted. No other well moves.
- Without the planted offset, the test finds none (p = 0.075) and nothing is proposed; without DMSO among the compounds, the offset is graded not identifiable.

This checks the recovery of a planted offset on real profiles, not of an artifact the plates have themselves, nor a transfer from one platemap to another.

## Rerun

The fast tests in `tests/test_benchmark.py` check the baseline at a 50% hit rate on a few seeds.
The full sweep runs as a test of false corrections with

```bash
CYTODXRX_BENCHMARK=1 uv run pytest -m benchmark
```

and redraws this page's figure and table (about ten minutes; both are stamped with the identifier of the sweep they come from, and a test checks that they match) with

```bash
uv run python docs/make_benchmark.py
```
