# The statistics of CytoDxRx

This page states every adjustment CytoDxRx makes as a formula, works a small example by hand, and runs the code on the same example.
Every `>>>` line below is executed by the test suite (`tests/test_statistics_document.py`), so the hand results and the code cannot drift apart.
Examples that need a whole design are proven in the tests named at the end of each section.

## Notation

- $x_{w,f}$: the value of feature $f$ in well $w$, in the original units of the profiles.
- $p(w)$, $r(w)$, $c(w)$, $L(w)$: the plate, row, column and plate layout of well $w$.
- $u(w)$: the control a control well holds, such as DMSO.
- $k(w)$: the kind of cells in well $w$, from the biology columns of the experiment file (one kind when there are none). Each correction below compares only wells of one kind (and, for controls, of one control), as its section says, so a difference between kinds is not fitted as an artifact. The exception is the pccma option `reference: compounds` of the control-to-interior offset, which pools the compound wells of all kinds; discover never uses it.
- Every correction is a **shift** $\delta_{w,f}$ that is **added**: $x'_{w,f} = x_{w,f} + \delta_{w,f}$.
  It is one number per well and feature, so the same shift applies to every cell of the well.

## 1. Plate scaling: the units of the cell-count and tilt corrections

Each plate is centered on the median of its control wells and divided by the scaled median absolute deviation (MAD) of the controls, as pycytominer's `mad_robustize` does:

$$
m_{p,f} = \operatorname{median}_{w \in C_p} x_{w,f}, \qquad
s_{p,f} = 1.4826 \cdot \operatorname{median}_{w \in C_p} \lvert x_{w,f} - m_{p,f} \rvert, \qquad
z_{w,f} = \frac{x_{w,f} - m_{p,f}}{s_{p,f} + 10^{-18}}
$$

where $C_p$ are the control wells of plate $p$.
A shift found in scaled units is turned back with $\delta^{\text{original}}_{w,f} = \delta^{\text{scaled}}_{w,f} \cdot s_{p(w),f}$: a shift is a difference, so the center does not enter.
A feature is scaled only if, on every plate, its control MAD is not 0 and $\lvert \text{MAD} / \text{median} \rvert > 10^{-3}$.

**Example.** Controls 1, 2, 3, 4, 10 and a compound well at 100.
The median is 3; the absolute deviations are 2, 1, 0, 1, 7, whose median is 1; so $s = 1.4826$.
A value of 4.4826 is $(4.4826 - 3) / 1.4826 = 1$ scaled unit, and a scaled shift of 2 is $2 \times 1.4826 = 2.9652$ in original units.

```python
>>> import numpy as np
>>> from cytodxrx.plate_scaling import fit_plate_scale
>>> values = np.array([[1.0], [2.0], [3.0], [4.0], [10.0], [100.0]])
>>> plates = np.array(["P"] * 6)
>>> is_control = np.array([True, True, True, True, True, False])
>>> scale = fit_plate_scale(values, plates, is_control)
>>> float(scale.center[0, 0]), round(float(scale.scale[0, 0]), 4)
(3.0, 1.4826)
>>> round(float(scale.to_scaled(np.array([[4.4826]]), np.array(["P"]))[0, 0]), 6)
1.0
>>> round(float(scale.shift_to_original(np.array([[2.0]]), np.array(["P"]))[0, 0]), 4)
2.9652

```

## 2. Rank-preserving matching: the two control-column corrections

To map values $v_1, \dots, v_n$ onto a reference $u_{(1)} \le \dots \le u_{(m)}$, the value of rank $k$ (counted from 0) sits at the percentile $q_k = (k + 0.5)/n$ and takes the reference value at that percentile, interpolated linearly between the reference points $\big((j + 0.5)/m,\ u_{(j+1)}\big)$:

$$
v_k \mapsto \operatorname{interp}\!\left(\tfrac{k + 0.5}{n};\ \tfrac{j + 0.5}{m},\ u_{(j+1)}\right)
$$

Ranks are kept, so the order of the wells does not change; only their distribution does.

**Example.** Values 3, 1, 2 onto the reference 10, 20, 30, 40.
Ranks 2, 0, 1 sit at percentiles 5/6, 1/6, 1/2; the reference sits at 1/8, 3/8, 5/8, 7/8.
So 1/6 maps to $10 + (1/6 - 1/8)/(1/4) \times 10 = 11.667$, 1/2 to 25, and 5/6 to 38.333.

```python
>>> from cytodxrx.corrections.quantile_matching import match_to_reference
>>> mapped = match_to_reference(np.array([[3.0], [1.0], [2.0]]), np.array([[10.0], [20.0], [30.0], [40.0]]))
>>> [round(float(value), 3) for value in mapped[:, 0]]
[38.333, 11.667, 25.0]

```

**Control-column offset.** On each plate and for each control on each kind of cells, the wells of that control and kind in each column that holds only controls are matched onto the pooled wells of that control and kind in all those columns of the plate: $\delta_{w,f} = \text{matched} - x_{w,f}$. A control and kind found in one control column only are left as they are.
Matching within a kind keeps biology: with healthy DMSO at 10 and failing DMSO at 20, a column of three healthy and one failing well and a column of one healthy and three failing wells would both be pulled to 10, 10, 20, 20 if pooled, halving the difference between the kinds; within each kind, nothing moves.
For example, column 2 holding 0 and 1 and column 11 holding 10 and 11 pool to 0, 1, 10, 11; two wells per column sit at percentiles 1/4 and 3/4, which map to 0.5 and 10.5, so column 2 moves by 0.5 and 9.5 and column 11 by −9.5 and −0.5.

**Control-to-interior offset.** On each plate $p$, for each control on each kind of cells, the outer wells $O_p$ (in use, in the columns without compounds; all such columns together, since the control-column offset has lined them up) are compared with the reference $R_p$, the same control on the same kind in the plate's compound columns. Per feature, in units of the plate's control spread $s_p$ (1.4826 times the MAD of all its control wells):

$$
d_p = \frac{\operatorname{median}(O_p) - \operatorname{median}(R_p)}{s_p}, \qquad
\sigma_p = \frac{1.2533}{s_p}\sqrt{\frac{s_O^2}{n_O} + \frac{s_R^2}{n_R}}
$$

where $s_O$ and $s_R$ are 1.4826 times the MAD of each set, $n_O$ and $n_R$ their numbers of wells, and 1.2533 ($\sqrt{\pi/2}$) the standard error of a median over that of a mean.
Each $d_p$ is shrunk toward the other plates of the experiment with the same control and kind exactly as a tilt amplitude is (section 4d), giving $\hat d_p$, and every outer well of the group moves by $\delta_{w,f} = -\hat d_{p,f} \, s_{p,f}$: a constant per plate, control, kind and feature, so ranks are kept.
With no real offset, the plate-to-plate variance $\tau^2$ is about 0 and each plate gets the others' mean, so the noise of a few interior wells moves a plate much less (about half as much in the simulation, since $\tau^2$ estimated from few wells is often above 0); an offset shared by the plates is kept; a plate-specific offset (such as the half of one column's offset that the control-column alignment leaves in all of a plate's controls) is kept as far as the evidence supports.
The pull is toward all plates of the experiment, not a layout's plates, because a layout often has two plates and with fewer than two others nothing is shrunk.
A plate with fewer than two outer or two reference wells of a control and kind is left as it is, with a note, and takes no part in the test; empty wells, and outer wells without a reference, are never corrected.

**Example.** Outer DMSO at 3 and 4, interior DMSO at 0 and 1, and $s_p = 1$: $d_p = 3.5 - 0.5 = 3$; both MADs are 0.5, so $\sigma_p = 1.2533 \times \sqrt{2 \times 0.7413^2 / 2} = 0.929$.
Four plates with offsets 1, −1, 0 and 0 and standard errors 1: for the first, the others' variance $1/3$ is below their mean $\sigma^2 = 1$, so $\tau^2 = 0$ and it gets the others' mean, $-1/3$.
If all four read 3, 3.2, 2.8 and 3 with standard errors 0.93, the shared offset is kept: about 3 each.
If every DMSO well is at 0 and the compounds at 10, nothing moves, because the compound-versus-DMSO difference is biology.

```python
>>> from cytodxrx.corrections.control_columns import plate_offset, shrunk_plate_offsets
>>> offset, error = plate_offset(np.array([[3.0], [4.0]]), np.array([[0.0], [1.0]]), np.array([1.0]))
>>> float(offset[0]), round(float(error[0]), 3)
(3.0, 0.929)
>>> [round(float(v), 3) for v in shrunk_plate_offsets(np.array([[1.0], [-1.0], [0.0], [0.0]]), np.ones((4, 1)))[:, 0]]
[-0.333, 0.333, 0.0, 0.0]
>>> [round(float(v), 2) for v in shrunk_plate_offsets(np.array([[3.0], [3.2], [2.8], [3.0]]), np.full((4, 1), 0.93))[:, 0]]
[3.0, 2.93, 3.07, 3.0]

```

The pccma pipeline matched the outer columns onto the compound wells instead, layout by layout and keeping ranks, which assumes most compounds have no effect; that is an option (`reference: compounds`), not the default.

Proven in `tests/test_corrections.py`: `test_control_columns_are_mapped_onto_the_pooled_controls`, `test_control_columns_are_matched_within_each_kind_of_cells`, `test_the_interior_offset_uses_the_shared_controls`, `test_an_interior_offset_of_the_shared_controls_is_removed`, `test_the_interior_offset_is_matched_plate_by_plate`, `test_without_an_offset_the_noise_of_few_interior_controls_is_shrunk`, `test_a_plate_without_enough_interior_controls_is_left_with_a_note` and `test_an_outer_column_can_be_mapped_onto_its_layouts_compounds`.

## 3. Cell count

The slope of each feature on the log cell count is fitted on the control wells, after centering both within plate, column, control and kind of cells (so only count differences between wells that hold the same control on the same cells count; two donors, or DMSO and a positive control, in one column are kept apart):

$$
\beta_f = \frac{\sum_{w \in C} \tilde z_w\, \tilde y_{w,f}}{\sum_{w \in C} \tilde z_w^2}, \qquad
\tilde z_w = \log n_w - \overline{\log n}_{p(w),c(w),u(w),k(w)}, \qquad
\tilde y_{w,f} = z_{w,f} - \bar z_{p(w),c(w),u(w),k(w),f}
$$

in plate-scaled units.
The shift of a well is $\delta_{w,f} = -\beta_f\, g_w$, where the covariate $g_w$ depends on the mode chosen in the experiment file:

| `cell_count_adjustment` | $g_w$                                                                                                                                                                 |
| ----------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `none` (default)        | nothing is fitted or applied                                                                                                                                          |
| `observed`              | compound wells: $\log n_w$ minus the mean over the compound wells of the same plate and kind, clipped to that group's 5th and 95th percentiles; control wells: $\tilde z_w$, clipped to the 5th and 95th percentiles of their plate |
| `technical`             | the row-plus-column map of the plate-centered log counts (section 4b) at the well's position, whatever its own count                                                  |

**Example.** Three controls in one column with log counts 1, 2, 3 and values $-2, 0, 2$: $\tilde z = (-1, 0, 1)$, $\tilde y = (-2, 0, 2)$, so $\beta = (2 + 0 + 2)/(1 + 0 + 1) = 2$.
Three compound wells of one kind with log counts 1, 2, 3 are centered to $-1, 0, 1$ and clipped to the 5th and 95th percentiles of that plate and kind, $-0.9$ and $0.9$ (linear interpolation: $-1 + 0.05 \times 2$), so in `observed` mode their shifts are $-2 \times (-0.9, 0, 0.9) = (1.8, 0, -1.8)$.

```python
>>> from cytodxrx.group_statistics import center_within_groups, clip_to_group_quantiles
>>> log_count = np.array([1.0, 2.0, 3.0])
>>> one_group = np.array(["plate 1, column 2"] * 3)
>>> z = center_within_groups(log_count, one_group)
>>> y = center_within_groups(np.array([-2.0, 0.0, 2.0]), one_group)
>>> float((z * y).sum() / (z * z).sum())
2.0
>>> covariate = clip_to_group_quantiles(z, np.array(["P"] * 3), (0.05, 0.95))
>>> [round(float(value), 6) for value in covariate]
[-0.9, 0.0, 0.9]

```

Proven in `tests/test_corrections.py`: `test_cell_count_slope_and_effect` (the same example through the correction), and in `tests/test_simulation.py`: `test_technical_mode_adjusts_by_position_not_by_a_well_s_own_count`.

## 4. Tilt

### 4a. Compound profiles

Compound wells are centered on their plate, then averaged per compound, row and column, so that each profile $P_i$ is one compound at one position:

$$
P_{i,f} = \operatorname{mean}_{w \in i}\big(z_{w,f} - \bar z_{p(w),f}^{\text{compounds}}\big)
$$

### 4b. The map

The map is additive: $T_f(r, c) = \rho_f(r) + \gamma_f(c) - \kappa_f$.

- **`median_backfit`** (default, pccma). Start from the residuals $P_{i,f} - \operatorname{median}_i P_{i,f}$, then alternate six times: each row level is the median, over the profiles of that row, of the residual minus its column level; then each column level likewise. $\kappa_f = 0$.
- **`winsorized_least_squares`** (cardiac fibrosis screen). Least squares with one indicator per row and per column (the first column is the reference), then a refit after clipping each residual to its median $\pm 3 \times 1.4826 \times \text{MAD}$. $\kappa_f$ is the mean fitted value, so the map averages to 0 over the profiles.

**Example (median backfit).** A 3 × 3 table that is additive (row effects 0, 1, 2 and column effects 0, 1, 2) except for one outlier of $+10$ at row 3, column 3:

```text
 0  1   2
 1  2   3
 2  3  14
```

The median of the nine values is 2, so the residuals are $(-2, -1, 0;\ -1, 0, 1;\ 0, 1, 12)$.
Pass 1: the row levels are the row medians, $-1, 0, 1$; the column levels are the medians of the residuals minus the row levels, $\operatorname{median}(-1, -1, -1) = -1$, $0$ and $\operatorname{median}(1, 1, 11) = 1$.
Pass 2 changes nothing.
So the map at row 3, column 3 is $1 + 1 = 2$: the additive part, without the outlier.

```python
>>> from cytodxrx.position_map import backfit_median_map
>>> table = np.array([[0.0], [1.0], [2.0], [1.0], [2.0], [3.0], [2.0], [3.0], [14.0]])
>>> rows = np.array([0, 0, 0, 1, 1, 1, 2, 2, 2])
>>> columns = np.array([0, 1, 2, 0, 1, 2, 0, 1, 2])
>>> tilt_map = backfit_median_map(table, rows, columns, 3, 3)
>>> tilt_map.row_level[:, 0].tolist(), tilt_map.column_level[:, 0].tolist()
([-1.0, 0.0, 1.0], [-1.0, 0.0, 1.0])
>>> float(tilt_map.at(np.array([2]), np.array([2]))[0, 0])
2.0

```

### 4c. One amplitude per plate layout

The amplitude $a_L$ is the scale at which the map matches layout $L$'s profiles.

- **`weighted_median_slope`** (default, pccma): per feature the slope $b_f = \sum_i P_{i,f} T_{i,f} / \sum_i T_{i,f}^2$; $a_L$ is the median of the $b_f$ weighted by the map energy $e_f = \sum_i T_{i,f}^2$ (the first slope, in sorted order, whose cumulative weight reaches half the total).
- **`least_squares`** (cardiac): $a_L = \sum_{i,f} P_{i,f} T_{i,f} / \sum_{i,f} T_{i,f}^2$.

Its standard error is the standard deviation of $a_L$ over 200 bootstrap resamples of the layout's profiles.

**Example.** Three features whose map values have energies 1, 1 and 4, and profiles that follow the map with slopes 1, 2 and 10.
Weighted median: the cumulative weights in sorted order are 1, 2, 6; half the total is 3, first reached at the slope 10.
Least squares: $(1 + 2 + 40)/(1 + 1 + 4) = 43/6 = 7.1667$.

```python
>>> from cytodxrx.position_map import least_squares_slope, weighted_median_slope
>>> map_values = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 2.0]])
>>> profiles = map_values * np.array([1.0, 2.0, 10.0])
>>> weighted_median_slope(profiles, map_values)
10.0
>>> round(least_squares_slope(profiles, map_values), 4)
7.1667

```

### 4d. Shrinkage

A layout's amplitude is pulled toward the other layouts by empirical Bayes.
With the other layouts' amplitudes $a_j$ and standard errors $\sigma_j$:

$$
\tau^2 = \max\!\big(0,\ \operatorname{var}(a_j) - \overline{\sigma_j^2}\big), \qquad
\mu = \frac{\sum_j a_j / (\sigma_j^2 + \tau^2)}{\sum_j 1 / (\sigma_j^2 + \tau^2)}, \qquad
\hat a_L = \mu + \frac{\tau^2}{\tau^2 + \sigma_L^2}\,(a_L - \mu)
$$

The weight lies between 0 and 1, so $\hat a_L$ lies between $a_L$ and $\mu$ (a property test checks this for random inputs).
With fewer than two other layouts, $\hat a_L = a_L$.

**Example.** Others 1.0 and 2.0 with standard errors 0.1: $\operatorname{var} = 0.5$, $\overline{\sigma^2} = 0.01$, $\tau^2 = 0.49$, equal weights so $\mu = 1.5$.
Own 3.0 with standard error 0.7: weight $0.49 / (0.49 + 0.49) = 0.5$, so $\hat a = 1.5 + 0.5 \times 1.5 = 2.25$.

```python
>>> from cytodxrx.position_map import shrink_amplitude
>>> shrink_amplitude({"a": (1.0, 0.1), "b": (2.0, 0.1), "c": (3.0, 0.7)}, "c")
2.25

```

### 4e. The shift

$$
\delta_{w,f} = -\hat a_{L(w)} \, T_f\big(r(w), c(w)\big) \cdot s_{p(w),f}
$$

With the default `control_effect = row_only`, a well outside the compound columns (a control column) gets only the row part, $T_f = \rho_f(r) - \kappa_f$, because no compound sits there to estimate its column level.

Proven in `tests/test_simulation.py`: `test_the_tilt_fit_recovers_the_planted_tilt` and `test_after_the_corrections_the_tilt_is_no_longer_found`.

## 5. Detection: permutation tests

Each correction is proposed only if its test finds the artifact.
A test compares a statistic $S$ with the same statistic after $B = 199$ shuffles that break the artifact but keep everything else:

$$
p = \frac{1 + \#\{b : S_b \ge S\}}{1 + B}
$$

The artifact is found when $p < 0.01$.
With 199 shuffles the smallest possible $p$ is $1/200 = 0.005$.

| Artifact                   | Statistic $S$                                                                                                                                                 | Shuffled                               |
| -------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------- |
| control-column offset      | mean over features of the share of within-plate variance of the controls that lies between control columns                                                    | columns, within each plate and kind of cells |
| control-to-interior offset | the same share between the outer columns and their interior reference (the same control on the same kind of cells)                                            | the two labels, within each plate, control and kind (within each layout with `reference: compounds`) |
| cell count                 | mean over features of the squared correlation $(\sum \tilde z \tilde y)^2 / (\sum \tilde z^2 \sum \tilde y^2)$                                         | counts, within each plate, column and kind |
| tilt                       | correlation between each held-out layout's profiles and the row-plus-column means of the other layouts, $\sum \hat P P / \sqrt{\sum \hat P^2 \sum P^2}$ | positions within every layout at once, rebuilding every prediction |

For the tilt, every feature counts equally: after centering each layout, each feature of the compound profiles is divided by its root mean square, so that a few features with a large spread cannot carry the pooled statistic (in plate-scaled units, 10 of 2,227 features of the cardiac fibrosis screen held 61% of it, and its tilt was missed). The profiles are formed within each layout (one per layout, well and kind of cells, so two kinds in one well are never averaged), and a held-out layout is predicted only from training profiles of other compounds, so a compound placed in the same row in two layouts cannot predict itself. Compounds are matched by identifier: by the part that the tilt's `compound_pattern` captures when one is given (so batches of one compound count as one), and otherwise by the exact identifier, in which case two batches of one compound under different identifiers can still predict each other. The null shuffles the positions of every layout at once and rebuilds every prediction: with two layouts each predicts the other, and shuffling each fold on its own made the null too narrow (about 11% of noise-only cases below 0.05 instead of 5%). Proven in `tests/test_held_out_position.py`.

The between-group share, within one block centered on its mean, is $\sum_g n_g \bar y_g^2 / \sum_w y_w^2$: 0 when the groups have the same mean, 1 when each group is constant.

**Example.** Null statistics 1, 2, 3, 4 and an observed 3: two are at least as large, so $p = (1 + 2)/(1 + 4) = 0.6$.
Groups $(0, 0)$ and $(4, 4)$: after centering $(-2, -2, 2, 2)$, the between-group share is $(2 \times 4 + 2 \times 4) / 16 = 1$.

```python
>>> from cytodxrx.permutation_tests import between_group_share_test, permutation_evidence
>>> permutation_evidence(3.0, np.array([1.0, 2.0, 3.0, 4.0]), "example").p_value
0.6
>>> evidence = between_group_share_test(
...     np.array([[0.0], [0.0], [4.0], [4.0]]),
...     np.array(["x", "x", "y", "y"]),
...     np.array(["plate"] * 4),
...     "example",
...     n_permutations=20,
... )
>>> evidence.statistic
1.0

```

Calibration is proven in `tests/test_simulation.py`: `test_false_findings_stay_near_the_significance_level` (15 experiments without artifacts, at most 2 false findings in 60 tests) and `test_a_planted_artifact_is_found`.

## 6. Identifiability: what may be corrected

An artifact compares groups of positions, for example the rows.
Two groups are **linked by design** when the same control or compound, on the same kind of cells, sits in both; they are **linked under an assumption** when both hold compounds on the same kind of cells and which compound sits where changes between plate layouts.
An artifact is *by design* if the links by design connect all of its groups, *under an assumption* if the links do once placement links are added, and *not identifiable* otherwise; it is then never corrected.

**Example.** A 4 × 6 plate, controls in columns 2 and 6, one compound per other well, one plate layout.
Rows are linked by design (the control sits in every row), so the row effect is correctable.
Columns 1, 3, 4 and 5 hold only compounds that never move, so they cannot be linked to anything: the column effect is not identifiable.
With a second layout that places other compounds, columns 1, 3, 4 and 5 become linked under an assumption, but still not to the control columns.

Proven in `tests/test_position_effect_identifiability.py`: `test_one_layout_ties_every_compound_to_its_position`, `test_compounds_that_move_between_layouts_allow_their_columns`, and the property test `test_adding_controls_of_a_kind_already_present_never_lowers_a_grade`.

## 7. Apply: wells and single cells

The approved shifts are summed and added by plate and well: $x'_{\text{cell},f} = x_{\text{cell},f} + \sum_{\text{approved}} \delta_{w(\text{cell}),f}$.
Because the shift is the same for every cell of a well, $\operatorname{median}(x + \delta) = \operatorname{median}(x) + \delta$: the median of a well's corrected cells equals its corrected well profile.

```python
>>> cells = np.array([1.0, 4.0, 9.0])
>>> shift = 2.5
>>> float(np.median(cells + shift)) == float(np.median(cells) + shift)
True

```

Proven for random cells and shifts in `tests/test_correction_table.py`: `test_the_median_of_corrected_cells_is_the_corrected_well`.

## 8. Agreement with earlier analyses

On the same per-plate well profiles, CytoDxRx reproduces the correction tables of the pccma neuroblastoma pipeline (CHP-134 and SK-N-AS; largest relative difference $6 \times 10^{-8}$, the float32 precision of the stored tables, and identical layout amplitudes and standard errors), and the tilt of the cardiac fibrosis screen (amplitudes to six decimals).
These tests need the original data: `tests/test_equivalence_pccma.py` and `tests/test_equivalence_cardiac.py`.
