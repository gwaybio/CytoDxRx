# The statistics of CytoDxRx

This page explains **what CytoDxRx does in plain English**, followed by the **exact statistical derivation**, a hand-worked example, and executable doctests (`>>>`) run by `tests/test_statistics_document.py` so the prose, formulas, and code never drift apart.

Full bibliographic details for every citation appear in [CITATION.cff](https://github.com/WayScience/CytoDxRx/blob/main/CITATION.cff) and in the [References](#references) section below.

## Notation

- $x_{w,f}$: value of feature $f$ in well $w$, in the original units of the profiles.
- $p(w)$, $r(w)$, $c(w)$, $L(w)$: plate, row, column, and plate layout of well $w$.
- $u(w)$: control identity in a control well (e.g., DMSO).
- $k(w)$: biological kind of cells in well $w$ from `biology_columns` (one kind when none are given). By default, every correction compares only wells of the same kind (and, for controls, the same control) so biological differences between cell types or controls are never fitted as technical artifacts. The exception is the legacy pccma option `ControlInteriorMatching(reference="compounds")`, which pools compound wells across kinds within each layout and is never used by `discover`.
- Every correction is an **additive shift** $\delta_{w,f}$ in original units: $x'_{w,f} = x_{w,f} + \delta_{w,f}$. Because every cell in well $w$ receives the same shift, the median of the corrected cells equals the corrected well profile.

---

## 1. Plate scaling: common units for cell-count and tilt fitting

**In plain English.** Raw CellProfiler features live on wildly different scales (areas in thousands of pixels, correlations between −1 and 1, intensities in arbitrary units). Before fitting cell-count slopes or spatial tilt maps across plates, CytoDxRx puts every feature on a common scale using each plate's control wells, then converts the fitted shift back into original units before saving it.

**Derivation.** Following `pycytominer`'s `mad_robustize` and the normal-consistency median absolute deviation (MAD) scale of Rousseeuw & Croux (1993), for each plate $p$ and feature $f$:

$$
m_{p,f} = \operatorname{median}_{w \in C_p} x_{w,f}, \qquad
s_{p,f} = 1.4826 \cdot \operatorname{median}_{w \in C_p^{\text{rep}}} \lvert r_{w,f} \rvert, \qquad
z_{w,f} = \frac{x_{w,f} - m_{p,f}}{s_{p,f} + 10^{-18}}
$$

where $C_p$ are all control wells of plate $p$, $C_p^{\text{rep}} \subseteq C_p$ are the control wells in replicated `(control, kind)` strata (strata with at least 2 wells; singleton strata have identically zero residuals and are excluded, giving $s_{p,f} = 0$ if none qualify), and $r_{w,f} = x_{w,f} - \operatorname{median}_{v \in C_{p,u(w),k(w)}} x_{v,f}$ are within-stratum control residuals so biological spread between distinct controls or cell kinds does not inflate the technical scale $s_{p,f}$. A shift fitted in scaled units is converted back by $\delta^{\text{original}}_{w,f} = \delta^{\text{scaled}}_{w,f} \cdot s_{p(w),f}$.

A feature is included in plate-scaled corrections only if, on every plate, its raw control MAD is strictly positive ($s_{p,f} > 0$) and either $m_{p,f} = 0$ (preserving signed features like correlations or orientations) or $\lvert \text{MAD} / m_{p,f} \rvert > 10^{-3}$.

**Example.** Controls 1, 2, 3, 4, 10 and a compound well at 100: median is 3, absolute deviations are 2, 1, 0, 1, 7 (median 1), so $s = 1.4826$. A value of $4.4826$ is $(4.4826 - 3)/1.4826 = 1$ scaled unit, and a scaled shift of $2$ is $2 \times 1.4826 = 2.9652$ in original units.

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

---

## 2. Control-column and control-to-interior offsets

### 2a. Control-column offset (rank-averaged quantile alignment)

**In plain English.** Plates often put negative controls in two outer columns (for example columns 2 and 11). If one side of the plate runs warmer or evaporates faster, those two control columns disagree even though they hold identical DMSO. CytoDxRx lines up the control-only columns by mapping each column's sorted values onto the **rank-averaged** distribution across the control columns (Bolstad et al. 2003). Averaging sorted quantiles removes the column-to-column shift without inflating within-column spread (unlike pooling raw shifted values into a bimodal mixture).

**Derivation.** For each plate, control $u$, and cell kind $k$, let $G_1, \dots, G_C$ be the control-only columns containing $(u, k)$, with sizes $n_1, \dots, n_C$ and $m = \max_c n_c$. Each column is sorted and interpolated onto the common grid $q_j = (j + 0.5)/m$, then averaged across columns to form the sorted reference $u_{(1)} \le \dots \le u_{(m)}$:

$$
u_{(j+1)} = \frac{1}{C} \sum_{c=1}^{C} \operatorname{interp}\!\left(\tfrac{j + 0.5}{m};\ \tfrac{r + 0.5}{n_c},\ v^{(c)}_{(r+1)}\right)
$$

Each column's value of rank $k$ (stable sort preserving order of appearance for ties) is mapped onto $u$ at percentile $(k + 0.5)/n_c$:

$$
v_k \mapsto \operatorname{interp}\!\left(\tfrac{k + 0.5}{n};\ \tfrac{j + 0.5}{m},\ u_{(j+1)}\right), \qquad \delta_{w,f} = \text{mapped} - x_{w,f}
$$

**Example.** Column 2 holds $\{0, 1\}$ and column 11 holds $\{10, 11\}$ (both with spread 1). The rank-averaged reference is $\{5, 6\}$ (preserving spread 1), so column 2 shifts by $+5$ and column 11 shifts by $-5$.

```python
>>> from cytodxrx.corrections.quantile_matching import match_to_reference, rank_averaged_reference
>>> ref = rank_averaged_reference([np.array([[0.0], [1.0]]), np.array([[10.0], [11.0]])])
>>> [float(v) for v in ref[:, 0]]
[5.0, 6.0]
>>> mapped = match_to_reference(np.array([[3.0], [1.0], [2.0]]), np.array([[10.0], [20.0], [30.0], [40.0]]))
>>> [round(float(value), 3) for value in mapped[:, 0]]
[38.333, 11.667, 25.0]

```

### 2b. Control-to-interior offset (empirical Bayes across plates)

**In plain English.** Even after outer control columns agree with each other, they may still sit systematically above or below controls placed *inside* the compound region (Lundholt et al. 2003; Malo et al. 2006). Because a single plate often has only a handful of interior control wells, estimating the outer-minus-interior offset plate by plate can be noisy. CytoDxRx estimates each plate's offset and its sampling uncertainty, then uses empirical Bayes shrinkage across all plates of the screen so noisy single-plate fluctuations shrink toward the shared screen-wide offset while genuine plate-specific offsets are preserved.

**Derivation.** On each plate $p$, for each control $u$ and cell kind $k$, compare outer control wells $O_p$ ($n_O \ge 2$) against interior reference controls $R_p$ ($n_R \ge 2$) in units of the plate's within-stratum control spread $s_{p,f}$:

$$
d_{p,f} = \frac{\operatorname{median}(O_p) - \operatorname{median}(R_p)}{s_{p,f}}, \qquad
\sigma_{p,f} = \sqrt{\frac{c(n_O)^2}{n_O} + \frac{c(n_R)^2}{n_R}}
$$

where $c(n) = 1.0$ for $n = 2$ (median equals mean) and $c(n) = \sqrt{\pi/2} \approx 1.2533$ for $n \ge 3$ (asymptotic efficiency of the normal median). Using the pooled plate spread $s_{p,f}$ avoids noisy 2-well MAD estimates dominating inverse-variance weights; any feature with $s_{p,f} = 0$ on plate $p$ is excluded from shrinkage and left unshifted ($\delta = 0$) rather than dividing by a floor. Each $d_{p,f}$ is shrunk across plates via `shrink_amplitude` (Section 4d), and every outer well receives $\delta_{w,f} = -\hat d_{p,f} \, s_{p,f}$.

**Example.** Outer DMSO at $\{3, 4\}$ ($n_O=2$), interior DMSO at $\{0, 1\}$ ($n_R=2$), $s_p = 1$: $d_p = 3.5 - 0.5 = 3.0$, $\sigma_p = \sqrt{1/2 + 1/2} = 1.0$. Four plates with offsets $1, -1, 0, 0$ and $\sigma_p = 1$ have $Q = 2 < K - 1 = 3$, so $\hat\tau^2 = 0$ and all four shrink cleanly to the pooled mean $0.0$.

```python
>>> from cytodxrx.corrections.control_columns import plate_offset, shrunk_plate_offsets
>>> offset, error = plate_offset(np.array([[3.0], [4.0]]), np.array([[0.0], [1.0]]), np.array([1.0]))
>>> float(offset[0]), round(float(error[0]), 3)
(3.0, 1.0)
>>> [round(float(v), 3) for v in shrunk_plate_offsets(np.array([[1.0], [-1.0], [0.0], [0.0]]), np.ones((4, 1)))[:, 0]]
[0.0, 0.0, 0.0, 0.0]
>>> [round(float(v), 2) for v in shrunk_plate_offsets(np.array([[3.0], [3.2], [2.8], [3.0]]), np.full((4, 1), 0.93))[:, 0]]
[3.0, 3.0, 3.0, 3.0]

```

---

## 3. Cell count

**In plain English.** Cell density strongly shapes cell morphology (Snijder et al. 2009; Rezvani et al. 2022), and cell count alone can confound bioactivity benchmarks (Seal et al. 2026). However, in compound wells, low cell count is often a **biological** effect (cytotoxicity or growth inhibition). Therefore, CytoDxRx defaults to `cell_count_adjustment: none` (test and report only). When enabled, slopes are always learned **only from control wells** (within the same plate, column, control, and cell kind), using Huber-style leverage weights so a single near-empty control well cannot hijack the slope while preserving exact linear slopes on the original predictor scale.

**Derivation.** In plate-scaled units, center log cell counts and features within each `(plate, column, control, kind)` group:

$$
\tilde z_w = \log n_w - \overline{\log n}_{p(w),c(w),u(w),k(w)}, \qquad
\tilde y_{w,f} = z_{w,f} - \bar z_{p(w),c(w),u(w),k(w),f}
$$

With threshold $\ell = 3 \times 1.4826 \cdot \operatorname{median}_w \lvert \tilde z_w \rvert$, assign bounded-influence weights $w_w = \min(1, \ell / \lvert \tilde z_w \rvert)$ (taking $w_w = 1$ when $\tilde z_w = 0$ or the MAD is $0$), and fit the weighted least-squares slope through the origin:

$$
\beta_f = \frac{\sum_{w \in C} w_w\, \tilde z_w\, \tilde y_{w,f}}{\sum_{w \in C} w_w\, \tilde z_w^2}, \qquad
\delta_{w,f} = -\beta_f \, g_w
$$

| `cell_count_adjustment` | Covariate $g_w$ |
| ----------------------- | --------------- |
| `none` (default)        | Nothing is fitted or applied (cell count is tested and reported only). |
| `observed`              | Compound wells: $\log n_w$ centered within `(plate, kind)`, clipped to that group's 5th–95th percentiles **and** bounded by the control wells' observed centered log-count range (preventing linear extrapolation into extreme cytotoxicity). Control wells: $\tilde z_w$ clipped to the 5th–95th percentiles of `(plate, kind)`. |
| `technical`             | The row-plus-column map (Section 4b) of log counts centered within `(plate, kind, substance)` evaluated at well $w$'s position, ignoring $w$'s own compound-induced count. |

**Example.** Three controls in one column with log counts 1, 2, 3 and values $-2, 0, 2$: $\tilde z = (-1, 0, 1)$, $\tilde y = (-2, 0, 2)$, so $\beta = 2$. Compound wells with log counts 1, 2, 3 clip to $[-0.9, 0, 0.9]$, giving shifts $(1.8, 0, -1.8)$.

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

---

## 4. Tilt (shared spatial row-plus-column gradient)

### 4a. Compound profiles

**In plain English.** To estimate a plate-wide spatial gradient without mistaking active compounds for position effects, CytoDxRx centers compound wells within each `(plate, kind)` and averages replicates of each compound at the same position (or within each `(layout, well, kind)` under `layout_well`).

**Derivation.**

$$
P_{i,f} = \operatorname{mean}_{w \in i}\big(z_{w,f} - \bar z_{p(w),k(w),f}^{\text{compounds}}\big)
$$

### 4b. The additive map

**In plain English.** The spatial pattern is modeled as a row effect plus a column effect, using robust estimators (Tukey 1977 median polish / backfitting, as in Brideau et al. 2003, or winsorized least squares) so strong active hits cannot distort the map. Both the row levels and the column levels are centered around 0 separately so the row component never absorbs an arbitrary column constant.

**Derivation.** $T_f(r, c) = \rho_f(r) + \gamma_f(c) - \kappa_f$:

- **`median_backfit`** (default): Start from $P_{i,f} - \operatorname{median}_i P_{i,f}$, alternate six passes of row medians and column medians, then subtract $\operatorname{median}_r \rho_f(r)$ from $\rho_f$ and $\operatorname{median}_c \gamma_f(c)$ from $\gamma_f$, storing their negative sum in $\kappa_f$ (Tukey 1977).
- **`winsorized_least_squares`**: Fit OLS row + column indicators, clip residuals to $\operatorname{median} \pm 3 \times 1.4826 \cdot \text{MAD}$, refit once, and enforce sum-to-zero centering on present rows and columns.

**Example (median backfit).** A $3 \times 3$ additive table (row effects 0, 1, 2; column effects 0, 1, 2) with one $+10$ outlier at $(2, 2)$ recovers row and column levels $(-1, 0, 1)$ and predicts $2.0$ at $(2, 2)$, ignoring the outlier.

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

### 4c. Leave-one-layout-out amplitude per plate layout

**In plain English.** Different plate layouts (or batches) can experience the same spatial pattern at different strengths. To avoid in-sample overfitting bias — where regressing a layout onto a map that already includes that layout produces an amplitude near $1$ even on pure noise — when at least two layouts are present, CytoDxRx fits each layout $L$'s amplitude against the map learned from **all other layouts** ($T_{-L}$). With only a single layout, it falls back to the in-sample map and records a note in the plan.

**Derivation.**

- **`weighted_median_slope`** (default): Per feature, $b_f = \sum_i P_{i,f} T_{-L,i,f} / \sum_i T_{-L,i,f}^2$ with weight $e_f = \sum_i T_{-L,i,f}^2$; $a^{\text{LOO}}_L$ is the energy-weighted median of $b_f$ (averaging the two bracketing slopes if cumulative weight hits $0.5$ exactly).
- **`least_squares`**: $a^{\text{LOO}}_L = \sum_{i,f} P_{i,f} T_{-L,i,f} / \sum_{i,f} T_{-L,i,f}^2$.

Before shrinkage and application, each leave-one-layout-out amplitude and its 200 bootstrap draws are converted into the shared map $T$'s units by multiplying by:

$$
c_L = \frac{\langle T_{-L}, T \rangle}{\langle T, T \rangle}, \qquad
a_L = c_L \, a^{\text{LOO}}_L, \qquad
\sigma_L = \lvert c_L \rvert \, \sigma^{\text{LOO}}_L
$$

evaluated at layout $L$'s profile positions (layouts where $\langle T, T \rangle = 0$ have undefined scale conversion and are excluded from the shrinkage pool and left uncorrected). Standard errors $\sigma_L$ use `ddof=1` over the 200 bootstrap resamples.

```python
>>> from cytodxrx.position_map import least_squares_slope, weighted_median_slope
>>> map_values = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 2.0]])
>>> profiles = map_values * np.array([1.0, 2.0, 10.0])
>>> weighted_median_slope(profiles, map_values)
10.0
>>> round(least_squares_slope(profiles, map_values), 4)
7.1667

```

### 4d. Empirical Bayes shrinkage (DerSimonian–Laird)

**In plain English.** When a layout's amplitude (or a plate's control-to-interior offset) is noisy, empirical Bayes borrows strength across all $K$ layouts (or plates) by pulling noisy estimates toward the pooled average while trusting precise estimates.

**Derivation.** Using the DerSimonian & Laird (1986) random-effects moment estimator (Viechtbauer 2005) across all $K \ge 3$ units with estimates $a_i$ and standard errors $\sigma_i > 0$:

$$
w_i = \frac{1}{\sigma_i^2}, \qquad
\bar a_w = \frac{\sum w_i a_i}{\sum w_i}, \qquad
Q = \sum_{i=1}^{K} w_i (a_i - \bar a_w)^2, \qquad
\tau^2 = \max\!\left(0,\ \frac{Q - (K - 1)}{\sum w_i - \sum w_i^2 / \sum w_i}\right)
$$

With random-effects pooled mean $\mu = \frac{\sum a_i / (\sigma_i^2 + \tau^2)}{\sum 1 / (\sigma_i^2 + \tau^2)}$, the empirical Bayes posterior mean (Morris 1983) is:

$$
\hat a_L = \mu + \frac{\tau^2}{\tau^2 + \sigma_L^2}\,(a_L - \mu)
$$

The shrinkage weight lies in $[0, 1]$, so $\hat a_L$ always lies between $a_L$ and $\mu$ (verified by property test). When $K < 3$ or $\sigma_L = 0$, $\hat a_L = a_L$.

```python
>>> from cytodxrx.position_map import shrink_amplitude
>>> round(shrink_amplitude({"a": (1.0, 0.1), "b": (2.0, 0.1), "c": (3.0, 0.7)}, "c"), 4)
2.4167

```

### 4e. The shift

$$
\delta_{w,f} = -\hat a_{L(w)} \, T_f\big(r(w), c(w)\big) \cdot s_{p(w),f}
$$

With the default `control_effect = row_only`, wells outside the compound columns (control-only columns) receive only the centered row component $\rho_f(r)$ (no column offset leaks into outer control columns).

---

## 5. Detection: permutation tests

**In plain English.** By default, CytoDxRx proposes a correction only when its permutation test finds the artifact (though callers can explicitly override this via `discover --include` for an identifiable artifact or a custom `apply_when` in `run_corrections`). For each test, we shuffle the labels that create the artifact $B = 999$ times (keeping plate, control, and cell-kind structure intact) and ask how often pure chance produces a pattern as strong as the real data.

**Derivation.** Using the exact Monte Carlo permutation p-value of Phipson & Smyth (2010):

$$
p = \frac{1 + \#\{b : S_b \ge S_{\text{obs}} - \epsilon\}}{1 + B}
$$

where $\epsilon = 10^{-12} \max(1, \lvert S_{\text{obs}} \rvert)$ guards floating-point ties. With $B = 999$ shuffles (Marriott 1979; Jöckel 1986), p-value resolution is $0.001$, avoiding the Monte Carlo power loss of smaller $B$ at $\alpha = 0.01$. An artifact is found when $p \le 0.01$.

| Artifact                   | Statistic $S$ | Shuffled |
| -------------------------- | ------------- | -------- |
| `control_column_offset`    | Mean over features of within-block variance share explained by control column (standardized within blocks) | Column labels within each `(plate, control, kind)` |
| `control_interior_offset`  | Same variance share between outer control columns and interior controls | Outer/interior labels within each `(plate, control, kind)` |
| `cell_count`               | Mean over features of squared correlation $(\sum \tilde z \tilde y)^2 / (\sum \tilde z^2 \sum \tilde y^2)$ | Log cell counts within each `(plate, column, control, kind)` |
| `tilt`                     | Leave-one-layout-out Pearson correlation between held-out compound profiles (equal RMS per feature) and row+column means of other layouts (excluding overlapping compounds) | Positions within each `(layout, kind)` stratum at once, rebuilding all predictions |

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

---

## 6. Identifiability: what may be corrected

**In plain English.** A technical artifact can only be separated from biology if the plate design compares the same biology across different positions (by design), or places different compounds at different positions across multiple layouts (under the assumption that compounds are placed independently of position). If a position effect is completely confounded with biology (for instance, a single layout where every compound sits in one fixed well), CytoDxRx grades it `not_identifiable` and refuses to approve it.

**Derivation.** Two position groups are *linked by design* if the same control or compound on the same cell kind sits in both; they are *linked under an assumption* if both hold compounds of the same kind whose identities change across layouts. An artifact is `by_design` if design links connect all its groups, `under_assumption` if adding placement links connects them, and `not_identifiable` otherwise.

---

## 7. Apply: wells and single cells

Approved shifts are summed and added by `(Metadata_Plate, Metadata_Well)`:

$$
x'_{\text{cell},f} = x_{\text{cell},f} + \sum_{\text{approved}} \delta_{w(\text{cell}),f}
$$

Because every cell in a well gets the same constant shift, $\operatorname{median}(x + \delta) = \operatorname{median}(x) + \delta$: the median of a well's corrected cells equals its corrected well profile.

```python
>>> cells = np.array([1.0, 4.0, 9.0])
>>> shift = 2.5
>>> float(np.median(cells + shift)) == float(np.median(cells) + shift)
True

```

---

## References

- **Bolstad, B. M., Irizarry, R. A., Åstrand, M., & Speed, T. P. (2003).** A comparison of normalization methods for high density oligonucleotide array data based on variance and bias. *Bioinformatics*, 19(2), 185–193. https://doi.org/10.1093/bioinformatics/19.2.185
- **Brideau, C., Gunter, B., Pikounis, B., & Liaw, A. (2003).** Improved statistical methods for hit selection in high-throughput screening. *Journal of Biomolecular Screening*, 8(6), 634–647. https://doi.org/10.1177/1087057103258285
- **DerSimonian, R., & Laird, N. (1986).** Meta-analysis in clinical trials. *Controlled Clinical Trials*, 7(3), 177–188. https://doi.org/10.1016/0197-2456(86)90046-2
- **Jöckel, K.-H. (1986).** Finite sample properties and asymptotic efficiency of Monte Carlo tests. *The Annals of Statistics*, 14(1), 336–347. https://doi.org/10.1214/aos/1176349860
- **Lundholt, B. K., Scudder, K. M., & Pagliaro, L. (2003).** A simple technique for reducing edge effect in cell-based assays. *Journal of Biomolecular Screening*, 8(5), 566–570. https://doi.org/10.1177/1087057103256465
- **Malo, N., Hanley, J. A., Cerquozzi, S., Pelletier, J., & Nadon, R. (2006).** Statistical practice in high-throughput screening data analysis. *Nature Biotechnology*, 24(2), 167–175. https://doi.org/10.1038/nbt1186
- **Marriott, F. H. C. (1979).** Barnard's Monte Carlo tests: how many simulations? *Applied Statistics*, 28(1), 75–77. https://doi.org/10.2307/2346816
- **Morris, C. N. (1983).** Parametric empirical Bayes inference: theory and applications. *Journal of the American Statistical Association*, 78(381), 47–55. https://doi.org/10.1080/01621459.1983.10477920
- **Mpindi, J.-P., et al. (2015).** Impact of normalization methods on high-throughput screening data with high hit rates and drug testing with dose–response data. *Bioinformatics*, 31(23), 3815–3821. https://doi.org/10.1093/bioinformatics/btv455
- **Phipson, B., & Smyth, G. K. (2010).** Permutation P-values should never be zero: calculating exact P-values when permutations are randomly drawn. *Statistical Applications in Genetics and Molecular Biology*, 9(1), Article 39. https://doi.org/10.2202/1544-6115.1585
- **Rezvani, A., Bigverdi, M., & Rohban, M. H. (2022).** Image-based cell profiling enhancement via data cleaning methods. *PLOS ONE*, 17(5), e0267280. https://doi.org/10.1371/journal.pone.0267280
- **Rousseeuw, P. J., & Croux, C. (1993).** Alternatives to the median absolute deviation. *Journal of the American Statistical Association*, 88(424), 1273–1283. https://doi.org/10.1080/01621459.1993.10476408
- **Seal, S., et al. (2026).** Counting cells can accurately predict small-molecule bioactivity benchmarks. *Nature Communications*, 17(1), 2436. https://doi.org/10.1038/s41467-026-68725-5
- **Snijder, B., et al. (2009).** Population context determines cell-to-cell variability in endocytosis and virus infection. *Nature*, 461(7263), 520–523. https://doi.org/10.1038/nature08282
- **Tukey, J. W. (1977).** *Exploratory Data Analysis*. Addison-Wesley.
- **Viechtbauer, W. (2005).** Bias and efficiency of meta-analytic variance estimators in the random-effects model. *Journal of Educational and Behavioral Statistics*, 30(3), 261–293. https://doi.org/10.3102/10769986030003261
