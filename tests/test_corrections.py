"""Tests of the corrections on small cases worked out by hand."""

import dataclasses

import numpy as np
import pytest

from cytodxrx.correction import CorrectionContext
from cytodxrx.correction_pipeline import found
from cytodxrx.corrections.cell_count import CellCountAdjustment
from cytodxrx.corrections.control_columns import (
    ControlColumnAlignment,
    ControlInteriorMatching,
)
from cytodxrx.corrections.quantile_matching import match_to_reference
from cytodxrx.corrections.tilt import TiltCorrection
from cytodxrx.permutation_tests import permutation_evidence


def _context(  # noqa: PLR0917 - one argument per column of the design
    plate: list[str],
    role: list[str],
    column: list[int],
    row: list[int] | None = None,
    layout: list[int] | None = None,
    cell_count: list[float] | None = None,
    kind: list[str] | None = None,
) -> CorrectionContext:
    n = len(plate)
    row = row or [0] * n
    return CorrectionContext(
        features=("f",),
        plate=np.array(plate),
        well=np.array(
            [f"{chr(ord('A') + r)}{c:02d}" for r, c in zip(row, column, strict=True)]
        ),
        role=np.array(role),
        row=np.array(row),
        column=np.array(column),
        compound=np.array(
            [f"x{i}" if r == "compound" else None for i, r in enumerate(role)]
        ),
        plate_layout=np.array(layout or [1] * n),
        cell_count=np.array(cell_count, dtype=float)
        if cell_count
        else np.full(n, np.nan),
        n_rows=8,
        n_columns=12,
        kind=np.array(kind, dtype=object) if kind else None,
    )


def test_matching_keeps_ranks_and_interpolates_percentiles() -> None:
    # Ranks of 3, 1, 2 sit at percentiles 5/6, 1/6, 1/2. The reference 10, 20, 30, 40
    # sits at 1/8, 3/8, 5/8, 7/8, so 1/6 maps to 10 + (1/6 - 1/8) / (1/4) * 10 =
    # 11.667, 1/2 to 25 and 5/6 to 38.333.
    mapped = match_to_reference(
        np.array([[3.0], [1.0], [2.0]]), np.array([[10.0], [20.0], [30.0], [40.0]])
    )
    assert mapped[:, 0] == pytest.approx([38.3333333, 11.6666667, 25.0])


def test_control_columns_are_mapped_onto_the_pooled_controls() -> None:
    # Column 2 holds 0 and 1, column 11 holds 10 and 11; pooled 0, 1, 10, 11 at
    # percentiles 1/8 to 7/8. Two wells sit at 1/4 and 3/4, which map to 0.5 and
    # 10.5, so column 2 moves by 0.5 and 9.5 and column 11 by -9.5 and -0.5.
    context = _context(["P"] * 5, ["control"] * 4 + ["compound"], [2, 2, 11, 11, 5])
    values = np.array([[0.0], [1.0], [10.0], [11.0], [99.0]])
    shift = ControlColumnAlignment().fit(values, context).shift[:, 0]
    assert shift == pytest.approx([0.5, 9.5, -9.5, -0.5, 0.0])


def test_an_outer_column_can_be_mapped_onto_its_layouts_compounds() -> None:
    # The pccma rule, an option: column 2 (no compounds) holds 0 and 100; the
    # compounds 1, 2, 3, 4 are the reference, so 0 and 100 map to 1.5 and 3.5.
    context = _context(
        ["P"] * 6, ["control", "control"] + ["compound"] * 4, [2, 2, 5, 5, 6, 6]
    )
    values = np.array([[0.0], [100.0], [1.0], [2.0], [3.0], [4.0]])
    shift = ControlInteriorMatching(reference="compounds").fit(values, context).shift
    assert shift[:, 0] == pytest.approx([1.5, -96.5, 0, 0, 0, 0])


def test_cell_count_slope_and_effect() -> None:
    # Controls in one column with log counts 1, 2, 3 and values twice the centered
    # log count: the slope is 2. Compounds with log counts 1, 2, 3 are centered to
    # -1, 0, 1 and clipped to the plate's 5th and 95th percentiles (-0.9 and 0.9), so
    # their shifts are -2 * z = 1.8, 0, -1.8. Controls get -2 * (-0.9, 0, 0.9).
    e = np.e
    context = _context(
        ["P"] * 6,
        ["control"] * 3 + ["compound"] * 3,
        [2, 2, 2, 5, 6, 7],
        cell_count=[e, e**2, e**3, e, e**2, e**3],
    )
    values = np.array([[-2.0], [0.0], [2.0], [5.0], [5.0], [5.0]])
    fitted = CellCountAdjustment(mode="observed").fit(values, context)
    assert fitted.parameters["slopes"]["slope"].tolist() == pytest.approx([2.0])
    assert fitted.shift[:, 0] == pytest.approx([1.8, 0.0, -1.8, 1.8, 0.0, -1.8])


def test_wells_without_a_count_are_not_corrected() -> None:
    e = np.e
    context = _context(
        ["P"] * 4,
        ["control"] * 3 + ["compound"],
        [2, 2, 2, 5],
        cell_count=[e, e**2, e**3, np.nan],
    )
    fitted = CellCountAdjustment(mode="observed").fit(
        np.array([[-2.0], [0.0], [2.0], [7.0]]), context
    )
    assert fitted.shift[3, 0] == 0.0
    assert any("1 wells have no cell count" in note for note in fitted.notes)


def test_by_default_the_cell_count_is_not_adjusted() -> None:
    e = np.e
    context = _context(
        ["P"] * 3, ["control"] * 3, [2, 2, 2], cell_count=[e, e**2, e**3]
    )
    with pytest.raises(ValueError, match="not adjusted"):
        CellCountAdjustment().fit(np.zeros((3, 1)), context)
    with pytest.raises(ValueError, match="not one of"):
        CellCountAdjustment(mode="sometimes")


def test_cell_counts_that_do_not_vary_are_not_fitted() -> None:
    # equal counts in every control well leave no slope to fit (0 / 0)
    context = _context(["P"] * 4, ["control"] * 4, [2, 2, 2, 2], cell_count=[100.0] * 4)
    values = np.array([[1.0], [2.0], [3.0], [4.0]])
    adjustment = CellCountAdjustment(mode="observed")
    assert not adjustment.detect(values, context).tested
    with pytest.raises(ValueError, match="do not vary"):
        adjustment.fit(values, context)


def test_features_that_do_not_vary_leave_cell_count_untested() -> None:
    e = np.e
    context = _context(
        ["P"] * 3, ["control"] * 3, [2, 2, 2], cell_count=[e, e**2, e**3]
    )
    evidence = CellCountAdjustment(mode="observed").detect(np.ones((3, 1)), context)
    assert not evidence.tested


@pytest.mark.parametrize(
    ("observed", "null"),
    [(np.nan, np.zeros(5)), (1.0, np.array([0.0, np.nan])), (np.inf, np.zeros(5))],
    ids=["observed NaN", "null NaN", "observed infinite"],
)
def test_a_statistic_that_is_not_finite_is_not_evidence(
    observed: float, null: np.ndarray
) -> None:
    evidence = permutation_evidence(observed, null, "a statistic")
    assert not evidence.tested
    assert not found(evidence)


def test_bootstrap_samples_where_the_map_is_zero_are_skipped() -> None:
    # Three layouts, each on two plates; in each, three compounds in rows A to C of
    # one column hold -1, 0 and 1, so the map is the row level, 0 in row B. A
    # bootstrap resample of only the row B compound has no map energy, and its
    # amplitude would be 0 / 0.
    n_layouts, n_plates = 3, 2
    plates = [
        f"P{layout}{plate}"
        for layout in range(n_layouts)
        for plate in range(n_plates)
        for _ in range(3)
    ]
    n = len(plates)
    context = _context(
        plates,
        ["compound"] * n,
        [5] * n,
        row=[0, 1, 2] * (n // 3),
        layout=[int(plate[1]) for plate in plates],
    )
    values = np.array([[-1.0], [0.0], [1.0]] * (n // 3))
    fitted = TiltCorrection(
        replicate_grouping="layout_well", amplitude_method="least_squares"
    ).fit(values, context)
    errors = fitted.parameters["amplitudes"]["standard_error"]
    assert np.isfinite(errors).all()
    assert np.isfinite(fitted.shift).all()


def test_control_columns_are_matched_within_each_kind_of_cells() -> None:
    # Healthy DMSO holds 10 and failing DMSO 20, with no technical offset. Column 2
    # holds three healthy wells and one failing, column 11 one healthy and three
    # failing. Pooling the kinds would map both columns to 10, 10, 20, 20 and halve
    # the healthy-versus-failing difference; matching within each kind leaves
    # every well where it is.
    kind = ["healthy"] * 3 + ["failing"] + ["healthy"] + ["failing"] * 3
    context = _context(["P"] * 8, ["control"] * 8, [2] * 4 + [11] * 4, kind=kind)
    values = np.array([[10.0 if k == "healthy" else 20.0] for k in kind])
    shift = ControlColumnAlignment().fit(values, context).shift[:, 0]
    assert shift == pytest.approx(np.zeros(8))


def test_a_column_offset_is_found_within_each_kind_of_cells() -> None:
    # The same design with column 11 reading 4 higher than column 2 for both kinds:
    # within each kind, the two columns are pulled to their pooled distribution.
    kind = ["healthy", "healthy", "failing", "failing"] * 2
    column = [2] * 4 + [11] * 4
    context = _context(["P"] * 8, ["control"] * 8, column, kind=kind)
    base = {"healthy": [10.0, 11.0], "failing": [20.0, 21.0]}
    values = np.array(
        [
            [base[k][i % 2] + (4.0 if c == 11 else 0.0)]
            for i, (k, c) in enumerate(zip(kind, column))
        ]
    )
    shift = ControlColumnAlignment().fit(values, context).shift[:, 0]
    corrected = values[:, 0] + shift
    for k in ("healthy", "failing"):
        in_kind = np.array(kind) == k
        column_2 = corrected[in_kind & (np.array(column) == 2)]
        column_11 = corrected[in_kind & (np.array(column) == 11)]
        assert column_2 == pytest.approx(column_11)


def test_the_interior_offset_uses_the_shared_controls() -> None:
    # DMSO sits in outer column 2 and among the compounds of column 6, all at 0;
    # the compounds are at 10. The DMSO wells agree, so there is no offset: the
    # compound-versus-DMSO difference must not become a correction.
    role = ["control", "control", "control", "control", "compound", "compound"]
    column = [2, 2, 6, 6, 6, 6]
    context = _context(["P"] * 6, role, column)
    values = np.array([[0.0], [0.0], [0.0], [0.0], [10.0], [10.0]])
    shift = ControlInteriorMatching().fit(values, context).shift[:, 0]
    assert shift == pytest.approx(np.zeros(6))


def test_an_interior_offset_of_the_shared_controls_is_removed() -> None:
    # The same plate with the outer DMSO 3 higher than the interior DMSO.
    role = ["control", "control", "control", "control", "compound", "compound"]
    context = _context(["P"] * 6, role, [2, 2, 6, 6, 6, 6])
    values = np.array([[3.0], [4.0], [0.0], [1.0], [10.0], [10.0]])
    shift = ControlInteriorMatching().fit(values, context).shift[:, 0]
    assert shift == pytest.approx([-3.0, -3.0, 0.0, 0.0, 0.0, 0.0])


def test_the_interior_offset_is_matched_plate_by_plate() -> None:
    # Two replicate plates of one layout that differ in level and spread. Each has
    # outer DMSO in column 2, and interior DMSO and a compound in column 6. Plate
    # P has no offset (outer and interior DMSO at 50 and 51); plate Q's outer DMSO
    # (60, 65) is 20 above its interior DMSO (40, 45). Matched within each plate,
    # P stays and Q's outer DMSO moves by -20. Pooled over the layout, the outer
    # wells 50, 51, 60, 65 would be mapped onto 40, 45, 50, 51: P's would move by
    # -10 and -6, and Q's by -10 and -14.
    plate = ["P"] * 5 + ["Q"] * 5
    role = ["control"] * 4 + ["compound"]
    context = _context(plate, role * 2, [2, 2, 6, 6, 6] * 2)
    values = np.array([[50.0, 51.0, 50.0, 51.0, 0.0, 60.0, 65.0, 40.0, 45.0, 0.0]]).T
    shift = ControlInteriorMatching().fit(values, context).shift[:, 0]
    assert shift == pytest.approx([0, 0, 0, 0, 0, -20, -20, 0, 0, 0])


def test_without_an_offset_the_noise_of_few_interior_controls_is_shrunk() -> None:
    # Eight plates of pure noise, as in the simulation: sixteen outer DMSO wells
    # in column 2, eight interior DMSO wells and a compound in column 6, each
    # plate at its own level and scale. Each plate's own median difference is
    # noise of about 0.5 of its scale. Shrunk toward the
    # other plates, whose differences vary about as much as their noise
    # explains, the outer wells move by much less. Over 20 experiments, the
    # median ratio of the shift to the plate's own difference is below 0.6
    # (shrinkage does not remove it all: the plate-to-plate variance, estimated
    # from few wells, is often above 0).
    plates, roles, columns = [], [], []
    for plate in range(8):
        plates += [f"P{plate}"] * 25
        roles += ["control"] * 24 + ["compound"]
        columns += [2] * 16 + [6] * 9
    context = _context(plates, roles, columns)
    outer = np.array(columns) == 2
    interior = ~outer & context.is_control
    plate_number = np.array([int(p[1:]) for p in plates])
    level, scale = 10.0 * plate_number, 1.0 + plate_number / 4
    ratios = []
    for seed in range(20):
        noise = np.random.default_rng(seed).normal(size=len(plates))
        values = (level + scale * noise)[:, None]
        shift = ControlInteriorMatching().fit(values, context).shift[:, 0] / scale
        own = [
            np.median(noise[outer & (context.plate == p)])
            - np.median(noise[interior & (context.plate == p)])
            for p in dict.fromkeys(plates)
        ]
        ratios.append(np.abs(shift[outer]).mean() / np.abs(own).mean())
    assert np.median(ratios) < 0.6


def test_a_plate_without_enough_interior_controls_is_left_with_a_note() -> None:
    # Plate P has two interior DMSO wells; plate Q only one, so Q's outer wells
    # cannot be matched and are left as they are.
    plate = ["P"] * 5 + ["Q"] * 4
    role = ["control"] * 4 + ["compound"] + ["control"] * 3 + ["compound"]
    column = [2, 2, 6, 6, 6, 2, 2, 6, 6]
    context = _context(plate, role, column)
    values = np.array([[3.0, 4.0, 0.0, 1.0, 50.0, 3.0, 4.0, 0.0, 50.0]]).T
    fitted = ControlInteriorMatching().fit(values, context)
    assert fitted.shift[:, 0] == pytest.approx([-3, -3, 0, 0, 0, 0, 0, 0, 0])
    assert any("plate Q" in note for note in fitted.notes)


def test_detection_uses_only_the_groups_the_fit_corrects() -> None:
    # Plate P has eight outer and eight interior DMSO wells that agree (noise).
    # Plates Q0 to Q3 each have eight outer DMSO wells 50 above their single
    # interior DMSO well: too few interior wells to fit, so they are left as
    # they are, and they must not make the test find an offset either.
    rng = np.random.default_rng(0)
    plates, roles, columns = ["P"] * 17, ["control"] * 16 + ["compound"], []
    columns += [2] * 8 + [6] * 9
    values = list(rng.normal(size=17))
    for q in range(4):
        plates += [f"Q{q}"] * 10
        roles += ["control"] * 9 + ["compound"]
        columns += [2] * 8 + [6] * 2
        values += [*(50 + rng.normal(size=8)), 0.0, 0.0]
    context = _context(plates, roles, columns)
    values = np.array(values)[:, None]
    correction = ControlInteriorMatching()
    assert not found(correction.detect(values, context))
    fitted = correction.fit(values, context)
    assert (fitted.shift[np.array(plates) != "P"] == 0).all()
    assert sum("plate Q" in note for note in fitted.notes) == 4


def test_the_interior_offset_test_does_not_depend_on_plate_scale() -> None:
    # Plate P's eight outer DMSO wells are 2 above its eight interior DMSO wells;
    # plate Q has no offset. Multiplying Q by 1,000 changes nothing within either
    # plate, so the statistic must not change (with one spread per feature over
    # both plates, Q's noise drowned out P's offset).
    rng = np.random.default_rng(0)
    plates = ["P"] * 17 + ["Q"] * 17
    roles = (["control"] * 16 + ["compound"]) * 2
    columns = ([2] * 8 + [6] * 9) * 2
    context = _context(plates, roles, columns)
    noise = rng.normal(size=34)
    offset = np.where((np.array(plates) == "P") & (np.array(columns) == 2), 2.0, 0)
    values = (noise + offset)[:, None]
    rescaled = values * np.where(np.array(plates) == "Q", 1000.0, 1.0)[:, None]
    correction = ControlInteriorMatching()
    statistic = correction.detect(values, context).statistic
    assert correction.detect(rescaled, context).statistic == pytest.approx(statistic)
    assert found(correction.detect(rescaled, context))


def test_without_shared_controls_the_interior_offset_is_not_fitted() -> None:
    context = _context(
        ["P"] * 6, ["control", "control"] + ["compound"] * 4, [2, 2, 5, 5, 6, 6]
    )
    values = np.array([[0.0], [100.0], [1.0], [2.0], [3.0], [4.0]])
    with pytest.raises(ValueError, match="no control wells among the compounds"):
        ControlInteriorMatching().fit(values, context)


def test_the_cell_count_slope_is_fitted_within_each_kind_of_cells() -> None:
    # Two donors share a control column. Within each donor the feature does not
    # follow the count; donor B has more cells and a higher feature. Pooled, the
    # donors would make a slope; within each donor there is none.
    e = np.e
    kind = ["A", "A", "B", "B"]
    context = _context(
        ["P"] * 4,
        ["control"] * 4,
        [2] * 4,
        cell_count=[e, e**1.2, e**3, e**3.2],
        kind=kind,
    )
    values = np.array([[1.0], [1.0], [3.0], [3.0]])
    fitted = CellCountAdjustment(mode="observed").fit(values, context)
    assert fitted.parameters["slopes"]["slope"].tolist() == pytest.approx([0.0])


def test_two_controls_in_the_control_columns_are_never_pooled() -> None:
    # DMSO at 10 and a positive control at 20, with no technical offset: column 2
    # holds three DMSO wells and one positive control, column 11 one DMSO and three
    # positive controls. Pooled, both columns would map to 10, 10, 20, 20 and
    # halve the difference between the controls; matched within each control,
    # nothing moves.
    control = ["DMSO"] * 3 + ["POS"] + ["DMSO"] + ["POS"] * 3
    context = dataclasses.replace(
        _context(["P"] * 8, ["control"] * 8, [2] * 4 + [11] * 4),
        compound=np.array(control, dtype=object),
    )
    values = np.array([[10.0 if c == "DMSO" else 20.0] for c in control])
    shift = ControlColumnAlignment().fit(values, context).shift[:, 0]
    assert shift == pytest.approx(np.zeros(8))


def test_the_cell_count_slope_is_fitted_within_each_control() -> None:
    # DMSO and a positive control share a column; each has counts that vary but
    # features that do not. The controls differ in both count and feature, which
    # would make a slope if pooled; within each control there is none.
    e = np.e
    context = dataclasses.replace(
        _context(
            ["P"] * 8,
            ["control"] * 8,
            [2] * 8,
            cell_count=[e**4, e**4.1, e**4.2, e**4.3, e**5, e**5.1, e**5.2, e**5.3],
        ),
        compound=np.array(["DMSO"] * 4 + ["POS"] * 4, dtype=object),
    )
    values = np.array([[10.0]] * 4 + [[20.0]] * 4)
    fitted = CellCountAdjustment(mode="observed").fit(values, context)
    assert fitted.parameters["slopes"]["slope"].tolist() == pytest.approx([0.0])


def test_names_with_the_separator_do_not_merge_groups() -> None:
    # Joined as text, plate "P|cell_type=x" of kind "cell_type=y" and plate "P" of
    # kind "cell_type=x|cell_type=y" would read the same.
    context = _context(
        ["P|cell_type=x", "P"],
        ["control", "control"],
        [2, 2],
        kind=["cell_type=y", "cell_type=x|cell_type=y"],
    )
    labels = context.within_kind(context.plate)
    assert labels[0] != labels[1]


def _two_kinds_by_row() -> CorrectionContext:
    """Two layouts, each on two plates; kind A compounds in rows A to D, kind B
    compounds in rows E to H, moving between columns 3 to 6 across layouts, and
    controls of both kinds in every row (A in column 2, B in column 11)."""
    plate, role, column, row, layout, kind, compound = [], [], [], [], [], [], []
    for layout_number in range(2):
        for plate_number in range(2):
            for r in range(8):
                for c in range(3, 7):
                    plate.append(f"P{layout_number}{plate_number}")
                    role.append("compound")
                    column.append(3 + (c - 3 + layout_number) % 4)
                    row.append(r)
                    layout.append(layout_number)
                    kind.append("A" if r < 4 else "B")
                    compound.append(f"K{layout_number}{r}{c}")
                for c, k in ((2, "A"), (11, "B")):
                    plate.append(f"P{layout_number}{plate_number}")
                    role.append("control")
                    column.append(c)
                    row.append(r)
                    layout.append(layout_number)
                    kind.append(k)
                    compound.append("DMSO")
    context = _context(plate, role, column, row=row, layout=layout, kind=kind)
    return dataclasses.replace(context, compound=np.array(compound, dtype=object))


def test_the_tilt_map_leaves_kinds_of_cells_alone() -> None:
    # Kind A compounds read 4 and kind B compounds 6, with no position effect:
    # their rows differ only because the kinds sit in different rows. Pooled, the
    # map would take the difference for a tilt; centered within each kind, it
    # finds nothing.
    context = _two_kinds_by_row()
    rng = np.random.default_rng(0)
    level = np.where(context.kind == "A", 4.0, 6.0)
    values = (level + rng.normal(scale=0.01, size=context.n_wells))[:, None]
    fitted = TiltCorrection().fit(values, context)
    assert np.abs(fitted.shift).max() < 0.1


def test_the_technical_count_map_leaves_kinds_of_cells_alone() -> None:
    # The same design: kind A compounds have log count 4, kind B 6, and the
    # feature follows the count with slope 1 inside each control group. The count
    # map is fitted within each kind, so the kinds' positions give it nothing
    # and the compound wells are not moved.
    context = _two_kinds_by_row()
    wiggle = np.where(context.row % 2 == 0, 0.5, -0.5)
    log_count = np.where(
        context.is_control, 5.0 + wiggle, np.where(context.kind == "A", 4.0, 6.0)
    )
    context = dataclasses.replace(context, cell_count=np.exp(log_count))
    values = log_count[:, None].copy()
    fitted = CellCountAdjustment(mode="technical").fit(values, context)
    assert fitted.parameters["slopes"]["slope"].tolist() == pytest.approx([1.0])
    assert np.abs(fitted.shift[context.is_compound]).max() < 0.1
