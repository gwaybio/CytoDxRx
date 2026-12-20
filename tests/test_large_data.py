"""CytoDxRx on real screens: what it corrects, and what it leaves alone.

These tests need data that is too large for the repository; see
``tests/large_data.py`` for where each dataset comes from. They are skipped
without it. To run them:

    export CYTODXRX_LARGE_DATA=1                          # CPJUMP1, downloaded once
    export CYTODXRX_CARDIAC_DIR=/path/to/cardiac_fibrosis_rescue_screen_profiling
    export CYTODXRX_CARDIAC_VALIDATION_PROFILES=/path/to/bulk_feature_selected.parquet
    uv run pytest -m large_data
"""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from large_data import (
    LARGE_DATA,
    SCREEN_WELL_MEDIANS,
    VALIDATION_PROFILES,
    RecoveryPlates,
    cardiac_screen_experiment,
    cardiac_validation_experiment,
    cpjump1_experiment,
    cpjump1_recovery_experiment,
)

from cytodxrx.discover import discover_corrections
from cytodxrx.experiment_file import read_experiment_file
from cytodxrx.plan.apply import apply_correction_plan

pytestmark = pytest.mark.large_data

KEY = ["Metadata_Plate", "Metadata_Well"]


def _approve_proposed(out: Path) -> Path:
    """Approve what discover proposed, as a person who agrees with it would."""
    plan = out / "correction_plan.yaml"
    plan.write_text(plan.read_text().replace("status: proposed", "status: approved"))
    return plan


def _status(result: object) -> dict[str, str]:
    return {e.technical_artifact: e.status for e in result.plan.entries}


def _standardized(
    profiles: pd.DataFrame, reference: pd.DataFrame, features: list[str]
) -> np.ndarray:
    """Divide each feature by its standard deviation over the reference wells.

    One scale per feature, the same before and after correction, so that every
    feature counts equally and a correction is not hidden by rescaling.
    """
    scale = reference[features].to_numpy(dtype=float).std(axis=0)
    return profiles[features].to_numpy(dtype=float) / np.where(scale > 0, scale, 1)


def _row_share(values: np.ndarray, rows: np.ndarray, plates: np.ndarray) -> float:
    """Mean over features of the share of within-plate variance between rows."""
    between = np.zeros(values.shape[1])
    total = np.zeros(values.shape[1])
    for plate in np.unique(plates):
        on_plate = plates == plate
        centered = values[on_plate] - values[on_plate].mean(axis=0)
        total += (centered**2).sum(axis=0)
        for row in np.unique(rows[on_plate]):
            in_row = rows[on_plate] == row
            between += in_row.sum() * centered[in_row].mean(axis=0) ** 2
    usable = total > 0
    return float(np.mean(between[usable] / total[usable]))


@pytest.mark.skipif(
    not VALIDATION_PROFILES.exists(),
    reason="set CYTODXRX_CARDIAC_DIR and CYTODXRX_CARDIAC_VALIDATION_PROFILES",
)
def test_validation_plates_keep_the_difference_between_cell_types(
    tmp_path: Path,
) -> None:
    # Failing and nonfailing DMSO sit in their own columns, so the control
    # columns hold different biology: lining them up would remove the difference
    # between the cell types. Both control-column corrections must be refused,
    # and whatever is applied must keep that difference.
    experiment = read_experiment_file(cardiac_validation_experiment(tmp_path))
    result = discover_corrections(experiment, tmp_path / "out")
    status = _status(result)
    grades = {e.technical_artifact: e.identifiability for e in result.plan.entries}
    assert grades["control_column_offset"] == "not_identifiable"
    assert grades["control_interior_offset"] == "not_identifiable"
    assert status["control_column_offset"] == "rejected"
    assert status["control_interior_offset"] == "rejected"

    corrected, _ = apply_correction_plan(
        _approve_proposed(tmp_path / "out"), result.profiles
    )
    platemaps = pd.concat(
        [
            pd.read_csv(path).assign(
                Metadata_Plate=path.name.removesuffix("_platemap.csv")
            )
            for path in Path(experiment.platemap_dir).glob("*_platemap.csv")
        ]
    ).rename(columns={"well_position": "Metadata_Well"})
    features = result.run.features

    def contrast(profiles: pd.DataFrame) -> np.ndarray:
        """Mean failing DMSO minus mean nonfailing DMSO, per feature."""
        annotated = profiles.merge(platemaps, on=KEY)
        dmso = annotated[annotated["treatment"] == "DMSO"]
        means = dmso.groupby("cell_type")[features].mean()
        return (means.loc["failing"] - means.loc["nonfailing"]).to_numpy()

    before, after = contrast(result.profiles), contrast(corrected)
    assert np.corrcoef(before, after)[0, 1] > 0.99
    assert np.linalg.norm(after) / np.linalg.norm(before) == pytest.approx(1, abs=0.05)


@pytest.mark.skipif(not SCREEN_WELL_MEDIANS.exists(), reason="set CYTODXRX_CARDIAC_DIR")
def test_screen_tilt_is_removed_and_replicates_still_agree(tmp_path: Path) -> None:
    # The 44 plates hold 11 platemaps whose compounds move between platemaps, so
    # the tilt can be learned on some and checked on others. Correcting it must
    # shrink the row effect of the compound wells and make wells alike less for
    # sharing a position, while replicates of a compound stay as distinct from
    # other compounds as before.
    # The tilt must be found and proposed. Its test weighs every feature
    # equally; pooled in plate-scaled units, a few features whose controls barely
    # vary carried the statistic and the tilt was missed (p of about 0.04).
    experiment = read_experiment_file(cardiac_screen_experiment(tmp_path))
    result = discover_corrections(experiment, tmp_path / "out")
    tilt = next(e for e in result.plan.entries if e.technical_artifact == "tilt")
    assert tilt.found
    assert tilt.status == "proposed"
    corrected, _ = apply_correction_plan(
        _approve_proposed(tmp_path / "out"), result.profiles
    )
    context = result.run.context
    compound = np.where(context.is_compound)[0]
    features = result.run.features

    def row_share(profiles: pd.DataFrame) -> float:
        values = _standardized(profiles, result.profiles, features)[compound]
        return _row_share(values, context.row[compound], context.plate[compound])

    def similarity(profiles: pd.DataFrame) -> dict[str, float]:
        """Median correlation of replicate pairs, same-well pairs and all others.

        Replicates of a compound sit in the same well on every plate of their
        platemap, so they share its tilt; pairs of different compounds in the same
        well of different platemaps share the tilt and nothing else.
        """
        values = _standardized(profiles, result.profiles, features)[compound]
        values -= values.mean(axis=1, keepdims=True)
        values /= np.linalg.norm(values, axis=1, keepdims=True)
        upper = np.triu_indices(len(compound), 1)
        correlation = (values @ values.T)[upper]
        names, wells = context.compound[compound], context.well[compound]
        layouts = context.plate_layout[compound]
        replicate = (names[:, None] == names[None, :])[upper]
        same_well = (
            (wells[:, None] == wells[None, :]) & (layouts[:, None] != layouts[None, :])
        )[upper]
        return {
            "replicates": float(np.median(correlation[replicate])),
            "same well": float(np.median(correlation[same_well])),
            "others": float(np.median(correlation[~replicate])),
        }

    # by chance alone the rows of a plate's compound wells hold about an eighth of
    # its variance (six rows of about forty wells); the tilt takes the share from
    # about 0.19 to about 0.16, half of the excess
    assert row_share(corrected) < 0.9 * row_share(result.profiles)
    before, after = similarity(result.profiles), similarity(corrected)
    # sharing a well made different compounds look alike (0.08 above other pairs
    # before, 0.02 after)
    assert after["same well"] - after["others"] < 0.5 * (
        before["same well"] - before["others"]
    )
    # replicates lose the tilt they shared, but stay as far above same-well pairs
    # of other compounds as before (0.38 before, 0.39 after)
    assert (
        after["replicates"] - after["same well"]
        >= (before["replicates"] - before["same well"]) - 0.005
    )


@pytest.mark.skipif(not LARGE_DATA, reason="set CYTODXRX_LARGE_DATA=1 to download")
def test_cpjump1_plates_get_no_correction(tmp_path: Path) -> None:
    # BR00117008 and BR00117009 share one compound platemap, so every compound
    # sits at one position on both plates: a tilt cannot be told apart from the
    # compounds. Their DMSO wells are scattered among the compounds, with no
    # column that holds only controls, so neither control-column offset has
    # columns to line up. CytoDxRx grades all three not identifiable, tests none
    # of them, and proposes nothing.
    experiment = read_experiment_file(cpjump1_experiment())
    result = discover_corrections(experiment, tmp_path / "out")
    entries = {e.technical_artifact: e for e in result.plan.entries}
    for artifact in ("control_column_offset", "control_interior_offset", "tilt"):
        assert entries[artifact].identifiability == "not_identifiable", artifact
        assert entries[artifact].status == "rejected", artifact
        assert not result.run.result(artifact).evidence.tested, artifact
    assert all(entry.status == "rejected" for entry in result.plan.entries)


def _recover_interior_offset(
    folder: Path, offset: float, *, interior_controls: bool = True
) -> tuple[RecoveryPlates, dict, np.ndarray, np.ndarray]:
    """Plant an offset on the recovery plates, discover, and apply what is proposed.

    Returns the plates, the plan entries by artifact, and the spiked and the
    corrected values, both in the row order of ``plates.unspiked``.
    """
    plates = cpjump1_recovery_experiment(
        folder, offset, interior_controls=interior_controls
    )
    result = discover_corrections(
        read_experiment_file(plates.experiment), folder / "out"
    )
    corrected, _ = apply_correction_plan(
        _approve_proposed(folder / "out"), result.profiles
    )
    rows = pd.MultiIndex.from_frame(plates.unspiked[KEY])
    features = list(plates.spread.columns)

    def aligned(profiles: pd.DataFrame) -> np.ndarray:
        return profiles.set_index(KEY).loc[rows, features].to_numpy()

    entries = {e.technical_artifact: e for e in result.plan.entries}
    return plates, entries, aligned(result.profiles), aligned(corrected)


def _rms_error_of_outer_wells(plates: RecoveryPlates, values: np.ndarray) -> float:
    """RMS difference of the outer DMSO from the unspiked plates, in spreads."""
    outer = plates.outer.to_numpy()
    spread = plates.spread.loc[plates.unspiked.loc[outer, "Metadata_Plate"]].to_numpy()
    unspiked = plates.unspiked.loc[outer, list(plates.spread.columns)].to_numpy()
    usable = spread > 0
    error = (values[outer] - unspiked)[usable] / spread[usable]
    return float(np.sqrt(np.mean(error**2)))


@pytest.mark.skipif(not LARGE_DATA, reason="set CYTODXRX_LARGE_DATA=1 to download")
def test_cpjump1_interior_offset_is_recovered(tmp_path: Path) -> None:
    # Four A549 plates of one platemap, with column 17 left to its five DMSO
    # wells, which are moved by 2 spreads of the plate's interior DMSO in every
    # feature. That column holds no compounds, so the interior offset can be
    # fitted from the DMSO wells among the compounds. Corrected, the outer wells
    # are 0.53 spreads (RMS) from where they were before the offset: 2 without
    # correction, 0.63 when each plate's own median difference of outer and
    # interior DMSO is subtracted. No other well moves.
    plates, entries, spiked, corrected = _recover_interior_offset(tmp_path, 2.0)
    assert entries["control_interior_offset"].identifiability == "by_design"
    assert entries["control_interior_offset"].status == "proposed"
    assert entries["control_column_offset"].status == "rejected"
    assert entries["tilt"].status == "rejected"

    outer, interior = plates.outer.to_numpy(), plates.interior.to_numpy()
    unspiked = plates.unspiked[list(plates.spread.columns)].to_numpy()
    assert np.array_equal(corrected[~outer], unspiked[~outer])
    assert _rms_error_of_outer_wells(plates, spiked) == pytest.approx(2.0)

    own_median = spiked.copy()
    plate = plates.unspiked["Metadata_Plate"].to_numpy()
    for name in dict.fromkeys(plate):
        on_plate = plate == name
        own_median[on_plate & outer] -= np.median(
            spiked[on_plate & outer], axis=0
        ) - np.median(spiked[on_plate & interior], axis=0)
    error = _rms_error_of_outer_wells(plates, corrected)
    assert error < 0.6
    assert error < _rms_error_of_outer_wells(plates, own_median)


@pytest.mark.skipif(not LARGE_DATA, reason="set CYTODXRX_LARGE_DATA=1 to download")
@pytest.mark.parametrize(
    ("offset", "interior_controls", "identifiability"),
    [(0.0, True, "by_design"), (2.0, False, "not_identifiable")],
    ids=["no offset", "no interior controls"],
)
def test_cpjump1_interior_offset_is_left_alone_without_evidence(
    tmp_path: Path, offset: float, interior_controls: bool, identifiability: str
) -> None:
    # Without a planted offset the test finds none (p = 0.075); without DMSO
    # among the compounds the outer column has nothing to be matched to. Either
    # way nothing is proposed and every well stays as it was.
    _, entries, spiked, corrected = _recover_interior_offset(
        tmp_path, offset, interior_controls=interior_controls
    )
    entry = entries["control_interior_offset"]
    assert entry.identifiability == identifiability
    assert entry.status == "rejected"
    assert np.array_equal(corrected, spiked)
