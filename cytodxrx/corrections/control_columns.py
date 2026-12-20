"""Corrections of the control columns.

**Control-column offset** (``control_column_offset``).
On many plates the control wells of one control column differ from those of
another by a plate-specific offset, although they hold the same substance.
Within each plate, control, kind of cells and feature, the control wells of each
control column are mapped, keeping their ranks, onto the pooled distribution of
the plate's wells of that control and kind in all control columns.
Only columns that hold controls and no compounds take part. Matching within one
kind of cells keeps the difference between kinds, which is biology: pooling a
column of mostly healthy cells with one of mostly failing cells would pull both
toward the mixture. Two controls (such as DMSO and a positive control) are kept
apart the same way.

**Control-to-interior offset** (``control_interior_offset``).
The columns outside the compound columns (usually the control columns at the
edges) can differ from the interior of the plate.
The outer wells are compared with a reference from the interior:

- ``reference="controls"`` (the default): plate by plate, the same control on
  the same kind of cells in the plate's compound columns. The same biology sits
  in both places, so the difference is technical; this is the comparison that
  makes the correction identifiable by design. Each plate's offset (difference
  of medians, in units of the plate's control spread) is shrunk toward the
  offsets of the experiment's other plates by empirical Bayes, and the outer
  wells move by minus it: a constant per plate, control, kind and feature.
  Without a real offset each plate gets about the others' mean, so the noise
  of a few interior controls moves it much less; an offset shared by the plates
  is kept, and a plate-specific one (such as the half of one column's offset
  that the control-column alignment leaves in all of a plate's controls) as
  far as the evidence supports. The pull is toward all plates, not a layout's,
  because a layout often has only two plates and nothing is shrunk with fewer
  than two others. A plate with fewer than two outer or reference wells is
  left as it is, with a note.
- ``reference="compounds"``: layout by layout, each outer column mapped,
  keeping ranks, onto the layout's compound wells, as the pccma neuroblastoma
  pipeline did. This assumes that most compounds have no
  effect, so the compound wells stand in for controls; a design grade does not
  cover it.

The two are the steps E3a and E3 of the pccma pipeline. They work in original
units.
"""

import numpy as np

from cytodxrx.correction import (
    Correction,
    CorrectionContext,
    Evidence,
    FittedCorrection,
)
from cytodxrx.correction_registry import register_correction
from cytodxrx.corrections.quantile_matching import match_to_reference
from cytodxrx.decision_rules import (
    MAD_TO_STANDARD_DEVIATION,
    MIN_WELLS_PER_GROUP,
    SCALE_EPSILON,
)
from cytodxrx.permutation_tests import between_group_share_test
from cytodxrx.position_map import shrink_amplitude

MEDIAN_STANDARD_ERROR_FACTOR = 1.2533
"""The standard error of the median of normal values over that of the mean,
``sqrt(pi / 2)``."""


def _control_wells_in_control_columns(context: CorrectionContext) -> np.ndarray:
    """Whether each well is a control well in a column without compounds."""
    return context.is_control & np.isin(context.column, context.control_only_columns)


@register_correction
class ControlColumnAlignment(Correction):
    """Line up the control columns of each plate."""

    technical_artifact = "control_column_offset"

    def detect(self, values: np.ndarray, context: CorrectionContext) -> Evidence:
        """Test whether the control columns of a plate differ.

        The statistic is the share of the within-plate variance of the control
        wells that lies between their columns, averaged over features; columns
        are shuffled among the control wells of each plate.

        Parameters
        ----------
        values : numpy.ndarray
            Wells by features, in original units.
        context : cytodxrx.correction.CorrectionContext
            The design of every well.

        Returns
        -------
        cytodxrx.correction.Evidence
            The permutation test, or untested with fewer than two control columns.
        """
        if len(context.control_only_columns) < MIN_WELLS_PER_GROUP:
            return Evidence.untested("fewer than two columns hold only controls")
        wells = _control_wells_in_control_columns(context)
        scale = values[wells].std(axis=0)
        usable = scale > 0
        standardized = values[np.ix_(wells, usable)] / scale[usable]
        # blocks of one plate, control and kind of cells: shuffling columns within
        # them keeps a difference between controls or kinds from looking like a
        # column difference
        return between_group_share_test(
            standardized,
            context.column[wells],
            context.within_kind(context.plate, context.compound)[wells],
            "share of the within-plate variance of the control wells of one control "
            "and kind of cells that lies between control columns",
        )

    def fit(self, values: np.ndarray, context: CorrectionContext) -> FittedCorrection:
        """Map the controls of each control column onto the plate's pooled controls.

        Parameters
        ----------
        values : numpy.ndarray
            Wells by features, in original units.
        context : cytodxrx.correction.CorrectionContext
            The design of every well.

        Returns
        -------
        cytodxrx.correction.FittedCorrection
            The shift of the control wells in control columns; 0 elsewhere.

        Raises
        ------
        ValueError
            With fewer than two control columns, or a plate on which no control
            on one kind of cells sits in two control columns.
        """
        columns = context.control_only_columns
        if len(columns) < MIN_WELLS_PER_GROUP:
            msg = "fewer than two columns hold only controls"
            raise ValueError(msg)
        wells = _control_wells_in_control_columns(context)
        shift = np.zeros_like(values)
        unmatched: dict[str, int] = {}
        for plate in dict.fromkeys(context.plate[wells]):
            on_plate = wells & (context.plate == plate)
            matched_any = False
            # the same control on the same kind of cells: two controls (such as
            # DMSO and a positive control) or two kinds are never pooled
            biology = context.within_kind(context.compound)
            for label in dict.fromkeys(biology[on_plate]):
                of_kind = on_plate & (biology == label)
                groups = [
                    group
                    for group in (
                        np.where(of_kind & (context.column == c))[0] for c in columns
                    )
                    if len(group)
                ]
                if len(groups) < MIN_WELLS_PER_GROUP:
                    # this control and kind sit in one control column only:
                    # nothing to compare them with, so they are left as they are
                    unmatched[str(plate)] = unmatched.get(str(plate), 0) + int(
                        of_kind.sum()
                    )
                    continue
                matched_any = True
                pooled = np.sort(np.vstack([values[g] for g in groups]), axis=0)
                for group in groups:
                    shift[group] = (
                        match_to_reference(values[group], pooled) - values[group]
                    )
            if not matched_any:
                msg = (
                    f"plate {plate}: no control on one kind of cells sits in two "
                    "control columns"
                )
                raise ValueError(msg)
        notes = [
            f"plate {plate}: {count} control wells whose control and kind of cells "
            "sit in one control column only were left as they are"
            for plate, count in unmatched.items()
        ]
        return FittedCorrection(
            shift, np.ones(values.shape[1], dtype=bool), notes=notes
        )


_REFERENCES = ("controls", "compounds")


def _standardize_within_blocks(values: np.ndarray, block: np.ndarray) -> np.ndarray:
    """Scale each feature to unit spread within each block of wells.

    Parameters
    ----------
    values : numpy.ndarray
        Wells by features.
    block : numpy.ndarray
        The block of each well.

    Returns
    -------
    numpy.ndarray
        The values divided, block by block, by each feature's standard
        deviation over the block's wells; a feature constant in a block is 0
        there.
    """
    standardized = np.zeros_like(values, dtype=float)
    for label in dict.fromkeys(block):
        rows = block == label
        spread = values[rows].std(axis=0)
        varies = spread > 0
        standardized[np.ix_(rows, varies)] = (
            values[np.ix_(rows, varies)] / spread[varies]
        )
    return standardized


def _outer_wells(context: CorrectionContext) -> np.ndarray:
    """Wells in use in a column that holds no compound on any plate."""
    in_use = context.role != "empty"
    return in_use & ~np.isin(context.column, context.compound_columns)


@register_correction
class ControlInteriorMatching(Correction):
    """Match the columns outside the compound columns to the interior."""

    technical_artifact = "control_interior_offset"
    requires = ("control_column_offset",)

    def __init__(self, reference: str = "controls") -> None:
        """Choose the interior reference of the outer columns.

        Parameters
        ----------
        reference : str, optional
            ``controls`` (default): the same control on the same kind of cells
            in the compound columns of the same plate. ``compounds``: the
            layout's compound wells, as the pccma pipeline did; this assumes
            most compounds have no effect.

        Raises
        ------
        ValueError
            For another reference.
        """
        if reference not in _REFERENCES:
            msg = f"reference must be one of {_REFERENCES}, got {reference!r}"
            raise ValueError(msg)
        self.reference = reference

    def _unit(self) -> str:
        """Name the unit within which outer and interior wells are compared."""
        return "plate" if self.reference == "controls" else "plate layout"

    def _pairs(self, context: CorrectionContext) -> list[tuple[np.ndarray, np.ndarray]]:
        """Pair each group of outer wells with its interior reference wells.

        With ``controls``, a group is the outer wells of one plate, control and
        kind of cells (all outer columns together, as the control-column
        alignment has lined them up), and its reference the wells of the same
        control and kind in the plate's compound columns. With ``compounds``, a
        group is an outer column of a plate layout, and its reference the
        layout's compound wells. Groups without reference wells are left out.
        """
        outer = _outer_wells(context)
        pairs = []
        if self.reference == "compounds":
            for layout in dict.fromkeys(context.plate_layout[outer]):
                in_layout = context.plate_layout == layout
                reference = np.where(context.is_compound & in_layout)[0]
                for column in sorted(set(context.column[outer & in_layout])):
                    rows = np.where(outer & in_layout & (context.column == column))[0]
                    if len(reference):
                        pairs.append((rows, reference))
            return pairs
        interior = context.is_control & np.isin(
            context.column, context.compound_columns
        )
        identity = context.within_kind(context.compound)
        for plate in dict.fromkeys(context.plate[outer]):
            on_plate = context.plate == plate
            for label in dict.fromkeys(identity[outer & on_plate]):
                rows = np.where(outer & on_plate & (identity == label))[0]
                reference = np.where(interior & on_plate & (identity == label))[0]
                if len(reference):
                    pairs.append((rows, reference))
        return pairs

    def _eligible_pairs(
        self, context: CorrectionContext
    ) -> tuple[list[tuple[np.ndarray, np.ndarray]], list[str]]:
        """Return the groups that are tested and fitted, and notes on the others.

        With ``controls``, a group with fewer than `MIN_WELLS_PER_GROUP` outer or
        reference wells is neither tested nor corrected; detection and fit use
        this one rule. With ``compounds``, every group takes part (the fit
        raises on one that is too small).
        """
        pairs = self._pairs(context)
        if self.reference == "compounds":
            return pairs, []
        eligible, notes = [], []
        for rows, reference in pairs:
            if min(len(rows), len(reference)) < MIN_WELLS_PER_GROUP:
                notes.append(
                    f"plate {context.plate[rows[0]]}: {len(rows)} outer and "
                    f"{len(reference)} interior wells of one control and kind; need "
                    f"at least {MIN_WELLS_PER_GROUP} of each, so they were left as "
                    "they are"
                )
            else:
                eligible.append((rows, reference))
        return eligible, notes

    def detect(self, values: np.ndarray, context: CorrectionContext) -> Evidence:
        """Test whether the outer columns differ from the interior compound wells.

        The statistic is the share of the variance within blocks that lies
        between the outer wells and their interior reference, averaged over
        features; the two labels are shuffled within each block: plate, control
        and kind of cells with ``controls``, plate layout with ``compounds``.
        With ``controls``, each feature is first scaled to unit spread within
        each block, so a plate's weight does not depend on its scale; with
        ``compounds``, by one spread per feature over all the wells compared.

        Parameters
        ----------
        values : numpy.ndarray
            Wells by features, in original units.
        context : cytodxrx.correction.CorrectionContext
            The design of every well.

        Returns
        -------
        cytodxrx.correction.Evidence
            The permutation test, or untested without outer or compound wells.
        """
        pairs, _ = self._eligible_pairs(context)
        if not pairs:
            return Evidence.untested(
                "no outer wells with interior reference wells of the same biology"
                if self.reference == "compounds"
                else f"no plate has at least {MIN_WELLS_PER_GROUP} outer and "
                f"{MIN_WELLS_PER_GROUP} interior wells of one control and kind"
            )
        outer_rows = np.concatenate([rows for rows, _ in pairs])
        reference_rows = np.unique(np.concatenate([ref for _, ref in pairs]))
        wells = np.concatenate([outer_rows, reference_rows])
        is_outer = np.r_[
            np.ones(len(outer_rows), bool), np.zeros(len(reference_rows), bool)
        ]
        block = (
            context.within_kind(context.plate, context.compound)
            if self.reference == "controls"
            else context.plate_layout.astype(str)
        )
        if self.reference == "controls":
            # each feature is scaled within each block (plate, control and kind),
            # over all its wells whatever their label, so that every plate weighs
            # the same whatever its spread, as in the fit and the shuffle
            standardized = _standardize_within_blocks(values[wells], block[wells])
        else:
            scale = values[wells].std(axis=0)
            standardized = values[np.ix_(wells, scale > 0)] / scale[scale > 0]
        return between_group_share_test(
            standardized,
            is_outer,
            block[wells],
            f"share of the variance within {self._unit()} that lies between the "
            f"outer columns and their interior reference ({self.reference})",
        )

    def fit(self, values: np.ndarray, context: CorrectionContext) -> FittedCorrection:
        """Fit the shift of the outer wells from their interior reference.

        With ``controls``, each plate's offset (the median of the outer wells of
        a control and kind minus that of the reference) is shrunk toward the
        offsets of the experiment's other plates, and the outer wells move by
        minus the shrunk offset; see `shrunk_plate_offsets`. A plate whose group
        has fewer than two outer or reference wells is left as it is, with a
        note. With ``compounds``, each outer column of a layout is mapped,
        keeping ranks, onto the layout's compound wells.

        Parameters
        ----------
        values : numpy.ndarray
            Wells by features, in original units.
        context : cytodxrx.correction.CorrectionContext
            The design of every well.

        Returns
        -------
        cytodxrx.correction.FittedCorrection
            The shift of the wells in outer columns; 0 elsewhere.

        Raises
        ------
        ValueError
            When no outer well has an interior reference (with ``controls``: no
            control wells among the compounds of the same control and kind);
            with ``controls``, when no plate has two outer and two reference
            wells; with ``compounds``, when any group has fewer.
        """
        pairs = self._pairs(context)
        if not pairs:
            what = (
                "no control wells among the compounds hold the outer columns' "
                "controls on the same kind of cells"
                if self.reference == "controls"
                else "no compound wells to match the outer columns to"
            )
            raise ValueError(what)
        if self.reference == "controls":
            eligible, notes = self._eligible_pairs(context)
            if not eligible:
                msg = (
                    f"no plate has at least {MIN_WELLS_PER_GROUP} outer and "
                    f"{MIN_WELLS_PER_GROUP} interior wells of one control and kind"
                )
                raise ValueError(msg)
            shift = _shift_by_shrunk_offsets(values, context, eligible)
        else:
            shift, notes = _match_onto_compounds(values, pairs), []
        n_left = int(_outer_wells(context).sum()) - sum(len(rows) for rows, _ in pairs)
        if n_left:
            notes.append(
                f"{n_left} outer wells have no interior reference and were left "
                "as they are"
            )
        return FittedCorrection(
            shift, np.ones(values.shape[1], dtype=bool), notes=notes
        )


def _robust_spread(values: np.ndarray) -> np.ndarray:
    """Return 1.4826 times the MAD of each column, at least `SCALE_EPSILON`."""
    mad = np.median(np.abs(values - np.median(values, axis=0)), axis=0)
    return np.maximum(MAD_TO_STANDARD_DEVIATION * mad, SCALE_EPSILON)


def plate_offset(
    outer: np.ndarray, reference: np.ndarray, plate_scale: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Estimate one plate's control-to-interior offset and its standard error.

    Parameters
    ----------
    outer : numpy.ndarray
        The outer wells of one control and kind of cells, by features.
    reference : numpy.ndarray
        The same control and kind among the plate's compound columns.
    plate_scale : numpy.ndarray
        1.4826 times the MAD of all the plate's control wells, per feature.

    Returns
    -------
    tuple of numpy.ndarray
        Per feature, in units of ``plate_scale``: the offset
        ``median(outer) - median(reference)``, and its standard error
        ``1.2533 * sqrt(s_o ** 2 / n_o + s_r ** 2 / n_r)``, with ``s`` 1.4826
        times the MAD of each set (the standard error of a median of normal
        values is 1.2533 times that of a mean).
    """
    offset = np.median(outer, axis=0) - np.median(reference, axis=0)
    error = MEDIAN_STANDARD_ERROR_FACTOR * np.sqrt(
        _robust_spread(outer) ** 2 / len(outer)
        + _robust_spread(reference) ** 2 / len(reference)
    )
    return offset / plate_scale, error / plate_scale


def shrunk_plate_offsets(offsets: np.ndarray, errors: np.ndarray) -> np.ndarray:
    """Shrink each plate's offset toward the other plates' (empirical Bayes).

    Feature by feature, `cytodxrx.position_map.shrink_amplitude` pulls each
    plate's offset toward the weighted mean of the other plates, as far as the
    plate-to-plate variance left after sampling error allows. With no real
    offset that variance is about 0 and every plate gets the common mean; an
    offset shared by the plates is kept; a plate-specific offset is kept as far
    as the evidence supports. The pull is toward all plates of the experiment
    with the same control and kind of cells, not toward a plate layout's
    plates: a layout often has only two, and with fewer than two other plates
    nothing is shrunk.

    Parameters
    ----------
    offsets : numpy.ndarray
        Plates by features, from `plate_offset`.
    errors : numpy.ndarray
        Their standard errors.

    Returns
    -------
    numpy.ndarray
        The shrunk offsets, plates by features.
    """
    shrunk = np.empty_like(offsets)
    for feature in range(offsets.shape[1]):
        estimates = {
            plate: (offsets[plate, feature], errors[plate, feature])
            for plate in range(offsets.shape[0])
        }
        for plate in range(offsets.shape[0]):
            shrunk[plate, feature] = shrink_amplitude(estimates, plate)
    return shrunk


def _shift_by_shrunk_offsets(
    values: np.ndarray,
    context: CorrectionContext,
    pairs: list[tuple[np.ndarray, np.ndarray]],
) -> np.ndarray:
    """Move each plate's outer wells by minus its shrunk offset.

    One offset is fitted per plate, control, kind of cells and feature, and the
    plates of one control and kind are shrunk together.
    """
    identity = context.within_kind(context.compound)
    shift = np.zeros_like(values)
    by_label: dict[int, list[tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]]
    by_label = {}
    for rows, reference in pairs:
        plate = context.plate[rows[0]]
        scale = _robust_spread(values[(context.plate == plate) & context.is_control])
        offset, error = plate_offset(values[rows], values[reference], scale)
        by_label.setdefault(int(identity[rows[0]]), []).append(
            (rows, offset, error, scale)
        )
    for groups in by_label.values():
        shrunk = shrunk_plate_offsets(
            np.array([offset for _, offset, _, _ in groups]),
            np.array([error for _, _, error, _ in groups]),
        )
        for (rows, _, _, scale), plate_shrunk in zip(groups, shrunk, strict=True):
            shift[rows] = -plate_shrunk * scale
    return shift


def _match_onto_compounds(
    values: np.ndarray, pairs: list[tuple[np.ndarray, np.ndarray]]
) -> np.ndarray:
    """Map each outer column of a layout onto the layout's compound wells."""
    shift = np.zeros_like(values)
    for rows, reference in pairs:
        if min(len(rows), len(reference)) < MIN_WELLS_PER_GROUP:
            msg = (
                f"{len(rows)} outer and {len(reference)} reference wells; need "
                f"at least {MIN_WELLS_PER_GROUP} of each"
            )
            raise ValueError(msg)
        shift[rows] = (
            match_to_reference(values[rows], np.sort(values[reference], axis=0))
            - values[rows]
        )
    return shift
