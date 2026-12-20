"""Real datasets for the large-data tests, found locally or downloaded on request.

The tests in ``tests/test_large_data.py`` run CytoDxRx on real screens. Their data
is too large to keep in the repository, so each dataset is prepared here, in a
cache folder, as an experiment file that `cytodxrx.experiment_file` can read.

- **CPJUMP1 pilot** (public): plates BR00117008 and BR00117009 of the JUMP
  pilot, which share one compound platemap. The profiles (about 7 MB each) come
  from the Cell Painting Gallery and the platemaps from the CPJUMP1 repository.
  They are downloaded only when ``CYTODXRX_LARGE_DATA=1``.
- **CPJUMP1 recovery plates** (public): the A549 compound plates BR00117015,
  BR00117016, BR00117017 and BR00117019, of the same platemap, for a test that
  plants a known control-to-interior offset. Downloaded with the pilot; each
  file's SHA-256 is pinned in ``CPJUMP1_RECOVERY_DIGESTS``.
- **Cardiac fibrosis screen** (not yet public): the 44 plates (11 platemaps) of
  the screen, from the cached well medians of its position correction, and the
  five validation plates, from their uncorrected well-level profiles. The
  platemaps come from the profiling repository. Set:

  - ``CYTODXRX_CARDIAC_DIR``: the ``cardiac_fibrosis_rescue_screen_profiling``
    repository (platemaps, and the screen's ``well_medians.parquet``);
  - ``CYTODXRX_CARDIAC_VALIDATION_PROFILES``: the validation plates' uncorrected
    ``bulk_feature_selected.parquet``.

The cache folder is ``CYTODXRX_DATA_DIR``, by default ``~/.cache/cytodxrx``.
"""

import dataclasses
import hashlib
import os
import urllib.request
from pathlib import Path

import pandas as pd
import yaml

LARGE_DATA = os.environ.get("CYTODXRX_LARGE_DATA") == "1"
DATA_DIR = Path(
    os.environ.get("CYTODXRX_DATA_DIR", Path.home() / ".cache" / "cytodxrx")
)
# resolved now: the experiment files written below sit in a temporary folder, and
# a relative path in them would be read against that folder
CARDIAC_DIR = Path(os.environ.get("CYTODXRX_CARDIAC_DIR", "/nonexistent")).resolve()
VALIDATION_PROFILES = Path(
    os.environ.get("CYTODXRX_CARDIAC_VALIDATION_PROFILES", "/nonexistent")
).resolve()
SCREEN_WELL_MEDIANS = (
    CARDIAC_DIR
    / "4.image_based_profiling"
    / "3a.position_correction"
    / "well_medians.parquet"
)

CPJUMP1_PLATES = ("BR00117008", "BR00117009")
CPJUMP1_PROFILES = (
    "https://cellpainting-gallery.s3.amazonaws.com/cpg0000-jump-pilot/source_4/"
    "workspace/profiles/2020_11_04_CPJUMP1/{plate}/{plate}.csv.gz"
)
CPJUMP1_PLATEMAPS = (
    "https://raw.githubusercontent.com/jump-cellpainting/"
    "2024_Chandrasekaran_NatureMethods_CPJUMP1/main/metadata/platemaps/"
    "2020_11_04_CPJUMP1/"
)
CPJUMP1_PLATEMAP = "JUMP-Target-1_compound_platemap"
CPJUMP1_RECOVERY_DIGESTS = {
    "BR00117015": "65588a3f07d451d45f2d53f6f461fc6656b9fea88f4ebed181943c694a2f309c",
    "BR00117016": "db0caf7d355097ef480bea7d6b1f6dabc11dc4e059d227f6e30b212024318e60",
    "BR00117017": "2492f32e3616eb1cbf1c93a2b24bc1c970fc989f4f629ed908f075d321cf8b28",
    "BR00117019": "330f4a3370d8296ea6bff3834f99c7887cda7cd8f80c7aef9d32110ae435b809",
}
# the column of the platemap left to its DMSO wells: it holds five, and eleven
# compounds that the recovery plates leave out
CPJUMP1_RECOVERY_COLUMN = 17


def _fetch(url: str, target: Path) -> Path:
    """Download a file once into the cache; later calls reuse it."""
    if not target.exists():
        target.parent.mkdir(parents=True, exist_ok=True)
        partial = target.with_name(target.name + ".partial")
        urllib.request.urlretrieve(url, partial)
        partial.replace(target)
    return target


def _write_experiment_file(folder: Path, contents: dict) -> Path:
    """Write ``experiment.yaml`` in a dataset's folder and return its path."""
    path = folder / "experiment.yaml"
    path.write_text(yaml.safe_dump({"cytodxrx_experiment": 1, **contents}))
    return path


def _cpjump1_platemap(folder: Path) -> pd.DataFrame:
    """Download the CPJUMP1 compound platemap; return it with its barcodes."""
    barcodes = _fetch(
        CPJUMP1_PLATEMAPS + "barcode_platemap.csv",
        DATA_DIR / "cpjump1" / "barcodes.csv",
    )
    platemap_text = _fetch(
        CPJUMP1_PLATEMAPS + f"platemap/{CPJUMP1_PLATEMAP}.txt",
        DATA_DIR / "cpjump1" / f"{CPJUMP1_PLATEMAP}.txt",
    )
    folder.mkdir(parents=True, exist_ok=True)
    pd.read_csv(barcodes).to_csv(folder / "barcodes.csv", index=False)
    return pd.read_csv(platemap_text, sep="\t")


def _cpjump1_profiles(
    plates: tuple[str, ...], digests: dict | None = None
) -> pd.DataFrame:
    """Download CPJUMP1 well profiles: plate, well and numeric features."""
    profiles = []
    for plate in plates:
        raw = _fetch(
            CPJUMP1_PROFILES.format(plate=plate),
            DATA_DIR / "cpjump1" / f"{plate}.csv.gz",
        )
        if digests is not None:
            digest = hashlib.sha256(raw.read_bytes()).hexdigest()
            if digest != digests[plate]:
                msg = f"{raw} has SHA-256 {digest}, expected {digests[plate]}"
                raise ValueError(msg)
        profiles.append(pd.read_csv(raw))
    combined = pd.concat(profiles, ignore_index=True)
    if "Metadata_Plate" not in combined:
        combined["Metadata_Plate"] = combined["Metadata_Assay_Plate_Barcode"]
    metadata = [column for column in combined if column.startswith("Metadata_")]
    features = combined.drop(columns=metadata).select_dtypes("number")
    return combined[["Metadata_Plate", "Metadata_Well"]].join(features)


def _write_cpjump1_experiment(
    folder: Path,
    plates: tuple[str, ...],
    platemap: pd.DataFrame,
    profiles: pd.DataFrame,
) -> Path:
    """Write a CPJUMP1 dataset's platemap, barcodes, profiles and experiment file."""
    platemaps = folder / "platemaps"
    platemaps.mkdir(parents=True, exist_ok=True)
    platemap.to_csv(platemaps / f"{CPJUMP1_PLATEMAP}.csv", index=False)
    table = pd.read_csv(folder / "barcodes.csv")
    table[table["Assay_Plate_Barcode"].isin(plates)].to_csv(
        folder / "barcode_platemap.csv", index=False
    )
    profiles.to_parquet(folder / "profiles.parquet", index=False)
    return _write_experiment_file(
        folder,
        {
            "plate_format": 384,
            "barcode_file": "barcode_platemap.csv",
            "platemap_dir": "platemaps",
            "barcode_columns": {
                "plate": "Assay_Plate_Barcode",
                "platemap": "Plate_Map_Name",
            },
            "platemap_columns": {
                "well": "well_position",
                "compound": "broad_sample",
                "solvent": "solvent",
            },
            "profiles": "profiles.parquet",
            "biology_columns": [],
        },
    )


def cpjump1_experiment() -> Path:
    """Download the two CPJUMP1 compound plates and write their experiment file.

    Returns
    -------
    pathlib.Path
        The experiment file. DMSO wells have no ``broad_sample``.
    """
    folder = DATA_DIR / "cpjump1"
    platemap = _cpjump1_platemap(folder)
    profiles = _cpjump1_profiles(CPJUMP1_PLATES)
    return _write_cpjump1_experiment(folder, CPJUMP1_PLATES, platemap, profiles)


@dataclasses.dataclass(frozen=True)
class RecoveryPlates:
    """The CPJUMP1 recovery plates, with or without a planted offset.

    Attributes
    ----------
    experiment : pathlib.Path
        The experiment file of the plates as CytoDxRx reads them.
    unspiked : pandas.DataFrame
        The same profiles before the offset was planted.
    spread : pandas.DataFrame
        Plates by features: the standard deviation of each plate's interior
        DMSO wells, the unit of the planted offset.
    outer : pandas.Series
        Whether each row of ``unspiked`` is a DMSO well of the recovery column.
    interior : pandas.Series
        Whether each row of ``unspiked`` is a DMSO well among the compounds.
    """

    experiment: Path
    unspiked: pd.DataFrame
    spread: pd.DataFrame
    outer: pd.Series
    interior: pd.Series


def cpjump1_recovery_experiment(
    folder: Path, offset: float = 0.0, *, interior_controls: bool = True
) -> RecoveryPlates:
    """Write the four CPJUMP1 A549 plates with a known control-to-interior offset.

    Column 17 of the platemap keeps only its five DMSO wells, so it is a column
    without compounds whose controls sit among the compounds' DMSO wells. Its
    DMSO wells are moved by ``offset`` times each plate's spread of the
    interior DMSO wells, in every feature.

    Parameters
    ----------
    folder : pathlib.Path
        Where to write the dataset.
    offset : float, optional
        The planted offset, in spread units.
    interior_controls : bool, optional
        False drops the DMSO wells among the compounds, so the outer column has
        nothing to be matched to.

    Returns
    -------
    RecoveryPlates
        The experiment file, and the profiles before the offset.
    """
    plates = tuple(CPJUMP1_RECOVERY_DIGESTS)
    platemap = _cpjump1_platemap(folder)
    in_column = platemap["well_position"].str[1:].astype(int) == CPJUMP1_RECOVERY_COLUMN
    dmso = platemap["broad_sample"].isna()
    outer_wells = platemap.loc[dmso & in_column, "well_position"]
    interior_wells = platemap.loc[dmso & ~in_column, "well_position"]
    keep = dmso | ~in_column
    if not interior_controls:
        keep &= ~(dmso & ~in_column)

    full = _cpjump1_profiles(plates, CPJUMP1_RECOVERY_DIGESTS)
    features = [c for c in full if not c.startswith("Metadata_")]
    # the unit: each plate's spread over all its interior DMSO wells, the same
    # whether or not those wells are kept
    spread = (
        full[full["Metadata_Well"].isin(interior_wells)]
        .groupby("Metadata_Plate")[features]
        .std()
    )
    platemap = platemap[keep]
    profiles = full[full["Metadata_Well"].isin(platemap["well_position"])]
    profiles = profiles.reset_index(drop=True)
    outer = profiles["Metadata_Well"].isin(outer_wells)
    spiked = profiles.copy()
    shift = spread.loc[spiked.loc[outer, "Metadata_Plate"]].to_numpy() * offset
    spiked.loc[outer, features] = spiked.loc[outer, features].to_numpy() + shift
    experiment = _write_cpjump1_experiment(folder, plates, platemap, spiked)
    interior = profiles["Metadata_Well"].isin(interior_wells)
    return RecoveryPlates(experiment, profiles, spread, outer, interior)


def cardiac_validation_experiment(folder: Path) -> Path:
    """Write the experiment file of the five cardiac validation plates.

    Each plate has its own platemap: failing and nonfailing DMSO in their own
    columns, compounds on failing cells. The cell type is named as biology.

    Parameters
    ----------
    folder : pathlib.Path
        Where to write the barcode table, the experiment file and the profiles.

    Returns
    -------
    pathlib.Path
        The experiment file.
    """
    platemap_dir = (
        CARDIAC_DIR / "5.validation_plate_profiling" / "metadata" / "platemaps"
    )
    profiles = pd.read_parquet(VALIDATION_PROFILES)
    plates = sorted(profiles["Metadata_Plate"].unique())
    pd.DataFrame(
        {"plate": plates, "platemap": [f"{plate}_platemap" for plate in plates]}
    ).to_csv(folder / "barcode_platemap.csv", index=False)
    profiles.drop(
        columns=[
            column
            for column in profiles
            if column.startswith("Metadata_")
            and column not in ("Metadata_Plate", "Metadata_Well")
        ]
    ).to_parquet(folder / "profiles.parquet", index=False)
    return _write_experiment_file(
        folder,
        {
            "plate_format": 96,
            "barcode_file": "barcode_platemap.csv",
            "platemap_dir": str(platemap_dir),
            "barcode_columns": {"plate": "plate", "platemap": "platemap"},
            "platemap_columns": {
                "well": "well_position",
                "compound": "treatment",
                "control_values": ["DMSO"],
            },
            "profiles": "profiles.parquet",
            "biology_columns": ["cell_type"],
        },
    )


def cardiac_screen_experiment(folder: Path) -> Path:
    """Write the experiment file of the 44 plates of the cardiac fibrosis screen.

    The profiles are the screen's cached well medians of normalized single cells.
    DMSO (healthy and failing cells) and TGFRi (failing cells) are the controls;
    the compounds are on failing cells. The cell type is named as biology.

    Parameters
    ----------
    folder : pathlib.Path
        Where to write the experiment file and the profiles.

    Returns
    -------
    pathlib.Path
        The experiment file.
    """
    wells = pd.read_parquet(SCREEN_WELL_MEDIANS)
    metadata = ["plate", "platemap", "well", "treatment", "cell_type", "n"]
    profiles = wells.drop(columns=metadata)
    profiles.insert(0, "Metadata_Cell_Count", wells["n"].to_numpy())
    profiles.insert(0, "Metadata_Well", wells["well"].to_numpy())
    profiles.insert(0, "Metadata_Plate", wells["plate"].astype(str).to_numpy())
    profiles.to_parquet(folder / "profiles.parquet", index=False)
    platemaps = CARDIAC_DIR / "metadata" / "updated_platemaps"
    return _write_experiment_file(
        folder,
        {
            "plate_format": 96,
            "barcode_file": str(platemaps / "updated_barcode_platemap.csv"),
            "platemap_dir": str(platemaps),
            "barcode_columns": {"plate": "plate_barcode", "platemap": "platemap_file"},
            "platemap_columns": {
                "well": "well_position",
                "compound": "treatment",
                "control_values": ["DMSO", "TGFRi"],
            },
            "profiles": "profiles.parquet",
            "cell_count_column": "Metadata_Cell_Count",
            "biology_columns": ["cell_type"],
        },
    )
