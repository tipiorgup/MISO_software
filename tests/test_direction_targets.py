"""
Tests for src/direction_targets.py: coordinate targets in `direction` entries.

Run from the repository root:  python -m pytest tests/test_direction_targets.py
"""

import sys
from pathlib import Path

import numpy as np
import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.direction_targets import (  # noqa: E402
    check_coordinate_target,
    resolve_direction_targets,
    resolve_target,
)


@pytest.fixture
def circles():
    # 15 rows of [X, Y, Height], as pipeline.load_circle_data returns them.
    rows = np.arange(15, dtype=float)
    return np.column_stack([rows * 5.0 + 0.25, rows * 3.0 + 0.5, np.full(15, 1.5)])


def test_row_index_resolves_to_that_csv_row(circles):
    out = resolve_direction_targets([["GlcNAc_10", "C1", [12]]], circles, verbose=False)
    assert out == [["GlcNAc_10", "C1", [60.25, 36.5, 1.5]]]


def test_row_index_is_not_broadcast(circles):
    # The old behaviour: np.array([12]) became the point (12, 12, 12).
    target = resolve_direction_targets([["GlcNAc_10", "C1", [12]]], circles,
                                       verbose=False)[0][2]
    assert target != [12.0, 12.0, 12.0]
    assert len(target) == 3


def test_row_and_explicit_point_give_the_same_target(circles):
    from_row = resolve_direction_targets([["GlcNAc_10", "C1", [12]]], circles,
                                         verbose=False)
    explicit = resolve_direction_targets(
        [["GlcNAc_10", "C1", [60.25, 36.5, 1.5]]], circles, verbose=False)
    assert from_row == explicit


def test_explicit_point_is_kept(circles):
    out = resolve_direction_targets([["Glc_0", "C1", [1, 2.5, 3]]], circles,
                                    verbose=False)
    assert out == [["Glc_0", "C1", [1.0, 2.5, 3.0]]]


def test_coordinate_first_form(circles):
    out = resolve_direction_targets([[[3], "Glc_0", "C1"]], circles, verbose=False)
    assert out == [[[15.25, 9.5, 1.5], "Glc_0", "C1"]]


def test_six_element_form_with_coordinate_acceptor(circles):
    entry = ["Glc_0", "C1", [2], None, "beta", "Glc_0 to surface"]
    out = resolve_direction_targets([entry], circles, verbose=False)
    assert out[0][2] == [10.25, 6.5, 1.5]
    assert out[0][3:] == [None, "beta", "Glc_0 to surface"]


def test_sugar_to_sugar_entries_are_unchanged(circles):
    entries = [
        ["Glc_0", "C1", "Glc_1", "C4"],
        ["Glc_1", "C1", "Glc_2", "C4", "beta", "Glc_1 Glc_2 beta(1,4)"],
    ]
    assert resolve_direction_targets(entries, circles, verbose=False) == entries


def test_input_list_is_not_modified(circles):
    entries = [["GlcNAc_10", "C1", [12]]]
    resolve_direction_targets(entries, circles, verbose=False)
    assert entries == [["GlcNAc_10", "C1", [12]]]


def test_numpy_integer_row_is_accepted(circles):
    assert resolve_target([np.int64(4)], circles) == [20.25, 12.5, 1.5]


def test_result_is_plain_python_and_yaml_safe(circles):
    out = resolve_direction_targets([["GlcNAc_10", "C1", [12]]], circles,
                                    verbose=False)
    assert all(type(v) is float for v in out[0][2])
    yaml.safe_dump(out)


def test_empty_or_missing_direction(circles):
    assert resolve_direction_targets([], circles) == []
    assert resolve_direction_targets(None, circles) is None


@pytest.mark.parametrize("bad", [[15], [99]])
def test_row_outside_the_csv_is_an_error(circles, bad):
    with pytest.raises(ValueError, match="outside the coordinates CSV"):
        resolve_target(bad, circles, "GlcNAc_10.C1")


def test_negative_row_is_an_error(circles):
    # Python would otherwise count from the end of the table without warning.
    with pytest.raises(ValueError, match="outside the coordinates CSV"):
        resolve_target([-1], circles, "GlcNAc_10.C1")


@pytest.mark.parametrize("bad", [[12.0], [True], ["12"]])
def test_one_value_that_is_not_an_integer_row_is_an_error(circles, bad):
    with pytest.raises(ValueError, match="integer row"):
        resolve_target(bad, circles, "GlcNAc_10.C1")


@pytest.mark.parametrize("bad", [[1, 2], [1, 2, 3, 4], []])
def test_wrong_number_of_values_is_an_error(circles, bad):
    with pytest.raises(ValueError, match="expected \\[row\\] or \\[x, y, z\\]"):
        resolve_target(bad, circles, "GlcNAc_10.C1")


def test_non_numeric_point_is_an_error(circles):
    with pytest.raises(ValueError, match="three numbers"):
        resolve_target([1, "a", 3], circles, "GlcNAc_10.C1")


def test_row_without_csv_is_an_error():
    with pytest.raises(ValueError, match="no coordinates CSV"):
        resolve_target([3], None, "GlcNAc_10.C1")


def test_error_names_the_sugar_and_carbon(circles):
    with pytest.raises(ValueError, match="GlcNAc_10.C1"):
        resolve_direction_targets([["GlcNAc_10", "C1", [99]]], circles)


def test_builder_guard_rejects_unresolved_row():
    with pytest.raises(ValueError, match="must be \\[x, y, z\\]"):
        check_coordinate_target([12], "GlcNAc_10.C1")


def test_builder_guard_accepts_point():
    check_coordinate_target([1.0, 2.0, 3.0], "GlcNAc_10.C1")
    check_coordinate_target(np.array([1.0, 2.0, 3.0]), "GlcNAc_10.C1")


# ---------------------------------------------------------------------------
# Builder guard and a real assembly (glucose dimer)
# ---------------------------------------------------------------------------

import contextlib  # noqa: E402
import io  # noqa: E402
import os  # noqa: E402

from src.rotation_optimization.structure import building_chain  # noqa: E402

DIMER = Path(__file__).resolve().parent / "glucose_dimer"


def test_normalize_refuses_an_unresolved_row():
    with pytest.raises(ValueError, match="GlcNAc_10.C1 must be \\[x, y, z\\]"):
        building_chain.normalize_linkage_definitions([("GlcNAc_10", "C1", [12])])


def test_normalize_refuses_an_unresolved_row_in_the_six_element_form():
    with pytest.raises(ValueError, match="must be \\[x, y, z\\]"):
        building_chain.normalize_linkage_definitions(
            [("Glc_0", "C1", [3], None, "beta", "Glc_0 to point")])


def test_normalize_accepts_a_point():
    links = building_chain.normalize_linkage_definitions(
        [("Glc_0", "C1", [1.0, 2.0, 3.0]), ("Glc_0", "C1", "Glc_1", "C4")])
    assert links[0][2] == [1.0, 2.0, 3.0]
    assert links[1][2] == "Glc_1"


@pytest.fixture(scope="module")
def dimer_with_target():
    """Glucose dimer plus a third CSV row on the far side of Glc_1 (the root).

    Row 2 lies on the line Glc_0 to Glc_1, so C4 of Glc_1 can face Glc_0 while
    C1 faces row 2, for either face of the ring.
    """
    import pipeline as lpf

    cwd = os.getcwd()
    os.chdir(DIMER)
    try:
        config = lpf.load_config("dimer_input_file.yaml")
        circles, brightness = lpf.load_circle_data(config["circle_input_path"])
        circles = np.vstack([circles, [10.6, 0.8, 2.0]])
        brightness = np.append(brightness, brightness[-1])
        cp = config["conformer_parameters"]
        with contextlib.redirect_stdout(io.StringIO()):
            conformers = lpf.generate_conformers(
                config["sugars"], cp["num_conformers"], cp["max_keep"])
            monomer_data = lpf.extract_monomer_data(conformers)
            translated, _ = lpf.translate_conformers_to_positions(
                monomer_data, config["experimental_positions"], circles)
            mdd, _ = lpf.build_molecule_dict(
                translated, config["experimental_positions"],
                config["conformer_selection"]["strategy"], brightness)
    finally:
        os.chdir(cwd)
    return mdd, circles


def _carbon_angle_deg(mol, carbon, target):
    com = np.asarray(mol["COM"], float)
    c = np.asarray(mol["absolute_coordinates"][mol["carbon_map"][carbon]], float)
    u, t = c - com, np.asarray(target, float) - com
    return float(np.degrees(np.arccos(np.clip(
        u @ t / (np.linalg.norm(u) * np.linalg.norm(t)), -1.0, 1.0))))


@pytest.mark.parametrize("face", [1, -1])
def test_row_target_is_used_in_assembly(dimer_with_target, face):
    from src.rotation_optimization.rotation.rotation_optimization import face_sign

    mdd, circles = dimer_with_target
    direction = resolve_direction_targets(
        [["Glc_0", "C1", "Glc_1", "C4"], ["Glc_1", "C1", [2]]], circles, verbose=False)
    with contextlib.redirect_stdout(io.StringIO()):
        chain, _ = building_chain.align_and_position_molecules(
            mdd, [tuple(d) for d in direction], root_mol="Glc_1", iterations=50,
            face_state={"Glc_1": face, "Glc_0": 1}, seed=1)

    root = chain["Glc_1"]
    assert face_sign(root) == face
    # C1 of the root points at row 2 of the CSV ...
    assert _carbon_angle_deg(root, "C1", circles[2]) < 15.0
    # ... and not at the broadcast point (2, 2, 2) of the old code.
    assert _carbon_angle_deg(root, "C1", [2.0, 2.0, 2.0]) > 90.0
