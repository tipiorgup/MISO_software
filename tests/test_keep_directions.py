"""
Directions kept after assembly: face screening, joint rotation and REFINE.

A direction aims one carbon of a sugar at a point (a coordinate entry of
`direction`).  Seen from above it is free within 15 degrees, then held by a
capped torque; it is never a reason to drop a structure, and one that ends
more than 20 degrees off is flagged.

    python -m pytest tests/test_keep_directions.py -q

The pipeline tests use the glucose dimer (Glc_1 is the root, its C4 bonds to
C1 of Glc_0) with targets for C1 of Glc_1 placed around it.
"""
import contextlib
import copy
import io
import os
import subprocess
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DIMER = os.path.join(HERE, "glucose_dimer")
sys.path.insert(0, ROOT)

import pipeline as lpf                                                       # noqa: E402
from src.direction_targets import (                                          # noqa: E402
    DIRECTION_FLAG_DEG, direction_angles, direction_targets, planar_angle_deg,
    planar_direction_term, planar_unit, validate_directions)
from src.rotation_optimization.rotation.face_screening import screen_faces  # noqa: E402
from src.rotation_optimization.rotation.joint_rotation import (              # noqa: E402
    joint_rigid_rotation)
from src.rotation_optimization.structure import building_chain, pdb_export   # noqa: E402


def _quiet(fn, *a, **kw):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **kw)


# ---------------------------------------------------------------------------
# The direction term
# ---------------------------------------------------------------------------

def test_term_is_zero_inside_the_free_zone_and_matches_finite_differences():
    rng = np.random.default_rng(3)
    h = 1e-6
    for _ in range(300):
        u = rng.normal(size=3) * 1.5
        t = planar_unit(rng.normal(size=3))
        e, g = planar_direction_term(u, t, 15.0)
        if planar_angle_deg(u, t) < 15.0:
            assert e == 0.0 and not g.any()
        if np.linalg.norm(u[:2]) < 0.3:
            continue
        fd = np.array([(planar_direction_term(u + h * ax, t, 15.0)[0]
                        - planar_direction_term(u - h * ax, t, 15.0)[0]) / (2 * h)
                       for ax in np.eye(3)])
        assert np.abs(fd - g).max() < 1e-5


def test_term_torque_is_capped():
    t = np.array([1.0, 0.0, 0.0])
    for deg in (20, 45, 90, 135, 179):
        a = np.radians(deg)
        u = 1.5 * np.array([np.cos(a), np.sin(a), 0.0])
        _, g = planar_direction_term(u, t, 15.0)
        torque = np.linalg.norm(np.cross(u, g))       # dE / d angle
        assert torque <= 15.0 + 1e-9


def test_term_ignores_tilt():
    # Standing the carbon up out of the plane must not lower the energy;
    # only turning it towards the target does.
    t = np.array([1.0, 0.0, 0.0])
    flat = np.array([0.0, 1.5, 0.0])
    tilted = np.array([0.0, 0.5, 1.4])
    assert planar_direction_term(flat, t, 15.0)[0] == pytest.approx(
        planar_direction_term(tilted, t, 15.0)[0])


# ---------------------------------------------------------------------------
# Input
# ---------------------------------------------------------------------------

def test_direction_targets_takes_only_coordinate_entries():
    out = direction_targets([
        ["Glc_1", "C1", [1.0, 2.0, 3.0]],
        ["Glc_0", "C1", "Glc_1", "C4"],
        [[4, 5, 6], "Glc_0", "C3"],
        ["Glc_0", "C6", [7, 8, 9], None, "beta", "to point"],
    ])
    assert [d["name"] for d in out] == ["Glc_1.C1", "Glc_0.C3", "Glc_0.C6"]
    assert out[1]["target"] == [4.0, 5.0, 6.0]


def test_direction_targets_refuses_an_unresolved_row():
    with pytest.raises(ValueError, match="must be \\[x, y, z\\]"):
        direction_targets([["Glc_1", "C1", [12]]])


def test_validate_directions():
    mdd = {"Glc_1": {"carbon_map": {"C1": 0, "C4": 3, "ring_oxygen": 5}},
           "Glc_2": {"carbon_map": {"C1": 0}, "fixed_orientation": True}}
    with pytest.raises(ValueError, match="no sugar named"):
        validate_directions(direction_targets([["Glc_9", "C1", [0, 0, 0]]]), mdd)
    with pytest.raises(ValueError, match="has no carbon 'C3'"):
        validate_directions(direction_targets([["Glc_1", "C3", [0, 0, 0]]]), mdd)
    with pytest.raises(ValueError, match="more than once"):
        validate_directions(direction_targets(
            [["Glc_1", "C1", [0, 0, 0]], ["Glc_1", "C1", [1, 0, 0]]]), mdd)
    warn = validate_directions(direction_targets(
        [["Glc_1", "C4", [0, 0, 0]], ["Glc_2", "C1", [1, 0, 0]]]), mdd)
    assert len(warn) == 1 and "user defined orientation" in warn[0]


# ---------------------------------------------------------------------------
# Glucose dimer setup
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def dimer():
    cwd = os.getcwd()
    os.chdir(DIMER)
    try:
        config = lpf.load_config("dimer_input_file.yaml")
        circles, brightness = lpf.load_circle_data(config["circle_input_path"])
        cp = config["conformer_parameters"]
        with contextlib.redirect_stdout(io.StringIO()):
            conformers = lpf.generate_conformers(
                config["sugars"], cp["num_conformers"], cp["max_keep"])
            monomer_data = lpf.extract_monomer_data(conformers)
            translated, _ = lpf.translate_conformers_to_positions(
                monomer_data, config["experimental_positions"], circles)
            mdd, name_to_conf = lpf.build_molecule_dict(
                translated, config["experimental_positions"],
                config["conformer_selection"]["strategy"], brightness)
    finally:
        os.chdir(cwd)
    links = building_chain.normalize_linkage_definitions(
        [tuple(l) for l in config["glycosidic_bonds"]])
    return {"config": config, "circles": circles, "mdd": mdd, "links": links,
            "conformers": conformers, "name_to_conf": name_to_conf}


def _target(dimer, off_deg, distance=5.0):
    """A point seen from Glc_1 at off_deg from the line Glc_0 -> Glc_1."""
    mdd = dimer["mdd"]
    com1 = np.asarray(mdd["Glc_1"]["COM"], float)
    axis = (com1 - np.asarray(mdd["Glc_0"]["COM"], float))[:2]
    axis /= np.linalg.norm(axis)
    a = np.radians(off_deg)
    rot = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
    t = com1.copy()
    t[:2] += distance * rot @ axis
    return t.tolist()


def _assemble(dimer, entries, face):
    links = [("Glc_0", "C1", "Glc_1", "C4")] + [tuple(e) for e in entries]
    chain, _ = _quiet(building_chain.align_and_position_molecules,
                      dimer["mdd"], links, root_mol="Glc_1", iterations=50,
                      face_state={"Glc_1": face, "Glc_0": 1}, seed=1)
    return chain


# ---------------------------------------------------------------------------
# Face screening
# ---------------------------------------------------------------------------

def test_screen_one_direction_keeps_both_faces(dimer):
    dirs = direction_targets([["Glc_1", "C1", _target(dimer, 0)]])
    sc = screen_faces(dimer["mdd"], dimer["links"], directions=dirs)["Glc_1"]
    assert sc["valid"] == [1, -1]
    assert sc["n_directions"] == 1


def test_screen_two_directions_fix_the_face(dimer):
    # Aim C3 where it sits when face +1 is up and C1 points along the axis:
    # the order C1, C3 around the ring then only fits face +1.
    t1 = _target(dimer, 0)
    chain = _assemble(dimer, [["Glc_1", "C1", t1]], 1)
    m = chain["Glc_1"]
    com = np.asarray(m["COM"], float)
    c3 = np.asarray(m["absolute_coordinates"][m["carbon_map"]["C3"]], float)
    t3 = com + 4.0 * planar_unit(c3 - com)
    dirs = direction_targets([["Glc_1", "C1", t1], ["Glc_1", "C3", t3.tolist()]])
    sc = screen_faces(dimer["mdd"], dimer["links"], directions=dirs)["Glc_1"]
    assert sc["valid"] == [1]
    assert sc["note"] == "face fixed by layout"


def test_screen_conflicting_directions_keep_both_faces_and_flag(dimer):
    # C1 and C4 sit opposite each other on the ring; targets 90 degrees apart
    # cannot both be met in either face.
    dirs = direction_targets([["Glc_1", "C1", _target(dimer, 0)],
                              ["Glc_1", "C4", _target(dimer, 90)]])
    sc = screen_faces(dimer["mdd"], dimer["links"], directions=dirs)["Glc_1"]
    assert sc["valid"] == [1, -1]
    assert sc["note"] == "directions conflict"
    assert min(sc["direction_best"].values()) > 30.0


def test_screen_without_directions_is_unchanged(dimer):
    a = screen_faces(dimer["mdd"], dimer["links"])
    b = screen_faces(dimer["mdd"], dimer["links"], directions=[])
    assert {k: v["valid"] for k, v in a.items()} == {k: v["valid"] for k, v in b.items()}


# ---------------------------------------------------------------------------
# Joint rotation
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("face", [1, -1])
def test_joint_rotation_keeps_the_direction(dimer, face):
    # Target 60 degrees off the bond axis: closing the linkage alone turns C1
    # far away from it; with the direction term C1 stays near its free zone.
    t = _target(dimer, 60)
    dirs = direction_targets([["Glc_1", "C1", t]])
    chain = _assemble(dimer, [["Glc_1", "C1", t]], face)
    state = {"Glc_1": face, "Glc_0": 1}
    without, _ = _quiet(joint_rigid_rotation, chain, dimer["links"], state)
    _, rep = _quiet(joint_rigid_rotation, chain, dimer["links"], state, directions=dirs)
    assert rep["valid"]
    row = rep["directions"][0]
    assert row["name"] == "Glc_1.C1" and not row["flagged"]
    assert row["angle"] < DIRECTION_FLAG_DEG
    assert direction_angles(without, dirs)["Glc_1.C1"] > 40.0
    assert rep["worst_gap"] < 3.0


def test_joint_rotation_conflict_still_gives_a_structure(dimer):
    # C4 of Glc_1 is bonded towards Glc_0; aiming it the other way cannot be
    # met.  The capped term must not tear the linkage open: the state stays
    # valid, the bond stretches a little and the direction is flagged.
    dirs = direction_targets([["Glc_1", "C4", _target(dimer, 0)]])
    chain = _assemble(dimer, [], 1)
    _, rep = _quiet(joint_rigid_rotation, chain, dimer["links"],
                    {"Glc_1": 1, "Glc_0": 1}, directions=dirs)
    assert rep["valid"], rep["reason"]
    assert rep["directions"][0]["flagged"]
    assert rep["worst_gap"] < 3.3


def test_joint_rotation_without_directions_has_no_direction_rows(dimer):
    chain = _assemble(dimer, [], 1)
    _, rep = _quiet(joint_rigid_rotation, chain, dimer["links"], {"Glc_1": 1, "Glc_0": 1})
    assert rep["directions"] == [] and rep["worst_direction"] == 0.0


# ---------------------------------------------------------------------------
# Rigid REFINE
# ---------------------------------------------------------------------------

def _exported_states(dimer, entries, faces=(1, -1)):
    """Assemble (with joint rotation), export and add hydrogens per face."""
    config = copy.deepcopy(dimer["config"])
    config["direction"] = list(config["direction"]) + [list(e) for e in entries]
    glyco = [tuple(l) for l in config["glycosidic_bonds"]]
    strategy = config["conformer_selection"]["strategy"]
    out = []
    cwd = os.getcwd()
    os.chdir(DIMER)
    try:
        for face in faces:
            state = {"Glc_1": face, "Glc_0": 1}
            label = f"dirtest_{'0' if face == 1 else '1'}"
            with contextlib.redirect_stdout(io.StringIO()):
                chain_dict, bonds, _, rep = lpf.build_glycan_chain(
                    dimer["mdd"], config, 50, face_state=state, seed=1,
                    joint_rotation=True, max_gap=3.0, return_report=True)
                no_h, _ = lpf.export_structure(
                    chain_dict, dimer["name_to_conf"], bonds, glyco, [], [], [], {},
                    dimer["conformers"], None, [], label, strategy)
                with_h, _ = lpf.prepare_structure_for_optimization(no_h, label, strategy)
            out.append((face, chain_dict, no_h, with_h, glyco, rep, config))
    finally:
        for f in os.listdir("."):
            if f.startswith("dirtest_"):
                os.remove(f)
        os.chdir(cwd)
    return out


@pytest.fixture(scope="module")
def refine_states(dimer):
    t = _target(dimer, 45)
    return t, _exported_states(dimer, [["Glc_1", "C1", t]])


def test_refine_direction_torque_matches_finite_differences(dimer, refine_states):
    from rdkit import Chem
    from src.rotation_optimization.rigid_refine import build_beads, find_linkages
    from src.rotation_optimization.rigid_refine.refine import (
        RigidRefine, RigidRefineConfig, _State)

    t, states = refine_states
    face, chain_dict, no_h, with_h, glyco, _, config = states[0]
    mol = Chem.Mol(with_h)
    pdb_export.propagate_residue_info_to_h(no_h, mol)
    bs = build_beads(mol, pdb_export.build_residue_index(mol), chain_dict, verbose=False)
    links = find_linkages(mol, bs, glyco, verbose=False)
    eng = RigidRefine(mol, bs, links, RigidRefineConfig(verbose=False),
                      directions=direction_targets([["Glc_1", "C1", t]]))
    assert len(eng.dirs) == 1
    nb = len(bs.beads)
    st = _State(mol.GetConformer().GetPositions(), bs)
    # turn the beads so the direction term is well outside its free zone
    st = st.move(np.zeros((nb, 3)), np.tile([0.0, 0.0, 0.9], (nb, 1)), np.zeros((1, 3)))
    slab, ceil = st.pos[:, 2].min() - 5.0, st.pos[:, 2].max() + 5.0
    assert eng.energy(st, slab, ceil)[1]["dir"] > 0
    _, T, _, _ = eng.forces(st, slab, ceil)
    h = 1e-5
    for k in range(nb):
        for ax in range(3):
            d = np.zeros((nb, 3))
            d[k, ax] = h
            ep, _ = eng.energy(st.move(np.zeros((nb, 3)), d, np.zeros((1, 3))), slab, ceil)
            em, _ = eng.energy(st.move(np.zeros((nb, 3)), -d, np.zeros((1, 3))), slab, ceil)
            assert abs(-(ep - em) / (2 * h) - T[k, ax]) < 1e-2 * max(1.0, abs(T[k, ax]))


def test_refine_keeps_the_direction_and_the_templates(dimer, refine_states):
    from src.rotation_optimization.rigid_refine import RigidRefineConfig, refine_structure

    t, states = refine_states
    dirs = direction_targets([["Glc_1", "C1", t]])
    for face, chain_dict, no_h, with_h, glyco, jrep, config in states:
        assert jrep["valid"] and not jrep["directions"][0]["flagged"]
        _, rep = _quiet(refine_structure, with_h, no_h, copy.deepcopy(chain_dict), glyco,
                        config=RigidRefineConfig(verbose=False), directions=dirs)
        assert rep["max_rigid_rmsd"] < 1e-9
        assert rep["faces_kept"] and rep["stereo_ok"]
        row = rep["directions"][0]
        assert row["name"] == "Glc_1.C1"
        assert row["angle"] < DIRECTION_FLAG_DEG and not row["flagged"], (face, row)
        assert rep["worst_direction"] == row["angle"]


def test_refine_conflict_keeps_the_bond_and_flags_the_direction(dimer):
    # C4 of Glc_1 aimed away from Glc_0, which it is bonded to: the direction
    # gives, the bridge stretches only a little, nothing deforms or inverts.
    from src.rotation_optimization.rigid_refine import RigidRefineConfig, refine_structure

    dirs = direction_targets([["Glc_1", "C4", _target(dimer, 0)]])
    for face, chain_dict, no_h, with_h, glyco, _, _ in _exported_states(dimer, [], faces=(1,)):
        _, rep = _quiet(refine_structure, with_h, no_h, copy.deepcopy(chain_dict), glyco,
                        config=RigidRefineConfig(verbose=False), directions=dirs)
        assert rep["max_rigid_rmsd"] < 1e-9
        assert rep["faces_kept"] and rep["stereo_ok"]
        assert rep["directions"][0]["flagged"]
        link = rep["linkages"][0]
        assert max(link["r_donor"], link["r_acceptor"]) < 1.43 + 0.2


def test_refine_does_not_pull_a_sugar_with_a_user_orientation(dimer, refine_states):
    # A rotation set in the GUI CSV wins over a direction: REFINE measures and
    # reports the direction but adds no pull on that sugar.
    from rdkit import Chem
    from src.rotation_optimization.rigid_refine import RigidRefineConfig, refine_structure
    from src.rotation_optimization.rigid_refine import build_beads, find_linkages
    from src.rotation_optimization.rigid_refine.refine import RigidRefine, _State

    t, states = refine_states
    face, chain_dict, no_h, with_h, glyco, _, _ = states[0]
    dirs = direction_targets([["Glc_1", "C1", t]])
    mol = Chem.Mol(with_h)
    pdb_export.propagate_residue_info_to_h(no_h, mol)
    bs = build_beads(mol, pdb_export.build_residue_index(mol), chain_dict, verbose=False)
    links = find_linkages(mol, bs, glyco, verbose=False)
    eng = RigidRefine(mol, bs, links, RigidRefineConfig(verbose=False), directions=dirs,
                      fixed_sugars={"Glc_1"})
    nb = len(bs.beads)
    st = _State(mol.GetConformer().GetPositions(), bs)
    st = st.move(np.zeros((nb, 3)), np.tile([0.0, 0.0, 0.9], (nb, 1)), np.zeros((1, 3)))
    assert eng.energy(st, -100.0, 100.0)[1]["dir"] == 0.0

    fixed_chain = copy.deepcopy(chain_dict)
    fixed_chain["Glc_1"]["fixed_orientation"] = True
    _, rep = _quiet(refine_structure, with_h, no_h, fixed_chain, glyco,
                    config=RigidRefineConfig(verbose=False), directions=dirs)
    assert rep["directions"][0]["fixed_orientation"] is True


def test_refine_without_directions_reports_none(dimer, refine_states):
    from src.rotation_optimization.rigid_refine import RigidRefineConfig, refine_structure

    _, states = refine_states
    face, chain_dict, no_h, with_h, glyco, _, _ = states[0]
    _, rep = _quiet(refine_structure, with_h, no_h, copy.deepcopy(chain_dict), glyco,
                    config=RigidRefineConfig(verbose=False))
    assert rep["directions"] == [] and rep["worst_direction"] == 0.0


# ---------------------------------------------------------------------------
# module_B end to end
# ---------------------------------------------------------------------------

def test_module_b_writes_the_directions_csv(dimer, tmp_path):
    import yaml

    with open(os.path.join(DIMER, "dimer_input_file.yaml")) as fh:
        cfg = yaml.safe_load(fh)
    rows = open(os.path.join(DIMER, "dimer_coordinates.csv")).read().strip().splitlines()
    t = _target(dimer, 60)
    rows.append(f"{t[0]:.4f},{t[1]:.4f},{t[2]:.4f},2.0")
    (tmp_path / "dimer_coordinates.csv").write_text("\n".join(rows) + "\n")
    cfg["direction"] = cfg["direction"] + [["Glc_1", "C1", [len(rows) - 2]]]
    (tmp_path / "dimer_input_file.yaml").write_text(yaml.safe_dump(cfg))

    env = dict(os.environ, PYTHONPATH=ROOT, PYTHONDONTWRITEBYTECODE="1")
    res = subprocess.run(
        [sys.executable, os.path.join(ROOT, "module_B.py"), "-i", "dimer_input_file.yaml",
         "-n", "50", "-p", "2"],
        cwd=tmp_path, env=env, capture_output=True, text=True, timeout=900)
    assert res.returncode == 0, res.stdout[-3000:] + res.stderr[-3000:]
    assert "DIRECTION TARGETS" in res.stdout and "Glc_1.C1" in res.stdout

    lines = (tmp_path / "glcdimer_directions.csv").read_text().strip().splitlines()
    assert lines[0].startswith("polymer,face_state,direction,sugar,carbon")
    assert len(lines) == 3                       # two polymers, one direction each
    for line in lines[1:]:
        cells = line.split(",")
        assert cells[2] == "Glc_1.C1"
        assert float(cells[10]) < DIRECTION_FLAG_DEG and cells[11] == "0"
    summary = (tmp_path / "glcdimer_rigid_refine.csv").read_text().strip().splitlines()
    assert summary[0].endswith(",worst_direction_deg")
    assert all(float(l.split(",")[-1]) < DIRECTION_FLAG_DEG for l in summary[1:])
