"""
User defined orientations (GUI orientation CSV) and REFINE settings.

The CSV has one row per placed subunit: Point (circle index), Instance, Type,
Conformer, quat_x..quat_w and the row major rotation R00..R22.  With
use_fixed_orientation the listed sugars take that rotation instead of QUEST,
keep it through assembly (no face enumeration, not rotated by the joint
rotation) and are only rotated as rigid bodies by REFINE.
"""
import copy
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest
from scipy.spatial.transform import Rotation as Rot

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DIMER = os.path.join(HERE, 'glucose_dimer')
sys.path.insert(0, ROOT)

import pipeline as lpf                                                    # noqa: E402
from src.rotation_optimization.rotation.rotation_optimization import (   # noqa: E402
    face_sign, oriented_ring_normal)


def _rotation_to_face(md, face, spin_deg):
    """R that lays the template ring flat with the given face up, then spins it
    about z, for the template as stored (absolute = COM + R @ rel)."""
    n = oriented_ring_normal(md)
    target = np.array([0.0, 0.0, float(face)])
    v = np.cross(n, target)
    s, c = np.linalg.norm(v), float(n @ target)
    if s < 1e-9:
        R0 = np.eye(3) if c > 0 else Rot.from_rotvec(np.pi * np.array([1.0, 0, 0])).as_matrix()
    else:
        R0 = Rot.from_rotvec(v / s * np.arctan2(s, c)).as_matrix()
    return Rot.from_euler('z', spin_deg, degrees=True).as_matrix() @ R0


@pytest.fixture(scope='module')
def dimer_setup():
    cwd = os.getcwd()
    os.chdir(DIMER)
    try:
        config = lpf.load_config('dimer_input_file.yaml')
        cp = config['conformer_parameters']
        circles, brightness = lpf.load_circle_data(config['circle_input_path'])
        conformers = lpf.generate_conformers(config['sugars'], cp['num_conformers'], cp['max_keep'])
        monomer_data = lpf.extract_monomer_data(conformers)
        translated, _ = lpf.translate_conformers_to_positions(
            monomer_data, config['experimental_positions'], circles)
        mdd, _ = lpf.build_molecule_dict(
            translated, config['experimental_positions'],
            config['conformer_selection']['strategy'], brightness)
    finally:
        os.chdir(cwd)
    return config, translated, mdd


def _write_csv(path, mdd, rotations, conformer_names=None):
    rows = []
    for point, (key, R) in enumerate(rotations.items()):
        q = Rot.from_matrix(R).as_quat()
        row = {'Point': point, 'Instance': key, 'Type': 'sugar',
               'Conformer': (conformer_names or {}).get(key, 'unknown_conformer'),
               'quat_x': q[0], 'quat_y': q[1], 'quat_z': q[2], 'quat_w': q[3]}
        for i in range(3):
            for j in range(3):
                row[f'R{i}{j}'] = R[i, j]
        rows.append(row)
    pd.DataFrame(rows).to_csv(path, index=False)


def test_csv_rotation_replaces_quest_and_survives_assembly(dimer_setup, tmp_path):
    config, translated, mdd0 = dimer_setup
    mdd = copy.deepcopy(mdd0)
    rot = {'Glc_0': _rotation_to_face(mdd['Glc_0'], -1, 30.0),
           'Glc_1': _rotation_to_face(mdd['Glc_1'], +1, -50.0)}
    csv = tmp_path / 'orient.csv'
    names = {'Glc_0': list(translated['Glc'][0].keys())[0]}
    _write_csv(csv, mdd, rot, names)
    cfg = dict(config, use_fixed_orientation=True, orientation_csv_path=str(csv))
    rel0 = {k: np.asarray(mdd[k]['absolute_coordinates']) - np.asarray(mdd[k]['COM'])
            for k in rot}

    applied = lpf.apply_defined_orientations(cfg, mdd, translated)
    assert set(applied) == {'Glc_0', 'Glc_1'}
    assert applied['Glc_0']['face'] == -1 and applied['Glc_1']['face'] == +1

    # only one face state: both faces fixed by the user
    order, states, _ = lpf.plan_face_states(mdd, cfg, 4, seed=0)
    assert len(states) == 1
    assert states[0] == {'Glc_1': 1, 'Glc_0': -1}

    cwd = os.getcwd()
    os.chdir(DIMER)
    try:
        chain, bonds, _, rep = lpf.build_glycan_chain(
            mdd, cfg, 100, face_state=states[0], seed=1, joint_rotation=True,
            max_gap=6.0, return_report=True)
    finally:
        os.chdir(cwd)
    # no QUEST, no joint rotation: every atom where COM + R @ template puts it
    for k, R in rot.items():
        want = np.asarray(chain[k]['COM']) + rel0[k] @ R.T
        assert np.abs(np.asarray(chain[k]['absolute_coordinates']) - want).max() < 1e-8, k
        assert face_sign(chain[k]) == applied[k]['face']


def test_reflection_is_refused(dimer_setup, tmp_path):
    config, translated, mdd0 = dimer_setup
    mdd = copy.deepcopy(mdd0)
    mirror = np.diag([1.0, 1.0, -1.0])
    csv = tmp_path / 'mirror.csv'
    _write_csv(csv, mdd, {'Glc_0': np.eye(3), 'Glc_1': np.eye(3)})
    df = pd.read_csv(csv)
    df.loc[0, 'R22'] = -1.0               # det -1: would make L glucose
    df.to_csv(csv, index=False)
    cfg = dict(config, use_fixed_orientation=True, orientation_csv_path=str(csv))
    with pytest.raises(ValueError, match='enantiomer'):
        lpf.apply_defined_orientations(cfg, mdd, translated)
    assert np.allclose(mirror @ mirror, np.eye(3))


def test_off_switch_leaves_quest(dimer_setup, tmp_path):
    config, translated, mdd0 = dimer_setup
    mdd = copy.deepcopy(mdd0)
    csv = tmp_path / 'orient.csv'
    _write_csv(csv, mdd, {'Glc_0': np.eye(3), 'Glc_1': np.eye(3)})
    cfg = dict(config, use_fixed_orientation=False, orientation_csv_path=str(csv))
    assert lpf.apply_defined_orientations(cfg, mdd, translated) == {}
    assert not lpf.fixed_orientation_molecules(mdd)
    _, states, _ = lpf.plan_face_states(mdd, cfg, 4, seed=0)
    assert len(states) == 4


def test_full_run_with_csv_and_user_gravity(dimer_setup, tmp_path):
    """module_B end to end: user rotations kept until REFINE, templates rigid
    through REFINE, and the REFINE uses the gravity and compression steps from
    the environment."""
    import shutil
    config, translated, mdd0 = dimer_setup
    for f in ('dimer_input_file.yaml', 'dimer_coordinates.csv'):
        shutil.copy(os.path.join(DIMER, f), tmp_path)
    mdd = copy.deepcopy(mdd0)
    rot = {'Glc_0': _rotation_to_face(mdd['Glc_0'], +1, 10.0),
           'Glc_1': _rotation_to_face(mdd['Glc_1'], -1, 170.0)}
    _write_csv(tmp_path / 'orient.csv', mdd, rot)
    with open(tmp_path / 'dimer_input_file.yaml', 'a') as fh:
        fh.write("use_fixed_orientation: true\norientation_csv_path: 'orient.csv'\n")
    env = dict(os.environ, DEFAULT_GRAVITY='0.7', DEFAULT_COMPRESSION_STEPS='40',
               PYTHONDONTWRITEBYTECODE='1')
    log = subprocess.run([sys.executable, os.path.join(ROOT, 'module_B.py'),
                          '-i', 'dimer_input_file.yaml', '-n', '100', '-p', '4'],
                         cwd=tmp_path, capture_output=True, text=True, timeout=900, env=env)
    out = log.stdout
    assert log.returncode == 0, log.stderr[-2000:]
    assert 'USER DEFINED ORIENTATIONS' in out
    assert out.count('User defined orientation kept') >= 1
    assert 'Root Glc_1: user defined orientation kept' in out
    assert 'QUEST_face' not in out                  # no QUEST for user defined sugars
    assert 'generating at most 1 polymers' in out
    assert 'REFINE settings: gravity 0.7' in out and 'compression steps 40' in out
    rows = pd.read_csv(tmp_path / 'glcdimer_rigid_refine.csv')
    assert len(rows) == 1
    assert rows.loc[0, 'rigid_ok'] == 1 and rows.loc[0, 'faces_kept'] == 1
    assert str(rows.loc[0, 'face_state']) in ('10', '01')


def test_monomer_data_path_with_csv_and_refine_flags(tmp_path):
    """GUI workflow: the GUI's monomer pickle (no conformer generation), the CSV
    naming a conformer from that pickle, and --gravity / --compression_steps on
    the command line (they beat the environment and the yaml)."""
    import pickle
    import shutil
    from rdkit import Chem
    cwd = os.getcwd()
    os.chdir(DIMER)
    try:
        config = lpf.load_config('dimer_input_file.yaml')
        cp = config['conformer_parameters']
        conformers = lpf.generate_conformers(config['sugars'], cp['num_conformers'], 3)
        monomer_data = lpf.extract_monomer_data(conformers)
    finally:
        os.chdir(cwd)
    names = list(monomer_data['Glc'].keys())
    pick = names[-1]                                  # not the one lowest_energy would take
    with open(tmp_path / 'monomers.pkl', 'wb') as fh:
        pickle.dump(monomer_data, fh)
    for f in ('dimer_input_file.yaml', 'dimer_coordinates.csv'):
        shutil.copy(os.path.join(DIMER, f), tmp_path)

    tmpl = dict(monomer_data['Glc'][pick])
    tmpl['absolute_coordinates'] = tmpl['relative_coordinates']
    tmpl['COM'] = [0.0, 0.0, 0.0]
    rot = {'Glc_0': _rotation_to_face(tmpl, +1, 25.0), 'Glc_1': _rotation_to_face(tmpl, -1, -60.0)}
    _write_csv(tmp_path / 'orient.csv', None, rot, {'Glc_0': pick, 'Glc_1': pick})
    with open(tmp_path / 'dimer_input_file.yaml', 'a') as fh:
        fh.write("use_fixed_orientation: true\norientation_csv_path: 'orient.csv'\n"
                 "monomer_data_path: 'monomers.pkl'\n"
                 "build_options:\n  gravity: 5.0\n")
    env = dict(os.environ, DEFAULT_GRAVITY='0.7', PYTHONDONTWRITEBYTECODE='1')
    log = subprocess.run([sys.executable, os.path.join(ROOT, 'module_B.py'),
                          '-i', 'dimer_input_file.yaml', '-n', '100', '-p', '2',
                          '--gravity', '1.3', '--compression_steps', '25'],
                         cwd=tmp_path, capture_output=True, text=True, timeout=900, env=env)
    out = log.stdout
    assert log.returncode == 0, log.stderr[-2000:]
    assert 'conformer generation skipped' in out
    assert 'CONFORMER GENERATION' not in out
    assert f'conformer {pick}' in out and 'not generated in this run' not in out
    assert 'REFINE settings: gravity 1.3' in out and 'compression steps 25' in out
    assert 'gravity=1.3 (cli)' in out
    rows = pd.read_csv(tmp_path / 'glcdimer_rigid_refine.csv')
    assert len(rows) == 1 and rows.loc[0, 'rigid_ok'] == 1 and rows.loc[0, 'faces_kept'] == 1
