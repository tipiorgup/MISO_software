"""Fixed orientation (GUI CSV) and REFINE press options."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import pipeline as lpf  # noqa: E402
from src.rotation_optimization.rigid_refine.refine import RigidRefineConfig  # noqa: E402

SMILES = 'C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O'


def _rz(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])


def _write_csv(path, mats):
    rows = []
    for pt, R in mats.items():
        row = {'Point': pt, 'Instance': f'Glc_{pt}', 'Type': 'Glc', 'Conformer': 0}
        row.update({f'R{i}{j}': R[i, j] for i in range(3) for j in range(3)})
        rows.append(row)
    pd.DataFrame(rows).to_csv(path, index=False)


def test_load_orientations_roundtrip(tmp_path):
    p = tmp_path / 'o.csv'
    _write_csv(p, {0: _rz(0.3), 2: _rz(1.0)})
    o = lpf.load_orientations(str(p))
    assert sorted(o) == [0, 2]
    assert np.allclose(o[2], _rz(1.0))


def test_load_orientations_rejects_duplicate_and_missing(tmp_path):
    p = tmp_path / 'o.csv'
    _write_csv(p, {0: _rz(0.3)})
    df = pd.read_csv(p)
    pd.concat([df, df]).to_csv(p, index=False)
    with pytest.raises(ValueError):
        lpf.load_orientations(str(p))
    pd.DataFrame({'Point': [0], 'R00': [1.0]}).to_csv(p, index=False)
    with pytest.raises(ValueError):
        lpf.load_orientations(str(p))


def test_translate_applies_rotation_and_keeps_com():
    conf = lpf.generate_conformers({'Glc': SMILES}, 10, 1)
    md = lpf.extract_monomer_data(conf)
    circles = np.array([[0.0, 0.0, 2.0], [5.0, 0.0, 2.0]])
    pos = {'Glc': [0, 1]}
    base, _ = lpf.translate_conformers_to_positions(md, pos, circles)
    R = _rz(0.7)
    rot, _ = lpf.translate_conformers_to_positions(md, pos, circles, orientations={0: R, 1: R})
    for p in (0, 1):
        for cn in base['Glc'][p]:
            a = np.asarray(base['Glc'][p][cn]['absolute_coordinates'])
            b = np.asarray(rot['Glc'][p][cn]['absolute_coordinates'])
            com = np.asarray(base['Glc'][p][cn]['COM'])
            assert np.allclose(b, (R @ (a - com).T).T + com, atol=1e-8)
    with pytest.raises(KeyError):
        lpf.translate_conformers_to_positions(md, pos, circles, orientations={0: R})


def test_press_increments_default_off():
    assert RigidRefineConfig().press_increments is None
