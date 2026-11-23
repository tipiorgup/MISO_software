"""
Lipids follow the drawn path.

The builder lays the chain as a natural zig zag (1.54 A bonds, angles near
112 deg) through the midpoint, if drawn, to the tip; the carbons on those
points sit exactly on them.  The carbon count is auto or asked for; an asked
count that cannot fit the path is raised or lowered.  The first segment
descends from the linkage to the sugar's contact height, the rest lies flat.
REFINE holds the midpoint and tip carbons within pin_radius in x and y;
gravity is the same on every atom.
"""
import csv
import os
import shutil
import subprocess
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from src.rotation_optimization.structure.lipid_building import (   # noqa: E402
    ANGLE_MAX, ANGLE_MIN, ZIGZAG_ANGLE_DEG, _zigzag_angle, _zigzag_step,
    build_chain_on_path)

B = 1.54


def _chain(data, start):
    return np.vstack([np.asarray(start, dtype=float)] + [np.asarray(c) for c in data['chain_carbons']])


def _bonds(P):
    return np.linalg.norm(np.diff(P, axis=0), axis=1)


def _angles(P):
    out = []
    for i in range(1, len(P) - 1):
        v1, v2 = P[i - 1] - P[i], P[i + 1] - P[i]
        out.append(np.degrees(np.arccos(np.clip(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2), -1, 1))))
    return np.array(out)


START = np.array([0.0, 0.0, 1.0])


def test_straight_path_auto_count():
    tip = [12.0, 3.0, 0.0]
    d = build_chain_on_path(START, [tip])
    P = _chain(d, START)
    assert np.allclose(_bonds(P), B, atol=1e-9)
    ang = _angles(P)
    assert np.all(np.abs(ang - ZIGZAG_ANGLE_DEG) < 6.0), ang
    assert np.allclose(P[-1, :2], tip[:2], atol=1e-9)
    assert np.ptp(P[:, 2]) < 1e-9                       # flat at the start height
    assert d['mid_carbon_index'] is None and d['end_carbon_index'] == len(d['chain_carbons']) - 1


def test_bent_path_passes_through_midpoint_and_tip():
    mid, tip = [5.0, 4.0, 0.0], [12.0, 2.0, 0.0]
    d = build_chain_on_path(START, [mid, tip])
    P = _chain(d, START)
    C = np.asarray(d['chain_carbons'])
    assert np.allclose(C[d['mid_carbon_index'], :2], mid[:2], atol=1e-9)
    assert np.allclose(C[d['end_carbon_index'], :2], tip[:2], atol=1e-9)
    assert np.allclose(_bonds(P), B, atol=1e-9)
    ang = _angles(P)
    # every angle inside a segment is the natural range; the bend carbon may differ
    inner = np.delete(ang, d['mid_carbon_index'])
    assert np.all((inner > ANGLE_MIN - 1e-6) & (inner < ANGLE_MAX + 1e-6)), ang


def test_requested_count_used_when_it_fits():
    """An asked count is used whenever its zig zag angle is inside the natural
    range; otherwise the nearest count that fits is used."""
    tip = [12.0, 0.0, 0.0]
    d = float(np.linalg.norm(np.asarray(tip) - START))

    def fits(n):
        a = _zigzag_step(d, n, B)
        return a is not None and ANGLE_MIN <= _zigzag_angle(a, B) <= ANGLE_MAX

    fitting = [n for n in range(2, 30) if fits(n)]
    assert len(fitting) >= 2
    for n in range(4, 16):
        got = build_chain_on_path(START, [tip], n_requested=n)['n_carbons']
        if fits(n):
            assert got == n
        else:
            assert got in fitting and abs(got - n) == min(abs(f - n) for f in fitting), (n, got)


def test_too_few_carbons_are_added():
    tip = [14.0, 0.0, 0.0]
    d = build_chain_on_path(START, [tip], n_requested=4)
    assert d['n_carbons'] > 4 and d['n_requested'] == 4
    P = _chain(d, START)
    assert np.allclose(_bonds(P), B, atol=1e-9)
    assert np.allclose(P[-1, :2], tip[:2], atol=1e-9)


def test_too_many_carbons_are_removed():
    tip = [6.0, 0.0, 0.0]
    d = build_chain_on_path(START, [tip], n_requested=20)
    assert d['n_carbons'] < 20
    P = _chain(d, START)
    assert np.allclose(_bonds(P), B, atol=1e-9)
    assert np.all(_angles(P) > ANGLE_MIN - 1e-6)
    assert np.allclose(P[-1, :2], tip[:2], atol=1e-9)


def test_chain_descends_to_the_surface_then_lies_flat():
    start = np.array([0.0, 0.0, 3.0])
    mid, tip = [5.0, 2.0, 0.0], [12.0, 1.0, 0.0]
    d = build_chain_on_path(start, [mid, tip], z_surface=0.8)
    P = _chain(d, start)
    C = np.asarray(d['chain_carbons'])
    assert np.allclose(_bonds(P), B, atol=1e-9)
    assert np.allclose(C[d['mid_carbon_index']], [mid[0], mid[1], 0.8], atol=1e-9)
    assert np.allclose(C[d['end_carbon_index']], [tip[0], tip[1], 0.8], atol=1e-9)
    assert np.ptp(C[d['mid_carbon_index']:, 2]) < 1e-9   # second segment flat
    # the zig zag of the descending segment stays across the surface
    assert np.all(np.diff(C[:d['mid_carbon_index'] + 1, 2]) < 1e-9)


# ---------------------------------------------------------------------------
# Full run: glycolipid with a bent lipid and a branch, rigid REFINE
# ---------------------------------------------------------------------------

LIPIDS_YAML = """Lipids:
  - connection: ['GlcN_0', 'C2']
    connection_anchor: 'sugar'
    linkage: 'amide'
    direction: [3]
    midpoint: [5]
    n_carbons: 12
  - connection_anchor: 'lipid'
    connection_blob: [6]
    linkage: 'ester'
    direction: [7]
"""


@pytest.fixture(scope='module')
def glycolipid_run(tmp_path_factory):
    tmp = tmp_path_factory.mktemp('glycolipid_lipids')
    src = os.path.join(HERE, 'glycolipid')
    yaml_text = open(os.path.join(src, 'gl_input_file.yaml')).read()
    head, tail = yaml_text.split('Lipids:', 1)
    tail = tail[tail.index('PEtN:'):]
    open(tmp / 'gl_input_file.yaml', 'w').write(head + LIPIDS_YAML + tail)
    rows = open(os.path.join(src, 'gl_coordinates.csv')).read().splitlines()
    rows[4] = '-12.0,-6.0,2.0,2.0'                            # 3: tip of the first lipid
    rows += ['-6.0,-4.5,2.0,2.0',                             # 5: its midpoint
             '-9.0,-5.3,2.0,2.0',                             # 6: branch point on it
             '-12.0,-11.0,2.0,2.0']                           # 7: tip of the branch
    open(tmp / 'gl_coordinates.csv', 'w').write('\n'.join(rows) + '\n')
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1')
    log = subprocess.run([sys.executable, os.path.join(ROOT, 'module_B.py'),
                          '-i', 'gl_input_file.yaml', '-n', '100', '-p', '1'],
                         cwd=tmp, capture_output=True, text=True, timeout=900, env=env)
    return tmp, log


def test_glycolipid_lipids_keep_their_points(glycolipid_run):
    tmp, log = glycolipid_run
    assert log.returncode == 0, log.stderr[-2000:]
    assert 'REFINE mode: rigid' in log.stdout
    rows = list(csv.DictReader(open(tmp / 'glycolipid_lipids.csv')))
    assert len(rows) == 2, rows
    sugar = [r for r in rows if r['branched'] == '0'][0]
    assert int(sugar['n_requested']) == 12
    for r in rows:
        for k in ('mid_off', 'tip_off'):
            if r[f'{k}_refined']:
                assert float(r[f'{k}_built']) < 1e-6, (k, r)
                assert float(r[f'{k}_refined']) < 0.17, (k, r)
        assert 1.45 < float(r['cc_min_refined']) and float(r['cc_max_refined']) < 1.62, r


def test_glycolipid_sugar_lipid_geometry(glycolipid_run):
    tmp, log = glycolipid_run
    rows = list(csv.DictReader(open(tmp / 'glycolipid_lipids.csv')))
    r = [r for r in rows if r['branched'] == '0'][0]
    assert 1.40 < float(r['anchor_bond_built']) < 1.50, r          # the sugar's own N position
    # gravity is uniform, so the descending amide end pulls on the sugar to N
    # bond; it stretches to about 1.6 A (MMFF minimum 1.46 A)
    assert float(r['anchor_bond_refined']) < 1.62, r
    assert 100.0 < float(r['ccc_min_refined']) and float(r['ccc_max_refined']) < 135.0, r
    assert float(r['tail_z_spread_refined']) < 0.8, r
    ref = list(csv.DictReader(open(tmp / 'glycolipid_rigid_refine.csv')))
    assert ref[0]['rigid_ok'] == '1' and ref[0]['faces_kept'] == '1'
