"""
Tests for branched glycans: per sugar face screening, sampling only valid
face states, and the joint rotation of all sugars about their fixed COMs.

    python -m pytest tests/test_branched_faces.py -q
"""
import io
import contextlib
import os
import sys

import numpy as np
from scipy.spatial.transform import Rotation as R

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from src.rotation_optimization.structure import building_chain as bc  # noqa: E402
from src.rotation_optimization.rotation import rotation_optimization as ro  # noqa: E402
from src.rotation_optimization.rotation.face_screening import screen_faces, count_states  # noqa: E402
from src.rotation_optimization.rotation.joint_rotation import joint_rigid_rotation  # noqa: E402


def _templates(positions):
    from test_face_diversity import _glucose_template
    out = {}
    for name, com in positions.items():
        mol, data = _glucose_template(com)
        out[name] = data
    return mol, out


# A branch point: S1 hangs from S0 (C1 -> S0.C4) and carries S2 on C4 and S5 on C6,
# laid out as in a branched glucan seen in STM (chain along x, branch along y).
BRANCH_POS = {'S0': [0.0, 0.0, 2.0], 'S1': [5.3, 0.0, 2.0],
              'S2': [10.6, 0.0, 2.0], 'S5': [5.3, 5.3, 2.0]}
BRANCH_LINKS = [['S1', 'C1', 'S0', 'C4', 'beta', 'S1-S0'],
                ['S2', 'C1', 'S1', 'C4', 'beta', 'S2-S1'],
                ['S5', 'C1', 'S1', 'C6', 'beta', 'S5-S1']]


def _quiet(fn, *a, **k):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn(*a, **k)


def _build(data, state):
    links4 = [tuple(l[:4]) for l in BRANCH_LINKS]
    chain, _ = _quiet(bc.align_and_position_molecules, data, links4, root_mol='S0',
                      iterations=100, face_state=state, seed=1)
    return chain


def test_dimer_screen_allows_every_face():
    _, data = _templates({'Glc_1': [5.3, 0.4, 2.0], 'Glc_0': [0.0, 0.0, 2.0]})
    scr = screen_faces(data, [['Glc_0', 'C1', 'Glc_1', 'C4', 'beta', 'x']])
    assert scr['Glc_0']['valid'] == [1, -1] and scr['Glc_1']['valid'] == [1, -1]


def test_branch_point_face_is_fixed_by_layout():
    _, data = _templates(BRANCH_POS)
    scr = screen_faces(data, BRANCH_LINKS)
    assert len(scr['S1']['valid']) == 1, scr['S1']
    assert scr['S1']['note'] == 'face fixed by layout'
    for leaf in ('S0', 'S2', 'S5'):
        assert scr[leaf]['valid'] == [1, -1]
    order = bc.chain_molecule_order([tuple(l[:4]) for l in BRANCH_LINKS], 'S0', data)
    allowed = {m: scr[m]['valid'] for m in order}
    assert count_states(order, allowed) == 8
    states = bc.generate_face_states(order, 100, allowed=allowed)
    assert len(states) == 8 and all(s['S1'] == scr['S1']['valid'][0] for s in states)


def test_sampling_respects_allowed_faces():
    order = [f'S{i}' for i in range(12)]
    allowed = {m: [1, -1] for m in order}
    allowed['S3'] = [-1]
    allowed['S7'] = [1]
    states = bc.generate_face_states(order, 50, seed=2, allowed=allowed)
    labels = {bc.face_state_label(s, order) for s in states}
    assert len(labels) == 50
    assert all(s['S3'] == -1 and s['S7'] == 1 for s in states)


def test_joint_rotation_closes_valid_and_reports_open_invalid_branch_state():
    """A valid face state closes every linkage.  An invalid one (wrong face
    at the branch point) keeps its faces, since the face is the hypothesis,
    and is accepted with its unclosable linkages listed as open (built with
    long bonds, reported as stretch).  The strict old behaviour is still
    available through max_gap."""
    mol, data = _templates(BRANCH_POS)
    scr = screen_faces(data, BRANCH_LINKS)
    good = scr['S1']['valid'][0]
    for s1_face, expect_closed in ((good, True), (-good, False)):
        state = {'S0': 1, 'S1': s1_face, 'S2': 1, 'S5': -1}
        chain = _build(data, state)
        new, rep = _quiet(joint_rigid_rotation, chain, BRANCH_LINKS, state)
        assert rep['valid'], (s1_face, rep)
        assert rep['faces_kept'], (s1_face, rep)
        if expect_closed:
            assert not rep['open'], rep
            assert rep['worst_gap'] < 2.6
            assert rep['min_nonbonded'] > 2.5
        else:
            assert rep['open'], rep
            assert rep['worst_gap'] > 2.86
            _, strict = _quiet(joint_rigid_rotation, chain, BRANCH_LINKS, state, max_gap=3.0)
            assert not strict['valid'] and 'linkage open' in strict['reason']
        # rigid: COMs and every internal distance unchanged
        for m in chain:
            a = np.asarray(chain[m]['absolute_coordinates'])
            b = np.asarray(new[m]['absolute_coordinates'])
            assert np.allclose(a.mean(0), b.mean(0), atol=1e-9)
            da = np.linalg.norm(a[:, None] - a[None], axis=2)
            db = np.linalg.norm(b[:, None] - b[None], axis=2)
            assert np.allclose(da, db, atol=1e-9)
            assert np.allclose(np.asarray(new[m]['relative_coordinates']),
                               b - np.asarray(new[m]['COM']), atol=1e-9)


def test_joint_rotation_closes_a_badly_seeded_dimer():
    _, data = _templates({'Glc_1': [5.3, 0.4, 2.0], 'Glc_0': [0.0, 0.0, 2.0]})
    # random orientations, faces as found: the joint step alone must close the linkage
    chain = {m: ro.rotate_molecule_around_com(d, R.random(random_state=i).as_matrix())
             for i, (m, d) in enumerate(data.items())}
    state = {m: ro.face_sign(chain[m]) for m in chain}
    link = [['Glc_0', 'C1', 'Glc_1', 'C4', 'beta', 'b14']]
    _, rep = _quiet(joint_rigid_rotation, chain, link, state)
    assert rep['valid'] and rep['worst_gap'] < 2.6 and rep['faces_kept']


if __name__ == '__main__':
    for name, fn in list(globals().items()):
        if name.startswith('test_') and callable(fn):
            fn()
            print(f"PASS {name}")
