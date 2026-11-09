"""
Tests for structural diversity: QUEST, face sign, proper flip, face states and
face constrained placement on a real glucose dimer.

Run from the repository root:

    python -m pytest tests/test_face_diversity.py -q
or
    python tests/test_face_diversity.py
"""
import os
import sys

import numpy as np
from scipy.spatial.transform import Rotation as R

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import src.rotation_optimization.rotation.rotation_optimization as ro  # noqa: E402
from src.rotation_optimization.structure import building_chain  # noqa: E402


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _chair_monomer():
    """Synthetic pyranose: ring O5 C1..C5 plus four exocyclic atoms."""
    j = np.arange(6)
    a = 2 * np.pi * j / 6
    ring = np.c_[1.45 * np.cos(a), 1.45 * np.sin(a), 0.25 * (-1) ** j]

    def out(c, d=1.45):
        v = c - ring.mean(0)
        v[2] = 0
        return c + d * v / np.linalg.norm(v) + np.array([0, 0, 0.6])

    atoms = np.vstack([ring, out(ring[1]), out(ring[4]), out(ring[5], 1.52), out(ring[2])])
    cmap = {'C1': 1, 'C2': 2, 'C3': 3, 'C4': 4, 'C5': 5,
            'all_ring_carbons': [1, 2, 3, 4, 5], 'ring_oxygen': 0}
    return atoms, cmap


def _mol(coords, cmap, com=None):
    com = coords.mean(0) if com is None else np.asarray(com, float)
    return {'absolute_coordinates': coords.tolist(),
            'relative_coordinates': (coords - com).tolist(),
            'COM': com.tolist(), 'quaternion': [0, 0, 0, 1], 'carbon_map': cmap}


def _signed_volume(coords, i, j, k, l):
    a, b, c, d = (np.asarray(coords[x]) for x in (i, j, k, l))
    return float(np.dot(b - a, np.cross(c - a, d - a)))


# ---------------------------------------------------------------------------
# QUEST
# ---------------------------------------------------------------------------

def test_quest_returns_the_rotation_not_its_inverse():
    rng = np.random.default_rng(0)
    for k in range(50):
        true = R.random(random_state=k)
        obs = rng.normal(size=(3, 3))
        ref = true.apply(obs)
        M = ro.solve_wahba_quest(list(obs), list(ref))
        assert np.allclose(M, true.as_matrix(), atol=1e-8)


def test_quest_matches_scipy_align_vectors_with_weights():
    rng = np.random.default_rng(1)
    for k in range(20):
        obs = rng.normal(size=(4, 3))
        ref = rng.normal(size=(4, 3))
        w = rng.uniform(0.5, 3, size=4)
        obs_u = obs / np.linalg.norm(obs, axis=1)[:, None]
        ref_u = ref / np.linalg.norm(ref, axis=1)[:, None]
        sp, _ = R.align_vectors(ref_u, obs_u, weights=w)
        M = ro.solve_wahba_quest(list(obs), list(ref), w)
        assert np.degrees((R.from_matrix(M) * sp.inv()).magnitude()) < 1e-4


# ---------------------------------------------------------------------------
# face sign and flip
# ---------------------------------------------------------------------------

def test_face_sign_follows_the_molecule_not_the_svd_sign():
    atoms, cmap = _chair_monomer()
    for k in range(200):
        rot = R.random(random_state=k)
        m = _mol(rot.apply(atoms), cmap)
        expected = 1 if rot.apply([0, 0, 1.0])[2] > 0 else -1
        assert ro.face_sign(m) == expected


def test_flip_is_proper_and_refreshes_everything():
    atoms, cmap = _chair_monomer()
    com = atoms.mean(0)
    m = _mol(R.random(random_state=3).apply(atoms - com) + com, cmap, com)
    f = ro.flip_molecule_coordinates(m, com)
    a, b = np.array(m['absolute_coordinates']), np.array(f['absolute_coordinates'])
    # face reversed
    assert ro.face_sign(f) == -ro.face_sign(m)
    # handedness kept (a mirror would change the sign of every signed volume)
    for quad in [(0, 1, 2, 6), (3, 4, 5, 7), (1, 2, 3, 9)]:
        assert np.sign(_signed_volume(a, *quad)) == np.sign(_signed_volume(b, *quad))
    # all internal distances kept
    da = np.linalg.norm(a[:, None] - a[None], axis=2)
    db = np.linalg.norm(b[:, None] - b[None], axis=2)
    assert np.allclose(da, db)
    # relative coordinates and COM consistent with the absolute ones
    assert np.allclose(np.array(f['relative_coordinates']), b - com)
    # quaternion describes the same rotation that was applied
    q_rot = R.from_quat(f['quaternion']) * R.from_quat(m['quaternion']).inv()
    assert np.allclose(q_rot.apply(a - com), b - com, atol=1e-8)


# ---------------------------------------------------------------------------
# face states
# ---------------------------------------------------------------------------

def test_dimer_gets_all_four_face_states():
    order = ['Glc_1', 'Glc_0']
    states = building_chain.generate_face_states(order, 5)
    labels = [building_chain.face_state_label(s, order) for s in states]
    assert labels == ['00', '01', '10', '11']


def test_sampled_face_states_are_distinct_and_reproducible():
    order = [f'S{i}' for i in range(9)]
    a = building_chain.generate_face_states(order, 20, seed=4)
    b = building_chain.generate_face_states(order, 20, seed=4)
    la = [building_chain.face_state_label(s, order) for s in a]
    assert la == [building_chain.face_state_label(s, order) for s in b]
    assert len(set(la)) == 20 and la[0] == '0' * 9


def test_ringless_molecules_do_not_multiply_states():
    order = ['A', 'B', 'X']
    states = building_chain.generate_face_states(order, 10, faceable=['A', 'B'])
    assert len(states) == 4 and all(s['X'] == 1 for s in states)


# ---------------------------------------------------------------------------
# face constrained placement on a real glucose dimer
# ---------------------------------------------------------------------------

def _glucose_template(com):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    from src.monomer_building.monomer_building import identify_sugar_carbons
    mol = Chem.AddHs(Chem.MolFromSmiles('C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O'))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(mol)
    xyz = mol.GetConformer().GetPositions()
    xyz = xyz - xyz.mean(0) + np.asarray(com, float)
    data = _mol(xyz, identify_sugar_carbons(mol), com)
    data['atom_types'] = [a.GetSymbol() for a in mol.GetAtoms()]
    return mol, data


def _chiral_tags(mol, xyz):
    from rdkit import Chem
    m = Chem.Mol(mol)
    conf = m.GetConformer()
    for i, p in enumerate(xyz):
        conf.SetAtomPosition(i, p.tolist())
    Chem.AssignStereochemistryFrom3D(m)
    return [a.GetPropsAsDict().get('_CIPCode') for a in m.GetAtoms()]


def _check_bridge_keeps_configuration(mol, chain):
    """The bridging oxygen must sit on the same side as the hydroxyl it
    replaces at both carbons: same sign of the volume spanned by the
    carbon's three other neighbours and the oxygen."""
    from src.rotation_optimization.structure.bonds_creation import create_glycosidic_bond
    # The old side test depended on the arbitrary sign of an SVD normal, so it
    # was right or wrong depending on orientation: check many orientations.
    for k in range(12):
        rot = R.random(random_state=100 + k)
        acc, don = (dict(chain[m]) for m in ('Glc_1', 'Glc_0'))
        for d in (acc, don):
            d['absolute_coordinates'] = rot.apply(np.asarray(d['absolute_coordinates'])).tolist()
        _check_one_bridge(mol, acc, don, create_glycosidic_bond)


def _check_one_bridge(mol, acc, don, create_glycosidic_bond):
    bond = create_glycosidic_bond(acc, 'C4', don, 'C1', 'beta', 'test')
    o_new = np.asarray(bond['oxygen_position'])
    for data, cname in ((acc, 'C4'), (don, 'C1')):
        xyz = np.asarray(data['absolute_coordinates'])
        c = data['carbon_map'][cname]
        nbrs = [n.GetIdx() for n in mol.GetAtomWithIdx(c).GetNeighbors()]
        o_old = [n for n in nbrs if mol.GetAtomWithIdx(n).GetSymbol() == 'O'
                 and n != data['carbon_map']['ring_oxygen']][0]
        others = [n for n in nbrs if n != o_old]
        def vol(o):
            a, b, d = (xyz[i] - xyz[c] for i in others)
            return np.dot(np.cross(a - d, b - d), o - xyz[c])
        assert np.sign(vol(xyz[o_old])) == np.sign(vol(o_new)), cname


def test_glucose_dimer_four_states_are_distinct_and_intact():
    try:
        import rdkit  # noqa: F401
    except ImportError:
        print("rdkit not installed, skipping dimer test")
        return
    mol, glc1 = _glucose_template([5.3, 0.4, 2.0])
    _, glc0 = _glucose_template([0.0, 0.0, 2.0])
    data = {'Glc_1': glc1, 'Glc_0': glc0}
    links = [('Glc_0', 'C1', 'Glc_1', 'C4')]
    order = building_chain.chain_molecule_order(links, 'Glc_1', data)
    ref_tags = _chiral_tags(mol, np.array(glc0['absolute_coordinates']))

    structures = {}
    for st in building_chain.generate_face_states(order, 4):
        label = building_chain.face_state_label(st, order)
        chain, _ = building_chain.align_and_position_molecules(
            data, links, root_mol='Glc_1', iterations=200, face_state=st, seed=11)
        for m in order:
            assert ro.face_sign(chain[m]) == st[m], (label, m)
            # rigid: COM pinned and stereochemistry unchanged
            xyz = np.array(chain[m]['absolute_coordinates'])
            assert np.allclose(xyz.mean(0), data[m]['COM'], atol=1e-6)
            assert _chiral_tags(mol, xyz) == ref_tags
        c1 = np.array(chain['Glc_0']['absolute_coordinates'][chain['Glc_0']['carbon_map']['C1']])
        c4 = np.array(chain['Glc_1']['absolute_coordinates'][chain['Glc_1']['carbon_map']['C4']])
        cc = float(np.linalg.norm(c1 - c4))
        print(f"  state {label}: linkage C1...C4 = {cc:.2f} A")
        # an ether bridge spans at most 2 x 1.43 A; allow some slack for REFINE
        assert cc < 3.5, (label, cc)
        structures[label] = np.vstack([chain[m]['absolute_coordinates'] for m in order])

        _check_bridge_keeps_configuration(mol, chain)

    labels = sorted(structures)
    assert labels == ['00', '01', '10', '11']
    for i in range(4):
        for j in range(i + 1, 4):
            a, b = structures[labels[i]], structures[labels[j]]
            rmsd = np.sqrt(((a - b) ** 2).sum(1).mean())
            print(f"  RMSD {labels[i]} vs {labels[j]}: {rmsd:.2f} A")
            assert rmsd > 0.25


if __name__ == '__main__':
    for name, fn in list(globals().items()):
        if name.startswith('test_') and callable(fn):
            fn()
            print(f"PASS {name}")
