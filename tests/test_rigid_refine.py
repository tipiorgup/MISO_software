"""
Tests for the rigid body REFINE (src/rotation_optimization/rigid_refine).

    python -m pytest tests/test_rigid_refine.py -q

The pipeline tests build beta cellobiose with the real builder (conformers,
face states, export, hydrogens) and run the rigid REFINE in every face
state.  They take about 20 s.
"""
import os
import sys

import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from rdkit import Chem                                             # noqa: E402
from rdkit.Chem import AllChem                                     # noqa: E402

from src.rotation_optimization.rigid_refine.beads import (         # noqa: E402
    kabsch_rmsd, ring_pucker, oriented_normal)
from src.rotation_optimization.rigid_refine.refine import (        # noqa: E402
    external_energy_forces, RigidRefineConfig, RigidRefine, _State)
from src.rotation_optimization.rigid_refine import (               # noqa: E402
    refine_structure, build_beads, find_linkages, bead_rigidity)
from src.rotation_optimization.structure import pdb_export         # noqa: E402


# ---------------------------------------------------------------------------
# Unit tests, no pipeline
# ---------------------------------------------------------------------------

def test_kabsch_rmsd_detects_rigid_motion_and_mirror():
    rng = np.random.default_rng(0)
    a = rng.normal(size=(12, 3))
    from scipy.spatial.transform import Rotation as R
    b = a @ R.random(random_state=1).as_matrix().T + np.array([3.0, -1.0, 2.0])
    rmsd, mx, det = kabsch_rmsd(a, b)
    assert rmsd < 1e-12 and det > 0
    m = a * np.array([1.0, 1.0, -1.0])
    rmsd, mx, det = kabsch_rmsd(a, m)
    assert det < 0 and rmsd > 0.1


def test_external_forces_are_minus_gradient_of_energy():
    cfg = RigidRefineConfig()
    z = np.array([-0.3, 0.2, 0.8, 1.6, 2.9, 3.6, 4.2])
    m = np.full_like(z, 12.0)
    w = np.ones_like(z)
    e, f = external_energy_forces(z, m, w, slab_z=0.4, ceiling_z=3.8, cfg=cfg)
    h = 1e-6
    for i in range(len(z)):
        zp, zm = z.copy(), z.copy()
        zp[i] += h
        zm[i] -= h
        ep, _ = external_energy_forces(zp, m, w, 0.4, 3.8, cfg)
        em, _ = external_energy_forces(zm, m, w, 0.4, 3.8, cfg)
        assert abs(-(ep - em) / (2 * h) - f[i]) < 1e-3 * max(1.0, abs(f[i]))


def test_ring_pucker_chair():
    mol = Chem.AddHs(Chem.MolFromSmiles('C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O'))
    AllChem.EmbedMolecule(mol, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(mol)
    pos = mol.GetConformer().GetPositions()
    ring = next(r for r in mol.GetRingInfo().AtomRings() if len(r) == 6)
    o5 = next(i for i in ring if mol.GetAtomWithIdx(i).GetSymbol() == 'O')
    # order O5, C1 (bonded to O5 and to an exocyclic O), then around the ring
    c1 = next(n.GetIdx() for n in mol.GetAtomWithIdx(o5).GetNeighbors()
              if n.GetIdx() in ring and any(x.GetSymbol() == 'O' and x.GetIdx() != o5
                                            for x in n.GetNeighbors()))
    order = [o5, c1]
    prev, cur = o5, c1
    while len(order) < 6:
        nxt = next(n.GetIdx() for n in mol.GetAtomWithIdx(cur).GetNeighbors()
                   if n.GetIdx() in ring and n.GetIdx() != prev)
        order.append(nxt)
        prev, cur = cur, nxt
    Q, theta = ring_pucker(pos, order)
    assert 0.5 < Q < 0.65
    assert theta < 20 or theta > 160


# ---------------------------------------------------------------------------
# Pipeline tests
# ---------------------------------------------------------------------------

DIMER = os.path.join(HERE, 'glucose_dimer')


def _build_dimer_states(n_states=4):
    import pipeline as lpf
    cwd = os.getcwd()
    os.chdir(DIMER)
    try:
        config = lpf.load_config('dimer_input_file.yaml')
        sugars = config['sugars']
        cp = config['conformer_parameters']
        strategy = config['conformer_selection']['strategy']
        circles, brightness = lpf.load_circle_data(config['circle_input_path'])
        conformers = lpf.generate_conformers(sugars, cp['num_conformers'], cp['max_keep'])
        monomer_data = lpf.extract_monomer_data(conformers)
        translated, _ = lpf.translate_conformers_to_positions(
            monomer_data, config['experimental_positions'], circles)
        mdd, name_to_conf = lpf.build_molecule_dict(
            translated, config['experimental_positions'], strategy, brightness)
        mol_order, states, _ = lpf.plan_face_states(mdd, config, n_states, seed=0)
        glyco = [tuple(l) for l in config['glycosidic_bonds']]
        out = []
        for k, state in enumerate(states[:n_states]):
            label = lpf.building_chain.face_state_label(state, mol_order)
            chain_dict, bonds, _, rep = lpf.build_glycan_chain(
                mdd, config, 100, face_state=state, seed=k + 1,
                joint_rotation=True, max_gap=3.0, return_report=True)
            assert rep is None or rep['valid']
            phos, unbonded = lpf.add_phosphate_linkages(config, mdd, chain_dict)
            petn = lpf.add_petn_modifications(config, chain_dict, circles)
            lipids = lpf.add_lipid_chains(config, mdd, circles)
            no_h, residue_index = lpf.export_structure(
                chain_dict, name_to_conf, bonds, glyco, phos, petn, lipids, unbonded,
                conformers, None, [], f"test_{label}", strategy)
            with_h, _ = lpf.prepare_structure_for_optimization(no_h, f"test_{label}", strategy)
            out.append((label, chain_dict, no_h, with_h, glyco))
        return out
    finally:
        for f in os.listdir('.'):
            if f.startswith('test_') and (f.endswith('.sdf') or f.endswith('.gro')
                                          or f.endswith('.itp') or f.endswith('.pdb')):
                os.remove(f)
        os.chdir(cwd)


@pytest.fixture(scope='module')
def dimer_states():
    return _build_dimer_states(4)


def test_beads_cover_sugars_and_bridging_oxygen_is_free(dimer_states):
    label, chain_dict, no_h, with_h, glyco = dimer_states[0]
    mol = Chem.Mol(with_h)
    pdb_export.propagate_residue_info_to_h(no_h, mol)
    bs = build_beads(mol, pdb_export.build_residue_index(mol), chain_dict, verbose=False)
    assert len(bs.beads) == 2
    assert len(bs.bridging_oxygens) == 1
    assert bs.free_atoms == bs.bridging_oxygens
    assert all(len(b.heavy) == 11 for b in bs.beads)        # 12 template atoms minus the leaving OH
    assert sum(len(b.atoms) for b in bs.beads) + 1 == mol.GetNumAtoms()
    links = find_linkages(mol, bs, glyco, verbose=False)
    assert len(links) == 1 and links[0]['anomer'] == 'beta'


def test_generalized_forces_match_finite_differences(dimer_states):
    label, chain_dict, no_h, with_h, glyco = dimer_states[1]
    mol = Chem.Mol(with_h)
    pdb_export.propagate_residue_info_to_h(no_h, mol)
    bs = build_beads(mol, pdb_export.build_residue_index(mol), chain_dict, verbose=False)
    links = find_linkages(mol, bs, glyco, verbose=False)
    cfg = RigidRefineConfig(verbose=False)
    eng = RigidRefine(mol, bs, links, cfg)
    pos0 = mol.GetConformer().GetPositions()
    st = _State(pos0, bs)
    # move a little so every term is active, including the xy restraint
    st = st.move(np.array([[0.7, -0.2, 0.3], [-0.1, 0.6, -0.2]]),
                 np.array([[0.2, -0.1, 0.3], [0.1, 0.25, -0.2]]), np.array([[0.1, 0.0, 0.05]]))
    slab, ceil = st.pos[:, 2].min() + 0.3, st.pos[:, 2].max() - 0.3
    F, T, Ff, _ = eng.forces(st, slab, ceil)
    h = 1e-5
    nb = 2
    for k in range(nb):
        for ax in range(3):
            d = np.zeros((nb, 3)); d[k, ax] = h
            ep, _ = eng.energy(st.move(d, np.zeros((nb, 3)), np.zeros((1, 3))), slab, ceil)
            em, _ = eng.energy(st.move(-d, np.zeros((nb, 3)), np.zeros((1, 3))), slab, ceil)
            assert abs(-(ep - em) / (2 * h) - F[k, ax]) < 1e-2 * max(1.0, abs(F[k, ax]))
            ep, _ = eng.energy(st.move(np.zeros((nb, 3)), d, np.zeros((1, 3))), slab, ceil)
            em, _ = eng.energy(st.move(np.zeros((nb, 3)), -d, np.zeros((1, 3))), slab, ceil)
            assert abs(-(ep - em) / (2 * h) - T[k, ax]) < 1e-2 * max(1.0, abs(T[k, ax]))
    for ax in range(3):
        d = np.zeros((1, 3)); d[0, ax] = h
        ep, _ = eng.energy(st.move(np.zeros((nb, 3)), np.zeros((nb, 3)), d), slab, ceil)
        em, _ = eng.energy(st.move(np.zeros((nb, 3)), np.zeros((nb, 3)), -d), slab, ceil)
        assert abs(-(ep - em) / (2 * h) - Ff[0, ax]) < 1e-2 * max(1.0, abs(Ff[0, ax]))


def test_rigid_refine_keeps_templates_faces_and_linkage(dimer_states):
    for label, chain_dict, no_h, with_h, glyco in dimer_states:
        cfg = RigidRefineConfig(verbose=False)
        out, rep = refine_structure(with_h, no_h, chain_dict, glyco, config=cfg)
        assert rep['max_rigid_rmsd'] < 1e-9, label
        assert rep['faces_kept'], label
        assert rep['stereo_ok'], label
        for r in rep['linkages']:
            # the glycosidic O is rigid in the donor bead: exact C1-O geometry;
            # the linkage strain sits at the acceptor carbon and stays on the
            # correct side of it (well below 90 degrees)
            assert r['site_angle_donor'] == 0.0 and 1.38 < r['r_donor'] < 1.46, (label, r)
            assert r['site_angle_acceptor'] < 50, (label, r)
        for r in rep['template_deviation_before']:
            assert r['rmsd'] is not None and r['rmsd'] < 1e-3 and not r['mirror'], label
        for r in rep['linkages']:
            assert 1.30 < r['r_donor'] < 1.60 and 1.30 < r['r_acceptor'] < 1.60, (label, r)
            assert 100 < r['angle'] < 150, (label, r)
        # flat: one rigid glucose thick plus the hydrogens
        pos = out.GetConformer().GetPositions()
        assert pos[:, 2].max() - pos[:, 2].min() < max(rep['thickness']) + 0.6, label
        for r in rep['beads']:
            assert r['xy_drift'] <= cfg.r0_xy + 0.05, (label, r)
            assert r['Q'] > 0.5 and (r['theta'] < 20 or r['theta'] > 160), (label, r)


def test_face_states_remain_distinct_after_refine(dimer_states):
    outs = {}
    for label, chain_dict, no_h, with_h, glyco in dimer_states:
        out, rep = refine_structure(with_h, no_h, chain_dict, glyco,
                                    config=RigidRefineConfig(verbose=False))
        pos = out.GetConformer().GetPositions()
        heavy = [a.GetIdx() for a in out.GetAtoms() if a.GetSymbol() != 'H']
        outs[label] = pos[heavy]
    labels = list(outs)
    for i, a in enumerate(labels):
        for b in labels[i + 1:]:
            rmsd = np.sqrt(((outs[a] - outs[b]) ** 2).sum(axis=1).mean())
            assert rmsd > 1.0, (a, b, rmsd)


def test_state_quaternion_and_com_reproduce_refined_coordinates(dimer_states):
    """(template, COM, quaternion) per sugar must rebuild the refined atoms, and
    chain_dict must carry the refined state after REFINE."""
    import copy
    from scipy.spatial.transform import Rotation as Rot
    label, chain_dict, no_h, with_h, glyco = dimer_states[2]
    chain_before = copy.deepcopy(chain_dict)
    mol = Chem.Mol(with_h)
    pdb_export.propagate_residue_info_to_h(no_h, mol)
    bs = build_beads(mol, pdb_export.build_residue_index(mol), chain_dict, verbose=False)
    cfg = RigidRefineConfig(verbose=False)
    out, rep = refine_structure(with_h, no_h, chain_dict, glyco, config=cfg)
    pos = out.GetConformer().GetPositions()
    for b, r in zip(bs.beads, rep['state']):
        assert r['bead'] == b.name
        R = Rot.from_quat(r['refine_quaternion']).as_matrix()
        rebuilt = np.asarray(r['com']) + b.body @ R.T
        assert np.abs(rebuilt - pos[b.atoms]).max() < 1e-8, label
        # chain_dict updated: COM moved with the bead, quaternion composed on the old one
        md, md0 = chain_dict[b.name], chain_before[b.name]
        assert np.allclose(md['COM'], r['com'])
        q_expected = (Rot.from_matrix(R) * Rot.from_quat(md0['quaternion'])).as_quat()
        q_got = np.asarray(md['quaternion'])
        assert np.allclose(q_got, q_expected) or np.allclose(q_got, -q_expected)
        # the unit's own coordinates followed the same rigid motion
        rel0 = np.asarray(md0['absolute_coordinates']) - np.asarray(md0['COM'])
        assert np.abs(np.asarray(md['absolute_coordinates']) - (np.asarray(md['COM']) + rel0 @ R.T)).max() < 1e-8
        # and the bead really moved (z dropped in the press)
        assert r['com'][2] < r['com_start'][2]


def test_glycolipid_runs_rigid_by_default(tmp_path):
    """Lipids, PEtN and KDO: auto mode must pick the rigid engine, the three
    sugars (KDO included) must stay rigid, faces kept, no linear linkage."""
    import csv
    import shutil
    import subprocess
    src = os.path.join(HERE, 'glycolipid')
    for f in ('gl_input_file.yaml', 'gl_coordinates.csv'):
        shutil.copy(os.path.join(src, f), tmp_path)
    log = subprocess.run([sys.executable, os.path.join(ROOT, 'module_B.py'),
                          '-i', 'gl_input_file.yaml', '-n', '100', '-p', '1'],
                         cwd=tmp_path, capture_output=True, text=True, timeout=900)
    assert log.returncode == 0, log.stderr[-2000:]
    assert 'REFINE mode: rigid' in log.stdout
    assert 'Beads: 3 sugar units' in log.stdout
    assert 'PIPELINE COMPLETE - 1 optimized polymers' in log.stdout
    rows = list(csv.DictReader(open(tmp_path / 'glycolipid_rigid_refine.csv')))
    assert len(rows) == 1 and rows[0]['rigid_ok'] == '1' and rows[0]['faces_kept'] == '1'
    angles = [float(line.split('C-O-C')[1].split()[0]) for line in log.stdout.splitlines()
              if 'C-O-C' in line and 'stretch' in line]
    assert angles and all(85 < a < 160 for a in angles), angles
