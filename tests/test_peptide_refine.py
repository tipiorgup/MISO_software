"""
Tests for the peptide part of the rigid REFINE (rigid residue placement,
Calpha and functional point restraints, L guard, input checks).

    python -m pytest tests/test_peptide_refine.py -q

The last test builds and refines a Glc dimer with an Asn Phe Ala Gly Ala Ser
peptide N linked to it (tests/glycopeptide) with module_B; about 15 s.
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

from rdkit import Chem                                             # noqa: E402
from rdkit.Chem import AllChem                                     # noqa: E402

from src.rotation_optimization.rigid_refine.beads import BeadSet   # noqa: E402
from src.rotation_optimization.rigid_refine.refine import (        # noqa: E402
    RigidRefine, RigidRefineConfig, _State)
from src.rotation_optimization.rigid_refine.peptide import (       # noqa: E402
    L_VOLUME_MIN, SIDE_CHAIN_REACH, check_peptide_input, chirality_quads,
    find_residues, peptide_report, signed_volume)
from src.rotation_optimization.structure import peptide_building   # noqa: E402


def _embedded(smiles, seed=3):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert AllChem.EmbedMolecule(m, randomSeed=seed) == 0
    AllChem.MMFFOptimizeMolecule(m)
    return m


def _spec(mol, aas, func=None):
    """Residue spec with each circle on the current Calpha (and an optional
    functional circle per residue index)."""
    pos = mol.GetConformer().GetPositions()
    res = find_residues(mol, [{'aa': a, 'ca_position': [0, 0], 'functional_position': None}
                              for a in aas], verbose=False)
    spec = []
    for r in res:
        f = (func or {}).get(r['k'])
        spec.append({'aa': r['aa'], 'ca_position': pos[r['ca']].tolist(),
                     'functional_position': f})
    return spec


def test_signed_volume_is_positive_for_l_and_negative_for_d():
    for smi, sign in (('CC(=O)N[C@@H](C)C(=O)NC', 1), ('CC(=O)N[C@H](C)C(=O)NC', -1),
                      ('CC(=O)N[C@@H]([C@H](O)C)C(=O)NC', 1), ('CC(=O)N[C@@H](CS)C(=O)NC', 1)):
        m = _embedded(smi)
        res = find_residues(m, [{'aa': 'Ala', 'ca_position': [0, 0], 'functional_position': None}],
                            verbose=False)
        r = res[0]
        v = signed_volume(m.GetConformer().GetPositions(), r['n'], r['ca'], r['c'], r['cb'])
        assert np.sign(v) == sign and abs(v) > L_VOLUME_MIN


def test_residues_follow_the_backbone_and_pick_the_functional_points():
    m = _embedded('CC(=O)N[C@@H](CCCCN)C(=O)N[C@@H](C(C)C)C(=O)N[C@@H]([C@H](O)C)C(=O)N[C@@H](Cc1ccccc1)C(=O)NC')
    spec = _spec(m, ['Lys', 'Val', 'Thr', 'Phe'])
    res = find_residues(m, spec, verbose=False)
    assert [r['aa'] for r in res] == ['Lys', 'Val', 'Thr', 'Phe']
    sym = lambda i: m.GetAtomWithIdx(i).GetSymbol()                               # noqa: E731
    assert [sym(i) for i in res[0]['func_atoms']] == ['N'] and res[0]['func_kind'] == 'amine_n'
    assert len(res[1]['func_atoms']) == 3 and res[1]['func_kind'] == 'side_chain_centroid'
    assert [sym(i) for i in res[2]['func_atoms']] == ['O'] and res[2]['func_kind'] == 'hydroxyl_o'
    assert len(res[3]['func_atoms']) == 6 and res[3]['func_kind'] == 'ring_centroid'
    # backbone order: each residue's carbonyl C is bonded to the next residue's N
    for a, b in zip(res[:-1], res[1:]):
        assert m.GetBondBetweenAtoms(a['c'], b['n']) is not None


def test_peptide_forces_match_finite_differences():
    """Calpha pin, functional centroid pin and an active L guard: the forces on
    free atoms must be minus the gradient of the energy."""
    m = _embedded('CC(=O)N[C@@H](C)C(=O)N[C@@H](Cc1ccccc1)C(=O)NC')
    pos = m.GetConformer().GetPositions()
    spec = _spec(m, ['Ala', 'Phe'])
    res = find_residues(m, spec, verbose=False)
    # move the circles so both pins are outside their radius
    spec[0]['ca_position'] = (pos[res[0]['ca']] + [2.0, -1.0, 0.0]).tolist()
    spec[1]['functional_position'] = (pos[res[1]['func_atoms']].mean(axis=0) + [-1.5, 2.0, 0.0]).tolist()
    res = find_residues(m, spec, verbose=False)
    # push the Ala CB toward the N-CA-C plane so the L guard is active
    r0 = res[0]
    plane = np.cross(pos[r0['n']] - pos[r0['ca']], pos[r0['c']] - pos[r0['ca']])
    plane /= np.linalg.norm(plane)
    pos[r0['cb']] -= 0.9 * plane * np.sign(plane @ (pos[r0['cb']] - pos[r0['ca']]))
    assert signed_volume(pos, r0['n'], r0['ca'], r0['c'], r0['cb']) < L_VOLUME_MIN
    pos[:, 2] += 20.0                      # well above the floor term
    for sp in spec:
        if sp['functional_position'] is not None:
            sp['functional_position'][2] += 20.0
    conf = m.GetConformer()
    for i in range(m.GetNumAtoms()):
        conf.SetAtomPosition(i, pos[i].tolist())

    n = m.GetNumAtoms()
    bs = BeadSet(beads=[], free_atoms=list(range(n)), fixed_atoms=[], bridging_oxygens=[], n_atoms=n)
    cfg = RigidRefineConfig(verbose=False, k_phi=0.0, k_site=0.0)
    pins = [{'atoms': [res[0]['ca']], 'xy': spec[0]['ca_position'][:2], 'radius': 0.5, 'k': 50.0, 'kind': 'ca'},
            {'atoms': res[1]['func_atoms'], 'xy': spec[1]['functional_position'][:2], 'radius': 0.5,
             'k': 50.0, 'kind': 'func'}]
    eng = RigidRefine(m, bs, [], cfg, pins=pins, chiral=chirality_quads(res, bs.free_atoms))
    assert len(eng.chiral) == 2 and len(eng.pins) == 2
    st = _State(pos, bs)
    slab, ceil = -1e3, 1e3
    E0, parts = eng.energy(st, slab, ceil)
    assert parts['pin'] > 0 and parts['chi'] > 0
    _, _, Ff, _ = eng.forces(st, slab, ceil)
    rng = np.random.default_rng(0)
    for _ in range(3):
        d = rng.normal(size=(n, 3))
        d /= np.linalg.norm(d)
        h = 1e-5
        ep, _ = eng.energy(st.move(np.zeros((0, 3)), np.zeros((0, 3)), h * d), slab, ceil)
        em, _ = eng.energy(st.move(np.zeros((0, 3)), np.zeros((0, 3)), -h * d), slab, ceil)
        num = (ep - em) / (2 * h)
        ana = -float((Ff * d).sum())
        assert abs(num - ana) < 1e-3 * max(1.0, abs(num)), (num, ana)


def test_rigid_residue_placement_keeps_l_and_puts_calpha_on_circles():
    ca = [[0.0, 0.0, 0.0], [3.8, 0.4, 0.0], [7.5, -0.2, 0.0], [11.2, 0.5, 0.0]]
    rd = [{'aa': a, 'ca_position': p, 'functional_position': f} for a, p, f in
          zip(['Lys', 'Val', 'Thr', 'Ala'], ca, [[1.0, 4.0, 0.0], None, [7.0, -3.0, 0.0], None])]
    pd = peptide_building.build_peptide_with_rdkit_ca(['Lys', 'Val', 'Thr', 'Ala'], rd)
    assert pd['placement'] == 'rigid_residues'
    m = pd['rdkit_mol']
    pos = m.GetConformer().GetPositions()
    res = find_residues(m, rd, verbose=False)
    rep = peptide_report(m, pos, res)
    assert rep['max_ca_drift'] < 1e-6
    assert rep['n_D'] == 0 and rep['n_flat'] == 0 and all(r['hand'] == 'L' for r in rep['residues'])
    # every residue kept its own bond lengths: no bond inside a residue is off
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if m.GetAtomWithIdx(i).GetIntProp('residue_id') == m.GetAtomWithIdx(j).GetIntProp('residue_id'):
            assert 0.9 < np.linalg.norm(pos[i] - pos[j]) < 1.6
    # side chains aimed at their functional circles
    for k in (0, 2):
        r = res[k]
        s = pos[r['func_atoms']].mean(axis=0)[:2] - pos[r['ca']][:2]
        t = np.asarray(rd[k]['functional_position'][:2]) - np.asarray(rd[k]['ca_position'][:2])
        assert s @ t / (np.linalg.norm(s) * np.linalg.norm(t)) > 0.7


def test_input_check_flags_gaps_reach_and_far_side():
    rd = [{'aa': 'Lys', 'ca_position': [0, 0], 'functional_position': [9.0, 0]},
          {'aa': 'Asn', 'ca_position': [5.5, 0], 'functional_position': [3.5, 0]},
          {'aa': 'Ala', 'ca_position': [9.2, 0.5], 'functional_position': None}]
    w = check_peptide_input(rd, bonded_sugars={1: ('GlcNAc_1', (9.0, 2.0))}, r0_ca=0.5, r0_func=0.5)
    text = ' '.join(w)
    assert 'Lys0 and Asn1 are 5.50 A apart' in text and 'even with 1.0 A' in text
    assert 'Asn1 and Ala2' not in text
    w = check_peptide_input(rd, r0_ca=1.0)
    assert 'Lys0 and Asn1 are 5.50 A apart' in ' '.join(w) and 'only met by using 1.6 A' in ' '.join(w)
    assert f"reaches {SIDE_CHAIN_REACH['Lys']:.1f} A" in text
    assert 'far side from GlcNAc_1' in text
    assert check_peptide_input([{'aa': 'Ala', 'ca_position': [0, 0], 'functional_position': None},
                                {'aa': 'Ala', 'ca_position': [3.8, 0], 'functional_position': None}]) == []


def test_glycopeptide_keeps_calpha_functional_points_and_l(tmp_path):
    src = os.path.join(HERE, 'glycopeptide')
    for f in ('gp_input_file.yaml', 'gp_coordinates.csv'):
        shutil.copy(os.path.join(src, f), tmp_path)
    log = subprocess.run([sys.executable, os.path.join(ROOT, 'module_B.py'),
                          '-i', 'gp_input_file.yaml', '-n', '200', '-p', '1'],
                         cwd=tmp_path, capture_output=True, text=True, timeout=900)
    assert log.returncode == 0, log.stderr[-2000:]
    assert 'REFINE mode: rigid' in log.stdout
    assert 'peptide not rotated' in log.stdout
    assert 'PIPELINE COMPLETE - 1 optimized polymers' in log.stdout
    assert (tmp_path / 'gp_p1_lowest_energy_optimized.sdf').exists()      # output prefix kept
    rows = list(csv.DictReader(open(tmp_path / 'gp_rigid_refine.csv')))
    assert rows[0]['rigid_ok'] == '1' and rows[0]['faces_kept'] == '1'
    assert rows[0]['d_residues'] == '0' and rows[0]['flat_calpha_residues'] == '0'
    assert float(rows[0]['longest_peptide_bond_A']) < 1.65
    pep = list(csv.DictReader(open(tmp_path / 'gp_peptide.csv')))
    assert [r['aa'] for r in pep] == ['Asn', 'Phe', 'Ala', 'Gly', 'Ala', 'Ser']
    assert all(float(r['ca_drift_start_A']) < 1e-3 for r in pep)       # placed on the circles
    assert all(float(r['ca_drift_A']) < 1.0 + 0.2 for r in pep)         # r0_ca 1.0
    assert all(r['hand'] == 'L' for r in pep if r['aa'] != 'Gly')
    funcs = [float(r['func_drift_A']) for r in pep if r['func_drift_A']]
    assert len(funcs) == 2 and all(f < 1.0 + 0.5 for f in funcs)        # r0_func 1.0
