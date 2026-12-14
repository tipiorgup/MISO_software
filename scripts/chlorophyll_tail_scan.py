"""
Chlorophyll tail scan with MISO tools.

Explores the phytyl tail positions of a chlorophyll lying on a surface while
the porphyrin (chlorin) ring is held rigid:

    ceiling    z = 4 A  ==================================  (never above 4 A)
                         tail free, sampled + relaxed
    floor      z = 0  ==[==== ring ====]~~~~ tail ~~~~==  ring plane = floor
                         ring COM fixed in x, y

The floor to ceiling gap is at most 4 A (--ceiling, capped at 4).

Chlorophyll is not flat: the C13(2) carbomethoxy group and the first tail
carbon (on C17) leave the macrocycle plane by up to 1.7 A, on opposite
sides.  --ring-height decides where the plane sits:

    plane (default)  ring plane on the floor (z = 0); the frozen out of
                     plane groups may sit below it
    touch            ring lifted so its lowest atom touches the floor; the
                     ceiling stays 4 A above the floor, so less room above

For every ring pose (face up / face down, rotation theta about z through the
ring COM) the script

    1. places the ring rigidly (template geometry, COM x,y kept from the file)
    2. samples tail torsions, keeps the candidates that best fit the slab
    3. relaxes each candidate with MISO optimize_with_slab_and_rings
       (ring atoms frozen, gravity on, floor at z=0, ceiling at 4 A)
    4. scores (MMFF energy + slab penalty) and clusters by tail RMSD

No change to the MISO repository is needed.  Two MISO internals are replaced
at runtime for this script only:

    calculate_slab_forces         floor at z=0 (only pushes below 0), ceiling
                                  at --ceiling (max 4 A), no rising press
    run_final_minimization_phase  same polish, plus a flat bottom restraint
                                  that keeps tail atoms near their slab
                                  positions (the MISO version has no walls)
    minimize_with_constraint_no_com
                                  frozen atoms held by a 1e4 restraint and
                                  reset exactly after each call; the MISO
                                  1e15 restraint stalls the minimiser

Force field
    MMFF cannot type a Mg coordinated porphyrin.  Energies are computed on the
    free base form (Mg removed, two inner N-H added).  The ring is frozen, so
    this only changes the ring internal energy, which is the same for every
    structure.  Output structures have Mg put back (and the two N-H removed).

Note on theta
    The floor and ceiling are flat, so without an STM height grid every theta
    gives the same structures rotated.  Give --stm-npz (MISO npz format: x, y,
    z) to make theta meaningful, or use --angle-step 360 to scan one angle.

Usage
    python scripts/chlorophyll_tail_scan.py molecule.xyz --out chl_scan
    python scripts/chlorophyll_tail_scan.py molecule.xyz --out chl_scan \
        --angle-step 15 --n-tail 4 --workers 4 --stm-npz surface.npz
"""

import argparse
import contextlib
import csv
import os
import sys
import time
from multiprocessing import Pool

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdDetermineBonds, rdMolTransforms
from rdkit.Geometry import Point3D

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from src.rotation_optimization.md import force_field_optimization as ffo  # noqa: E402
from src.rotation_optimization.md.config import OptimizationConfig       # noqa: E402


# ============================================================================
# Structure preparation
# ============================================================================

def load_chlorophyll(xyz_path):
    """
    Read an XYZ chlorophyll and return the MMFF ready free base molecule.

    Returns dict with
        mol      : RDKit Mol, free base (no Mg, two inner N-H), with bonds
        mg_pos   : (3,) Mg position in the input frame
        nh_h     : indices (in mol) of the two added inner N-H hydrogens
        nh_n     : indices (in mol) of the two N that carry them
    """
    raw = Chem.MolFromXYZFile(xyz_path)
    if raw is None:
        raise ValueError(f"Could not read {xyz_path}")
    pos = raw.GetConformer().GetPositions()
    mg_idx = [a.GetIdx() for a in raw.GetAtoms() if a.GetSymbol() == "Mg"]
    if len(mg_idx) != 1:
        raise ValueError("Expected exactly one Mg atom")
    mg = mg_idx[0]
    mg_pos = pos[mg].copy()

    # The four inner N: the N atoms closest to Mg.
    n_idx = [a.GetIdx() for a in raw.GetAtoms() if a.GetSymbol() == "N"]
    n_idx = sorted(n_idx, key=lambda i: np.linalg.norm(pos[i] - mg_pos))[:4]
    # Opposite pairs: the two N farthest from each n.
    pairs = []
    for a in n_idx:
        b = max(n_idx, key=lambda j: np.linalg.norm(pos[j] - pos[a]))
        p = tuple(sorted((a, b)))
        if p not in pairs:
            pairs.append(p)

    last_err = None
    for pair in pairs:
        rw = Chem.RWMol(raw)
        conf = rw.GetConformer()
        for n in pair:
            v = mg_pos - pos[n]
            v /= np.linalg.norm(v)
            h = rw.AddAtom(Chem.Atom(1))
            conf.SetAtomPosition(h, Point3D(*(pos[n] + 1.01 * v)))
        rw.RemoveAtom(mg)
        mol = rw.GetMol()
        try:
            rdDetermineBonds.DetermineBonds(mol, charge=0)
            Chem.SanitizeMol(mol)
        except Exception as e:  # try the other tautomer
            last_err = e
            continue
        if AllChem.MMFFGetMoleculeProperties(mol) is None:
            last_err = "MMFF typing failed"
            continue
        n_atoms = mol.GetNumAtoms()
        nh_h = [n_atoms - 2, n_atoms - 1]
        nh_n = [mol.GetAtomWithIdx(h).GetNeighbors()[0].GetIdx() for h in nh_h]
        return {"mol": mol, "mg_pos": mg_pos, "nh_h": nh_h, "nh_n": nh_n}
    raise RuntimeError(f"Could not build an MMFF free base form: {last_err}")


def split_ring_tail(mol):
    """
    rigid : ring system atoms, small substituents, all their H
    tail  : the largest acyclic side chain (propionate + phytyl), with H
    anchor: (ring atom, first tail atom)
    """
    ring_atoms = {a.GetIdx() for a in mol.GetAtoms() if a.IsInRing()}
    rest = [i for i in range(mol.GetNumAtoms()) if i not in ring_atoms]
    # Connected components of the non ring atoms.
    seen, comps = set(), []
    for s in rest:
        if s in seen:
            continue
        comp, stack = [], [s]
        seen.add(s)
        while stack:
            i = stack.pop()
            comp.append(i)
            for nb in mol.GetAtomWithIdx(i).GetNeighbors():
                j = nb.GetIdx()
                if j not in ring_atoms and j not in seen:
                    seen.add(j)
                    stack.append(j)
        comps.append(comp)
    tail = max(comps, key=len)
    tail_set = set(tail)
    rigid = sorted(set(range(mol.GetNumAtoms())) - tail_set)
    anchor = None
    for i in tail:
        for nb in mol.GetAtomWithIdx(i).GetNeighbors():
            if nb.GetIdx() in ring_atoms:
                anchor = (nb.GetIdx(), i)
    macro = sorted(i for i in ring_atoms if mol.GetAtomWithIdx(i).GetAtomicNum() > 1)
    return rigid, sorted(tail), anchor, macro


def tail_torsions(mol, tail, anchor):
    """
    Rotatable tail torsions as (i, j, k, l) with j closer to the ring, so
    SetDihedral moves the far (tail end) side.  Ester C(=O)-O bonds and
    double bonds keep the template value.
    """
    tail_set = set(tail)
    # Bond distance from the ring anchor, to orient each torsion.
    dmat = Chem.GetDistanceMatrix(mol)
    ring_atom = anchor[0]
    tors = []
    for b in mol.GetBonds():
        if b.GetBondType() != Chem.BondType.SINGLE or b.IsInRing():
            continue
        j, k = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if dmat[ring_atom, j] > dmat[ring_atom, k]:
            j, k = k, j
        if k not in tail_set:
            continue
        aj, ak = mol.GetAtomWithIdx(j), mol.GetAtomWithIdx(k)
        if aj.GetAtomicNum() == 1 or ak.GetAtomicNum() == 1:
            continue
        heavy_k = [n.GetIdx() for n in ak.GetNeighbors()
                   if n.GetIdx() != j and n.GetAtomicNum() > 1]
        heavy_j = [n.GetIdx() for n in aj.GetNeighbors()
                   if n.GetIdx() != k and n.GetAtomicNum() > 1]
        if not heavy_k or not heavy_j:
            continue  # terminal methyl
        # Ester C(=O)-O: keep the template (Z) geometry.
        def is_carbonyl_c(a):
            return a.GetSymbol() == "C" and any(
                bb.GetBondType() == Chem.BondType.DOUBLE and
                bb.GetOtherAtom(a).GetSymbol() == "O" for bb in a.GetBonds())
        if (is_carbonyl_c(aj) and ak.GetSymbol() == "O") or \
           (is_carbonyl_c(ak) and aj.GetSymbol() == "O"):
            continue
        tors.append((heavy_j[0], j, k, heavy_k[0]))
    return tors


# ============================================================================
# Ring pose
# ============================================================================

def ring_frame(pos, macro, masses):
    """COM (mass weighted, macrocycle heavy atoms) and unit normal."""
    w = masses[macro]
    com = (pos[macro] * w[:, None]).sum(0) / w.sum()
    _, _, vt = np.linalg.svd(pos[macro] - com)
    n = vt[2]
    if n[2] < 0:  # face up = the file's own side facing +z
        n = -n
    return com, n


def rotation_to_z(n):
    z = np.array([0.0, 0.0, 1.0])
    v = np.cross(n, z)
    s, c = np.linalg.norm(v), float(np.dot(n, z))
    if s < 1e-9:
        return np.eye(3) if c > 0 else np.diag([1.0, -1.0, -1.0])
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx * ((1 - c) / s ** 2)


def rot_z(theta_deg):
    t = np.radians(theta_deg)
    return np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])


FLIP_X = np.diag([1.0, -1.0, -1.0])  # face down: 180 deg about x


def pose_positions(pos0, com, normal, face, theta, com_xy):
    """Rigidly place the whole molecule: ring plane on z=0, COM at com_xy."""
    R = rotation_to_z(normal)
    if face == "down":
        R = FLIP_X @ R
    R = rot_z(theta) @ R
    new = (pos0 - com) @ R.T
    new[:, 0] += com_xy[0]
    new[:, 1] += com_xy[1]
    return new, R


def set_positions(mol, xyz):
    conf = mol.GetConformer()
    for i, p in enumerate(xyz):
        conf.SetAtomPosition(i, Point3D(*p))


# ============================================================================
# Tail sampling
# ============================================================================

def slab_penalty(z, ceiling):
    return float(np.sum(np.clip(-z, 0, None) + np.clip(z - ceiling, 0, None)))


def clash_count(xyz, tail_heavy, other_heavy, far_pairs_mask, cutoff=2.6):
    d = np.linalg.norm(xyz[tail_heavy][:, None, :] - xyz[other_heavy][None, :, :], axis=2)
    return int(np.sum((d < cutoff) & far_pairs_mask))


def tail_candidates(mol, pos_posed, tail, torsions, ceiling, n_trials, rng,
                    slab_w=1.0, near_input=0.0):
    """
    Random staggered torsions (60/180/300 +- 20 deg).  A fraction near_input
    of the trials instead jitters the input tail torsions (+- 25 deg), so
    input like tails (curled over the ring) are among the starts; the
    ceiling then presses them into the slab.  Returns (score, xyz) sorted by
    score = slab_w x slab penalty + 2 x clashes.
    """
    heavy = np.array([a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1])
    tail_set = set(tail)
    tail_heavy = np.array([i for i in heavy if i in tail_set])
    other_heavy = heavy  # tail vs everything, bonded neighbours masked out
    dmat = Chem.GetDistanceMatrix(mol)
    far = dmat[np.ix_(tail_heavy, other_heavy)] > 3

    work = Chem.Mol(mol)
    set_positions(work, pos_posed)
    conf = work.GetConformer()
    base = np.array([rdMolTransforms.GetDihedralDeg(conf, *t) for t in torsions])
    cands = []
    for trial in range(n_trials):
        set_positions(work, pos_posed)
        if trial > 0 and rng.random() < near_input:
            vals = base + rng.normal(0.0, 25.0, size=len(torsions))
            for t, v in zip(torsions, vals):
                rdMolTransforms.SetDihedralDeg(conf, *t, float(v))
        elif trial > 0:  # trial 0 = template tail
            vals = rng.choice([60.0, 180.0, 300.0], size=len(torsions)) + \
                rng.uniform(-20, 20, size=len(torsions))
            for t, v in zip(torsions, vals):
                rdMolTransforms.SetDihedralDeg(conf, *t, float(v))
        xyz = conf.GetPositions()
        score = slab_w * slab_penalty(xyz[tail_heavy, 2], ceiling) + \
            2.0 * clash_count(xyz, tail_heavy, other_heavy, far)
        cands.append((score, xyz.copy()))
    cands.sort(key=lambda c: c[0])
    return cands


def sample_tails(mol, pos_posed, tail, torsions, ceiling, n_keep, n_trials,
                 rng, min_rmsd=1.5):
    """Up to n_keep diverse, best scoring random tails."""
    tail_set = set(tail)
    tail_heavy = np.array([a.GetIdx() for a in mol.GetAtoms()
                           if a.GetAtomicNum() > 1 and a.GetIdx() in tail_set])
    cands = tail_candidates(mol, pos_posed, tail, torsions, ceiling, n_trials, rng)
    kept = []
    for score, xyz in cands:
        if all(np.sqrt(np.mean(np.sum((xyz[tail_heavy] - k[1][tail_heavy]) ** 2, 1)))
               > min_rmsd for k in kept):
            kept.append((score, xyz))
        if len(kept) >= n_keep:
            break
    return kept


def tail_end_atom(mol, tail, anchor):
    """Isopropyl CH at the far end of the phytyl chain (farthest branching C)."""
    dmat = Chem.GetDistanceMatrix(mol)
    tail_set = set(tail)
    cands = []
    for i in tail:
        a = mol.GetAtomWithIdx(i)
        if a.GetAtomicNum() <= 1:
            continue
        heavy_deg = sum(1 for n in a.GetNeighbors() if n.GetAtomicNum() > 1)
        if heavy_deg >= 2 and i in tail_set:
            cands.append(i)
    return max(cands, key=lambda i: dmat[anchor[0], i])


def fibonacci_hemisphere(n, center_xy, z_floor, radius_xy, height):
    """
    n points on a half ellipsoid: semi axes radius_xy (x, y) and height (z).
    Point 0 at the pole (above the centre); the spiral opens downward and
    point n-1 lies on the equator.  Uniform in z fraction (equal area on a
    sphere) with golden angle azimuth steps.
    """
    golden = np.pi * (3.0 - np.sqrt(5.0))
    pts = []
    for k in range(n):
        u = 1.0 - k / (n - 1) if n > 1 else 1.0
        r = np.sqrt(max(0.0, 1.0 - u * u))
        phi = k * golden
        pts.append([center_xy[0] + radius_xy * r * np.cos(phi),
                    center_xy[1] + radius_xy * r * np.sin(phi),
                    z_floor + height * u])
    return np.array(pts)


def best_for_target(cands, end_idx, target, w_score=2.0, mid_idx=None, mid_target=None):
    """Candidate whose tail end (and middle) is closest to target, slab and clashes penalised."""
    def cost(sc, xyz):
        c = np.linalg.norm(xyz[end_idx] - target) + w_score * sc
        if mid_target is not None:
            c += np.linalg.norm(xyz[mid_idx] - mid_target)
        return c
    costs = [cost(sc, xyz) for sc, xyz in cands]
    k = int(np.argmin(costs))
    return cands[k]


# ============================================================================
# MISO patches (this process only)
# ============================================================================

PATCH = {"ceiling": 4.0, "tail": [], "tail_box": 0.3,
         "end": None, "target": None, "pull_k": 10.0,
         "mid": None, "mid_target": None,
         "record": False, "frames": [], "calls": 0, "floor_exempt": [],
         "ceil_exempt": []}


def record_frame(positions, phase, every=1):
    """Keep a copy of the coordinates for the movie (only with --trajectory)."""
    if not PATCH["record"]:
        return
    PATCH["calls"] += 1
    if PATCH["calls"] % every == 0:
        PATCH["frames"].append((phase, np.array(positions, dtype=np.float32)))


def slab_forces_floor_ceiling(positions, masses, slab_z, slab_force_scale):
    """Floor at z=0 that only pushes below 0, ceiling at PATCH['ceiling']."""
    record_frame(positions, "2 MD (gravity + floor)", every=2)
    z = positions[:, 2]
    zc = PATCH["ceiling"]
    f = np.zeros_like(positions)
    below = z < 0.5
    below[PATCH["floor_exempt"]] = False  # first tail C: its height is set by the frozen ring
    f[below, 2] += slab_force_scale * 200 * np.exp(-15 * (z[below] + 0.3))
    above = z > zc - 0.5
    above[PATCH["ceil_exempt"]] = False  # hydrogens, with --ceiling-heavy-only
    f[above, 2] -= slab_force_scale * 100 * np.exp(10 * (z[above] - zc))
    if PATCH["target"] is not None:  # spring on the tail end atom
        e = PATCH["end"]
        f[e] += PATCH["pull_k"] * (PATCH["target"] - positions[e])
    if PATCH["mid_target"] is not None:  # spring on the tail middle atom
        m = PATCH["mid"]
        f[m] += PATCH["pull_k"] * (PATCH["mid_target"] - positions[m])
    return f


FIX_K = 1.0e4  # position restraint for frozen atoms; MISO uses 1e15, which
               # stalls BFGS (the minimiser then barely moves any atom)


def _minimize_fixed(mol, props, fixed_atoms, max_its, tail_box=None):
    """MMFF minimisation with frozen atoms: stiff restraint, then exact reset."""
    conf = mol.GetConformer()
    ref = {i: conf.GetAtomPosition(i) for i in fixed_atoms}
    ff = AllChem.MMFFGetMoleculeForceField(mol, props)
    if ff is None:
        return False
    for i in fixed_atoms:
        ff.MMFFAddPositionConstraint(i, 0.0, FIX_K)
    if tail_box is not None:
        for i in PATCH["tail"]:
            ff.MMFFAddPositionConstraint(i, tail_box, 100.0)
    if PATCH["target"] is not None:  # pull the tail end to its target point
        ff.AddExtraPoint(*[float(v) for v in PATCH["target"]], fixed=True)
        ff.MMFFAddDistanceConstraint(PATCH["end"], mol.GetNumAtoms(), False,
                                     0.0, 0.0, PATCH["pull_k"])
    if PATCH["mid_target"] is not None:  # and the tail middle to the midpoint
        ff.AddExtraPoint(*[float(v) for v in PATCH["mid_target"]], fixed=True)
        n_extra = 2 if PATCH["target"] is not None else 1
        ff.MMFFAddDistanceConstraint(PATCH["mid"], mol.GetNumAtoms() + n_extra - 1,
                                     False, 0.0, 0.0, PATCH["pull_k"])
    ff.Initialize()
    ff.Minimize(maxIts=max_its)
    for i, p in ref.items():
        conf.SetAtomPosition(i, p)
    return True


def minimize_fixed_no_com(mol, props, use_mmff, fixed_atoms, n_atoms,
                          max_iterations, torsion_constraints=None):
    """Replacement for MISO minimize_with_constraint_no_com (phases 1 and 2)."""
    ok = _minimize_fixed(mol, props, fixed_atoms or [], max_iterations)
    record_frame(mol.GetConformer().GetPositions(), "1 minimise", every=8)
    return ok


def final_minimization_in_slab(mol_copy, props, use_mmff, config,
                               fixed_atoms=None, trajectory_path=None,
                               torsion_constraints=None):
    """MISO phase 3 polish, with tail atoms kept within tail_box of the slab result."""
    for _ in range(50):
        _minimize_fixed(mol_copy, props, fixed_atoms or [], 4,
                        tail_box=PATCH["tail_box"])
        record_frame(mol_copy.GetConformer().GetPositions(), "3 polish", every=1)
    return mol_copy


ffo.calculate_slab_forces = slab_forces_floor_ceiling
ffo.run_final_minimization_phase = final_minimization_in_slab
ffo.minimize_with_constraint_no_com = minimize_fixed_no_com


# ============================================================================
# One job
# ============================================================================

def run_job(job):
    mol = Chem.Mol(job["mol"])
    set_positions(mol, job["xyz"])
    PATCH["ceiling"] = job["ceiling"]
    PATCH["tail"] = job["tail"]
    PATCH["floor_exempt"] = list(job.get("floor_exempt", []))
    PATCH["ceil_exempt"] = list(job.get("ceil_exempt", []))
    PATCH["end"] = job.get("end")
    PATCH["target"] = job.get("target")
    PATCH["mid"] = job.get("mid")
    PATCH["mid_target"] = job.get("mid_target")
    PATCH["pull_k"] = job.get("pull_k", 10.0)
    np.random.seed(job["seed"])
    PATCH["record"] = bool(job.get("record"))
    PATCH["frames"] = [("0 start", np.array(job["xyz"], dtype=np.float32))]
    PATCH["calls"] = 0
    extra = {} if job.get("gravity") is None else {"gravity": job["gravity"]}
    cfg = OptimizationConfig(
        **extra,
        compression_steps=job["compression_steps"],
        enable_ring_rotation=False,
        fixed_atoms=list(job["rigid"]),
        save_images=False,
        output_name=os.path.join(job["out"], "logs", job["name"]),
    )
    t0 = time.perf_counter()
    log_path = os.path.join(job["out"], "logs", job["name"] + ".log")
    with open(log_path, "w") as log, contextlib.redirect_stdout(log):
        opt, ok = ffo.optimize_with_slab_and_rings(
            mol, cfg, stm_npy_path=job.get("stm_npz"))
    xyz = opt.GetConformer().GetPositions()
    props = AllChem.MMFFGetMoleculeProperties(opt)
    energy = AllChem.MMFFGetMoleculeForceField(opt, props).CalcEnergy()
    tail_heavy = [i for i in job["tail"] if opt.GetAtomWithIdx(i).GetAtomicNum() > 1
                  and i not in set(job.get("floor_exempt", []))]
    zt = xyz[tail_heavy, 2]
    ring_shift = float(np.max(np.linalg.norm(xyz[job["rigid"]] - job["xyz"][job["rigid"]], axis=1)))
    return {
        "name": job["name"], "face": job["face"], "theta": job["theta"],
        "tail_id": job["tail_id"], "ok": bool(ok), "ring_plane_z": job["lift"],
        "energy": float(energy),
        "slab_penalty": slab_penalty(zt, job["ceiling"]),
        "tail_z_min": float(zt.min()), "tail_z_max": float(zt.max()),
        "tail_on_floor_frac": float(np.mean(zt < 1.5)),
        "ring_max_shift": ring_shift,
        "tail_rmsd_to_input": float("nan") if job.get("ref_xyz") is None else
            float(np.sqrt(np.mean(np.sum((xyz[tail_heavy] - job["ref_xyz"][tail_heavy]) ** 2, 1)))),
        "target": "" if job.get("target") is None else
                  " ".join(f"{v:.2f}" for v in job["target"]),
        "end_to_target": float("nan") if job.get("target") is None else
                         float(np.linalg.norm(xyz[job["end"]] - job["target"])),
        "mid_to_target": float("nan") if job.get("mid_target") is None else
                         float(np.linalg.norm(xyz[job["mid"]] - job["mid_target"])),
        "seconds": time.perf_counter() - t0,
        "xyz": xyz,
        "frames": PATCH["frames"] + [("final", xyz.astype(np.float32))]
                  if PATCH["record"] else [],
    }


# ============================================================================
# Output
# ============================================================================

def with_mg(mol_ff, xyz, mg_pos_posed, nh_h, nh_n):
    """Chlorophyll for output: drop the inner N-H, N(-1) x2, Mg(+2), ionic."""
    m = Chem.RWMol(mol_ff)
    set_positions(m, xyz)
    for n in nh_n:
        m.GetAtomWithIdx(n).SetFormalCharge(-1)
        m.GetAtomWithIdx(n).SetNoImplicit(True)
    for h in sorted(nh_h, reverse=True):
        m.RemoveAtom(h)
    mg = m.AddAtom(Chem.Atom(12))
    m.GetAtomWithIdx(mg).SetFormalCharge(2)
    m.GetConformer().SetAtomPosition(mg, Point3D(*mg_pos_posed))
    out = m.GetMol()
    Chem.SanitizeMol(out)
    return out


def write_trajectories(out, results, mol, data, mg_posed):
    """Multi frame XYZ per run, chlorophyll with Mg (free base N-H dropped)."""
    os.makedirs(os.path.join(out, "trajectories"), exist_ok=True)
    keep = [i for i in range(mol.GetNumAtoms()) if i not in set(data["nh_h"])]
    sym = [mol.GetAtomWithIdx(i).GetSymbol() for i in keep] + ["Mg"]
    for r in results:
        mg = mg_posed(r)
        path = os.path.join(out, "trajectories", f"{r['rank']:03d}_{r['name']}.xyz")
        with open(path, "w") as fh:
            for k, (phase, xyz) in enumerate(r["frames"]):
                fh.write(f"{len(sym)}\nframe {k} phase {phase}\n")
                for sy, p in zip(sym, np.vstack([xyz[keep], mg])):
                    fh.write(f"{sy:2s} {p[0]:10.4f} {p[1]:10.4f} {p[2]:10.4f}\n")


def render_movie(out, r, mol, rigid, nh_h, mg_pos, fps=15):
    """Side view (x, z) and top view (x, y) MP4 of one relaxation."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FFMpegWriter

    os.makedirs(os.path.join(out, "movies"), exist_ok=True)
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    rig = [i for i in heavy if i in set(rigid)]
    tl = [i for i in heavy if i not in set(rigid)]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()
             if b.GetBeginAtom().GetAtomicNum() > 1 and b.GetEndAtom().GetAtomicNum() > 1]
    allxyz = np.vstack([f[1][heavy] for f in r["frames"]])
    lo, hi = allxyz.min(0) - 2, allxyz.max(0) + 2
    tgt = None
    if r.get("target"):
        tgt = np.array([float(v) for v in r["target"].split()])

    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 5), dpi=100)
    writer = FFMpegWriter(fps=fps)
    path = os.path.join(out, "movies", f"{r['rank']:03d}_{r['name']}.mp4")
    with writer.saving(fig, path, dpi=100):
        for phase, xyz in r["frames"]:
            for ax, (u, v), title in ((a1, (0, 2), "side view (x, z)"),
                                      (a2, (0, 1), "top view (x, y)")):
                ax.cla()
                for i, j in bonds:
                    c = "0.5" if (i in rigid and j in rigid) else "tab:orange"
                    ax.plot(xyz[[i, j], u], xyz[[i, j], v], color=c, lw=1.5)
                ax.scatter(xyz[rig, u], xyz[rig, v], s=12, c="0.4")
                ax.scatter(xyz[tl, u], xyz[tl, v], s=12, c="tab:orange")
                ax.scatter([mg_pos[u]], [mg_pos[v]], s=40, c="tab:green")
                if tgt is not None:
                    ax.scatter([tgt[u]], [tgt[v]], s=80, marker="x", c="tab:red")
                if v == 2:
                    ax.axhline(0.0, color="k", lw=1)
                    ax.set_ylim(lo[2] - 1, max(hi[2], 6))
                else:
                    ax.set_ylim(lo[1], hi[1])
                ax.set_xlim(lo[0], hi[0])
                ax.set_aspect("equal")
                ax.set_title(title, fontsize=9)
            fig.suptitle(f"{r['name']}   phase {phase}", fontsize=10)
            writer.grab_frame()
    plt.close(fig)


def tail_rmsd(a, b, tail_heavy):
    return float(np.sqrt(np.mean(np.sum((a[tail_heavy] - b[tail_heavy]) ** 2, 1))))


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("xyz", help="chlorophyll XYZ, ring at its STM position")
    ap.add_argument("--out", default="chl_scan")
    ap.add_argument("--faces", default="up,down")
    ap.add_argument("--angle-step", type=float, default=15.0)
    ap.add_argument("--ceiling", type=float, default=4.0,
                    help="ceiling height above the floor, A (at most 4)")
    ap.add_argument("--near-input", type=float, default=0.5,
                    help="fraction of tail starts that jitter the input tail (0 to 1)")
    ap.add_argument("--ceiling-heavy-only", action="store_true",
                    help="the ceiling acts on C, O, N only; H may stick above it")
    ap.add_argument("--ring-height", choices=["plane", "touch"], default="plane",
                    help="touch: lowest ring atom on the floor; plane: ring plane at z=0")
    ap.add_argument("--n-tail", type=int, default=4, help="tail candidates per face")
    ap.add_argument("--n-trials", type=int, default=3000, help="random tail draws per face")
    ap.add_argument("--compression-steps", type=int, default=100)
    ap.add_argument("--cluster-rmsd", type=float, default=1.0)
    ap.add_argument("--n-configs", type=int, default=0,
                    help="hemisphere mode: N Fibonacci target points for the tail "
                         "end, each run on every face (0 = random tails mode)")
    ap.add_argument("--hemi-radius", type=float, default=20.0,
                    help="hemisphere radius in x, y (A)")
    ap.add_argument("--hemi-centre", choices=["ring", "anchor"], default="ring",
                    help="ring: centred on the ring COM, equator in the ring plane "
                         "(small radius = tail on top of the ring); anchor: centred "
                         "on the tail anchor, equator on the floor")
    ap.add_argument("--gravity", type=float, default=None,
                    help="MISO gravity (default: MISO value, 0 = off)")
    ap.add_argument("--hemi-top", type=float, default=0.5,
                    help="pole sits this far below the ceiling (A)")
    ap.add_argument("--no-mid-point", dest="mid_point", action="store_false",
                    help="do not pull the tail middle to the anchor-target midpoint")
    ap.add_argument("--trajectory", action="store_true",
                    help="write trajectories/<name>.xyz (multi frame) of the relaxation")
    ap.add_argument("--movie", type=int, default=0,
                    help="render MP4 movies of the N best structures "
                         "(needs --trajectory and ffmpeg)")
    ap.add_argument("--pull-k", type=float, default=10.0,
                    help="spring on the tail end toward its target (kcal/mol/A^2)")
    ap.add_argument("--stm-npz", default=None, help="MISO STM height grid (x, y, z)")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--seed", type=int, default=7)
    args = ap.parse_args()
    if args.ceiling > 4.0:
        raise SystemExit("--ceiling must be at most 4 A (floor to ceiling)")

    os.makedirs(os.path.join(args.out, "logs"), exist_ok=True)
    rng = np.random.default_rng(args.seed)

    data = load_chlorophyll(args.xyz)
    mol = data["mol"]
    rigid, tail, anchor, macro = split_ring_tail(mol)
    torsions = tail_torsions(mol, tail, anchor)
    pos0 = mol.GetConformer().GetPositions()
    masses = np.array([a.GetMass() for a in mol.GetAtoms()])
    com, normal = ring_frame(pos0, macro, masses)
    tail_heavy = [i for i in tail if mol.GetAtomWithIdx(i).GetAtomicNum() > 1]

    faces = [f.strip() for f in args.faces.split(",") if f.strip()]
    thetas = list(np.arange(0.0, 360.0, args.angle_step)) if args.angle_step < 360 else [0.0]
    if args.n_configs > 0:
        thetas = [0.0]  # the hemisphere already covers every in plane direction
    print(f"Atoms {mol.GetNumAtoms()} | rigid {len(rigid)} | tail {len(tail)} "
          f"| tail torsions {len(torsions)}")
    print(f"Ring COM (file) {com.round(3)} | normal {normal.round(3)}")
    print(f"Faces {faces} | angles {len(thetas)} | tails per face {args.n_tail} "
          f"| ceiling {args.ceiling} A above floor | ring height {args.ring_height}")
    if args.stm_npz is None and len(thetas) > 1:
        print("NOTE: no --stm-npz, flat surface: every theta is the same structure "
              "rotated. Tails are sampled once per face and rotated.")

    jobs = []
    face_lift = {}
    hemi_rows = []
    end_idx = tail_end_atom(mol, tail, anchor)
    ceil_exempt = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 1] \
        if args.ceiling_heavy_only else []
    floor_exempt = [anchor[1]] + [n.GetIdx() for n in mol.GetAtomWithIdx(anchor[1]).GetNeighbors()
                                  if n.GetAtomicNum() == 1]
    path = list(Chem.GetShortestPath(mol, anchor[1], end_idx))
    mid_idx = path[len(path) // 2]  # tail atom halfway along the chain
    for face in faces:
        # Sample tails once per face at theta = 0; the slab only sees z, so
        # the same candidates hold for every theta (rotate about z).
        xyz0, _ = pose_positions(pos0, com, normal, face, 0.0, com[:2])
        # Lift: ring plane height h for this face.
        if args.ring_height == "touch":
            low = [i for i in rigid if mol.GetAtomWithIdx(i).GetAtomicNum() > 1]
            low.append(anchor[1])
            lift = float(-xyz0[low, 2].min())
        else:
            lift = 0.0
        xyz0[:, 2] += lift
        ceil_z = args.ceiling  # measured from the floor, never above 4 A
        face_lift[face] = lift
        print(f"Face {face}: ring plane at z = {lift:.2f} A, ceiling at z = {ceil_z:.2f} A")
        if args.n_configs > 0:
            # Hemisphere mode: one job per target point, theta = 0.
            # Low slab weight: the ceiling press fixes the height later, so
            # tails curled above the ring (like the input) stay eligible.
            cands = tail_candidates(mol, xyz0, tail, torsions, ceil_z,
                                    args.n_trials, rng, slab_w=0.1,
                                    near_input=args.near_input)
            if args.hemi_centre == "ring":
                # Centre on the ring COM, equator in the ring plane: small
                # radii put the tail end on top of the ring.
                centre_xy, z_eq = com[:2], lift
            else:
                centre_xy, z_eq = xyz0[anchor[1], :2], 0.0
            # True half sphere when it fits under the ceiling, otherwise
            # flattened so the pole sits hemi_top below the ceiling.
            height = min(args.hemi_radius, ceil_z - args.hemi_top - z_eq)
            pts = fibonacci_hemisphere(args.n_configs, centre_xy, z_eq,
                                       args.hemi_radius, height)
            hemi_rows.extend((face, k, p) for k, p in enumerate(pts))
            for k, target in enumerate(pts):
                mid_target = None
                if args.mid_point:
                    mid_target = 0.5 * (xyz0[anchor[1]] + target)
                    # Over the ring, keep the midpoint a stacking distance
                    # (3.5 A) above the ring plane so the path does not cut
                    # through the ring.
                    if np.linalg.norm(mid_target[:2] - com[:2]) < 5.0:
                        mid_target[2] = max(mid_target[2], lift + 3.5)
                sc, xyz = best_for_target(cands, end_idx, target,
                                          mid_idx=mid_idx, mid_target=mid_target)
                jobs.append({
                    "name": f"{face}_p{k:03d}", "face": face, "theta": 0.0,
                    "tail_id": k, "mol": mol, "xyz": xyz, "rigid": rigid,
                    "tail": tail, "ceiling": ceil_z, "ceil_off": args.ceiling, "lift": lift,
                    "out": args.out, "compression_steps": args.compression_steps,
                    "stm_npz": args.stm_npz, "seed": int(rng.integers(1 << 30)),
                    "end": end_idx, "target": target, "pull_k": args.pull_k,
                    "mid": mid_idx, "mid_target": mid_target, "ref_xyz": xyz0,
                    "floor_exempt": floor_exempt, "ceil_exempt": ceil_exempt,
                    "record": args.trajectory,
                    "gravity": args.gravity,
                })
            print(f"Face {face}: {len(pts)} hemisphere targets, centre = "
                  f"{args.hemi_centre} {centre_xy.round(2)}, radius {args.hemi_radius} A, "
                  f"equator z = {z_eq:.2f} A, pole z = {z_eq + height:.2f} A")
            continue
        kept = sample_tails(mol, xyz0, tail, torsions, ceil_z,
                            args.n_tail, args.n_trials, rng)
        print(f"Face {face}: kept {len(kept)} tails, pre scores "
              f"{[round(k[0], 2) for k in kept]}")
        for theta in thetas:
            Rz = rot_z(theta)
            for t_id, (_, xyz) in enumerate(kept):
                c = np.array([com[0], com[1], lift])
                xyz_t = (xyz - c) @ Rz.T + c
                jobs.append({
                    "name": f"{face}_a{int(round(theta)):03d}_t{t_id}",
                    "face": face, "theta": float(theta), "tail_id": t_id,
                    "mol": mol, "xyz": xyz_t, "rigid": rigid, "tail": tail,
                    "ceiling": ceil_z, "ceil_off": args.ceiling, "lift": lift, "out": args.out,
                    "compression_steps": args.compression_steps,
                    "stm_npz": args.stm_npz,
                    "seed": int(rng.integers(1 << 30)),
                    "record": args.trajectory,
                })

    if hemi_rows:
        with open(os.path.join(args.out, "hemisphere_points.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["face", "point", "x", "y", "z"])
            for face, k, p in hemi_rows:
                w.writerow([face, k] + [round(float(v), 3) for v in p])
    print(f"Running {len(jobs)} MISO relaxations on {args.workers} workers")
    t0 = time.perf_counter()
    results = []
    with Pool(args.workers) as pool:
        for k, r in enumerate(pool.imap_unordered(run_job, jobs), 1):
            results.append(r)
            print(f"  [{k}/{len(jobs)}] {r['name']} E={r['energy']:.1f} "
                  f"slab_pen={r['slab_penalty']:.2f} ({r['seconds']:.0f} s)", flush=True)
    print(f"Done in {time.perf_counter() - t0:.0f} s")

    # Score: energy, slab violations penalised.
    for r in results:
        r["score"] = r["energy"] + 100.0 * r["slab_penalty"]
    results.sort(key=lambda r: r["score"])

    # Cluster by tail RMSD (lab frame, so pose matters), greedy by score.
    reps = []
    for r in results:
        for c_id, rep in enumerate(reps):
            if r["face"] == rep["face"] and tail_rmsd(r["xyz"], rep["xyz"], tail_heavy) < args.cluster_rmsd:
                r["cluster"] = c_id
                break
        else:
            r["cluster"] = len(reps)
            reps.append(r)

    # Mg position follows the ring pose (rigid, so use the same transform).
    def mg_posed(r):
        R = rotation_to_z(normal)
        if r["face"] == "down":
            R = FLIP_X @ R
        R = rot_z(r["theta"]) @ R
        p = (data["mg_pos"] - com) @ R.T
        return np.array([p[0] + com[0], p[1] + com[1], p[2] + face_lift[r["face"]]])

    fields = ["rank", "name", "face", "theta", "tail_id", "cluster", "score", "ring_plane_z",
              "target", "end_to_target", "mid_to_target", "tail_rmsd_to_input",
              "energy", "slab_penalty", "tail_z_min", "tail_z_max",
              "tail_on_floor_frac", "ring_max_shift", "ok", "seconds"]
    with open(os.path.join(args.out, "results.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for rank, r in enumerate(results, 1):
            r["rank"] = rank
            w.writerow({k: (round(r[k], 4) if isinstance(r[k], float) else r[k]) for k in fields})

    def write_sdf(path, rows):
        sw = Chem.SDWriter(path)
        for r in rows:
            m = with_mg(mol, r["xyz"], mg_posed(r), data["nh_h"], data["nh_n"])
            m.SetProp("_Name", r["name"])
            for k in fields:
                m.SetProp(k, str(round(r[k], 4) if isinstance(r[k], float) else r[k]))
            sw.write(m)
        sw.close()

    write_sdf(os.path.join(args.out, "ranked_all.sdf"), results)
    write_sdf(os.path.join(args.out, "cluster_representatives.sdf"), reps)
    if args.trajectory:
        write_trajectories(args.out, results, mol, data, mg_posed)
        if args.movie > 0:
            for r in results[:args.movie]:
                render_movie(args.out, r, mol, rigid, data["nh_h"], mg_posed(r))

    # One file per structure, named by rank: structures/001_up_p004.sdf
    os.makedirs(os.path.join(args.out, "structures"), exist_ok=True)
    for r in results:
        write_sdf(os.path.join(args.out, "structures",
                               f"{r['rank']:03d}_{r['name']}.sdf"), [r])
    print(f"Clusters: {len(reps)} | wrote {args.out}/results.csv, ranked_all.sdf "
          f"({len(results)} structures in one file), cluster_representatives.sdf, "
          f"structures/ (one file each)")


if __name__ == "__main__":
    main()
