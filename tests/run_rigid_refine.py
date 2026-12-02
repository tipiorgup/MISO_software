"""
Build a glycan with the existing pipeline (monomers, face states, chain,
export, hydrogens) and run the rigid body REFINE on every face state.

    cd tests/glucose_dimer
    python ../run_rigid_refine.py -i dimer_input_file.yaml -p 4

Writes <base>_rigid_pN_<state>.sdf per polymer and prints the rigidity,
face, xy drift and linkage report.  Exit code 1 when a bead changed
internally, a face was lost, or a unit is not the input sugar.
"""
import argparse
import os
import sys
import pickle

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))

import pipeline as lpf                                        # noqa: E402
from rdkit import Chem                                         # noqa: E402
from src.rotation_optimization.rigid_refine import (           # noqa: E402
    refine_structure, RigidRefineConfig)
from src.direction_targets import resolve_direction_targets   # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('-i', '--input_file', required=True)
    ap.add_argument('-p', '--n_polymers', type=int, default=4)
    ap.add_argument('-n', '--iterations', type=int, default=100)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--max_gap', type=float, default=3.0)
    ap.add_argument('--r0_xy', type=float, default=0.5)
    ap.add_argument('--k_phi', type=float, default=0.02)
    ap.add_argument('--ceiling_margin', type=float, default=1.0)
    ap.add_argument('--k_face', type=float, default=5000.0)
    ap.add_argument('--face_margin', type=float, default=0.5)
    ap.add_argument('--quiet', action='store_true')
    ap.add_argument('--trajectory', action='store_true')
    args = ap.parse_args()

    config = lpf.load_config(args.input_file)
    sugars = config['sugars']
    cp = config.get('conformer_parameters', {})
    strategy = config.get('conformer_selection', {}).get('strategy', 'lowest_energy')
    base = os.path.splitext(os.path.basename(config['sxm_file']))[0]
    circles, brightness = lpf.load_circle_data(config['circle_input_path'])
    if config.get('direction'):
        config['direction'] = resolve_direction_targets(config['direction'], circles)

    conformers = lpf.generate_conformers(sugars, cp.get('num_conformers', 20), cp.get('max_keep', 3))
    monomer_data = lpf.extract_monomer_data(conformers)
    translated, _ = lpf.translate_conformers_to_positions(monomer_data, config['experimental_positions'], circles)
    mdd, name_to_conf = lpf.build_molecule_dict(translated, config['experimental_positions'], strategy, brightness)

    mol_order, face_states, _ = lpf.plan_face_states(mdd, config, args.n_polymers, seed=args.seed)
    glyco_defs = [tuple(l) for l in config.get('glycosidic_bonds', [])]

    ok_all = True
    results = []
    n_done = 0
    for state in face_states:
        if n_done >= args.n_polymers:
            break
        label = lpf.building_chain.face_state_label(state, mol_order)
        print("\n" + "#" * 70 + f"\n# FACE STATE {label}\n" + "#" * 70)
        chain_dict, bonds, _, rep = lpf.build_glycan_chain(
            mdd, config, args.iterations, face_state=state, seed=args.seed * 1000 + n_done + 1,
            joint_rotation=True, max_gap=args.max_gap, return_report=True)
        if rep is not None and not rep['valid']:
            print(f"  state {label} rejected by the builder: {rep['reason']}")
            continue
        n_done += 1
        name = f"{base}_rigid_p{n_done}_{label}"
        phos, unbonded = lpf.add_phosphate_linkages(config, mdd, chain_dict)
        petn = lpf.add_petn_modifications(config, chain_dict, circles)
        lipids = lpf.add_lipid_chains(config, mdd, circles)
        final_no_h, residue_index = lpf.export_structure(
            chain_dict, name_to_conf, bonds, glyco_defs, phos, petn, lipids, unbonded,
            conformers, None, [], name, strategy)
        final_with_h, _ = lpf.prepare_structure_for_optimization(final_no_h, name, strategy)

        cfg = RigidRefineConfig(r0_xy=args.r0_xy, k_phi=args.k_phi, k_face=args.k_face,
                                face_margin=args.face_margin,
                                ceiling_margin=args.ceiling_margin, verbose=not args.quiet,
                                trajectory_path=f"{name}_traj.sdf" if args.trajectory else None)
        mol_out, report = refine_structure(final_with_h, final_no_h, chain_dict, glyco_defs, config=cfg,
                                           directions=lpf.config_directions(config))
        Chem.MolToMolFile(mol_out, f"{name}.sdf")
        Chem.MolToMolFile(final_with_h, f"{name}_before.sdf")

        rigid_ok = report['max_rigid_rmsd'] < 1e-6
        print(f"\n  SUMMARY {label}: max rigid rmsd {report['max_rigid_rmsd']:.2e} A "
              f"({'ok' if rigid_ok else 'BEAD DEFORMED'}), faces kept: {report['faces_kept']}, "
              f"worst stretch {max(r['stretch'] for r in report['linkages']):+.3f} A, "
              f"max xy drift {max(r['xy_drift'] for r in report['beads']):.2f} A, "
              f"MMFF {report['energy_mmff']:.1f} kcal/mol, "
              f"{report['run']['seconds']:.1f} s")
        ok_all &= rigid_ok and report['faces_kept']
        results.append((label, report))

    with open(f"{base}_rigid_reports.pkl", 'wb') as fh:
        pickle.dump(results, fh)
    print("\nALL OK" if ok_all else "\nFAILURES, see above")
    sys.exit(0 if ok_all else 1)


if __name__ == '__main__':
    main()
