# Code map and tests

```
module_B.py            entry point, options, polymer loop, CSV files
pipeline.py            steps called by module_B.py
src/
  constants.py         defaults
  direction_targets.py directions
  monomer_building/    conformers, ring analysis
  rotation_optimization/
    rotation/          QUEST, face_screening.py, joint_rotation.py
    structure/         bonds, chains, lipids, PEtN, peptides, export
    rigid_refine/      beads.py, refine.py, peptide.py
    md/                atom level REFINE
    rigid_relax/       older module, see note
    geometry/          vector math
  IK/                  FABRIK solver
  martini_mapper/, auto_martini/    coarse graining tools
  src_stm/             STM image analysis
tests/
```

`rigid_relax` is not called by `module_B.py`. The rigid engine on use is `rigid_refine`.

## Data flow

```
 monomer_data  >  molecule_data_dict  >  chain_dict  >  RDKit molecule  >  report
 (templates)      (placed on circles)    (oriented)     (bonds, H)         (CSV)
```

## Tests

```bash
python -m pytest -q tests
```

| File | Covers |
|------|--------|
| `test_face_diversity.py` | face states, dimer |
| `test_branched_faces.py` | screening, joint rotation |
| `test_rigid_refine.py` | templates kept |
| `test_defined_orientations.py` | user rotations |
| `test_lipids.py` | lipid paths |
| `test_direction_targets.py`, `test_keep_directions.py` | directions |
| `test_peptide_refine.py` | peptide restraints |

`check_glycan_units.py` and `run_rigid_refine.py` are helper scripts.
