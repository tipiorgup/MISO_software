# Quickstart: glucose dimer

Two beta glucose units with centres 5.3 A apart, linked C1 to C4.

```
      Glc_0                Glc_1  (root)
       ___                  ___
      /   \ C1 ---- O ---- C4   \
      \___/                \___/
     (0.0, 0.0)           (5.3, 0.4)
```

## Run

```bash
cd tests/glucose_dimer
python ../../module_B.py -i dimer_input_file.yaml -n 100 -p 4
python ../check_glycan_units.py .
```

## The input

```yaml
sxm_file: 'glcdimer.sxm'
circle_input_path: 'dimer_coordinates.csv'
stm_grid_path: null
sugars:
  Glc: 'C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O'
experimental_positions:
  Glc: [0, 1]
conformer_parameters:
  num_conformers: 30
  max_keep: 1
conformer_selection:
  strategy: lowest_energy
root_mol: 'Glc_1'
direction:
  - ['Glc_0', 'C1', 'Glc_1', 'C4']
glycosidic_bonds:
  - ['Glc_0', 'C1', 'Glc_1', 'C4', 'beta', 'Glc-Glc beta(1-4)']
```

## Result

Run for these pages: 4 polymers in 10.7 s. All units were reported as beta D glucose.

| Polymer | Face state | MMFF energy (kcal/mol) | Relative | Worst bond stretch (A) | Largest xy drift (A) |
|---------|-----------|------------------------|----------|------------------------|----------------------|
| 1 | 00 | 260.24 | 47.95 | 0.005 short | 0.028 |
| 2 | 01 | 215.93 | 3.64 | 0.012 short | 0.057 |
| 3 | 10 | 212.29 | 0.00 | 0.038 long | 0.073 |
| 4 | 11 | 248.20 | 35.91 | 0.012 short | 0.089 |

```
 relative energy
   0 |# 10
   4 |## 01
  36 |################## 11
  48 |######################## 00
```

!!! warning "Reading the energy"
    These are gas phase MMFF energies with no surface term. Compare them only between
    structures with the same composition and templates. MISO does not rank for you.

## Files written

```
glcdimer_p1_lowest_energy_optimized.sdf     final structure, one per polymer
glcdimer_face_states.csv                    which states were built
glcdimer_rigid_refine.csv                   quality numbers per polymer
glcdimer_rigid_state.csv                    COM and quaternion per sugar
glcdimer_molecule_data.pkl                  monomer data
*_cg_bonded.gro / .itp, *_cg_unbonded.*     coarse grained debug models
```

## Other examples in `tests/`

| Folder | Shows |
|--------|-------|
| `far_dimer` | Circles too far apart for a normal bond |
| `branched_15` | 15 unit branched glycan, face screening |
| `glycolipid` | GlcN dimer, KDO, amide lipid, PEtN |
| `glycopeptide` | Glucose dimer on a six residue peptide |
