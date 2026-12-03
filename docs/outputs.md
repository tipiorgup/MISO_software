# Output files

Files are written to the **current folder**. `<name>` is the stem of `sxm_file`.

| File | Written when |
|------|--------------|
| `<name>_p<N>_<strategy>_optimized.sdf` | REFINE succeeded |
| `<name>_p<N>_<strategy>_partial.sdf` | REFINE finished with a problem |
| `<name>_p<N>_<strategy>_pre_refine.sdf` | rigid, with `--debug_checkpoints` |
| `<name>_p<N>_<strategy>_pre_opt.sdf` | with `--debug_checkpoints` |
| `<name>_p<N>_<strategy>_cg_*.gro`, `.itp` | coarse grained debug models of the assembled structure |
| `<name>_molecule_data.pkl` | sugar systems |
| `<name>_face_states.csv` | face enumeration |
| `<name>_rigid_refine.csv` | rigid REFINE |
| `<name>_rigid_state.csv` | rigid REFINE |
| `<name>_lipids.csv` | lipids present |
| `<name>_peptide.csv` | rigid REFINE with a peptide |
| `<name>_directions.csv` | directions present |

## rigid_refine.csv

| Column | Meaning |
|--------|---------|
| `polymer`, `face_state` | identity |
| `rigid_ok` | 1 if sugars equal their templates |
| `faces_kept` | 1 if no ring turned over |
| `mmff_energy_kcal`, `mmff_energy_before` | energy after and before |
| `worst_linkage_stretch_A` | longest C O bond minus 1.43; compression is not shown |
| `max_xy_drift_A` | furthest sugar COM from its circle |
| `thickness_A`, `seconds` | bead thickness, run time |
| `max_ca_drift_A`, `max_func_drift_A` | peptide only |
| `d_residues`, `flat_calpha_residues` | peptide only |
| `longest_peptide_bond_A`, `worst_omega_dev_deg` | peptide only |
| `worst_direction_deg` | directions only |

## rigid_state.csv

One row per sugar: final COM, total quaternion and the quaternion added by REFINE. Together
with the template this describes a polymer completely.

```
 structure  =  { (template, COM, quaternion) for every sugar }  +  free atoms
```

## face_states.csv

`try, label, status, polymer, worst_linkage_CC_A, reason`

## How to judge a polymer

| Check | Good | Look closer |
|-------|------|-------------|
| `rigid_ok`, `faces_kept` | 1, 1 | any 0 |
| worst stretch | near 0 | clearly positive |
| xy drift | within about 0.5 A | above 1 A |
| log: C O C angle | near 116 deg | above 135 or below 95 deg |
| log: `INVERTED` | absent | present |

The angle limits are a reading guide, not a test made by MISO.
