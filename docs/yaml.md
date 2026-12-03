# YAML input file

## Keys

| Key | Needed | Meaning |
|-----|--------|---------|
| `sxm_file` | yes | only its file stem is used, to name outputs |
| `circle_input_path` | yes | [coordinates CSV](coordinates.md) |
| `sugars` | for sugars | name to SMILES |
| `experimental_positions` | for sugars | name to circle row or list of rows |
| `root_mol` | for sugars | sugar placed first |
| `direction` | for sugars | who is aimed at whom |
| `glycosidic_bonds` | for sugars | bonds to create |
| `conformer_parameters` | no | `num_conformers` (20), `max_keep` (3) |
| `conformer_selection` | no | `strategy`: `lowest_energy` (default) or `random` |
| `build_options` | no | same settings as the [command line](cli.md) |
| `Lipids`, `PEtN`, `Phosphate` | no | [modifications](lipids.md) |
| `peptide`, `peptide_bonds` | no | [peptides](peptides.md) |
| `use_fixed_orientation`, `orientation_csv_path` | no | [user orientations](coordinates.md#user-orientations) |
| `monomer_data_path` | no | precomputed monomer geometry |
| `stm_grid_path` | no | height grid `.npz`, used by the atom level REFINE |

## sugars

One SMILES per sugar type.

| Rule | Why |
|------|-----|
| Write the anomeric centre explicitly | an open centre is chosen by RDKit, whatever the bond says |
| Alpha and beta donors of one sugar need two names | the anomer is taken from the SMILES |
| Keep the bond word consistent with the SMILES | a mismatch keeps the anomer but bends the linkage |

```yaml
sugars:
  GlcB: 'C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O'   # beta D glucose
  GlcA: 'C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)O'    # alpha D glucose
```

## experimental_positions

Row numbers count from 0, after the CSV header.

| You write | Sugar names created |
|-----------|---------------------|
| `Glc: [0, 1]` | `Glc_0`, `Glc_1` |
| `KDO: 2` | `KDO` |

## direction

| Form | Meaning |
|------|---------|
| `[donor, C, acceptor, C]` | aim the two linkage carbons at each other, anomer beta |
| `[donor, C, acceptor, C, anomer, label]` | same, full form |
| `[sugar, C, [row]]` | aim a carbon at a CSV row, see [directions](directions.md) |
| `[sugar, C, [x, y, z]]` | aim a carbon at a point in Angstrom |

## glycosidic_bonds

```yaml
glycosidic_bonds:
  - ['Glc_0', 'C1', 'Glc_1', 'C4', 'beta', 'Glc-Glc beta(1-4)']
#    donor    Cd    acceptor Ca   anomer   label
```

```
   donor ring            acceptor ring
      Cd ------- O ------- Ca
```

## build_options

A command line flag always wins over the YAML.

```yaml
build_options:
  faces: enumerate
  seed: 0
  max_gap: 6.0
  k_xy: 50
  r0_xy: 0.5
```

Unknown keys are reported and ignored. `orientation_constraints` (flat or perpendicular)
was removed and is ignored with a note.

!!! note "Random conformers"
    `strategy: random` is not tied to `seed`, so two runs may pick different conformers.
