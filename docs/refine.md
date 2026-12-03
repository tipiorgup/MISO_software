# Rigid REFINE

Every sugar is a **rigid bead**. Its bond lengths, angles, puckering and stereocentres stay
exactly as in the template. Only the connections between beads flex.

```
        ceiling  ---------------------------  moves down
                    ___            ___
                   (   )          (   )
                   (bead)----O----(bead)      bridge O rigid in its donor
                    \_/            \_/        the O to acceptor bond flexes
        slab     ---------------------------  moves up
        floor    ===========================  z = 0
```

## What can move

| Object | Rotate | Move in x, y | Move in z |
|--------|--------|--------------|-----------|
| Sugar bead | free | free within `r0_xy`, restrained outside | free |
| Bridging O | rigid with its donor sugar | with donor | with donor |
| Lipid, PEtN, phosphate, peptide atoms | free atoms | free (some pinned) | free |
| Fixed atoms (PEtN nitrogen, linker rings) | no | no | no |

## Energy terms

| Term | Purpose | Default strength |
|------|---------|------------------|
| MMFF94 | chemistry | force field |
| Gravity | pull to the surface | 2.0, scaled by brightness |
| Floor, slab, ceiling | press the molecule flat | slab force scale 50 |
| xy restraint | keep the experimental position | 50 kcal/mol/A^2 beyond 0.5 A |
| Face hold | keep the assembled face | 5000 |
| Phi window | glycosidic torsion near the anomer value | 0.02 beyond 25 deg; alpha +70, beta negative 70 |
| Bridge site spring | keeps the O on the correct side of each carbon | 50 per site |
| Lipid pins | midpoint and tip on the drawn points | 1000 beyond 0.15 A |
| Directions | carbon aimed at a point | torque up to 500 kcal/mol/rad beyond 15 deg |
| Calpha and functional pins | peptide on its circles | 50 beyond 1.0 A |
| L guard | keeps residues L | 50 |

Brightness weighting: each sugar atom gets the weight `max(1, brightness + 1)`, where
brightness is the `Z (Angstrom)` column of the [coordinates file](coordinates.md).

## Stages

```
 start  >  press  >  final  >  release
 lift      slab and   relax     slab and ceiling removed,
 above     ceiling    with both floor and gravity stay
 floor     close in   held
```

The press runs `compression_steps` increments (100). If that is too short to reach the
target, the rise per increment is enlarged and the log says so.

## Success logic

| Rigid RMSD below 0.000001 A | All faces kept | No D or flat Calpha | File suffix |
|-------------------------|----------------|---------------------|-------------|
| yes | yes | yes (or no peptide) | `_optimized` |
| no | any | any | `_partial` |
| any | no | any | `_partial` |
| any | any | no | `_partial` |

## Long linkages

When two circles are further apart than the templates can span, the error has to go
somewhere. `k_xy` decides where.

```
 low k_xy     sugars slide   o--> O <--o     short bond, positions move
 high k_xy    sugars stay    o----O----o     positions kept, bond stretched
```

On the `far_dimer` example (centres 8.5 A) the defaults move each sugar about 1.4 A with
C O bonds of 1.49 to 1.55 A. With `k_xy: 5000` and `r0_xy: 0.3` the drift is 0.5 A and the
C O bond 2.36 A (values from the example notes).

## Anomers

The alpha or beta of a bond comes from the **donor SMILES**. The word `alpha` or `beta` in
the YAML only sets the phi target and the starting side of the oxygen. Keep them consistent.
See [inputs](yaml.md#sugars).

## Atom level REFINE

The older path: MMFF minimisation, then compression MD. All atoms are free, so rings can
deform and carbons can invert. It runs for systems without sugars, or on request with
`--refine atom`.
