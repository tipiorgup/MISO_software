# Coordinates and orientations

## Coordinates CSV

All four columns are required and read by name.

| Column | Used as |
|--------|---------|
| `X (Angstrom)` | x of the circle |
| `Y (Angstrom)` | y of the circle |
| `Height` | z of the circle at placement |
| `Z (Angstrom)` | brightness, weights gravity on that sugar |

```
X (Angstrom),Y (Angstrom),Height,Z (Angstrom)
0.0,0.0,2.0,2.0
5.3,0.4,2.0,2.0
```

The GUI export writes `Z (Angstrom)` as 0, which gives uniform gravity.

Extra columns (for example the GUI columns `Point`, `Original_X`, `Original_Y`) do no harm.

## User orientations

Use this when you set sugar rotations by hand in the GUI and want no QUEST for them.

```yaml
use_fixed_orientation: true
orientation_csv_path: 'orientations.csv'
monomer_data_path: 'monomers.pkl'      # optional
```

Paths are resolved next to the YAML file.

Required columns:

```
Point, Instance, Type, Conformer,
quat_x, quat_y, quat_z, quat_w,
R00, R01, R02, R10, R11, R12, R20, R21, R22
```

| Column | Meaning |
|--------|---------|
| `Point` | circle row, used to match the sugar |
| `Type` | `sugar` rows are applied, others are skipped |
| `Conformer` | used if that conformer exists in the run |
| `R00..R22` | rotation matrix, row major: `new = COM + R @ relative` |
| `quat_*` | only checked against R |

R must be a proper rotation (determinant +1). A reflection would create the mirror
molecule and is refused.

## What changes for a sugar with a user orientation

| Step | Sugar with CSV row | Sugar without row |
|------|--------------------|-------------------|
| QUEST | skipped | runs |
| Face enumeration | face fixed | both faces |
| Joint rotation | not turned | turned |
| Rigid REFINE | small rigid turn allowed | free rotation |

## Monomer data file

`monomer_data_path` is a pickle of `{sugar: {conformer name: monomer data}}`. It skips
conformer generation.

!!! warning
    Loading a pickle can execute code. Only load files you created or trust.
