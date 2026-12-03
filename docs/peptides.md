# Peptides

The circles of a peptide are **centres of bright spots**, not exact atom positions, so they
are held loosely.

```
   func *            * func
        |            |
   Ca  (o)----------(o)----------(o)  Ca       free within 1.0 A in x, y
        ^
        +---- sugar (N or O glycosidic bond)
```

## Input

```yaml
peptide:
  sequence: ['Asn', 'Phe', 'Ala']        # or 'N-F-A'
  residues:
    - {aa: 'Asn', ca_position: 2, functional_position: 3}
    - {aa: 'Phe', ca_position: 4, functional_position: 5}
    - {aa: 'Ala', ca_position: 6, functional_position: null}
peptide_bonds:
  - sugar_mol: 'Glc_1'
    sugar_carbon: 'C1'
    aa_type: 'Asn'
    residue_index: 0                     # counts from 0 along the sequence
    glycosylation_type: 'N-glycosidic'
    anomeric_config: 'beta'
    use_spacer: false
```

List the residues in the same order as the sequence.

## Glycosylation sites

| Residue | Type | Status |
|---------|------|--------|
| Asn | `N-glycosidic` | supported |
| Ser, Thr, Tyr | `O-glycosidic` | supported |
| Trp | `C-glycosidic` | not implemented |

## Rigid REFINE behaviour

1. Each residue keeps its own 3D geometry and starts with its Calpha on its circle.
2. Calpha and side chain functional points are restrained in x and y.
3. Residues with a side chain are kept L.
4. A D or flat Calpha marks the polymer as failed (`_partial`).

## Input checks

MISO reports, once per run:

| Check | Limit |
|-------|-------|
| gap between neighbouring Calpha circles | more than 3.9 A needs the tolerance, or is impossible |
| functional circle beyond side chain reach | depends on the residue |
| functional circle on the far side from a bonded sugar | reported |

Side chain reach from Calpha to the functional point (A):

| Ala | Val | Leu | Ile | Met | Phe | Trp | Ser | Thr | Tyr |
|-----|-----|-----|-----|-----|-----|-----|-----|-----|-----|
| 1.6 | 2.0 | 2.7 | 2.5 | 3.4 | 3.9 | 4.5 | 2.5 | 2.5 | 6.6 |

| Cys | Asn | Gln | Asp | Glu | Lys | Arg | His | Pro |
|-----|-----|-----|-----|-----|-----|-----|-----|-----|
| 2.9 | 3.9 | 5.1 | 2.6 | 3.9 | 6.3 | 6.3 | 3.7 | 1.9 |

## Test result

`tests/glycopeptide`, 2 polymers: largest Calpha drift 1.07 A, largest functional point drift
1.29 A, no D residues, longest backbone bond 1.56 A.

## Cyclic peptides

`cyclic: true` uses a separate path with predefined cyclic SMILES (for example the sequence
`Pro-Gly-Leu-Asp-Thr-Linker`) and an optional `linker` block with `ca_position` and
`functional_position`. No repository test covers it.

!!! warning "A bad bond entry"
    A wrong `residue_index` is printed as `Error finding glycosylation site`, then the
    polymer fails later with an unrelated message, and the process still exits with code 0.
    `aa_type` is not checked against the residue at that index in this step.
