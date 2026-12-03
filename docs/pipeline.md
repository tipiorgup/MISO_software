# Pipeline

```
 PHASE 1  monomers (once per run)
          SMILES > conformers > pick one > move its COM onto the circle
             |
             v     repeated for every polymer
 PHASE 2  assembly
          face state > QUEST sugar by sugar > joint rotation > bridges
          then phosphate, PEtN, lipids, peptide
             |
             v
 PHASE 3  export to an RDKit molecule
             |
             v
 PHASE 4  REFINE (rigid or atom level) > SDF and CSV files
```

## CREATE

RDKit generates `num_conformers` conformers per sugar type and keeps up to `max_keep`.
Chair rings are requested. The chosen conformer is translated so that its centre of mass
sits on the circle (x, y and Height).

## ROTATE

1. The root sugar is oriented first.
2. Each further sugar is rotated about its own COM with QUEST, so that its linkage carbon
   points at its partner, and the requested face is kept.
3. **Joint rotation** then turns all sugars together to close every link.
4. The bridging oxygen is placed.

```
     before joint rotation            after
        o\         /o                  o>--O--<o
          C       C                    C ...... C   about 2.44 A
          |       |                    |        |
          +  COM  +  fixed             +        +   COM did not move
```

## REFINE

Relaxes the bonds and lays the molecule flat. See [rigid REFINE](refine.md).

## Which REFINE runs

| `--refine` | Sugars | Peptide | Engine used |
|------------|--------|---------|-------------|
| rigid (default) | yes | no | rigid |
| rigid | yes | yes | rigid, with peptide restraints |
| rigid | no | any | atom |
| auto | yes | no | rigid |
| auto | yes | yes | atom |
| auto | no | any | atom |
| atom | any | any | atom |
