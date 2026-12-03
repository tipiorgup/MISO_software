# MISO

**Model building from Identity, Sequence, and Observed location.**

MISO turns a hypothesis about a molecule seen on an STM image into 3D atomistic models.
You say which subunits are present, how they connect and where they sit. MISO builds
several candidate structures that are ready for DFT relaxation and image simulation.

```
   STM image               your hypothesis
   .  o    o  .            sugars  (SMILES)
   . o   o    .     +      links   (C1 to C4, beta)
   .      o   .            places  (circle rows)
        |                        |
        +-----------+------------+
                    v
                  MISO
                    v
        polymer 1   polymer 2   polymer 3  ...
        face 00     face 01     face 10
                    v
        DFT relaxation and STM simulation (outside MISO)
```

## Two ways to run

| You want | Use | Path |
|----------|-----|------|
| a window, pick molecules on the image | [SXM Viewer GUI](sxm_viewer.md) | [github.com/tipiorgup/sxm_viewer_ATLAS](https://github.com/tipiorgup/sxm_viewer_ATLAS), menu `Tools > Run MISO...` |
| command line or cluster | [engine](install.md) | `python module_B.py -i input.yaml` |

## What MISO handles

| System | Supported | Page |
|--------|-----------|------|
| Linear and branched glycans | Yes | [Face states](faces.md) |
| Glycolipids, PEtN | Yes | [Lipids](lipids.md) |
| Phosphate links | Present in the code, no repository test | [Lipids](lipids.md) |
| Linear glycopeptides | Yes | [Peptides](peptides.md) |
| Cyclic peptides | Special path, no repository test | [Peptides](peptides.md) |
| Scoring and ranking of candidates | **Not yet** | [Outputs](outputs.md) |

## Design goals

| Goal | Status | How |
|------|--------|-----|
| Structural diversity | Done for ring faces | One face state per polymer |
| Sugars keep their template and puckering | Done in rigid REFINE | Each sugar is a rigid bead |
| Experimental positions kept, bonds relaxed | Done | Free rotation on the sugar COM |
| A score for every structure | Open | Not implemented |

## Where to start

1. [Install](install.md) the dependencies.
2. Run the [quickstart](quickstart.md) glucose dimer.
3. Write your own [YAML file](yaml.md).

## Citation

C. L. Gomez Flores and K. Anggara, "Automating Model Building for SPM Images of
Biomolecules Using MISO", J. Chem. Inf. Model. 2026, 66, 10056 to 10069.
[doi:10.1021/acs.jcim.6c01134](https://doi.org/10.1021/acs.jcim.6c01134)

!!! note "Paper and code"
    The paper describes REFINE as an atom level MMFF94 relaxation and flattening.
    The code documented here defaults to [rigid REFINE](refine.md) for every system
    with sugars. The atom level path is still available.

These pages describe branch `main` at commit `9c42b0e` (December 2, 2026).
