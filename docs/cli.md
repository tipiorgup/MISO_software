# Command line

```bash
python module_B.py -i input.yaml [options]
```

## General

| Flag | Default | Meaning |
|------|---------|---------|
| `--input_file`, `-i` | required | YAML file |
| `--iterations`, `-n` | 100 | rotation search samples |
| `--n_polymers`, `-p` | 5 | polymers requested |
| `--debug_checkpoints` | off | save intermediate SDF files |
| `--phase1_kicks` | off | random kicks, atom level REFINE only |

## Assembly

| Flag | Default | Meaning |
|------|---------|---------|
| `--faces` | `enumerate` | `enumerate` or `legacy` |
| `--seed` | 0 | seed for state sampling and fallback rotations |
| `--duplicate_rmsd` | 0.25 | warn below this RMSD (A) |
| `--no_screen` | off | skip the face pre screen |
| `--no_joint_rotation` | off | skip joint rotation |
| `--max_gap` | 6.0 | reject a state above this linkage C...C (A) |
| `--pool_factor` | 4 | spare states per requested polymer |

## REFINE

| Flag | Default | Meaning |
|------|---------|---------|
| `--refine` | `rigid` | `rigid`, `atom` or `auto` |
| `--r0_xy` | 0.5 | free radius of each sugar COM (A) |
| `--k_xy` | 50 | stiffness outside it (kcal/mol/A^2) |
| `--gravity` | constants | gravity to the surface |
| `--compression_steps` | constants | press increments |
| `--ceiling_margin` | 1.0 | ceiling above the thickest sugar (A) |
| `--r0_ca` | 1.0 | free radius of each Calpha (A) |
| `--k_ca` | 50 | Calpha stiffness |
| `--r0_func` | 1.0 | free radius of functional points (A) |
| `--k_func` | 50 | functional point stiffness |

## Priority of a setting

```
 typed flag  >  build_options in YAML  >  built in default
```

For gravity and compression steps the default comes from the environment variable, and if
that is unset, from `src/constants.py`.

| Flag typed | In YAML | Env variable set | Value used |
|------------|---------|------------------|------------|
| yes | any | any | flag |
| no | yes | any | YAML |
| no | no | yes | environment |
| no | no | no | `constants.py` |

## Examples

```bash
python module_B.py -i dimer.yaml -p 4
python module_B.py -i tree.yaml -p 3 --compression_steps 60
python module_B.py -i far.yaml -p 4 --k_xy 5000 --r0_xy 0.3
```
