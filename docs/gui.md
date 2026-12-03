# GUI engine interface

For developers. To use the GUI, see [MISO in SXM Viewer](sxm_viewer.md).

The GUI runs `MISO/module_B.py` as a separate process.

```
 GUI  ==== temporary YAML + flags ====>  module_B.py
 GUI  <=== printed text + files =======  results folder (working directory)
```

## What the GUI sends

| Item | Value |
|------|-------|
| flags | `--input_file`, `--iterations`, `--n_polymers`, `--phase1_kicks`, `--debug_checkpoints` (if ticked) |
| extra flags, if the engine has them | `--gravity`, `--compression_steps` |
| environment | `PYTHONUTF8=1`, `PYTHONPATH` with the engine folder, `DEFAULT_GRAVITY`, `DEFAULT_COMPRESSION_STEPS` |

Before each run `sxm_viewer/utils/miso_engine.py` reads the options that `module_B.py`
declares, skips the ones it lacks and writes `[MISO] Note:` lines in the log.

## Printed text the GUI relies on

The engine can exit with code 0 after a failure, so the GUI reads the log.

| Text | Meaning |
|------|---------|
| `Failed:     N/M` | failed polymers |
| `Partial:    N/M` | partly optimised polymers |
| `generating at most N polymers instead of M` | face state cap |
| `missing from chain_dict` | a sugar in the linkages was not built |
| `Could not position all molecules` | some sugars not positioned |
| `not found in processed_mols` | a bond skipped at export |
| `Traceback (most recent call last)` | used by the failure report |

## Rules for engine changes

1. Add flags only, with defaults that keep the old behaviour.
2. Do not rename or remove flags.
3. Keep the text above.
4. Keep `src` and `pipeline` importable from the engine folder.

## Engine copy compared with MISO_software

Compared on December 3, 2026 (GUI `c293be0`, engine repository `9c42b0e`), ignoring line
endings.

| File | State |
|------|-------|
| `module_B.py` | same |
| `pipeline.py` | same |
| `src/rotation_optimization/structure/cg_export.py` | **different** |
| other files in `src/` | same |

The GUI copy of `cg_export.py` also writes `*_bead_carbon_guide.json` and
`*_ring_posre.itp`.

!!! warning "Updating the engine"
    To update, replace the contents of `MISO/`. Merge `cg_export.py` first, or the changes
    that exist only in the GUI copy are lost.

## Requested earlier, not found in module_B.py

`run_summary.json`, `--capabilities`, `--output_dir`, distinct exit codes for failed and
partial runs, clean exit on SIGTERM.
