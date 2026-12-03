# MISO in SXM Viewer (GUI)

MISO is also available on the GUI of **SXM Viewer ATLAS**. You pick molecules on the STM
image and run MISO from a window, with no command line.

## Paths

| What | Path |
|------|------|
| GUI repository (public) | [https://github.com/tipiorgup/sxm_viewer_ATLAS](https://github.com/tipiorgup/sxm_viewer_ATLAS) |
| MISO engine inside the GUI | `sxm_viewer_ATLAS/MISO/` |
| Engine entry script | `sxm_viewer_ATLAS/MISO/module_B.py` |
| Pick positions | menu `Tools > Position coordinates...` |
| Run MISO | menu `Tools > Run MISO...` |

```
 sxm_viewer_ATLAS/
   |
   +== sxm_viewer/          the viewer (GUI)
   |      gui/dialogs/miso_runner_dialog.py
   +== MISO/                the engine
   |      module_B.py
   |      pipeline.py
   |      src/
   +== scripts/             requirements, installer, desktop icon
```

## Install

You need conda (Miniforge or Anaconda).

Windows, in Miniforge Prompt:

```bash
conda create -n sxm_viewer -c conda-forge python=3.11 pip git
conda activate sxm_viewer
git clone https://github.com/tipiorgup/sxm_viewer_ATLAS.git
cd sxm_viewer_ATLAS
python -m pip install -r scripts/requirements.txt
python -m sxm_viewer
```

Linux, no sudo:

```bash
conda create -n sxm_viewer -c conda-forge python=3.11 pip git libgl libegl libglib libxkbcommon xcb-util-image xcb-util-keysyms xcb-util-renderutil xcb-util-wm fontconfig dbus
conda activate sxm_viewer
git clone https://github.com/tipiorgup/sxm_viewer_ATLAS.git
cd sxm_viewer_ATLAS
python -m pip install -r scripts/requirements.txt
python -m sxm_viewer
```

Start the program from the `sxm_viewer_ATLAS` folder. For a desktop icon named
`MISO GUI` (Windows and Linux), run `python scripts/create_launcher.py` once.

## Workflow

```
 open SXM scan
      v
 Tools > Position coordinates...
      Pick mode, click each molecule
      Build monomers, rotate if wanted, add connections
      v
 Export coordinates + MISO YAML
      v
 Tools > Run MISO...
      Add YAML(s), select positions CSV, Run MISO
      v
 results/  folder next to the CSV
```

## Export buttons

| Button | CSV, NPZ, PNG | Sugar orientations and monomer pickle | MISO YAML |
|--------|---------------|---------------------------------------|-----------|
| `Export coordinates` | yes | if sugars were built | no |
| `Export coordinates + MISO YAML` | yes | yes | yes |

The second button needs built sugars, a root and an orientation mode. The menu entry
`Tools > Position monomer...` places sugars and amino acids and also exports a CSV with a
MISO YAML.

!!! note "Brightness"
    The CSV from `Position coordinates` has `Z (Angstrom)` equal to 0, so every sugar gets
    the same gravity. The measured height is in the `Height` column.

## Run MISO window

![MISO Runner window after a glucose dimer run](img/miso_runner.png)

| Control | Meaning |
|---------|---------|
| `Add YAML(s)...` | one or several configurations, run one after the other |
| `Polymers` | number requested, per YAML |
| `Positions CSV` | shared by all YAML files |
| `Use fixed orientation` | keep your rotations, see [orientations](coordinates.md#user-orientations) |
| `Debugging option` | save intermediate structures |
| `Iterations`, `Compression steps`, `Gravity` | sent to the engine |
| `Run MISO`, `Stop` | start or cancel |
| `Why did MISO fail?` | offline checks after a failure, with an optional online assistant |

## What the window changes

Your YAML file is not edited. The GUI runs a temporary copy.

| Setting | In the temporary copy or command |
|---------|----------------------------------|
| `circle_input_path` | replaced by the CSV you selected |
| `stm_grid_path` | removed |
| fixed orientation unticked | `orientation_csv_path` removed |
| gravity, compression steps | sent as flags, so they beat `build_options` |
| `--phase1_kicks` | always sent, only matters for atom level REFINE |

## Results

| Case | Folder |
|------|--------|
| one YAML | `results/` next to the CSV |
| several YAMLs | `results/<yaml name>/` |

After a run each SDF is also converted to `.mol`. The coarse grained files
`*_cg_bonded.*` and `*_cg_unbonded.*` are deleted.

## Tested

GUI commit `c293be0`, engine inside it, glucose dimer example, window driven without a
display on Linux: 5 polymers requested, 4 built (all face states). The
`Position coordinates` window was not tested.
