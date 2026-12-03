# Installation

!!! tip "Prefer a window?"
    MISO is also part of the SXM Viewer GUI. See [MISO in SXM Viewer](sxm_viewer.md).

## Minimal environment

```bash
git clone https://github.com/tipiorgup/MISO_software
cd MISO_software
python -m venv env
source env/bin/activate        # Windows: env\Scripts\activate
pip install rdkit openbabel-wheel numpy scipy pandas pyyaml matplotlib pytest
```

## Check the installation

```bash
python -m pytest -q tests
```

Expected: `90 passed`, in about one minute.

Tested for these pages on Linux with:

| Package | Version |
|---------|---------|
| Python | 3.13.18 |
| rdkit | 2026.9.3 |
| numpy | 2.5.5 |
| scipy | 1.18.1 |
| pandas | 3.1.2 |
| PyYAML | 6.0.4 |
| matplotlib | 3.11.2 |

## The pinned requirements file

`requirements_cg_windows.txt` is a full Windows environment. It lists Windows only
packages such as `pywin32`, so use the minimal install above on Linux or macOS.

## Running in a cluster

`module_B_scratch.job` is a LoadLeveler script. Edit its paths, the `INPUT_PREFIXES`
list and the resource lines, then submit it with `llsubmit module_B_scratch.job`.
