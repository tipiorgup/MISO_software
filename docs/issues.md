# Known issues

## Verified on main (December 2026)

| Issue | Effect |
|-------|--------|
| Cremer Pople calculation in `monomer_building.py` sums m = 2 to 5 with one prefactor and takes phi from q4 and q2 | puckering amplitude, phi and conformer names are unreliable |
| No scoring of candidates | you compare them by hand |
| Exit code 0 with no polymers produced | scripts must read the output |
| `strategy: random` ignores `seed` | not reproducible |
| Lipid carbon count may drop a lot | check the lipid report |
| Compiled `__pycache__` files committed | repository noise |
| No license file in the repository | reuse terms unclear |
| README is outdated | for example `max_gap` 3.0, and files it names are missing |

## GUI repository (c293be0)

| Issue | Effect |
|-------|--------|
| `cg_export.py` differs from the engine repository | the two copies write different coarse grained files |
| `MISO/README.md` is outdated | still says manuscript under review |
| GUI README mentions `.mol2` output | the runner converts to `.mol` only |
