# Troubleshooting

Start from the symptom on the left.

| Symptom | Likely cause | Action |
|---------|--------------|--------|
| 0 polymers, exit code 0 | all face states rejected | read `face_states.csv`; check circle assignment; raise `max_gap` |
| `Layout check: ... cannot close a linkage` | circles further apart than the templates reach | confirm the linkage list; tune `k_xy` |
| Fewer polymers than requested | only that many states are possible | expected, see the log |
| `only X of Y requested polymers found a valid face state` | pool exhausted | raise `pool_factor`, check layout |
| Long C O bond | stiff positions, long link | lower `k_xy` or raise `r0_xy` |
| Sugars far from circles | soft positions, long link | raise `k_xy` |
| Wrong anomer | SMILES, not the bond word, sets it | fix the donor SMILES |
| `direction ... FLAGGED` | direction and bonds disagree | check carbon and target |
| Lipid shorter than asked | path too short | move the tip, add a midpoint |
| `Error finding glycosylation site` | wrong `residue_index` or residue | count from 0 |
| `_partial.sdf` | face lost, or D or flat Calpha | read the log and CSV |
| `pip install` fails on `pywin32` | Windows requirements file | use the [minimal install](install.md) |

## Decision path for a strained structure

```
 long bond?
   |-- no  --> check C O C angle and phi in the log
   |-- yes
        |
        circles further than the templates reach?
          |-- yes --> hypothesis suspect, or trade position for bond with k_xy
          |-- no  --> try another face state or seed
```
