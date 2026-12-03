# Lipids, PEtN and phosphate

## Lipids

The chain follows the path you draw and lies flat on the surface.

```
   sugar          midpoint (optional)            tip
    (o)--N--C(=O)\/\/\/\/\/\/\ * \/\/\/\/\/\/\/\/\ *
```

```yaml
Lipids:
  - connection: ['GlcN_0', 'C2']
    connection_anchor: 'sugar'
    linkage: 'amide'
    direction: [3]
    # midpoint: [5]       # optional
    n_carbons: 12
```

| Key | Meaning |
|-----|---------|
| `connection` | sugar and carbon |
| `connection_anchor` | `sugar`, or `lipid` for a branch |
| `linkage` | `amide`, `ester` or `ether` |
| `direction` | tip of the chain: `[row]` or `[x, y, z]` |
| `midpoint` | optional bend point |
| `n_carbons` | optional, omit for automatic |
| `connection_blob` | for a branch: `[row]` or point, the nearest chain carbon is used; omitted: second carbon of the first chain |

!!! warning "Carbon count"
    The count is changed when it cannot fit the path at natural angles. In the glycolipid
    example 12 carbons were requested and 5 were built, because the tip is close. Check the
    log line `Lipid chain: requested X, used Y` or the `n_used` column.

All branches attach to the first sugar that carries a lipid. Keep sugar attached lipids of a
branched system on one sugar.

## PEtN

```yaml
PEtN:
  - connection: ['KDO', 'C6']
    direction: [4]          # where the nitrogen goes
```

The PEtN nitrogen stays fixed during REFINE.

## Phosphate

A list of `[sugar to rotate, carbon, target sugar, target carbon]`.

```yaml
Phosphate:
  - ['GlcN_1', 'C1', 'GlcN_0', 'C4']
```

No repository test covers phosphate links.
