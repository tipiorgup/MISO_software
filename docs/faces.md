# Face states

A ring in a surface can lie with either face up. A **face state** picks one face for every
ring. This is the main source of structural diversity.

```
        face 0                       face 1

          ^  ring normal             ring turned over
          |                       
       ___|___                       _______
      /_______\                     \___|___/
                                         |
                                         v  ring normal
   ====================          ====================
         surface                       surface
```

The normal is oriented by the ring order O5, C1 to C5.

## Labels

One character per sugar, in positioning order, root first.

| Character | Meaning |
|-----------|---------|
| `0` | ring normal up |
| `1` | ring normal down |
| `x` | a user rotation puts the ring on its edge |

A dimer gives:

| State | Root | Second sugar |
|-------|------|--------------|
| 00 | up | up |
| 01 | up | down |
| 10 | down | up |
| 11 | down | down |

!!! note "00 and 11"
    Turning the whole dimer over maps 00 to 11. The internal shape is the same but a
    different face touches the surface, so both are kept as distinct adsorption structures.

## Choosing states

```
 all 2^N states
      |  1. face pre screen (per sugar, milliseconds)
      v
 possible states
      |  2. pool of up to pool_factor x n_polymers
      |     (all states if they fit, else first allowed + seeded random sample)
      v
 try one by one > assembly > joint rotation > accept or reject
      |
      v
 stop when n_polymers states are accepted
```

## Why branched glycans lose states

A sugar with several links needs one rigid orientation that serves all of them. Seen from
above, the order of C1, C3, C4 and C6 reverses when the ring turns over, so at a branch
point often only one face fits. On the 15 glucose test tree the screen fixes 4 faces and
leaves 2048 of 32768 states.

## Accept or reject

| Largest linkage C...C | Smallest C...C | Faces kept | Result |
|-----------------------|----------------|------------|--------|
| up to 2.86 A | at least 2.1 A | yes | accepted |
| 2.86 A to `max_gap` | at least 2.1 A | yes | accepted, long bond reported |
| above `max_gap` (6.0 A) | any | any | rejected |
| any | below 2.1 A | any | rejected |
| any | any | no | rejected |

Every attempt is written to `<name>_face_states.csv` with its reason.

## Near duplicates

A polymer closer than `duplicate_rmsd` (0.25 A) to an earlier one on assembly is reported
with a warning. It is not removed.

## Related options

`faces`, `seed`, `pool_factor`, `max_gap`, `no_screen`, `no_joint_rotation`.
See [command line](cli.md).
