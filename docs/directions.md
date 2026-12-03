# Directions

A direction keeps one carbon of a sugar pointing at a target, **seen from above**. Add one
when the image shows which way a group faces. Any carbon can be used, several per sugar.

```
   top view
                     target  *
                            /
                           /  angle
            carbon  C ----+
                     \   /
                      COM            ring may still tilt
```

```yaml
direction:
  - ['Glc_0', 'C1', 'Glc_1', 'C4']     # linkage
  - ['Glc_1', 'C1', [12]]              # row 12 of the coordinates CSV
  - ['Glc_1', 'C6', [3.0, 4.5, 2.0]]   # explicit point
```

## Behaviour by angle

| Angle to target | Force | Flag |
|-----------------|-------|------|
| 0 to 15 deg | none | no |
| 15 to 20 deg | torque back | no |
| above 20 deg | torque back, capped | yes |

## Constraints and faces

| Directions on one sugar | Face |
|-------------------------|------|
| none | both explored |
| one, or two opposite | both explored |
| two or more at an angle | usually fixed |
| fit neither face | both built, conflict flagged |

Rules:

1. A structure is always built. A direction never removes a polymer.
2. The bond wins a conflict, because the direction torque is capped.
3. Face screening accepts up to 30 deg, which is looser than the 20 deg flag. A face can
   pass the screen and still end flagged.
4. A wrong row number or a malformed target stops the run with a message.

Results are written to `<name>_directions.csv`.
