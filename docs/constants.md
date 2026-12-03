# Constants

Numerical defaults live in `src/constants.py`. Most can be overridden by an environment
variable of the same name.

```bash
DEFAULT_GRAVITY=0.5 python module_B.py -i input.yaml
```

## Used by rigid REFINE

| Variable | Default |
|----------|---------|
| `DEFAULT_GRAVITY` | 2.0 |
| `DEFAULT_COMPRESSION_STEPS` | 100 |
| `DEFAULT_SLAB_FORCE_SCALE` | 50.0 |
| `DEFAULT_SLAB_STEP_SIZE` | 0.05 A |
| `DEFAULT_SLAB_STEP_INTERVAL` | 10 |

## Used by atom level REFINE

| Variable | Default |
|----------|---------|
| `DEFAULT_RELAXATION_STEPS` | 50 |
| `DEFAULT_MINIMIZE_INTERVAL` | 5 |
| `DEFAULT_MINIMIZE_ITERATIONS` | 10 |
| `DEFAULT_CHECK_RINGS_INTERVAL` | 50 |
| `DEFAULT_BOND_TOLERANCE` | 0.10 A |
| `DEFAULT_ANGLE_TOLERANCE` | 10 deg |
| `DEFAULT_TIMESTEP` | 0.1 fs |
| `DEFAULT_FRICTION` | 0.1 |
| `TEMPERATURE_K` | 315 |

Set `DEBUG_CONSTANTS=1` to print some loaded values.

## Rigid REFINE settings without a flag

These are fields of `RigidRefineConfig` in
`src/rotation_optimization/rigid_refine/refine.py`.

| Field | Default |
|-------|---------|
| `k_face` | 5000 |
| `k_phi`, `phi_window` | 0.02, 25 deg |
| `phi_ref_alpha`, `phi_ref_beta` | 70, negative 70 |
| `k_site`, `site_bond` | 50, 1.43 A |
| `pin_radius`, `k_pin` | 0.15 A, 1000 |
| `k_chi` | 50 |
| `direction_torque`, `direction_free`, `direction_flag` | 500, 15 deg, 20 deg |
| `use_brightness` | True |
| `release` | True |
