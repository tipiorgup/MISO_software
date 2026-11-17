# Glucose dimer whose circles are too far apart

Same input as tests/glucose_dimer but the centres are 8.5 A apart, about
3 A more than a beta(1-4) linkage between two rigid templates can span
(joint rotation leaves the C...C at 5.65 A; 2.86 A is the strict limit).
This is the situation of real layouts where a linkage cannot close, for
example KDO to GlcN in the GEO2 glycolipid inputs (C...C 3.6 A).

    cd tests/far_dimer
    python ../../module_B.py -i dimer_input_file.yaml -n 100 -p 4

Expected: the face pre screen prints a layout check naming both sugars; the
joint rotation accepts every state and lists the open linkage; the rigid
REFINE closes the bond by moving each sugar about 1.4 A in xy (C-O 1.49 to
1.55 A).  The error can be moved from the positions into the bond instead:

    build_options:
      k_xy: 5000
      r0_xy: 0.3

in the yaml gives xy drift 0.5 A and C-O 2.36 A.  With `--max_gap 3.0` every
state is rejected as before.  All build options can be given in the yaml
under `build_options` (faces, seed, duplicate_rmsd, no_screen,
no_joint_rotation, max_gap, pool_factor, refine, r0_xy, k_xy,
ceiling_margin); command line flags override them.
