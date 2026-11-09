# Branched glycan of 15 glucose units: face screening and joint rotation

Main chain through C4, branches through C3 and C6, centres 5.3 A apart
(synthetic layout).  Of 2^15 = 32768 face states the pre screen keeps 2048:
Glc_1, Glc_2 and Glc_3 can only present face 0, Glc_4 only face 1.

    cd tests/branched_15
    python ../../module_B.py -i b15_input_file.yaml -n 100 -p 3
    python ../check_glycan_units.py .

Expected: the log lists the four fixed faces; every state tried is accepted
with linkage C...C about 2.35 to 2.6 A; every unit is beta-D-Glc.  Add
`--no_screen --pool_factor 20 -p 1` to see impossible states rejected (the
all 0 state is one of them).  `DEFAULT_COMPRESSION_STEPS=60` keeps a polymer
to about a minute.

Known limitation: REFINE (slab compression) can still turn terminal sugars
over after assembly; see the PR notes.
