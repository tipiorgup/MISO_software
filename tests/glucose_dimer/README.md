# Glucose dimer: face enumeration check

Beta-cellobiose with the two glucose centres 5.3 A apart. With face
enumeration (the default) the four polymers are the four face states
00, 01, 10, 11.

    cd tests/glucose_dimer
    python ../../module_B.py -i dimer_input_file.yaml -n 100 -p 4
    python ../check_glycan_units.py .

Expected: `glcdimer_face_states.csv` lists 00, 01, 10, 11 as accepted; the log reports
"Face state requested XX, assembled XX" for each polymer; every unit is
beta-D-Glc. `DEFAULT_COMPRESSION_STEPS=60` makes the run take about a minute.
