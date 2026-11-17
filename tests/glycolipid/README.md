# Glycolipid: GlcN dimer, KDO, a 12 carbon amide lipid and a PEtN

Synthetic input for the rigid REFINE with non sugar parts: the lipid chain
(on GlcN_0 C2), the PEtN (on KDO C6) and the bridging oxygens' acceptor
bonds are the flexible parts; the three sugars, including KDO and each
glycosidic oxygen as the donor's O1, are rigid.

    cd tests/glycolipid
    python ../../module_B.py -i gl_input_file.yaml -n 100 -p 2

Expected: `REFINE mode: rigid` without any flag (auto picks the rigid engine
whenever there are sugars; only a peptide sends a run to the atom level
path), 3 beads, the PEtN nitrogen fixed, rigid RMSD 1e-15 A, faces kept,
C-O-C between 95 and 135 degrees.  The layout is synthetic, so the KDO
linkage stretches (reported) and the sugars drift about 1 to 1.5 A in xy.
