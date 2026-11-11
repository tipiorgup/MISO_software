"""
Check the stereochemistry of every sugar unit in MISO output SDF files.

Each glycosidic bridge is cut at the acceptor carbon and the hydroxyl
restored, then every fragment is compared with the input beta-D-glucose
SMILES (or reported as its L-enantiomer, or printed when it is neither).

    python tests/check_glycan_units.py <directory with *_optimized.sdf>
"""
import sys, glob
from rdkit import Chem, RDLogger
RDLogger.DisableLog('rdApp.*')
glc = Chem.MolToSmiles(Chem.MolFromSmiles('C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O'))  # beta-D-Glc (input)
def units(f):
    m = Chem.MolFromMolFile(f, removeHs=False); Chem.AssignStereochemistryFrom3D(m); m = Chem.RemoveHs(m)
    ri = m.GetRingInfo(); ring_atoms = [set(r) for r in ri.AtomRings() if len(r) == 6]
    cut = []
    for a in m.GetAtoms():
        if a.GetSymbol() != 'O' or a.IsInRing(): continue
        # ring carbons, or an exocyclic carbon on a ring (C6 in 1->6 linkages)
        cs = [n for n in a.GetNeighbors() if n.GetSymbol() == 'C' and
              (n.IsInRing() or any(nn.IsInRing() for nn in n.GetNeighbors()))]
        if len(cs) != 2: continue
        # acceptor carbon = the one without a ring oxygen neighbour
        acc = [c for c in cs if not any(n.GetSymbol() == 'O' and n.IsInRing() for n in c.GetNeighbors())]
        if len(acc) != 1:
            continue
        if acc: cut.append(m.GetBondBetweenAtoms(a.GetIdx(), acc[0].GetIdx()).GetIdx())
    frag = Chem.FragmentOnBonds(m, cut, addDummies=True)
    out = []
    for fm in Chem.GetMolFrags(frag, asMols=True, sanitizeFrags=False):
        rw = Chem.RWMol(fm)
        dummies = [at for at in rw.GetAtoms() if at.GetAtomicNum() == 0]
        drop = []
        for at in dummies:
            nb = at.GetNeighbors()[0]
            if nb.GetSymbol() == 'O':      # donor side: the bridging O stays as O1, dummy -> H
                drop.append(at.GetIdx())
            else:                          # acceptor side: dummy becomes the restored OH
                at.SetAtomicNum(8); at.SetIsotope(0)
        for i in sorted(drop, reverse=True):
            rw.RemoveAtom(i)
        mm = rw.GetMol(); Chem.SanitizeMol(mm)
        s = Chem.MolToSmiles(mm)
        enant = Chem.MolToSmiles(Chem.MolFromSmiles(glc.replace('@@', '!').replace('@', '@@').replace('!', '@')))
        alpha = Chem.MolToSmiles(Chem.MolFromSmiles('C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)O'))
        out.append('beta-D-Glc' if s == glc else 'alpha-D-Glc (C1 inverted)' if s == alpha
                   else 'L-enantiomer' if s == enant else s)
    return out
for f in sorted(glob.glob(sys.argv[1] + '/*_optimized.sdf')):
    print(f.split('/')[-1][:12], units(f))
