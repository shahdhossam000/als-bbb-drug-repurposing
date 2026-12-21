import gemmi, sys
from rdkit import Chem
from rdkit.Geometry import Point3D

def build_crystal_mol(cif_path, pdb_path, lig_code, chain):
    doc = gemmi.cif.read(cif_path)
    b = doc.sole_block()
    # atom table
    atoms = {}
    tab = b.find('_chem_comp_atom.', ['atom_id','type_symbol','charge'])
    for row in tab:
        atoms[row[0]] = (row[1], int(row[2]))
    # crystal coordinates from the PDB HETATM records
    xyz = {}
    for l in open(pdb_path):
        if l.startswith('HETATM') and l[17:20].strip()==lig_code and l[21]==chain:
            name = l[12:16].strip()
            xyz[name] = (float(l[30:38]), float(l[38:46]), float(l[46:54]))
    order_map = {'SING': Chem.BondType.SINGLE, 'DOUB': Chem.BondType.DOUBLE,
                 'TRIP': Chem.BondType.TRIPLE, 'QUAD': Chem.BondType.QUADRUPLE,
                 'AROM': Chem.BondType.AROMATIC}
    btab = b.find('_chem_comp_bond.', ['atom_id_1','atom_id_2','value_order'])
    rw = Chem.RWMol()
    idx = {}
    for name,(el,chg) in atoms.items():
        if name not in xyz:
            continue
        a = Chem.Atom(el.strip().capitalize())
        a.SetFormalCharge(chg)
        pass
        idx[name] = rw.AddAtom(a)
    for a1,a2,vo in btab:
        if a1 in idx and a2 in idx:
            rw.AddBond(idx[a1], idx[a2], order_map[vo])
    m = rw.GetMol()
    conf = Chem.Conformer(m.GetNumAtoms())
    for name,i in idx.items():
        conf.SetAtomPosition(i, Point3D(*xyz[name]))
    m.AddConformer(conf)
    Chem.SanitizeMol(m)
    Chem.AssignStereochemistryFrom3D(m)
    return Chem.RemoveHs(m)

if __name__=='__main__':
    m = build_crystal_mol(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv)>4 else 'A')
    print('atoms', m.GetNumAtoms(), Chem.MolToSmiles(m))
