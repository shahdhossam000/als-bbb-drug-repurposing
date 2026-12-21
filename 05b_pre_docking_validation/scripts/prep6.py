import json, subprocess, sys
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
from dimorphite_dl import protonate_smiles

drugs = [
 ("Trifluoperazine",5566,"CN1CCN(CC1)CCCN2C3=CC=CC=C3SC4=C2C=C(C=C4)C(F)(F)F"),
 ("Celecoxib",2662,"CC1=CC=C(C=C1)C2=CC(=NN2C3=CC=C(C=C3)S(=O)(=O)N)C(F)(F)F"),
 ("Lenalidomide",216326,"C1CC(=O)NC(=O)C1N2CC3=C(C2=O)C=CC=C3N"),
 ("Rasagiline",3052776,"C#CCN[C@@H]1CCC2=CC=CC=C12"),
 ("Valproic acid",3121,"CCCC(CCC)C(=O)O"),
 ("Disulfiram",3117,"CCN(CC)C(=S)SSC(=S)N(CC)CC"),
 ("Bortezomib",387447,"B([C@H](CC(C)C)NC(=O)[C@H](CC1=CC=CC=C1)NC(=O)C2=NC=CN=C2)(O)O"),
]
out=[]
for name,cid,smi in drugs:
    prot = protonate_smiles(smi, ph_min=7.0, ph_max=7.8, max_variants=1, precision=1.0)
    psmi = prot[0] if prot else smi
    m = Chem.MolFromSmiles(psmi)
    if m is None:
        print(name,'PARSE FAIL'); continue
    mh = Chem.AddHs(m)
    cid_ok = AllChem.EmbedMolecule(mh, AllChem.ETKDGv3())
    ff = AllChem.MMFFOptimizeMolecule(mh)
    # meeko needs the SDF with explicit Hs
    fn = f"lig6/{name.replace(' ','_')}.sdf"
    w = Chem.SDWriter(fn); w.write(mh); w.close()
    net = Chem.GetFormalCharge(m)
    rec = dict(name=name, cid=cid, input_smiles=smi, protonated_smiles=psmi,
               net_charge=net, heavy_atoms=m.GetNumHeavyAtoms(),
               rotb=rdMolDescriptors.CalcNumRotatableBonds(m),
               mw=round(Descriptors.MolWt(m),2), embed=cid_ok, mmff=ff,
               sdf=fn)
    # meeko
    p = subprocess.run([sys.executable, "/home/sandbox/.local/bin/mk_prepare_ligand.py",
                        "-i", fn, "-o", f"lig6/{name.replace(' ','_')}.pdbqt"],
                       capture_output=True, text=True)
    rec['meeko_rc']=p.returncode
    rec['meeko_out']=p.stdout.strip().splitlines()[-3:] if p.stdout else []
    rec['meeko_err']=p.stderr.strip().splitlines()[-3:] if p.stderr else []
    out.append(rec)
print(json.dumps(out, indent=1))
