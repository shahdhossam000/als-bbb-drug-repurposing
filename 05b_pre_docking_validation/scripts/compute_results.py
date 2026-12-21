import json, os, re
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from meeko import PDBQTMolecule, RDKitMolCreate
from xmol import build_crystal_mol

SPEC = [
 ('4EKL','0RF','ipatasertib (GDC-0068)','ccd_0RF.cif','4EKL.pdb','A','out/4EKL_0RF_e8.pdbqt',8,46,[24,20,23],[28.03,5.22,10.89]),
 ('4EKL','0RF','ipatasertib (GDC-0068)','ccd_0RF.cif','4EKL.pdb','A','out/4EKL_0RF_e32.pdbqt',32,None,[24,20,23],[28.03,5.22,10.89]),
 ('6NJS','KQV','SD36','ccd_KQV.cif','6NJS.pdb','A','out/6NJS_KQV_e1.pdbqt',1,None,[22,33,24],[13.03,55.64,0.25]),
 ('6O0K','LBM','venetoclax','ccd_LBM.cif','6O0K.pdb','A','out/6O0K_LBM_e8.pdbqt',8,233,[22,25,32],[-15.32,2.21,-9.59]),
 ('2AZ5','307','SPD-304','ccd_307.cif','2AZ5.pdb','A','out/2AZ5_307_e8.pdbqt',8,90,[22,21,21],[-19.41,74.65,33.85]),
]

def per_model(path):
    txt = open(path).read()
    blocks = re.split(r'(?:^|\n)MODEL\s+\d+\n', txt)
    out = []
    for b in blocks[1:]:
        b = b.split('ENDMDL')[0]
        m = re.search(r'REMARK VINA RESULT:\s+(-?\d+\.\d+)', b)
        score = float(m.group(1)) if m else None
        try:
            pm = PDBQTMolecule(b, skip_typing=True)
            mols = [x for x in RDKitMolCreate.from_pdbqt_mol(pm) if x is not None]
            mol = Chem.RemoveHs(mols[0]) if mols else None
        except Exception:
            mol = None
        out.append((score, mol))
    return out

runs = []
for pdb, code, name, cif, pdbf, chain, out, exh, rt, box, ctr in SPEC:
    if not os.path.exists(out):
        runs.append(dict(pdb=pdb, code=code, name=name, status='not run')); continue
    xtal = build_crystal_mol(cif, pdbf, code, chain)
    scores, rms, dropped = [], [], 0
    for score, mol in per_model(out):
        if mol is None:
            dropped += 1; continue
        c = mol.GetConformer(0)
        mc = Chem.Mol(mol); mc.RemoveAllConformers(); mc.AddConformer(Chem.Conformer(c), assignId=True)
        scores.append(score); rms.append(round(rdMolAlign.GetBestRMS(Chem.Mol(mc), Chem.Mol(xtal)), 2))
    runs.append(dict(pdb=pdb, code=code, name=name, status='run', heavy=xtal.GetNumAtoms(),
                     exhaustiveness=exh, runtime_s=rt, box=box, center=ctr, dropped=dropped,
                     nposes=len(rms), scores=scores, rmsd=rms))
json.dump(dict(runs=runs), open('results.json','w'), indent=1)
for r in runs:
    if r.get('status')=='run':
        print(r['pdb'], 'exh', r['exhaustiveness'], 'poses', r['nposes'], 'dropped', r['dropped'])
        print('   scores', r['scores'])
        print('   rmsd  ', r['rmsd'])
    else:
        print(r['pdb'], 'not run')
