from rdkit import Chem
from rdkit.Chem import AllChem
s='N[C@@H](CC1=CC(I)=C(OC2=CC(I)=C(O)C(I)=C2)C(I)=C1)C(O)=O'
m=Chem.MolFromSmiles(s)
m=Chem.AddHs(m)
AllChem.EmbedMolecule(m,randomSeed=20261223)
AllChem.MMFFOptimizeMolecule(m)
Chem.MolToMolFile(m,'hw6/data/levothyroxine.mol')
Chem.MolToPDBFile(m,'hw6/data/levothyroxine.pdb')
print(Chem.MolToSmiles(Chem.RemoveHs(m)),m.GetNumAtoms())
