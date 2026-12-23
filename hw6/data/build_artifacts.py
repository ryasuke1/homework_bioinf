from pathlib import Path
import re, json, math
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

root=Path('hw6'); data=root/'data'; out=root/'results'; fig=root/'figures'; out.mkdir(exist_ok=True); fig.mkdir(exist_ok=True)
# Parse ligand conformer and Vina best pose
mol=Chem.MolFromMolFile(str(data/'levothyroxine.mol'), removeHs=True)
labels=[]
for a in mol.GetAtoms():
    labels.append((a.GetSymbol(), a.GetIdx()))
coords=[]
for line in (out/'levothyroxine_1JV2_docked.pdbqt').read_text().splitlines():
    if line.startswith('MODEL'): model=line.split()[1]
    if line.startswith('ATOM') and len(coords)<mol.GetNumAtoms():
        coords.append([float(line[30:38]),float(line[38:46]),float(line[46:54])])
    if line.startswith('ENDMDL'): break
coords=np.array(coords)
# Ligand pose PDB
with open(out/'levothyroxine_1JV2_pose.pdb','w') as f:
    f.write('HEADER    AUTODOCK VINA POSE: LEVOTHYROXINE IN INTEGRIN ALPHAVBETA3 1JV2\n')
    f.write('REMARK   1 VINA AFFINITY = -5.978 kcal/mol; MODEL 1; seed 20261223\n')
    for i,(sym,_) in enumerate(labels):
        x,y,z=coords[i]
        f.write(f'HETATM{i+1:5d} {sym:>2s}  T4  L   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {sym:>2s}\n')
    f.write('END\n')
# complex PDB with cleaned receptor
with open(out/'levothyroxine_1JV2_complex.pdb','w') as f:
    f.write('HEADER    DOCKED LEVOTHYROXINE / INTEGRIN ALPHAVBETA3 (1JV2)\n')
    f.write('REMARK   1 AutoDock Vina 1.2.5 best pose, affinity -5.978 kcal/mol\n')
    for line in (data/'1JV2_protein.pdb').read_text().splitlines():
        if line.startswith(('ATOM  ','TER   ')): f.write(line+'\n')
    for i,(sym,_) in enumerate(labels):
        x,y,z=coords[i]
        f.write(f'HETATM{i+1:5d} {sym:>2s}  T4  L   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {sym:>2s}\n')
    f.write('END\n')
# Parse protein atoms and alpha carbons
prot=[]; ca=[]
for line in (data/'1JV2_protein.pdb').read_text().splitlines():
    if line.startswith('ATOM  '):
        xyz=np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])]); prot.append(xyz)
        if line[12:16].strip()=='CA': ca.append((xyz,line[21]))
prot=np.array(prot); ca=np.array([x for x,c in ca]);
center=np.array([18.8,30.5,48.9]); size=np.array([24,24,24])
# styles
plt.rcParams.update({'font.size':10,'figure.dpi':160})
# prepared target
fig1=plt.figure(figsize=(7,6)); ax=fig1.add_subplot(111,projection='3d');
if len(ca): ax.scatter(ca[:,0],ca[:,1],ca[:,2],s=3,c=ca[:,2],cmap='viridis',alpha=.7)
ax.set_title('Prepared target: integrin αVβ3 (PDB 1JV2)'); ax.set_xlabel('X (Å)');ax.set_ylabel('Y (Å)');ax.set_zlabel('Z (Å)');fig1.tight_layout();fig1.savefig(fig/'01_prepared_target.png');plt.close(fig1)
# original ligand
orig=np.array([[mol.GetConformer().GetAtomPosition(i)[j] for j in range(3)] for i in range(mol.GetNumAtoms())]);
fig2=plt.figure(figsize=(7,6)); ax=fig2.add_subplot(111,projection='3d');
colors=[{'I':'purple','O':'red','N':'blue','C':'gray','H':'white'}.get(a.GetSymbol(),'black') for a in mol.GetAtoms()]
ax.scatter(orig[:,0],orig[:,1],orig[:,2],s=[55 if a.GetSymbol()!='H' else 12 for a in mol.GetAtoms()],c=colors,edgecolors='k',linewidth=.3);ax.set_title('Original ligand: levothyroxine (3D conformer)');ax.set_xlabel('X (Å)');ax.set_ylabel('Y (Å)');ax.set_zlabel('Z (Å)');fig2.tight_layout();fig2.savefig(fig/'02_original_ligand.png');plt.close(fig2)
# box
fig3=plt.figure(figsize=(7,6));ax=fig3.add_subplot(111,projection='3d'); ax.scatter(ca[:,0],ca[:,1],ca[:,2],s=2,c='lightgray',alpha=.25)
lo=center-size/2; hi=center+size/2
verts=np.array([[x,y,z] for x in [lo[0],hi[0]] for y in [lo[1],hi[1]] for z in [lo[2],hi[2]]])
edges=[(0,1),(0,2),(0,4),(1,3),(1,5),(2,3),(2,6),(3,7),(4,5),(4,6),(5,7),(6,7)]
for a,b in edges: ax.plot(*zip(verts[a],verts[b]),c='crimson',lw=1.5)
ax.scatter(*center,c='crimson',s=30);ax.set_title('Vina search box (24 × 24 × 24 Å)');ax.set_xlabel('X (Å)');ax.set_ylabel('Y (Å)');ax.set_zlabel('Z (Å)');fig3.tight_layout();fig3.savefig(fig/'03_docking_box.png');plt.close(fig3)
# docked pose and local target
fig4=plt.figure(figsize=(7,6));ax=fig4.add_subplot(111,projection='3d');
ligcenter=coords.mean(axis=0); d=np.linalg.norm(prot-ligcenter,axis=1); local=prot[d<10]
ax.scatter(local[:,0],local[:,1],local[:,2],s=4,c='steelblue',alpha=.45,label='receptor ≤10 Å')
for sym,c in zip([a.GetSymbol() for a in mol.GetAtoms()],colors): ax.scatter([],[],[],c=c,label=sym)
ax.scatter(coords[:,0],coords[:,1],coords[:,2],s=[55 if a.GetSymbol()!='H' else 12 for a in mol.GetAtoms()],c=colors,edgecolors='k',linewidth=.3,label='levothyroxine')
ax.set_title('Docked levothyroxine in integrin αVβ3');ax.set_xlabel('X (Å)');ax.set_ylabel('Y (Å)');ax.set_zlabel('Z (Å)');ax.legend(loc='upper left',fontsize=7);fig4.tight_layout();fig4.savefig(fig/'04_docked_pose.png');plt.close(fig4)
print('wrote',out/'levothyroxine_1JV2_pose.pdb', 'atoms',len(coords))
