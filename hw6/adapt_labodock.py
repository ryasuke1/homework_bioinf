import json
from pathlib import Path
src=Path('hw6/notebooks/basic_molecular_docking_template.ipynb')
out=Path('hw6/notebooks/basic_molecular_docking_levothyroxine_1JV2.ipynb')
nb=json.loads(src.read_text())
repls={
"Job_name = '7KBS'":"Job_name = '1JV2_levothyroxine'",
"Accession_ID = '7KBS'":"Accession_ID = '1JV2'",
"View = '7KBS_prot_A'":"View = '1JV2_prot_A'",
"Target_protein = '7KBS_prot_A'":"Target_protein = '1JV2_prot_A'",
"ID = 'RLXF'":"ID = 'LTX'",
"SMILES = 'C1CCN(CC1)CCOC2=CC=C(C=C2)C(=O)C3=C(SC4=C3C=CC(=C4)O)C5=CC=C(C=C5)O'":"SMILES = 'N[C@@H](CC1=CC(I)=C(OC2=CC(I)=C(O)C(I)=C2)C(I)=C1)C(O)=O'",
"View = 'RLXF'":"View = 'LTX'",
"LIG_ID = ID":"LIG_ID = ID",
"Method = 'LaBOX'":"Method = 'Manual-Mode'",
"X = 0 # @param {type: 'number'}":"X = 18.8 # @param {type: 'number'}",
"Y = 0 # @param {type: 'number'}":"Y = 30.5 # @param {type: 'number'}",
"Z = 0 # @param {type: 'number'}":"Z = 48.9 # @param {type: 'number'}",
"Width = 10 # @param {type: 'number'}":"Width = 24 # @param {type: 'number'}",
"Height = 10 # @param {type: 'number'}":"Height = 24 # @param {type: 'number'}",
"Depth = 10 # @param {type: 'number'}":"Depth = 24 # @param {type: 'number'}",
"Ligand_name = 'RLXF'":"Ligand_name = 'LTX'",
"Pose_name = 'RLXF_1'":"Pose_name = 'LTX_1'",
"View_protein = '7KBS_prot_A'":"View_protein = '1JV2_prot_A'",
"View_docked_ligand = 'RLXF_1'":"View_docked_ligand = 'LTX_1'",
"View_native_ligand = 'RAL_A'":"View_native_ligand = 'NONE'",
}
for c in nb['cells']:
    if 'source' in c:
        text=''.join(c['source'])
        for a,b in repls.items(): text=text.replace(a,b)
        c['source']=text.splitlines(True)
# add explicit note to native-ligand section and skip execution of native cells
note={"cell_type":"markdown","metadata":{},"source":["**Для этой работы native ligand не используется.** В задании этот раздел разрешено пропустить. Grid box задан вручную по центру (18.8, 30.5, 48.9) Å и размеру 24 × 24 × 24 Å."]}
nb['cells'].insert(12,note)
# disable native cells by adding markdown warning, leave code intact for reference
for idx in [14,16,17]:
    if idx < len(nb['cells']) and nb['cells'][idx]['cell_type']=='code':
        nb['cells'][idx]['source']=['# Native ligand section intentionally skipped for this assignment.\n']
# replace Google Drive end cells with local submission note
for c in nb['cells']:
    if c['cell_type']=='code' and 'drive.flush_and_unmount' in ''.join(c.get('source',[])):
        c['source']=['print("Google Drive export is optional. Files are retained in the Colab working directory for download.")\n']
    if c['cell_type']=='code' and 'Destination = ' in ''.join(c.get('source',[])):
        c['source']=['print("Submission files: 1JV2_levothyroxine/PROTEIN, LIGAND, DOCKING, INTERACTION")\n']
nb['metadata'].setdefault('labodock_adaptation',{})['source_url']='https://github.com/RyanZR/labodock/blob/main/notebooks/basic_molecular_docking.ipynb'
out.write_text(json.dumps(nb,ensure_ascii=False,indent=1))
print(out)
