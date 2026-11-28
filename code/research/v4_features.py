"""Evaluation atom cache and frozen representation definitions, without altering v3."""
import json,hashlib,inspect
from pathlib import Path
import numpy as np
import gemmi
from run_pilot import ROOT,DATA
from v3_features import digest

OUT=ROOT/'pipeline_v4';OUT.mkdir(exist_ok=True)
# A deterministic chemical-tip atom approximation, not a claim that each ET
# position is catalytic. Ambiguous symmetric choices are explicitly frozen.
TIP={'A':'CB','R':'CZ','N':'OD1','D':'OD1','C':'SG','Q':'OE1','E':'OE1','G':'CA','H':'NE2','I':'CD1','L':'CD1','K':'NZ','M':'SD','F':'CZ','P':'CG','S':'OG','T':'OG1','W':'NE1','Y':'OH','V':'CG1'}

def virtual_cb(atoms):
    n,ca,c=[np.asarray(atoms[k]['xyz']) for k in ('N','CA','C')]
    b=ca-n;v=c-ca
    return (-.58273431*np.cross(b,v)+.56802827*b-.54067466*v+ca).tolist()

def build():
    from v3_environment import verify_environment
    verify_environment()
    base=json.loads((ROOT/'pipeline_v3/evaluation_features.json').read_text())
    paths=sorted(DATA.glob('*.cif.gz'))
    fingerprint=digest([hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),hashlib.sha256((ROOT/'pipeline_v3/evaluation_features.json').read_bytes()).hexdigest(),{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}])
    target=OUT/'evaluation_features.json';manifest=OUT/'features_manifest.json'
    if manifest.exists() and target.exists():
        old=json.loads(manifest.read_text())
        if old['key']==fingerprint and old['sha256']==hashlib.sha256(target.read_bytes()).hexdigest():
            print('V4 atom/representation cache hit',flush=True);return json.loads(target.read_text())
    structures={}
    for c in base.values():
        if c['entry'] not in structures:structures[c['entry']]=gemmi.read_structure(str(DATA/(c['entry']+'.cif.gz')))
        s=structures[c['entry']];ch=next(ch for ch in s[c['model']-1] if ch.name==c['chain'])
        for r in c['residues']:
            matches=[x for x in ch if x.seqid.num==r['number'] and x.seqid.icode.strip()==r['icode'] and x.name==r['name']]
            assert len(matches)==1,(c['target'],r['number'])
            atoms={}
            for a in matches[0]:
                if a.occ<=0 or a.element.name in ('H','D') or a.altloc not in ('\x00',r['altloc']):continue
                if a.name not in atoms or (-a.occ,a.altloc)<(-atoms[a.name].occ,atoms[a.name].altloc):atoms[a.name]=a
            r['atoms']={name:{'xyz':a.pos.tolist(),'occupancy':float(a.occ),'B':float(a.b_iso)} for name,a in atoms.items()}
            assert np.allclose(r['atoms']['CA']['xyz'],r['ca'],atol=1e-10)
            if r['label']=='G' and all(k in atoms for k in ('N','CA','C')):
                r['cb']=virtual_cb(r['atoms']);r['cb_origin']='virtual_gly'
            elif 'CB' in atoms:r['cb']=atoms['CB'].pos.tolist();r['cb_origin']='observed'
            else:r['cb']=r['ca'];r['cb_origin']='CA_missing_backbone_or_CB'
            name=TIP.get(r['label'],'CA')
            if r['name']=='MSE' and name=='SD':name='SE'
            r['tip_atom']=name;r['tip']=r['atoms'][name]['xyz'] if name in atoms else r['ca'];r['tip_fallback']=name not in atoms
    target.write_text(json.dumps(base));summary={'key':fingerprint,'sha256':hashlib.sha256(target.read_bytes()).hexdigest(),'chains':len(base),
        'representations':{'ca':'observed CA','cb':'observed CB, virtual gly CB using ProteinMPNN backbone construction; missing N/CA/C or CB -> flagged CA',
            'sc':'all complete sidechain heavy atoms including CB; inherited frozen v3 policy','tip':'predeclared chemical representative atom approximation, not curated catalytic role','dual':'paired CA+SC, point types and same-residue correspondence required'},
        'tip_atoms':TIP,'virtual_cb_source':'https://github.com/dauparas/ProteinMPNN/blob/main/protein_mpnn_utils.py',
        'fallback_counts':{'cb':sum(r['cb_origin'].startswith('CA_') for c in base.values() for r in c['residues']),
            'virtual_gly_cb':sum(r['cb_origin']=='virtual_gly' for c in base.values() for r in c['residues']),
            'tip_missing':sum(r['tip_fallback'] for c in base.values() for r in c['residues'])}}
    manifest.write_text(json.dumps(summary,indent=2));print(summary,flush=True);return base

if __name__=='__main__':build()
