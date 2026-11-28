"""Resolve MSA disagreements by independent metal-ligand role, never fit score."""
import json
from collections import Counter
import numpy as np
import gemmi
from run_pilot import ROOT,DATA
from v4_features import OUT

def metals(c):
    s=gemmi.read_structure(str(DATA/(c['entry']+'.cif.gz')))
    return [{'element':a.element.name,'xyz':a.pos.tolist()} for ch in s[c['model']-1] for r in ch for a in r if a.element.name in ('Cu','Zn') and a.occ>0]

def contacts(residue,metal_points,cutoff):
    # Sulfur donation is a chemical role of Cys/Met, not a CA fit criterion.
    return [{'atom':name,'metal':m['element'],'distance':float(np.linalg.norm(np.array(a['xyz'])-m['xyz']))}
            for name,a in residue['atoms'].items() if name.startswith('S')
            for m in metal_points if np.linalg.norm(np.array(a['xyz'])-m['xyz'])<=cutoff]

def main():
    features=json.loads((OUT/'evaluation_features.json').read_text());truth=json.loads((OUT/'msa_truth.json').read_text());models=json.loads((OUT/'models.json').read_text())
    metal_cache={};audit=[]
    def get_metals(c):
        if c['target'] not in metal_cache:metal_cache[c['target']]=metals(c)
        return metal_cache[c['target']]
    for key,t in truth.items():
        if t['status']!='msa_modes_disagree':continue
        m=next(m for m in models if m['motif']==t['motif'] and m['representation']=='ca');source=features[m['source']];target=features[t['target']]
        votes=[];evidence=[]
        for cutoff in (3.,3.5,4.):
            surviving=[]
            for mode,proposal in t['proposals'].items():
                supported=True;anchored=0
                for j,ix in enumerate(m['source_indices']):
                    if len({p[j] for p in t['proposals'].values()})<=1:continue
                    src=contacts(source['residues'][ix],get_metals(source),cutoff)
                    if not src:supported=False;break
                    tgt=[] if proposal[j] is None else contacts(target['residues'][proposal[j]],get_metals(target),cutoff)
                    compatible=bool({r['metal'] for r in src}&{r['metal'] for r in tgt})
                    if not compatible:supported=False;break
                    anchored+=1;evidence.append({'mode':mode,'site_order':j,'cutoff':cutoff,'source_contacts':src,'target_contacts':tgt})
                if supported and anchored:surviving.append(mode)
            votes.append(surviving[0] if len(surviving)==1 else None)
        if len(set(votes))==1 and votes[0] is not None:
            mode=votes[0];t.update(status='metal_role_supported_unique',indices=t['proposals'][mode],mapping_evidence='Cu/Zn-S ligand-role consistency at all 3/3.5/4 A cutoffs; geometry fit and search not consulted')
            audit.append({'pair':key,'selected_mode':mode,'evidence':evidence})
    # Independent apo structures can have no metal. Transfer only from >=2
    # structures with identical full canonical sequence and identical numbering
    # in canonical coordinates, and only to an existing MSA proposal.
    for key,t in truth.items():
        if t['status']!='msa_modes_disagree':continue
        target=features[t['target']];supports=[]
        for other in truth.values():
            c=features[other['target']]
            if other['motif']==t['motif'] and other['status']=='metal_role_supported_unique' and c['canonical']==target['canonical']:
                supports.append(tuple(c['residues'][i]['label_seq'] for i in other['indices']))
        if len(supports)>=2 and len(set(supports))==1:
            lookup={r['label_seq']:i for i,r in enumerate(target['residues'])};mapped=[lookup.get(p) for p in supports[0]]
            if None not in mapped and mapped in list(t['proposals'].values()):
                t.update(status='identical_sequence_metal_role_transfer',indices=mapped,mapping_evidence='same complete canonical sequence as >=2 metal-role-anchored structures; proposal confirmed, no fit score')
                audit.append({'pair':key,'identical_sequence_supporting_entries':len(supports),'canonical_positions':supports[0]})
    (OUT/'operational_truth.json').write_text(json.dumps(truth,indent=2))
    summary={'states':dict(Counter(t['status'] for t in truth.values())),'role_anchor_audits':audit,
        'scope':'MSA + independent biochemical coordination evidence operational correspondence, not recovered original MSA; purely sequence-MSA sensitivity remains separately reported',
        'references':['https://www.rcsb.org/structure/1BQK','https://doi.org/10.1002/(SICI)1097-0134(19990201)34:2<206::AID-PROT6>3.0.CO;2-N']}
    (OUT/'coordination_audit.json').write_text(json.dumps(summary,indent=2));print(summary['states'],flush=True)

if __name__=='__main__':main()
