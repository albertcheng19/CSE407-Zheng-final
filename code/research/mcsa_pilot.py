"""Coverage-defined M-CSA pilot: all annotated sites, no outcome tuning."""
import json
from collections import Counter
import numpy as np
import run_study
from run_pilot import ROOT,DATA
from ma_baseline import read_ca
from fast_ma import search_fast


def main():
    out=ROOT/'mcsa_pilot';out.mkdir(exist_ok=True)
    annotations=json.loads((ROOT/'additional_sources/mcsa/mapped_major_candidates.json').read_text())
    families=json.loads((DATA/'families.json').read_text())
    originals={m['id']:m for m in json.loads((ROOT/'study/motifs.json').read_text())}
    motifs=[]
    for annotation in annotations:
        sites=annotation['candidate_sites']
        if not sites or not all(r['status']=='verified_unique_mapping' for r in sites):continue
        # No trimming to match outcomes. Restrict only to paper motif size 4-9.
        coords=[]
        for site in sorted(sites,key=lambda r:r['uniprot_residue']):
            res=site['coordinate_residues'][0]
            if res not in coords:coords.append(res)
        if not 4<=len(coords)<=9:continue
        mid=annotation['motif'];rows=read_ca(DATA/(mid[:4]+'.cif.gz'),originals[mid]['chain'])
        indices=[next(i for i,r in enumerate(rows) if r==s) for s in coords]
        motifs.append({'id':mid,'chain':originals[mid]['chain'],'source_indices':indices,'residues':coords,
                       'source':'exact-UniProt M-CSA curated sites mapped by RCSB/SIFTS + mmCIF numbering',
                       'rank_rule':'increasing annotated UniProt position, NOT ET','labels':'strict source amino acid',
                       'selection':'all uniquely mapped curated sites, 4-9 points; no evaluation outcome selection'})
    (out/'motifs.json').write_text(json.dumps(motifs,indent=2))
    x=np.array([r['xyz'] for r in motifs[0]['residues']]);labels=[r['label'] for r in motifs[0]['residues']]
    search_fast(x,[{s} for s in labels],x,labels,timeout=1000)
    run_study.search=search_fast
    results=[]
    with (out/'searches.jsonl').open('w',buffering=1) as log:
        for m in motifs:
            for f in families:
                for t in f['minors']:
                    r=run_study.worker((m,t,DATA/(t[:4]+'.cif.gz'),t[4:] or None,'positive' if f['major']==m['id'] else 'negative',6.))
                    results.append(r);log.write(json.dumps(r)+'\n')
    old=[json.loads(l) for l in (ROOT/'study/searches.jsonl').read_text().splitlines()]
    summary=[]
    for m in motifs:
        new=[r for r in results if r['motif']==m['id'] and r['group']=='positive']
        baseline=[r for r in old if r['motif']==m['id'] and r['group']=='positive' and r['vicinity']==6]
        summary.append({'motif':m['id'],'points':len(m['residues']),'positive_n':len(new),
                        'baseline_exact':sum(r.get('cognate_exact',False) for r in baseline),
                        'mcsa_exact':sum(r.get('cognate_exact',False) for r in new),
                        'baseline_compatible':sum(r.get('cognate_label_compatible',False) for r in baseline),
                        'mcsa_compatible':sum(r.get('cognate_label_compatible',False) for r in new)})
    payload={'searches':len(results),'counts':dict(Counter(r['status'] for r in results)),
             'scope':'four independently annotation-covered motifs only; motif/rank/point count changes are confounded',
             'not_a_representation_ablation':True,'not_original_ET_recovery':True,'metrics':summary}
    (out/'summary.json').write_text(json.dumps(payload,indent=2));print(json.dumps(payload,indent=2))


if __name__=='__main__':main()
