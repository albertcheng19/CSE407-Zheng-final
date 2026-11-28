"""Freeze matched inputs, independent label training, and alignment truth."""
import json,hashlib,time,inspect
from collections import Counter
import numpy as np
import v3_features
from v3_features import OUT,parse,digest
from v3_training import mapping_info
from v3_decontamination import near_targets
from run_pilot import ROOT,DATA


def main():
    from v3_environment import verify_environment
    verify_environment()
    start=time.time();families=json.loads((DATA/'families.json').read_text())
    input_paths=[ROOT/'study/motifs.json',ROOT/'mcsa_pilot/motifs.json',OUT/'training_download.json',
                 ROOT/'v3_training.py',ROOT/'v3_decontamination.py',ROOT/'v3_prepare.py']+sorted(DATA.glob('*.cif.gz'))
    fingerprint=digest({'files':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in input_paths},
                        'parser':digest([inspect.getsource(parse),v3_features.EXPECTED,v3_features.PARSER_VERSION])})
    manifest_path=OUT/'prepare_manifest.json'
    if manifest_path.exists():
        previous=json.loads(manifest_path.read_text())
        if previous['input_fingerprint']==fingerprint and all((OUT/n).exists() and hashlib.sha256((OUT/n).read_bytes()).hexdigest()==h for n,h in previous['outputs'].items()):
            print('Preparation cache hit: unchanged sequence training, model inputs and evaluation features',flush=True);return
    features={};parser_hash=digest([inspect.getsource(parse),v3_features.EXPECTED,v3_features.PARSER_VERSION])
    for p in DATA.glob('*.cif.gz'):
        for c in parse(p):
            c.update(target='eval:'+c['target'],stratum='evaluation',source_sha=hashlib.sha256(p.read_bytes()).hexdigest(),parser_hash=parser_hash)
            features[c['target']]=c
    (OUT/'evaluation_features.json').write_text(json.dumps(features))
    def get(identifier):
        matches=[c for c in features.values() if c['entry'].lower()==identifier[:4].lower() and c['model']==1 and (len(identifier)==4 or c['chain']==identifier[4:])]
        return matches[0]
    legacy=json.loads((ROOT/'study/motifs.json').read_text());curated={m['id']:m for m in json.loads((ROOT/'mcsa_pilot/motifs.json').read_text())}
    all_heldout=sorted([get(t) for f in families for t in f['minors']],key=lambda c:c['target'])
    downloads={r['motif']:r for r in json.loads((OUT/'training_download.json').read_text())}
    site_versions={};training_report=[];trained={};truth={}
    for fam,old in zip(families,legacy):
        mid=fam['major'];source=get(mid);residues=source['residues'];hybrid=curated.get(mid,old)
        site_versions[mid]={}
        for version,m in [('legacy',old),('hybrid',hybrid)]:
            indices=[next(i for i,r in enumerate(residues) if r['number']==s['number'] and r['icode']==s['icode'] and r['label']==s['label']) for s in m['residues']]
            site_versions[mid][version]=indices
        sites=site_versions[mid]['hybrid'];positions=[residues[i]['label_seq']-1 for i in sites]
        positives=[get(t) for t in fam['minors']];counts=[Counter() for i in sites];kept=[];excluded=[];seen=set()
        for record in downloads[mid]['records']:
            seq=record['sequence']
            if seq in seen:continue
            seen.add(seq)
            _,identity,coverage,_,_=mapping_info(source['canonical'],seq)
            if identity<.30 or coverage<.70:
                excluded.append([record['id'],'not_anchor_homolog']);continue
            if near_targets(seq,all_heldout)['hits']:
                excluded.append([record['id'],'heldout_target_95pct_identity_90pct_coverage']);continue
            mm,_,_,choices,total=mapping_info(source['canonical'],seq,positions)
            kept.append({'id':record['id'],'sequence_sha256':hashlib.sha256(seq.encode()).hexdigest(),'identity':identity,'coverage':coverage})
            for j,p in enumerate(positions):
                vals=choices[p]
                if len(vals)==1 and next(iter(vals)) is not None and next(iter(vals))!='unexamined_optima':
                    aa=seq[next(iter(vals))]
                    if aa in 'ACDEFGHIKLMNPQRSTVWY':counts[j][aa]+=1
        allowed=[];entropy=[]
        for index,count in zip(sites,counts):
            aa=residues[index]['label'];n=sum(count.values())
            labels={aa}
            if len(kept)>=5 and n>=.8*len(kept):labels|={a for a,c in count.items() if c>=2 and c/n>=.1}
            allowed.append(sorted(labels));freq=np.array(list(count.values()),float)/n if n else np.array([])
            entropy.append(float(-np.sum(freq*np.log2(freq))) if n else None)
        trained[mid]={'allowed':allowed,'entropy':entropy}
        training_report.append({'motif':mid,'downloaded':len(downloads[mid]['records']),'retained_unique':len(kept),'retained':kept,
                                'excluded':excluded,'position_counts':[dict(c) for c in counts],'allowed':allowed,'entropy':entropy,
                                'source':'reviewed UniProt same EC/name query, anchor-aligned, NOT original ET',
                                'label_rule':'at least 5 retained sequences; coverage>=80%; alternate count>=2 and frequency>=10%; source label always retained'})
        for f in families:
            for identifier in f['minors']:
                target=get(identifier)
                for version,ix in site_versions[mid].items():
                    pp=[residues[i]['label_seq']-1 for i in ix]
                    _,_,_,choices,optimal_count=mapping_info(source['canonical'],target['canonical'],pp)
                    lookup={r['label_seq']-1:i for i,r in enumerate(target['residues']) if r['label_seq'] is not None}
                    expected=[];status='unique'
                    for p in pp:
                        vals=choices[p]
                        if len(vals)!=1 or 'unexamined_optima' in vals:status='ambiguous';expected.append(None)
                        else:
                            v=next(iter(vals));j=lookup.get(v)
                            if j is None and status=='unique':status='gap_or_missing_coordinates'
                            expected.append(j)
                    truth[digest([mid,identifier,version])]={'status':status,'indices':expected,'optimal_alignments':optimal_count,'target':target['target']}
        print('Prepared',mid,'retained sequences',len(kept),'labels',allowed,flush=True)
    configurations=[]
    for mode,version,rep,learn,rank in [('legacy_CA','legacy','ca',False,False),('hybrid_CA','hybrid','ca',False,False),
        ('hybrid_SC','hybrid','sc',False,False),('learned_CA','hybrid','ca',True,False),('learned_SC','hybrid','sc',True,False),
        ('entropy_CA','hybrid','ca',True,True)]:
        for f in families:
            mid=f['major'];c=get(mid);ix=site_versions[mid][version]
            allowed=trained[mid]['allowed'] if learn else [[c['residues'][i]['label']] for i in ix]
            permutation=list(range(len(ix)))
            if rank:
                es=trained[mid]['entropy'];permutation.sort(key=lambda j:(es[j] if es[j] is not None else 999,j))
            ordered=[ix[j] for j in permutation]
            points=[c['residues'][i][rep] for i in ordered];ls=[allowed[j] for j in permutation]
            semantic={'points':points,'allowed':ls,'representation':rep,'epsilon':3.,'k':30,'vicinity':6.}
            configurations.append({'config':mode,'motif':mid,'representation':rep,'site_version':version,'source':c['target'],
                                   'source_indices':ordered,'unpermuted_indices':ix,'permutation':permutation,'points':points,'allowed':ls,
                                   'model_hash':digest(semantic),'fallback_source':sum(c['residues'][i]['fallback'] for i in ordered) if rep=='sc' else 0})
    protocol={'parser_sha':parser_hash,'alignment':'BLOSUM62 global, gap open -10, extend -0.5, enumerate <=128 optima; unresolved if cap exceeded',
              'centroid':'all standard side-chain heavy atoms INCLUDING CB; excludes backbone and OXT; coherent residue altloc; incomplete sidechain or glycine -> CA, flagged',
              'deviation':'clarifies ambiguous beyond-CB proposal wording; not original ET; four curated site substitutions are a separate input change',
              'primary_contrast':'hybrid_SC minus hybrid_CA, same sites/labels/ranks/targets/parameters',
              'budgets':{'first_nodes':50000,'first_seconds':5,'retry_nodes':2000000,'retry_seconds':30},
              'full_reference_configs':['legacy_CA','hybrid_CA','hybrid_SC'],'evaluation_configs':sorted({c['config'] for c in configurations})}
    for name,data in [('models.json',configurations),('truth.json',truth),('training_audit.json',training_report),('protocol.json',protocol)]:
        (OUT/name).write_text(json.dumps(data,indent=2))
    # Downstream independent SIFTS auditing can refine truth.json; do not
    # overwrite that refinement just to prove the input-preparation cache hit.
    outputs=['models.json','training_audit.json','protocol.json','evaluation_features.json']
    manifest_path.write_text(json.dumps({'input_fingerprint':fingerprint,'outputs':{n:hashlib.sha256((OUT/n).read_bytes()).hexdigest() for n in outputs}},indent=2))
    print('Prepared all inputs in',round(time.time()-start,1),'s',flush=True)


if __name__=='__main__':main()
