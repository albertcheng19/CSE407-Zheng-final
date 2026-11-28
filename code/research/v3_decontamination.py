"""Reusable sequence-only exclusion against the complete frozen evaluation set."""
import json,inspect,os
from collections import Counter
from v3_features import OUT,digest
from v3_training import mapping_info

def normalize(seq):
    return ''.join(c if c in 'ACDEFGHIKLMNPQRSTVWY' else 'X' for c in seq)

def near_targets(seq,targets):
    from v3_training import aligner
    seq=normalize(seq)
    normalized=[(t['target'],normalize(t['canonical'])) for t in targets]
    key=digest([seq,normalized,inspect.getsource(mapping_info),inspect.getsource(aligner),'composition-855-normalized-v2'])
    folder=OUT/'decontamination_cache';folder.mkdir(exist_ok=True)
    path=folder/(key+'.json')
    if path.exists():return json.loads(path.read_text())
    counts=Counter(seq);hits=[];aligned=0
    for target,t in normalized:
        if len(seq)<.9*len(t):continue
        if sum(min(counts[a],n) for a,n in Counter(t).items())+1e-9<.855*len(t):continue
        aligned+=1;_,identity,coverage,_,_=mapping_info(t,seq)
        if identity>=.95 and coverage>=.9:hits.append({'target':target,'identity':identity,'coverage':coverage})
    result={'key':key,'hits':hits,'aligned':aligned}
    tmp=path.with_suffix('.'+str(os.getpid())+'.tmp');tmp.write_text(json.dumps(result));os.replace(tmp,path)
    return result
