"""Independent reviewed sequence queries, held-out decontamination and labels."""
import json,ssl,certifi,urllib.request,urllib.parse,hashlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
from Bio import SeqIO
from Bio.Align import PairwiseAligner,substitution_matrices
from io import StringIO
from run_pilot import ROOT,DATA
from v3_features import OUT,digest

QUERIES=['ec:2.7.2.3','protein_name:pseudoazurin','ec:5.3.1.1','ec:2.7.4.3','protein_name:myoglobin','protein_name:"galectin-3"','protein_name:"cyclin-dependent kinase 2"','ec:3.2.1.8','ec:3.2.1.17','ec:3.2.1.4','ec:4.1.1.48','ec:3.2.1.18']


def aligner():
    a=PairwiseAligner(mode='global',open_gap_score=-10,extend_gap_score=-.5);a.substitution_matrix=substitution_matrices.load('BLOSUM62');return a


def mapping_info(a,b,positions=None,cap=128):
    # Unknown/modified monomers keep their sequence position as X; never
    # delete a position and silently shift coordinate numbering.
    standard='ACDEFGHIKLMNPQRSTVWY'
    a=''.join(c if c in standard else 'X' for c in a)
    b=''.join(c if c in standard else 'X' for c in b)
    alns=aligner().align(a,b)
    if positions is None:
        first=alns[0];mapping={i:j for xa,xb in zip(*first.aligned) for i,j in zip(range(*xa),range(*xb))}
        identity=sum(a[i]==b[j] for i,j in mapping.items())/max(1,len(mapping))
        return mapping,identity,len(mapping)/len(a),{},None
    try:count=len(alns)
    except OverflowError:count=cap+1
    first=alns[0];mapping={i:j for xa,xb in zip(*first.aligned) for i,j in zip(range(*xa),range(*xb))}
    identity=sum(a[i]==b[j] for i,j in mapping.items())/max(1,len(mapping));coverage=len(mapping)/len(a)
    candidates={i:{mapping.get(i)} for i in positions or []}
    if count<=cap:
        for aln in alns:
            mm={i:j for xa,xb in zip(*aln.aligned) for i,j in zip(range(*xa),range(*xb))}
            for i in candidates:candidates[i].add(mm.get(i))
    else:
        for i in candidates:candidates[i].add('unexamined_optima')
    return mapping,identity,coverage,candidates,count


def fetch(job):
    mid,query=job;p=OUT/'training';p.mkdir(exist_ok=True)
    path=p/(mid+'.fasta');url='https://rest.uniprot.org/uniprotkb/search?'+urllib.parse.urlencode({'query':f'reviewed:true AND ({query})','format':'fasta','size':500,'sort':'accession asc'})
    try:
        if not path.exists():
            with urllib.request.urlopen(url,context=ssl.create_default_context(cafile=certifi.where()),timeout=60) as r:path.write_bytes(r.read())
        records=list(SeqIO.parse(StringIO(path.read_text()),'fasta'))
        return {'motif':mid,'query':query,'url':url,'fasta_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
                'records':[{'id':r.id,'sequence':str(r.seq)} for r in records],'limit':500,'selection':'deterministic accession order, not a random sample'}
    except Exception as e:return {'motif':mid,'query':query,'url':url,'records':[],'error':str(e)}


def main():
    families=json.loads((DATA/'families.json').read_text())
    with ThreadPoolExecutor(4) as pool:r=list(pool.map(fetch,[(f['major'],q) for f,q in zip(families,QUERIES)]))
    (OUT/'training_download.json').write_text(json.dumps(r,indent=2))
    print([(x['motif'],len(x['records']),x.get('error','')) for x in r],flush=True)


if __name__=='__main__':main()
