"""Collect annotated active/binding sites, retaining provenance and evidence."""
import json
from concurrent.futures import ThreadPoolExecutor
from fetch_reproduction_resources import fetch,OUT


def acquire(accession):
    path=OUT/'uniprot'/(accession+'.json')
    try:
        source=fetch(f'https://rest.uniprot.org/uniprotkb/{accession}.json',path)
        data=json.loads(path.read_bytes())
        features=[f for f in data.get('features',[]) if f['type'] in ('Active site','Binding site','Metal binding','Site')]
        return {'accession':accession,'entry_type':data.get('entryType'),'sequence_length':len(data['sequence']['value']),
                'sites':features,'source':source,
                'caution':'preserve evidence codes and uncertain/ranged positions; annotations are not ET ranks or alternate labels'}
    except Exception as e:return {'accession':accession,'error':str(e)}


def main():
    metadata=json.loads((OUT/'major_metadata_manifest.json').read_text())
    ids=sorted({u for m in metadata for e in m.get('entities',[]) for u in e.get('uniprot_ids',[])})
    with ThreadPoolExecutor(4) as pool:records=list(pool.map(acquire,ids))
    by_id={r['accession']:r for r in records}
    report=[]
    for m in metadata:
        annotations=[by_id[u] for e in m.get('entities',[]) for u in e.get('uniprot_ids',[])]
        report.append({'major':m['motif'],'annotations':annotations})
        print(m['motif'],[(r['accession'],len(r.get('sites',[])),r.get('error','')) for r in annotations])
    (OUT/'uniprot_site_coverage.json').write_text(json.dumps(report,indent=2))


if __name__=='__main__':main()
