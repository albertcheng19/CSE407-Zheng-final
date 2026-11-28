"""Bulk independent entry release/quality metadata for current-coordinate drift."""
import json,sqlite3,hashlib,ssl,certifi,urllib.request,time
from concurrent.futures import ThreadPoolExecutor,as_completed
from v5_features import OUT
from run_pilot import ROOT

CTX=ssl.create_default_context(cafile=certifi.where())
def batch(ids):
    folder=OUT/'entry_metadata';folder.mkdir(exist_ok=True);name=hashlib.sha256(','.join(ids).encode()).hexdigest();path=folder/(name+'.json')
    query='{entries(entry_ids:'+json.dumps(ids)+'){rcsb_id rcsb_accession_info{initial_release_date} rcsb_entry_info{resolution_combined deposited_polymer_entity_instance_count} exptl{method}}}'
    if not path.exists():
        for attempt in range(3):
            try:
                req=urllib.request.Request('https://data.rcsb.org/graphql',data=json.dumps({'query':query}).encode(),headers={'Content-Type':'application/json','User-Agent':'CourseProject-reproducibility/1.0'})
                with urllib.request.urlopen(req,context=CTX,timeout=45) as response:raw=response.read()
                data=json.loads(raw)
                if data.get('errors') or not data.get('data',{}).get('entries'):raise ValueError(str(data.get('errors','No entries')))
                path.write_bytes(raw);break
            except Exception:
                if attempt==2:raise
                time.sleep(2+attempt)
    result=json.loads(path.read_bytes());return result['data']['entries'],{'url':'https://data.rcsb.org/graphql','query':query,'path':str(path),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}

def main():
    db=sqlite3.connect(ROOT/'pipeline_v3/features.sqlite');ids=sorted({r[0].upper() for r in db.execute("SELECT DISTINCT entry FROM chains WHERE stratum!='evaluation'")});chunks=[ids[i:i+250] for i in range(0,len(ids),250)];rows=[];sources=[]
    with ThreadPoolExecutor(3) as pool:
        futures=[pool.submit(batch,c) for c in chunks]
        for i,f in enumerate(as_completed(futures),1):
            data,source=f.result();rows.extend(x for x in data if x);sources.append(source)
            if i%20==0:print('Entry date batches',i,'/',len(chunks),flush=True)
    by={r['rcsb_id']:r for r in rows};assert set(by)==set(ids)
    (OUT/'entry_dates.json').write_text(json.dumps(by));(OUT/'entry_date_sources.json').write_text(json.dumps(sources,indent=2));print('Entry release/quality metadata',len(by),flush=True)

if __name__=='__main__':main()
