"""Download additional high-quality PDB entries, deduplicated against local data."""
import argparse,certifi,hashlib,json,os,random,sqlite3,ssl,threading,time,urllib.request
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import build_pdb_subset as base

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'pdb_additional_90'
CTX=ssl.create_default_context(cafile=certifi.where())
_urlopen=urllib.request.urlopen
def verified_open(*args,**kwargs):
    kwargs.setdefault('context',CTX)
    return _urlopen(*args,**kwargs)
base.urllib.request.urlopen=verified_open


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--max-gb',type=float,default=7.5);ap.add_argument('--workers',type=int,default=8);a=ap.parse_args()
    OUT.mkdir(exist_ok=True)
    external={}
    for directory in [ROOT/'pdb_subset',ROOT/'mycourseproject/data']:
        for pattern in ('*.pdb.gz','*.pdb','*.cif.gz','*.cif'):
            for p in directory.glob(pattern):
                pid=p.name.split('.')[0].upper()
                if len(pid)==4:external.setdefault(pid,[]).append(str(p))
    hashes={};dbpath=ROOT/'mycourseproject/allchains/chains.sqlite'
    if dbpath.exists():
        with sqlite3.connect(dbpath) as db:
            for path,report in db.execute('SELECT path,report FROM files'):
                h=json.loads(report).get('file_sha256')
                if h:hashes[h]=path
    query_dir=OUT/'selection';query_dir.mkdir(exist_ok=True)
    response=query_dir/'search_response.json'
    if response.exists():
        data=json.loads(response.read_text());selected=sorted({h['identifier'].split('_')[0].upper() for h in data['result_set']})
    else:
        print('Querying quality-matched 90% representatives...',flush=True)
        selected=base.query_ids(2.,.25,90,query_dir)
    ids=[pid for pid in selected if pid not in external]
    (OUT/'selected_ids.txt').write_text(''.join(pid+'\n' for pid in ids))
    (OUT/'existing_exclusions.json').write_text(json.dumps(external,indent=2))
    (OUT/'configuration.json').write_text(json.dumps({'resolution':2,'rfree':.25,'identity':90,'max_gb':a.max_gb,
        'workers':a.workers,'seed':20261105,'deduplication':'existing entry IDs across old PDB subset and project mmCIF; exact compressed file SHA256',
        'source':'RCSB; legacy PDB only; missing legacy format logged; all-chain integration is a later separate stage'},indent=2))
    random.Random(20261105).shuffle(ids)
    used=sum(p.stat().st_size for p in OUT.glob('*.pdb.gz'))
    budget={'used':used,'limit':a.max_gb*1e9};counts=Counter();started=time.time();lock=threading.Lock();processed=0
    def fetch(pid):
        pid,status,error=base.fetch((pid,str(OUT),budget))
        info={'id':pid,'status':status,'error':error,'url':base.FILES.format(pid)}
        if status in ('ok','cached'):
            path=OUT/(pid+'.pdb.gz');size=path.stat().st_size;h=hashlib.sha256(path.read_bytes()).hexdigest()
            with lock:
                duplicate=hashes.get(h)
                if duplicate and Path(duplicate)!=path:
                    path.unlink()
                    with base.BUDGET_LOCK:budget['used']-=size
                    info.update(status='duplicate_bytes',duplicate_of=duplicate)
                else:
                    hashes[h]=str(path);info.update(bytes=size,sha256=h)
        return info
    def summary(state):
        payload={'state':state,'pid':os.getpid(),'selected_entries_90pct':len(selected),'already_available_entries_excluded':len(set(selected)&external.keys()),
                 'new_candidates':len(ids),'processed_this_run':processed,'counts_this_run':dict(counts),
                 'bytes_on_disk':budget['used'],'max_bytes':budget['limit'],'elapsed_seconds':round(time.time()-started,1)}
        temp=OUT/'progress.tmp';temp.write_text(json.dumps(payload,indent=2));os.replace(temp,OUT/'progress.json')
        return payload
    print(json.dumps(summary('running')),flush=True)
    with ThreadPoolExecutor(a.workers) as pool,(OUT/'manifest.jsonl').open('a',encoding='utf-8',buffering=1) as log:
        for i in range(0,len(ids),a.workers*8):
            if counts['size_limit'] or budget['used']>=budget['limit']:break
            for result in pool.map(fetch,ids[i:i+a.workers*8]):
                counts[result['status']]+=1;processed+=1;log.write(json.dumps(result)+'\n')
            r=summary('running');print(f"{processed}/{len(ids)} | {budget['used']/1e9:.3f} GB | {dict(counts)}",flush=True)
    print(json.dumps(summary('size_cap' if counts['size_limit'] else 'complete'),indent=2),flush=True)


if __name__=='__main__':main()
