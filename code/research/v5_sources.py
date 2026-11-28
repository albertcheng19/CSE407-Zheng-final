"""Fail-closed raw-coordinate checksum verification, including cache-hit runs."""
import json,sqlite3,hashlib,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from v5_features import OUT
from run_pilot import ROOT

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def main():
    db=sqlite3.connect(ROOT/'pipeline_v3/features.sqlite');rows=db.execute("SELECT path,source_sha FROM files WHERE stratum!='evaluation' ORDER BY path").fetchall();start=time.time();bad=[]
    with ThreadPoolExecutor(8) as pool:
        for (path,expected),actual in zip(rows,pool.map(sha,[p for p,h in rows])):
            if actual!=expected:bad.append(path)
    result={'files':len(rows),'mismatches':bad,'elapsed_seconds':time.time()-start,'inventory_digest':hashlib.sha256(json.dumps(rows).encode()).hexdigest()}
    (OUT/'source_verification.json').write_text(json.dumps(result,indent=2));assert not bad,'Frozen coordinate bytes changed; do not reuse results for a different corpus';print(result,flush=True)

if __name__=='__main__':main()
