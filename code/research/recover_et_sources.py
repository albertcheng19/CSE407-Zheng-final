"""Read-only public-source recovery; preserve responses and failed attempts."""
import json,ssl,certifi,urllib.request,urllib.parse,hashlib,re,time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from datetime import datetime,timezone
from run_pilot import ROOT

OUT=ROOT/'proposal_audit_20261105';OUT.mkdir(exist_ok=True)
CTX=ssl.create_default_context(cafile=certifi.where())

def get(job):
    name,url=job;path=OUT/'sources'/name;path.parent.mkdir(exist_ok=True)
    result={'name':name,'url':url,'checked_utc':datetime.now(timezone.utc).isoformat()}
    try:
        if path.exists():raw=path.read_bytes();result['cached']=True
        else:
            req=urllib.request.Request(url,headers={'User-Agent':'CourseProject-reproducibility-research/1.0'})
            with urllib.request.urlopen(req,context=CTX,timeout=22) as r:
                raw=r.read(8_000_001);result.update(http_status=r.status,final_url=r.url,content_type=r.headers.get('Content-Type'))
            if len(raw)>8_000_000:raise ValueError('Response exceeds small-source acquisition limit')
            path.write_bytes(raw)
        result.update(path=str(path),bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())
        if name.endswith('.html'):
            content=raw.decode('utf-8',errors='replace')
            result['links']=[{'url':urllib.parse.urljoin(url,u),'text':re.sub('<[^>]*>','',t).strip()[:120]} for u,t in re.findall(r'href=["\']([^"\']+)["\'][^>]*>(.*?)</a>',content,re.I|re.S)]
            result['forms']=re.findall(r'<form[^>]*>',content,re.I)
            result['text_excerpt']=re.sub(r'\s+',' ',re.sub('<[^>]*>',' ',content))[-2500:]
    except Exception as e:result['error']=str(e)
    return result

def main():
    original='http://www.cs.rice.edu/~brianyc/papers/PSB2005/'
    jobs=[('rice_http.html',original),('rice_https.html',original.replace('http:','https:')),
          ('lehigh_old.html','https://www.cse.lehigh.edu/~chen/papers/PSB2005/'),
          ('wayback_available.json','https://archive.org/wayback/available?'+urllib.parse.urlencode({'url':original,'timestamp':'2005'})),
          ('wayback_cdx.json','https://web.archive.org/cdx/search/cdx?'+urllib.parse.urlencode({'url':'www.cs.rice.edu/~brianyc/papers/PSB2005/*','output':'json','filter':'statuscode:200','collapse':'urlkey'})),
          ('et_home.html','https://evolution.lichtargelab.org/'),
          ('et_faq.html','https://evolution.lichtargelab.org/faq/'),
          ('et_code.html','https://evolution.lichtargelab.org/ETcode/'),
          ('evotrace_tree.json','https://api.github.com/repos/LichtargeLab/EvoTrace/git/trees/master?recursive=1'),
          ('et_2010_fulltext.xml','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC2974822/fullTextXML'),
          ('uet_fulltext.xml','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4702906/fullTextXML')]
    models=json.loads((ROOT/'pipeline_v3/models.json').read_text())
    for m in models:
        if m['config']!='legacy_CA':continue
        pid=m['motif'][:4];chain=m['source'].split(':')[-1]
        jobs.append((pid+'_uet_availability.html','https://evolution.lichtargelab.org/cgi-bin/test_checkavailable.cgi?'+urllib.parse.urlencode({'PDBID_CHAIN':pid+chain,'bttnSubmit':'Next'})))
    with ThreadPoolExecutor(5) as pool:
        records=list(pool.map(get,jobs))
    (OUT/'recovery_manifest.json').write_text(json.dumps(records,indent=2),encoding='utf-8')
    for r in records:
        print(r['name'],r.get('http_status','cached' if r.get('cached') else ''),r.get('bytes',0),r.get('error',''),flush=True)
        if r.get('links') and '_uet_' in r['name']:
            print('  result links:',[(v['text'],v['url']) for v in r['links'] if any(s in v['url'].lower() for s in ('rank','report','trace','download','result','.zip','.gz','.et'))],flush=True)

if __name__=='__main__':main()
