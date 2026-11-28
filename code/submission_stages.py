"""Portable coordinate acquisition, feature construction and original-cohort scoring."""
import hashlib
import json
import os
import shutil
import sqlite3
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from zipfile import ZipFile

import gemmi
import numpy as np
import requests

from run_pilot import ROOT
from v3_features import digest, parse
from v4_run import geometry_feature, prepare, validate
from v5_backend import engine, search
from v5_features import OUT, augment, pack, parser_key

DATA = Path(os.environ['MA_PROJECT_DATA'])
WORKERS = int(os.environ['MA_WORKERS'])
RELEASE_URL = 'https://github.com/albertcheng19/CSE407-Zheng-final/releases/download'
EVAL_FEATURES = None
ENGINES = None


def read(path):
    return json.loads(path.read_text(encoding='utf-8'))


def save(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n', encoding='utf-8')
    temporary.replace(path)


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def download_asset(session, url, path, expected):
    if path.exists() and path.stat().st_size == expected['size'] and sha(path) == expected['sha256']:
        return
    temp = path.with_suffix(path.suffix + '.tmp')
    for attempt in range(3):
        try:
            with session.get(url, stream=True, timeout=(20,90)) as response:
                response.raise_for_status()
                with temp.open('wb') as stream:
                    for chunk in response.iter_content(2**20):
                        stream.write(chunk)
            if temp.stat().st_size != expected['size'] or sha(temp) != expected['sha256']:
                raise ValueError(f'Release checksum mismatch: {path.name}')
            temp.replace(path)
            return
        except (requests.RequestException, ValueError) as error:
            print(f'Download attempt {attempt+1}/3 for {path.name}: {error}', flush=True)
    raise RuntimeError(f'Cannot download {path.name} from the frozen dataset release')


def archive_path(asset, tag):
    path = DATA/'archives'/asset['name']
    if path.exists():
        if sha(path) != asset['sha256']:
            raise ValueError(f'Local archive checksum mismatch: {path}')
        return path
    folder = ROOT/'downloads'
    folder.mkdir(exist_ok=True)
    path = folder/asset['name']
    if path.exists() and sha(path) == asset['sha256']:
        return path
    base = f'{RELEASE_URL}/{tag}'
    with requests.Session() as session:
        session.trust_env = False
        parts = asset.get('parts')
        if parts:
            for part in parts:
                download_asset(session, f'{base}/{part["name"]}', folder/part['name'], part)
            temp = path.with_suffix('.assembling')
            with temp.open('wb') as stream:
                for part in parts:
                    with (folder/part['name']).open('rb') as source:
                        shutil.copyfileobj(source, stream)
            if temp.stat().st_size != asset['size'] or sha(temp) != asset['sha256']:
                raise ValueError(f'Reassembled archive checksum mismatch: {path.name}')
            temp.replace(path)
            for part in parts:
                (folder/part['name']).unlink()
        else:
            download_asset(session, f'{base}/{path.name}', path, asset)
    return path


def coords(records):
    local = os.environ.get('MA_COORDINATE_PARENT')
    if local:
        folders = {'old30':'pdb_subset', 'addition90':'pdb_additional_90'}
        return [(Path(local)/folders[r['file'].split('/')[0]]/Path(r['file']).name, r) for r in records]
    raw = ROOT/'coordinates'
    manifest = read(DATA/'release_archives.json')
    expected = {r['file']:r for r in records}
    for asset in manifest['archives']:
        if all((raw/name).is_file() and (raw/name).stat().st_size == expected[name]['bytes'] for name in asset['files']):
            continue
        path = archive_path(asset, manifest['tag'])
        with ZipFile(path) as bundle:
            if set(bundle.namelist()) != set(asset['files']):
                raise ValueError(f'Archive membership mismatch: {path.name}')
            for name in asset['files']:
                target = raw/name
                target.parent.mkdir(parents=True, exist_ok=True)
                with bundle.open(name) as src, target.with_suffix('.part').open('wb') as dst:
                    shutil.copyfileobj(src, dst)
                target.with_suffix('.part').replace(target)
        if path.parent == ROOT/'downloads':
            path.unlink()
        print(f'Unpacked {asset["name"]}', flush=True)
    return [(raw/r['file'],r) for r in records]


def parse_job(task):
    path, spec = task
    actual = sha(path)
    if actual != spec['sha256']:
        raise ValueError(f'Coordinate checksum mismatch: {path}')
    group = spec['file'].split('/')[0]
    structure = gemmi.read_structure(str(path))
    rows = []
    for chain in parse(path):
        chain['stratum'] = group
        feature = augment(chain, structure)
        rows.append((feature['target'],feature['entry'],group,digest(feature),pack(feature)))
    return spec['file'], actual, group, rows


def write_features(tasks, expected_chains=None):
    key = parser_key()
    with sqlite3.connect(OUT/'features.sqlite') as db:
        db.execute('CREATE TABLE IF NOT EXISTS files(path TEXT PRIMARY KEY,source_sha TEXT,parser TEXT,stratum TEXT,entry TEXT)')
        db.execute('CREATE TABLE IF NOT EXISTS chains(target TEXT PRIMARY KEY,entry TEXT,stratum TEXT,feature_hash TEXT,payload BLOB)')
        cached = {r[0]:r[1:] for r in db.execute('SELECT path,source_sha,parser FROM files')}
        pending = []
        for task in tasks:
            path, spec = task
            if cached.get(spec['file']) == (spec['sha256'],key):
                if sha(path) != spec['sha256']:
                    raise ValueError(f'Coordinate checksum mismatch: {path}')
            else:
                pending.append(task)
        if pending:
            with ProcessPoolExecutor(WORKERS) as pool:
                for i, (name, actual, group, rows) in enumerate(pool.map(parse_job, pending, chunksize=12),1):
                    entry = Path(name).name.split('.')[0]
                    db.execute('DELETE FROM chains WHERE entry=? AND stratum=?',(entry,group))
                    db.executemany('INSERT INTO chains VALUES (?,?,?,?,?)', rows)
                    db.execute('INSERT OR REPLACE INTO files VALUES (?,?,?,?,?)',(name,actual,key,group,entry))
                    if i%500 == 0:
                        db.commit()
                        print(f'Parsed {i:,}/{len(pending):,} coordinate files', flush=True)
        counts = dict(db.execute('SELECT stratum,COUNT(*) FROM chains GROUP BY stratum'))
        total = sum(counts.values())
        if expected_chains is not None and total != expected_chains:
            raise ValueError(f'Expected {expected_chains} protein chain/models, got {total}')
    save(OUT/'feature_manifest.json',{'parser':key,'files':len(tasks),'chain_models':total,'counts':counts})
    print(f'Feature database contains {total:,} chain/model records',flush=True)


def original_init():
    global EVAL_FEATURES, ENGINES
    EVAL_FEATURES = read(ROOT/'pipeline_v4/evaluation_features.json')
    ENGINES = {rep:engine(rep) for rep in ('ca','cb','sc','tip','dual')}
    models = read(ROOT/'pipeline_v4/models.json')
    for rep in ('ca','dual'):
        m = next(r for r in models if r['representation']==rep)
        search(m,EVAL_FEATURES[m['source']],timeout=1000,node_budget=100)


def original_search(job):
    m, target, identifier, group, truth = job
    c = EVAL_FEATURES[target]
    result = search(m,c)
    if result['status'] == 'unresolved':
        first = result['seconds']
        result = search(m,c,timeout=30,node_budget=2_000_000)
        result['seconds'] += first
        result['retried'] = True
    validate(m,c,result)
    known = truth is not None and truth.get('indices') is not None
    correct = result['status']=='match' and result['indices']==truth['indices'] if known else None
    rep=m['representation']
    return {'key':digest([ENGINES[rep],m['model_hash'],digest(geometry_feature(c,rep))]),
            'model_hash':m['model_hash'],'motif':m['motif'],'representation':rep,
            'target':target,'identifier':identifier,'group':group,
            'operational_truth_unique':known,'operational_cognate':correct,**result}


def original():
    features=read(ROOT/'pipeline_v4/evaluation_features.json')
    expected=read(ROOT/'pipeline_v4/models.json')
    models=prepare(features)
    if models!=expected:
        raise ValueError('Recovered source coordinates do not build the frozen motif models')
    families=read(ROOT/'data/families.json')
    truth=read(ROOT/'pipeline_v4/operational_truth.json')
    targets=[]
    for family in families:
        for identifier in family['minors']:
            target=next(c['target'] for c in features.values() if c['entry'].lower()==identifier[:4].lower()
                        and c['model']==1 and (len(identifier)==4 or c['chain']==identifier[4:]))
            targets.append((identifier,target,family['major']))
    path=OUT/'evaluation_results.jsonl'
    fingerprint=digest([models,{r:engine(r) for r in ('ca','cb','sc','tip','dual')},
                        sha(ROOT/'pipeline_v4/evaluation_features.json'),sha(ROOT/'pipeline_v4/operational_truth.json'),
                        sha(ROOT/'data/families.json'),sha(Path(__file__))])
    manifest=OUT/'original_execution.json'
    if path.exists() and manifest.exists():
        old=read(manifest)
        if old['fingerprint']==fingerprint and old['sha256']==sha(path):
            print('Reusing verified original-search results from this output workspace.',flush=True)
            return
    jobs=[(m,target,identifier,'HP' if family==m['motif'] else 'NHP',truth.get(f'{m["motif"]}|{identifier}'))
          for m in models for identifier,target,family in targets]
    counts=Counter()
    tmp=path.with_suffix('.tmp')
    with ProcessPoolExecutor(min(WORKERS,10),initializer=original_init) as pool, tmp.open('w',encoding='utf-8') as stream:
        for i,r in enumerate(pool.map(original_search,jobs,chunksize=8),1):
            stream.write(json.dumps(r)+'\n')
            counts[r['status']]+=1
            if i%500 == 0:
                print(f'Original search {i:,}/{len(jobs):,}',flush=True)
    tmp.replace(path)
    save(manifest,{'fingerprint':fingerprint,'sha256':sha(path),'searches':len(jobs),'statuses':dict(counts)})
    save(OUT/'active_backend.json',{'evaluation_results_sha256':sha(path)})


def report():
    analysis=read(OUT/'extension_analysis.json')
    ca=[r for r in analysis['original_metrics'] if r['representation']=='ca']
    n=sum(r['cognate'] for r in ca)
    auc=np.mean([r['auc'] for r in ca])
    h=read(OUT/'primary_inference.json')['external_SC_CA']
    followup=read(OUT/'paper_followup.json')
    hp,nhp=(followup['matched_only_rarity'][group] for group in ('HP','NHP'))
    rank=followup['rank_order']
    redundancy=max(r['sup_finite_upper'] for r in followup['sequence_weighting'])
    result=f'''# Results alongside Chen et al. (2005)

| Experiment | Published study | This run |
|---|---|---|
| Exact correspondence | 69/73 | {n}/73 confirmed with independent operational reference labels |
| Geometry separation | Figure 2, motif-by-target LRMSD | `figures/Fig1_original_LRMSD.pdf`, CA macro-AUC {auc:.4f} |
| Geometric rarity | Figure 4, density-based p values | `figures/PaperStyle_Rarity.pdf`: {hp['0.0001_to_0.01']}/{hp['kde_evaluable']} finite homolog p values in 0.01%–1%, {nhp['above_0.10']}/{nhp['kde_evaluable']} finite other-family values above 10% |
| Reduced reference | Figure 3, 5% sampling | `sampling_summary.json` and `figures/Fig10_sampling_cdf.pdf` compare 5% and 10% |
| Redundancy | Comparison with historical nonredundant subsets | Modern exact-sequence weighting sensitivity, maximum upper CDF difference {redundancy:.4f} |
| Search efficiency | MA versus Geometric Hashing | Within-MA ET versus shuffled orders, {rank['nodes_ranked']:,} versus {rank['mean_nodes_shuffled']:,.1f} mean counted nodes (adjusted p={rank['Holm_p_values']['nodes']:.4f}). The Geometric Hashing comparison was not repeated. |

Modern extension: SC minus CA paired family mean AUC difference {h['mean_difference']:.6f}, Holm p {h['Holm_primary_p']:.6f}.
Reference calibration measures rarity of structural match scores in the stated population.
'''
    (OUT/'paper_comparison.md').write_text(result,encoding='utf-8')


def main():
    name=sys.argv[1]
    if name=='original':
        original()
    elif name=='report':
        report()
    else:
        records=read(DATA/'reference_files.json')
        if name=='features':
            write_features(coords(records),64602)
        elif name=='benchmark-features':
            small=DATA/'benchmark_coordinates'
            selected={p.name for p in small.glob('*.pdb.gz')}
            tasks=[(small/Path(r['file']).name,r) for r in records if Path(r['file']).name in selected]
            write_features(tasks)
        else:
            raise ValueError(f'Unknown stage {name}')


if __name__=='__main__':
    main()
