"""Build submission inputs from the frozen local study (maintainer only)."""
import argparse
import hashlib
import json
import os
import shutil
import sqlite3
from pathlib import Path
from zipfile import ZIP_STORED, ZipFile

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def copy(source, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, target)


def dump(path, value):
    path.write_text(json.dumps(value, indent=2) + '\n', encoding='utf-8')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('study', type=Path)
    parser.add_argument('--archives', action='store_true', help='Build the complete coordinate release shards')
    args = parser.parse_args()
    study = args.study.resolve()
    data = ROOT/'data'
    small = data/'study'
    for directory, folders, files in os.walk(study):
        folders[:] = [d for d in folders if d not in {'tmp', '__pycache__', '.git', '.pytest_cache', 'qa'}]
        for name in files:
            path = Path(directory)/name
            destination = ROOT/'code/research'/path.relative_to(study)
            if path.suffix in {'.py', '.ps1', '.tex', '.bib'} and not destination.exists():
                copy(path, destination)
    for name in ('build_pdb_subset.py', 'download_pdb_additional.py', 'resume_pdb_download.ps1'):
        copy(study.parent/name, ROOT/'code/research/acquisition'/name)
    for path in sorted((study/'data').glob('*')):
        if path.is_file():
            copy(path, small/'data'/path.name)
    names = ['pipeline_v4/models.json','pipeline_v4/protocol.json','pipeline_v4/evaluation_features.json',
             'pipeline_v4/operational_truth.json','pipeline_v4/extended/hits.tsv',
             'pipeline_v4/extended/candidates.json','pipeline_v4/sensitivity.json',
             'pipeline_v4/quality_sensitivity.json','pipeline_v4/centroid_definition.json',
             'proposal_audit_20261105/original_pilot/author_motifs.json',
             'pipeline_v5/validation/clustered_candidates.json','pipeline_v5/entry_dates.json',
             'pipeline_v5/analysis_plan.json','pipeline_v5/composition_sensitivity_plan.json']
    for name in names:
        copy(study/name, small/name)
    for folder in ('proposal_audit_20261105/sources','pipeline_v5/entry_metadata','pipeline_v5/validation'):
        for directory, folders, files in os.walk(study/folder):
            folders[:] = [d for d in folders if not d.startswith('tmp') and d != '__pycache__']
            for name in files:
                path = Path(directory)/name
                if name != 'cognate_geometry.json' and path.suffix not in {'.sqlite','.db','.py','.ps1'}:
                    copy(path, data/'evidence'/path.relative_to(study))
    # Compact datasets measured during the study, used only by the explicit quick path.
    frozen = data/'frozen_search'
    for name in ('scores.npz','chain_inventory.json','matrix_manifest.json','extended_results.json',
                 'evaluation_results.jsonl','active_backend.json','primary_inference.json','benchmark_selection.json'):
        copy(study/'pipeline_v5'/name, frozen/name)
    copy(study/'chen-b.pdf', ROOT/'OriginalPaper.pdf')
    copy(study/'course_report/COURSE_REPORT.pdf', ROOT/'report/COURSE_REPORT.pdf')
    copy(study/'course_report/COURSE_REPORT.md', ROOT/'report/COURSE_REPORT.md')
    for path in (study/'course_report/figures').glob('*.png'):
        copy(path, ROOT/'report/figures'/path.name)
    for name in ('search_query.json','run_summary.json'):
        copy(study.parent/'pdb_subset'/name,data/'evidence/acquisition/old30'/name)
    for name in ('configuration.json','final_summary.json','selection/search_query.json'):
        copy(study.parent/'pdb_additional_90'/name,data/'evidence/acquisition/addition90'/name)
    db = sqlite3.connect(study/'pipeline_v3/features.sqlite')
    files = db.execute("SELECT path,source_sha,stratum FROM files WHERE stratum!='evaluation' ORDER BY stratum,path").fetchall()
    records = []
    bundles = []
    current = []
    size = 0
    for path, expected, group in files:
        path = Path(path)
        nbytes = path.stat().st_size
        if size+nbytes>700_000_000 and current:
            bundles.append(current)
            size = 0
            current = []
        relative = f'{group}/{path.name}'
        current.append((path, relative, expected, nbytes))
        records.append({'file':relative,'sha256':expected,'bytes':nbytes})
        size += nbytes
    if current:
        bundles.append(current)
    dump(data/'reference_files.json', records)
    benchmark_ids = {row['target'].split('/')[0].upper()
                     for row in json.loads((frozen/'benchmark_selection.json').read_text())}
    for path, _, _ in files:
        path = Path(path)
        if path.name.split('.')[0].upper() in benchmark_ids:
            copy(path, data/'benchmark_coordinates'/path.name)
    if args.archives:
        archive_dir = data/'archives'
        archive_dir.mkdir(exist_ok=True)
        assets = []
        for index, members in enumerate(bundles, 1):
            filename = f'coordinates-{index:02}.zip'
            path = archive_dir/filename
            tempfile = path.with_suffix('.part')
            with ZipFile(tempfile, 'w', compression=ZIP_STORED) as bundle:
                for member, relative, digest, _ in members:
                    if sha(member) != digest:
                        raise ValueError(f'Coordinate checksum mismatch: {member}')
                    bundle.write(member, relative)
            tempfile.replace(path)
            parts = []
            with path.open('rb') as stream:
                while payload := stream.read(32 * 2**20):
                    parts.append({'name':f'{filename}.part{len(parts):02}', 'size':len(payload),
                                  'sha256':hashlib.sha256(payload).hexdigest()})
            assets.append({'name':filename,'size':path.stat().st_size,'sha256':sha(path),
                           'files':[relative for _,relative,_,_ in members], 'parts':parts})
            print(filename, len(members), path.stat().st_size, flush=True)
        dump(data/'release_archives.json', {'tag':'dataset-v1', 'archives':assets})
    print(f'Packaged {len(records)} reference files ({sum(r["bytes"] for r in records):,} bytes)', flush=True)


if __name__ == '__main__':
    main()
