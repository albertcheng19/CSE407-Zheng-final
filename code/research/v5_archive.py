"""Move superseded presentation artifacts out of the active report surface."""
from pathlib import Path
import json,hashlib,shutil,os
from run_pilot import ROOT

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    root=ROOT.resolve();archive=(root/'archive_reports/2026-11-05').resolve();archive.relative_to(root);moves=[]
    names=['NEXT_STEPS.md','PROPOSAL_AUDIT_AND_PLAN.md','study/REPORT.md','study/PAPER_REPRODUCTION.md','study/original_vs_reproduction.pdf',
        'allchains/REPORT.md','allchains/original_vs_allchains.pdf','pipeline_v3/REPORT.md','pipeline_v3/SUMMARY_ZH.md','pipeline_v4/REPORT_ZH.md','study/snapshot_2048/REPORT.md']
    readme=root/'README.md'
    if readme.exists() and 'pipeline_v5/REPORT_ZH.md' not in readme.read_text(encoding='utf-8'):names.append('README.md')
    for directory in ['study/figures','study/paper_figures','allchains/figures','pipeline_v3/figures','pipeline_v4/figures','study/snapshot_2048/figures','proposal_audit_20261105/original_pilot/figures']:
        folder=(root/directory).resolve();folder.relative_to(root)
        if folder.exists():names.extend(str(p.relative_to(root)) for p in folder.rglob('*') if p.is_file() and p.suffix.lower() in ('.png','.pdf','.svg'))
    for name in names:
        source=(root/name).resolve();source.relative_to(root);destination=(archive/name).resolve();destination.relative_to(archive)
        if not source.exists():continue
        # Move only explicitly named presentation files, never raw data or caches.
        assert source.is_file() and source.suffix.lower() in ('.md','.png','.pdf','.svg')
        expected=sha(source);destination.parent.mkdir(parents=True,exist_ok=True)
        if destination.exists():
            if sha(destination)!=expected:raise RuntimeError('Archive collision: '+str(destination))
            continue
        shutil.move(str(source),str(destination));assert sha(destination)==expected
        moves.append({'old':str(source),'new':str(destination),'sha256':expected})
    manifest=archive/'manifest.json';old=json.loads(manifest.read_text()) if manifest.exists() else [];by={r['old']:r for r in old+moves};manifest.write_text(json.dumps(list(by.values()),indent=2))
    # Preserve byte-level provenance after relocation of presentation artifacts.
    provenance=[]
    for directory,subdirs,files in os.walk(root,followlinks=False):
        # WSL tool caches can contain Linux links inaccessible to Windows.
        # Provenance relocation never needs to enter cache or reparse folders.
        subdirs[:]=[d for d in subdirs if d not in ('archive_reports','tmp','__pycache__','.git')
            and not (getattr((Path(directory)/d).lstat(),'st_file_attributes',0)&0x400)]
        provenance.extend(Path(directory)/name for name in files if 'provenance' in name and name.endswith('.json'))
    for p in provenance:
        data=json.loads(p.read_text());hashes=data.get('sha256')
        if not isinstance(hashes,dict):continue
        changed=False
        for src,r in by.items():
            if src in hashes:
                expected=hashes.pop(src)
                if expected==r['sha256']:hashes[r['new']]=expected
                else:data.setdefault('superseded_artifact_expectations',[]).append({'original_path':src,'expected_sha256':expected,'archived_present_copy':r['new'],'present_copy_sha256':r['sha256']})
                changed=True
        if changed:p.write_text(json.dumps(data,indent=2))
    print('Archived presentation files',len(moves),'without removing source data or caches',flush=True)
if __name__=='__main__':main()
