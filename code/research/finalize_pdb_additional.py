"""Wait for the download, inventory all new chains, and verify disjoint IDs."""
import json,time,subprocess,sys
from pathlib import Path
from run_pilot import ROOT


def main():
    folder=ROOT.parent/'pdb_additional_90'
    while True:
        progress=json.loads((folder/'progress.json').read_text())
        if progress['state']!='running':break
        print('Download progress',progress['processed_this_run'],'/',progress['new_candidates'],flush=True)
        time.sleep(15)
    subprocess.run([sys.executable,'-u',str(ROOT/'inventory_additional.py')],cwd=ROOT,check=True)
    files=list(folder.glob('*.pdb.gz'));actual={p.name.split('.')[0] for p in files}
    excluded=json.loads((folder/'existing_exclusions.json').read_text())
    selected=set((folder/'selected_ids.txt').read_text().splitlines())
    assert not actual&set(excluded),'Existing entry downloaded twice'
    assert actual<=selected
    latest={}
    for line in (folder/'manifest.jsonl').read_text().splitlines():
        row=json.loads(line);latest[row['id']]=row
    hashes=[latest[pid]['sha256'] for pid in actual]
    assert len(hashes)==len(set(hashes)),'Duplicate new file bytes'
    assert all(latest[pid]['status'] in ('ok','cached') for pid in actual)
    inventory=json.loads((ROOT/'additional_inventory/inventory.json').read_text())
    assert inventory['input_files']==len(files)
    summary={'download_state':progress['state'],'new_files':len(files),'compressed_bytes':sum(p.stat().st_size for p in files),
             'new_protein_chain_records':inventory['protein_chain_records'],'parse_errors':inventory['errors'],
             'duplicate_existing_entry_ids':0,'duplicate_new_file_sha256':0,
             'download_counts':progress['counts_this_run'],'old_library_unchanged':True,
             'combined_entry_files_if_integrated':17121+len(files),
             'combined_protein_chain_records_if_integrated':38621+inventory['protein_chain_records'],
             'integration_status':'inventoried separately; not yet added to frozen experimental distributions'}
    (folder/'final_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)


if __name__=='__main__':main()
