"""Freeze extension/calibration design and sequence clusters before scoring."""
import json,hashlib,subprocess
from pathlib import Path
from v5_features import OUT
from v4_truth import linux,DISTRO
from v3_features import digest
from run_pilot import ROOT

def main():
    plan={'reference':'all 27636 files / 64602 chain-model records, all five frozen k30 models per motif; unknown mass retained',
        'primary_extended_positive_status':['function_supported_EC','function_supported_name','broader_family_supported'],
        'strict_function_positive_sensitivity':['function_supported_EC','function_supported_name'],
        'hard_negative_status':['function_conflict'],'uncertain_status':['sequence_homolog_function_unresolved','entity_sequence_mismatch','metadata_error'],
        'primary_targets':'one annotation-first, model1-first, lexicographic entry/chain representative per unique sequence-family candidate; all candidate chains scored as reference units',
        'positive_weights':'inverse count of accepted candidate sequences within each 70%-identity,80%-both-coverage cluster, normalized within family',
        'primary_null':'motif sequence-homologs excluded, target and source entire entries excluded, remaining entries equal weight with chains equal within entry',
        'inclusive_reference_sensitivity':'all chain-models equal; no files or chains discarded',
        'primary_tests':['external motif-paired SC minus CA weighted AUC','release-date-stratum CA mean difference across motifs in entry-balanced CDF at 1.0 A'],
        'primary_multiplicity':'Holm across the two primary new extension hypotheses; report raw and adjusted p',
        'secondary_representations':['cb-ca','tip-ca','dual-ca'],'secondary_multiplicity':'Holm across three comparisons, separate from primary tests',
        'inference':'paired exact signed-rank over eligible motifs, zero/ties explicit; motif bootstrap 10000; no chain-level pseudo-replication',
        'calibration':'two entry-disjoint deterministic folds, homolog exclusion; entry-balanced empirical rank upper p, no-match p=1; unknown p intervals; 5000 entry-cluster bootstrap intervals',
        'calibration_alpha':[.01,.05,.001],'rare_tail':'empirical resolution/uncertainty reported; smoothing does not manufacture tail information',
        'date_split':'initial release <=2003-08-17 vs later, current frozen coordinates; retrospective composition contrast, not a recovered historical snapshot',
        'KDE':'Gaussian SJ-DPI supplementary finite-match conditional density; ECDF and no-match/unknown masses primary'}
    path=OUT/'analysis_plan.json'
    if path.exists():assert json.loads(path.read_text())==plan,'Create a new analysis version if protocol changes'
    else:path.write_text(json.dumps(plan,indent=2))
    rows=json.loads((OUT/'validation/extended_truth.json').read_text());sequences={r['sequence_id']:r['sequence'] for r in rows};folder=OUT/'validation/clusters';folder.mkdir(exist_ok=True)
    fasta=folder/'candidates.fasta';fasta.write_bytes(''.join('>'+k+'\n'+v+'\n' for k,v in sorted(sequences.items())).encode())
    version=subprocess.run(['wsl','-d',DISTRO,'--','mmseqs','version'],capture_output=True,text=True,check=True).stdout.strip();key=digest([hashlib.sha256(fasta.read_bytes()).hexdigest(),version,'identity.7-coverageboth.8-mode0-LF-v2'])
    manifest=folder/'manifest.json';prefix=folder/('clusters_'+key[:12]);tsv=Path(str(prefix)+'_cluster.tsv')
    if not (manifest.exists() and tsv.exists() and json.loads(manifest.read_text()).get('key')==key and json.loads(manifest.read_text()).get('sha256')==hashlib.sha256(tsv.read_bytes()).hexdigest()):
        args=['wsl','-d',DISTRO,'--','mmseqs','easy-cluster',linux(fasta),linux(prefix),linux(folder/('tmp_'+key[:12])),'--threads','4','--min-seq-id','0.7','-c','0.8','--cov-mode','0']
        with (folder/'run.log').open('wb') as f:r=subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,timeout=600)
        if r.returncode:raise RuntimeError('Candidate sequence clustering failed')
        manifest.write_text(json.dumps({'key':key,'version':version,'arguments':args,'sha256':hashlib.sha256(tsv.read_bytes()).hexdigest()},indent=2))
    groups={member.strip():rep.strip() for rep,member in (line.split('\t') for line in tsv.read_bytes().decode().replace('\r','').splitlines())};assert set(groups)==set(sequences)
    for r in rows:r['cluster']=groups[r['sequence_id']]
    (OUT/'validation/clustered_candidates.json').write_text(json.dumps(rows,indent=2));print('Candidate sequence clusters',len(set(groups.values())),'for',len(sequences),'unique sequences',flush=True)

if __name__=='__main__':main()
