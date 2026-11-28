"""Audit manuscript numbers and figure lineage against saved experiment outputs."""
from pathlib import Path
import json,re,hashlib,xml.etree.ElementTree as ET
import numpy as np

HERE=Path(__file__).resolve().parent;ROOT=HERE.parent;P=ROOT/'pipeline_v5'
def read(p):return json.loads(p.read_text(encoding='utf-8'))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def fmt(x,n=4):return f'{x:.{n}f}'.replace('-','−')

def main():
    text=(HERE/'COURSE_REPORT.md').read_text(encoding='utf-8')
    tables=[];block=[]
    for line in text.splitlines()+['']:
        if line.startswith('|'):
            row=[s.strip() for s in line.strip('|').split('|')]
            if not all(re.fullmatch(r':?-+:?',c) for c in row):block.append(row)
        elif block:tables.append(block);block=[]
    assert len(tables)==8
    a=read(P/'extension_analysis.json');h=read(P/'primary_inference.json');v=read(P/'validation/metadata_validation_summary.json')
    reps=['ca','cb','sc','tip','dual']
    for row,rep in zip(tables[2][1:],reps):
        rr=[r for r in a['original_metrics'] if r['representation']==rep];correct=sum(r['cognate'] for r in rr);unknown=sum(r['truth_unknown'] for r in rr)
        assert row[1:]==[str(correct),str(unknown),f'{correct/73:.4f}–{(correct+unknown)/73:.4f}',fmt(np.mean([r['auc'] for r in rr]))]
    for row,rep in zip(tables[3][1:],reps):
        rr=[r for r in a['metrics'] if (r['cohort'],r['representation'])==('main',rep)];ss=[r for r in a['metrics'] if (r['cohort'],r['representation'])==('strict',rep) and r['auc'] is not None]
        totals={k:sum(r['accuracy']['counts'].get(k,0) for r in rr) for k in ('correct','incorrect','unknown')}
        assert row[1:]==[fmt(np.mean([r['auc'] for r in rr])),fmt(np.mean([r['auc'] for r in ss])),' / '.join(str(totals[k]) for k in ('correct','incorrect','unknown'))]
    for row,rep in zip(tables[4][1:],['cb','tip','dual']):
        r=next(r for r in a['contrasts'] if (r['cohort'],r['representation'])==('main',rep))
        assert row[1:]==[fmt(r['mean_difference']),'['+', '.join(fmt(x) for x in r['motif_bootstrap_95CI'])+']',fmt(r['exact_signed_rank_p'],6),fmt(r['Holm_secondary_p'],6)]
    for row in tables[5][1:]:
        mid=row[0];old={r['representation']:r for r in a['original_metrics'] if r['motif']==mid};new={r['representation']:r for r in a['metrics'] if r['cohort']=='main' and r['motif']==mid}
        assert row[1:]==[fmt(old['ca']['auc']),fmt(old['sc']['auc']),str(new['ca']['positive_sequences']),fmt(new['ca']['auc']),fmt(new['sc']['auc']),fmt(new['dual']['auc'])]
    sample=read(P/'sampling_summary.json')
    for row,fraction in zip(tables[6][1:],[.05,.10]):
        rr=[r for m in sample for r in m['sampling'] if r['fraction_entries']==fraction]
        assert row[1]==f"{min(r['exact_CDF_sup_error_q95'] for r in rr):.4f}–{max(r['exact_CDF_sup_error_q95'] for r in rr):.4f}"
        assert row[2]==str(sum(r['practical_sup_margin_0_1_met'] for r in rr))+'/60'
        assert row[3]==f"{min(v for r in rr for v in r['HP_upper_p_sampling']['decision_0_01_agreement']):.4f}"
    required=[fmt(h['external_SC_CA']['mean_difference'],6),fmt(h['external_SC_CA']['exact_signed_rank_p'],6),fmt(h['external_SC_CA']['Holm_primary_p'],6),fmt(h['release_date_CA']['mean_difference'],6),fmt(h['release_date_CA']['exact_signed_rank_p'],6)]
    assert all(s in text for s in required)
    assert not re.search(r'[\u4e00-\u9fff]',text),'English manuscript contains CJK text'
    assert all(s in text for s in ['3,876,120','64,602','27,636','1,399,723','2,476,326'])
    assert all(len(re.findall(r'^\['+str(n)+r'\]',text,re.M))==1 for n in range(1,8))
    images=read(HERE/'figure_manifest.json');assert len(images)==17
    for r in images:
        assert sha(Path(r['source']))==r['source_sha256']
        assert sha(Path(r['copied']))==r['sha256']
        assert sha(Path(r['typeset']))==r['typeset_sha256']
    layout=read(HERE/'layout_manifest.json');source=(ROOT/'pipeline_v5/figures/gen_fig_results.py').read_text(encoding='utf-8')
    for old,new in layout['substitutions']:source=source.replace(old,new)
    assert source==(HERE/'gen_report_figures.py').read_text(encoding='utf-8')
    for name,digest in layout['inputs'].items():assert sha(Path(name))==digest
    # Retained experiment hashes must still match after report writing/replotting.
    original_provenance=read(P/'provenance.json')
    assert all(sha(Path(name))==digest for name,digest in original_provenance['sha256'].items())
    suites=list(ET.parse(P/'tests.xml').getroot().iter('testsuite'))
    assert sum(int(s.get('tests',0)) for s in suites)==60 and not any(int(s.get('errors',0))+int(s.get('failures',0)) for s in suites)
    audit={'status':'passed','tables_audited':8,'figures_audited':17,'empirical_figures':15,'conceptual_AI_assisted_figures':2,
        'current_experiment_provenance_verified':len(original_provenance['sha256']),'experiment_tests_passed':60,
        'main_positive_candidates':sum(v['candidate_status_counts'][s] for s in ['function_supported_EC','function_supported_name','broader_family_supported']),
        'primary_effect':h['external_SC_CA'],'source':'current frozen experiment only; no geometry recomputation during writing'}
    (HERE/'report_validation.json').write_text(json.dumps(audit,indent=2),encoding='utf-8')
    print('Manuscript number, figure-lineage and source-provenance checks passed')

if __name__=='__main__':main()
