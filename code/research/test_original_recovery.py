"""Independent regression anchors from the recovered author supplement."""
import json
from pathlib import Path

ROOT=Path(__file__).parent
OUT=ROOT/'proposal_audit_20261105'

def test_historical_and_migrated_author_definitions_agree():
    assert (OUT/'sources/lehigh_old.html').read_bytes()==(OUT/'sources/rice_wayback_2007.html').read_bytes()
    motifs=json.loads((OUT/'original_pilot/author_motifs.json').read_text())
    assert len(motifs)==12 and sum(len(m['residues']) for m in motifs)==71
    pgk=next(m for m in motifs if m['motif']=='16pk')
    assert [(r['number'],r['rank']) for r in pgk['residues']]==[(241,1),(316,1),(342,1),(345,1),(375,4),(376,4)]

def test_original_val68_anchor_rejects_cognate_mutant_labels():
    motifs=json.loads((OUT/'original_pilot/author_motifs.json').read_text())
    m=next(m for m in motifs if m['motif']=='1a6m');site=next(r for r in m['residues'] if r['number']==68)
    assert site['label']=='V' and site['rank']==58 and set(site['allowed'])=={'V','I'}
    features=json.loads((ROOT/'pipeline_v3/evaluation_features.json').read_text())
    for pid in ('1m6c','1mno'):
        t=next(c for c in features.values() if c['entry']==pid and c['model']==1)
        residue=next(r for r in t['residues'] if r['number']==68 and r['icode']=='')
        assert residue['label']=='N' and residue['label'] not in site['allowed']
    # This says nothing about absence of a different complete match elsewhere.

def test_known_feasible_ca_correspondences_are_not_overlooked():
    summary=json.loads((OUT/'original_pilot/summary.json').read_text())
    assert summary['CA_feasible_independent_cognate_audit']['cases']>0
    assert summary['CA_feasible_independent_cognate_audit']['missed_or_worse']==[]
