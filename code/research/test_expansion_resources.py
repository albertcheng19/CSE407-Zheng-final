import json
from pathlib import Path
from run_pilot import ROOT


def test_additional_candidate_ids_are_unique_and_not_already_present():
    folder=ROOT.parent/'pdb_additional_90'
    candidates=(folder/'selected_ids.txt').read_text().splitlines()
    excluded=json.loads((folder/'existing_exclusions.json').read_text())
    assert len(candidates)==len(set(candidates))
    assert not set(candidates)&set(excluded)
    assert all(len(pid)==4 and pid.isalnum() for pid in candidates)
    assert not {p.stem.split('.')[0] for p in folder.glob('*.pdb.gz')}&set(excluded)


def test_curated_uniprot_numbering_maps_to_coordinate_numbering():
    coverage=json.loads((ROOT/'additional_sources/mcsa/mapped_major_candidates.json').read_text())
    lysozyme=next(x for x in coverage if x['motif']=='3lzt')['candidate_sites']
    acid=next(x for x in lysozyme if x['uniprot_residue']==53)
    assert acid['status']=='verified_unique_mapping'
    assert acid['coordinate_residues'][0]['name']=='GLU'
    assert acid['coordinate_residues'][0]['number']==35
    assert acid['coordinate_residues'][0]['chain']=='A'


def test_curated_pilot_uses_all_covered_motifs_and_all_original_targets():
    pilot=ROOT/'mcsa_pilot'
    motifs=json.loads((pilot/'motifs.json').read_text())
    rows=[json.loads(x) for x in (pilot/'searches.jsonl').read_text().splitlines()]
    assert {m['id'] for m in motifs}=={'16pk','3lzt','1juk','1f8eA'}
    assert len(rows)==4*73
    for m in motifs:
        assert len([r for r in rows if r['motif']==m['id']])==73
        assert m['rank_rule'].endswith('NOT ET')
