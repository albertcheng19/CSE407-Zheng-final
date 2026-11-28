import sqlite3
from allchain_inventory import extract,OUT
from run_pilot import SUBSET


def test_four_chain_entry_is_not_reduced_to_first_chain():
    _,rows,report=extract(SUBSET/'10BR.pdb.gz')
    assert report['protein_chains']==4
    assert {r[4] for r in rows}=={'A','B','C','D'}
    assert len({r[0] for r in rows})==4
    for row in rows:
        assert len(row[6])==row[5]
        assert len(row[7])==24*row[5]


def test_all_chain_coverage_and_unknown_coordinates():
    db=sqlite3.connect(OUT/'chains.sqlite')
    assert db.execute('SELECT COUNT(*) FROM files').fetchone()[0]==17121
    assert db.execute('SELECT COUNT(*) FROM chains').fetchone()[0]==38621
    assert db.execute('SELECT COUNT(*) FROM results').fetchone()[0]==463452
    assert not db.execute('SELECT target FROM results GROUP BY target HAVING COUNT(*)!=12').fetchall()
    missing=[r[0] for r in db.execute('SELECT target FROM chains WHERE n=0')]
    assert len(missing)==1
    assert db.execute("SELECT COUNT(*) FROM results WHERE target=? AND status='unusable_coordinates'",(missing[0],)).fetchone()[0]==12
    db.close()
