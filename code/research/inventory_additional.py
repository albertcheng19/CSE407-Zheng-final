"""Validate/inventory the finished addition without altering the frozen library."""
import json
import allchain_inventory as inventory
from run_pilot import ROOT


if __name__=='__main__':
    source=ROOT.parent/'pdb_additional_90'
    progress=json.loads((source/'progress.json').read_text())
    if progress['state'] not in ('complete','size_cap'):
        raise SystemExit('Download still running; inventory only a completed snapshot.')
    inventory.SUBSET=source
    inventory.OUT=ROOT/'additional_inventory'
    inventory.main()
