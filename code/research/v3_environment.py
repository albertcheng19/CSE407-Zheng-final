"""Reject cache reuse after a numerical/parser/alignment environment change."""
import json,platform,importlib.metadata
from run_pilot import ROOT


def verify_environment():
    current={'python':platform.python_version(),**{name:importlib.metadata.version(name) for name in ('numpy','scipy','gemmi','biopython','numba')}}
    path=ROOT/'pipeline_v3/environment.lock.json'
    if path.exists() and json.loads(path.read_text())!=current:
        raise RuntimeError('Pipeline cache environment differs; create a new versioned run directory before recomputing')
    if not path.exists():path.parent.mkdir(exist_ok=True);path.write_text(json.dumps(current,indent=2))
    return current
