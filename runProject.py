#!/usr/bin/env python3
"""Run the CSE 407 Match Augmentation reproduction from the repository root."""

import argparse
import importlib.metadata
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CODE = ROOT / 'code'
DATA = ROOT / 'data'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--from-frozen-scores', action='store_true',
                        help='Recompute the original searches and analyses using the published reference scores')
    parser.add_argument('--local-coordinates', type=Path,
                        help='Optional parent of the original pdb_subset and pdb_additional_90 directories')
    parser.add_argument('--workers', type=int, default=min(20, os.cpu_count() or 1))
    args = parser.parse_args()
    if args.workers < 1:
        parser.error('--workers must be positive')
    requirements = dict(line.split('==') for line in (ROOT/'requirements.txt').read_text().splitlines() if line)
    mismatched = []
    for name, version in requirements.items():
        try:
            actual = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            actual = 'missing'
        if actual != version:
            mismatched.append(f'{name} {actual} (requires {version})')
    if sys.version_info[:2] != (3, 11) or mismatched:
        parser.exit(2, 'Use Python 3.11 and install requirements.txt.\n' + '\n'.join(mismatched) + '\n')

    # 1. Copy only immutable inputs to the isolated output workspace. Paths in
    #    the original research scripts now resolve inside outputs/work.
    output = ROOT / 'outputs'
    output.mkdir(exist_ok=True)
    mode = 'quick' if args.from_frozen_scores else 'full'
    work = output / mode
    work.mkdir(exist_ok=True)
    shutil.copytree(DATA/'study', work, dirs_exist_ok=True)
    v5 = work/'pipeline_v5'
    v5.mkdir(exist_ok=True)
    env = os.environ | {'MA_PROJECT_ROOT':str(work),'MA_PROJECT_DATA':str(DATA),
                        'MA_WORKERS':str(args.workers),'PYTHONDONTWRITEBYTECODE':'1',
                        'PYTHONUTF8':'1','NUMBA_CACHE_DIR':str(work/'numba_cache'),
                        'MPLCONFIGDIR':str(work/'matplotlib_config'),
                        'PYTHONPATH':os.pathsep.join([str(CODE), str(CODE/'research')])}
    if args.local_coordinates:
        env['MA_COORDINATE_PARENT'] = str(args.local_coordinates.resolve())
    else:
        env.pop('MA_COORDINATE_PARENT', None)

    def run(path, *arguments):
        print(f'\n{path.name}', flush=True)
        subprocess.run([sys.executable, str(path), *arguments], cwd=ROOT, env=env, check=True)

    # 2. Rebuild motif coordinates and run all 4,380 original-target searches.
    #    Correspondence truth is independently frozen in data/study.
    run(CODE/'submission_stages.py', 'original')

    # 3. Default: verify exact coordinate bytes, parse every chain/model,
    #    compute all 60 x 64,602 searches, fit independently mapped sites,
    #    and extract a score matrix. Installed datasets may be reused.
    #    Quick mode explicitly starts from measured reference search records.
    if args.from_frozen_scores:
        for name in ('scores.npz','chain_inventory.json','matrix_manifest.json','extended_results.json'):
            shutil.copy2(DATA/'frozen_search'/name, v5/name)
        run(CODE/'submission_stages.py', 'benchmark-features')
    else:
        run(CODE/'submission_stages.py', 'features')
        run(CODE/'research/v5_reference.py', '--workers', str(args.workers))
        run(CODE/'research/v5_quality.py')
        run(CODE/'research/v5_cognate_geometry.py')
        run(CODE/'research/v5_matrix.py')

    # 4. Recompute original/extension comparisons, KDE, entry-disjoint p-value
    #    calibration, release-date effects, sampling, and fresh timings.
    for name in ('v5_analysis','v5_kde','v5_calibration','v5_sampling','v5_benchmark'):
        run(CODE/'research'/f'{name}.py')

    # 5. Generate the figures from these numerical results and export the
    #    paper comparison table. No pre-rendered figures are copied to outputs.
    run(CODE/'research/pipeline_v5/figures/gen_fig_results.py')
    run(CODE/'comparison_plot.py', str(v5/'evaluation_results.jsonl'), str(v5/'figures/PaperStyle_LRMSD.pdf'))
    # 6. Compare the paper's finite-match bands, exact-sequence weighting, and
    #    ranked versus shuffled CA searches. Reuse the scored reference matrix.
    run(CODE/'paper_followup.py', '--workers', str(args.workers))
    run(CODE/'submission_stages.py', 'report')
    # 7. Run the MLE and LDH/MDH follow-ups on their packaged evidence.
    # Export a standalone Chrome WebGL view from the computed MLE transfers.
    run(CODE/'mle_validation.py', '--output', str(work/'biological-validation'))
    run(CODE/'mle_viewer.py', '--output', str(work/'biological-validation'))
    run(CODE/'ldh_specificity.py', '--output', str(work/'biological-validation'))
    summary = json.loads((v5/'matrix_manifest.json').read_text(encoding='utf-8'))
    print(f'\nCompleted {mode} analysis of {summary["logical_searches"]:,} reference comparisons.')
    print(f'Results: {v5}')


if __name__ == '__main__':
    main()
