"""Compose presentation assets from the public paper and the frozen study."""
import shutil
import sys
from pathlib import Path

import fitz

ROOT=Path(__file__).resolve().parents[2]
ASSETS=Path(__file__).with_name('assets')
sys.path.insert(0,str(ROOT/'code'))
from comparison_plot import plot


def main():
    study=Path(sys.argv[1])
    ASSETS.mkdir(exist_ok=True)
    with fitz.open(ROOT/'OriginalPaper.pdf') as paper:
        paper[7].get_pixmap(matrix=fitz.Matrix(3,3),clip=fitz.Rect(136,148,468,337)).save(ASSETS/'original-figure2.png')
    plot(ROOT/'data/frozen_search/evaluation_results.jsonl',ASSETS/'current-figure2.pdf')
    for name in ['Fig2_AUC','Fig5_candidate_validation','Fig10_sampling_cdf']:
        shutil.copy2(study/'pipeline_v5/figures'/f'{name}.pdf',ASSETS/f'{name}.pdf')


if __name__=='__main__':
    main()
