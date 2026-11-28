"""Compose presentation assets from the paper and a completed project run."""
import argparse
import shutil
from pathlib import Path

import fitz
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parents[2]
ASSETS=Path(__file__).with_name('assets')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work',type=Path,help='Parent of pipeline_v5, for example outputs/quick')
    results=parser.parse_args().work/'pipeline_v5'
    ASSETS.mkdir(exist_ok=True)
    with fitz.open(ROOT/'OriginalPaper.pdf') as paper:
        crops={2:(7,(136,148,468,337)),3:(9,(222,398,454,521)),4:(10,(139,396,467,550))}
        for figure,(page,box) in crops.items():
            paper[page].get_pixmap(matrix=fitz.Matrix(3,3),clip=fitz.Rect(box)).save(
                ASSETS/f'original-figure{figure}.png')
    for source,destination in [('PaperStyle_LRMSD','current-figure2'),('PaperStyle_Rarity','current-figure4')]:
        shutil.copy2(results/'figures'/f'{source}.pdf',ASSETS/f'{destination}.pdf')
    for name in ['Fig2_AUC','Fig5_candidate_validation','Fig10_sampling_cdf']:
        shutil.copy2(results/'figures'/f'{name}.pdf',ASSETS/f'{name}.pdf')
    with np.load(results/'sampling/3lzt_ca.npz') as samples:
        fig,ax=plt.subplots(figsize=(5.0,2.9),layout='constrained')
        ax.fill_between(samples['refit_density_grid'],samples['refit_density_low_5'],
                        samples['refit_density_high_5'],color='#83c9c2',alpha=.55,label='5% draws, central 95%')
        ax.plot(samples['density_grid'],samples['finite_conditional_density'],color='#153149',lw=1.8,
                label='Full eligible reference')
        ax.set(xlabel='LRMSD (Å)',ylabel='Finite-match density',xlim=(0,3),ylim=(0,None))
        ax.spines[['top','right']].set_visible(False)
        ax.legend(loc='upper left',frameon=False,fontsize=8)
        fig.savefig(ASSETS/'current-figure3.pdf')
        plt.close(fig)


if __name__=='__main__':
    main()
