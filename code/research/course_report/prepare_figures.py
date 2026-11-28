"""Reflow empirical panels for A4 pages without changing statistical content."""
from pathlib import Path
import hashlib,json

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def main():
    original=ROOT/'pipeline_v5/figures/gen_fig_results.py'
    source=original.read_text(encoding='utf-8')
    changes=[
        ("ROOT=Path(__file__).resolve().parents[2]", "ROOT=Path(__file__).resolve().parents[1]"),
        ("F=OUT/'figures'", "F=ROOT/'course_report/figures'"),
        ("(OUT/'current_metrics.csv')", "(F.parent/'current_metrics.csv')"),
        ('plt.subplots(3,4,figsize=(12,8)', 'plt.subplots(4,3,figsize=(9,10.5)'),
        ('plt.subplots(1,2,figsize=(12,4)', 'plt.subplots(2,1,figsize=(8,7)'),
        ('figsize=(10,6)', 'figsize=(8,6)'),
        ("if title:fig.suptitle(title,fontsize=12)", "if title:fig.suptitle(__import__('textwrap').fill(title,88),fontsize=11)"),
        ("rect=(0,0,1,.96)", "rect=(0,0,1,.93)"),
    ]
    for old,new in changes:
        assert old in source,old
        source=source.replace(old,new)
    (HERE/'gen_report_figures.py').write_text(source,encoding='utf-8')
    exec(compile(source,str(HERE/'gen_report_figures.py'),'exec'),{'__name__':'__main__','__file__':str(HERE/'gen_report_figures.py')})
    names=['scores.npz','extension_analysis.json','calibrated_targets.json','reference_distributions.json','kde_targets.json','calibration.json','date_analysis.json','sampling_summary.json','benchmark.json']
    data={'policy':'Only panel dimensions, arrangement, title wrapping and output directory differ; all data selection and plotting statistics are unchanged.',
        'original_generator_sha256':sha(original),'report_generator_sha256':sha(HERE/'gen_report_figures.py'),
        'substitutions':changes,'inputs':{str(ROOT/'pipeline_v5'/n):sha(ROOT/'pipeline_v5'/n) for n in names},
        'figures':{str(p):sha(p) for p in sorted((HERE/'figures').glob('*')) if p.suffix in ('.png','.pdf')}}
    (HERE/'layout_manifest.json').write_text(json.dumps(data,indent=2),encoding='utf-8')
    print('Reflowed all empirical figures; numeric content unchanged')

if __name__=='__main__':main()
