"""Typeset the English course report from its Markdown and figure files."""
import argparse
from pathlib import Path
import re,json,hashlib,shutil
import fitz

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()

def escape(text):
    tokens={}
    def protect(value):
        k=f'ZZTOKEN{len(tokens)}ZZ';tokens[k]=value;return k
    text=re.sub(r'`([^`]+)`',lambda m:protect(r'\texttt{'+escape(m[1])+r'}'),text)
    text=re.sub(r'https?://[^\s]+',lambda m:protect(r'\url{'+m[0]+r'}'),text)
    text=''.join({'\\':r'\textbackslash{}','&':r'\&','%':r'\%','$':r'\$','#':r'\#','_':r'\_\allowbreak{}','{':r'\{','}':r'\}','~':r'\textasciitilde{}','^':r'\textasciicircum{}','/':r'/\allowbreak{}'}.get(c,c) for c in text)
    for k,v in tokens.items():text=text.replace(k,v)
    return text

PREAMBLE=r'''\documentclass[11pt,a4paper]{article}
\usepackage[margin=22mm,headheight=15pt]{geometry}
\usepackage{fontspec}
\setmainfont{Times New Roman}
\setsansfont{Arial}
\setmonofont[Scale=0.80]{Consolas}
\usepackage{amsmath,amssymb,graphicx,booktabs,longtable,array,ragged2e}
\usepackage{caption,pdflscape,fancyhdr,float,placeins}
\usepackage[unicode,colorlinks=true,linkcolor=blue,urlcolor=blue]{hyperref}
\hypersetup{pdftitle={Does Side-Chain Geometry Improve Protein Motif Search?},pdfauthor={Ruizhe Zheng}}
\linespread{1.04}
\setlength{\parindent}{0pt}
\setlength{\parskip}{5pt}
\setlength{\emergencystretch}{2em}
\setlength{\tabcolsep}{4pt}
\renewcommand{\floatpagefraction}{0.65}
\renewcommand{\topfraction}{0.90}
\renewcommand{\textfraction}{0.08}
\clubpenalty=10000
\widowpenalty=10000
\renewcommand{\arraystretch}{1.17}
\captionsetup{font=small,labelfont=bf,justification=raggedright,singlelinecheck=false}
\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\small Match Augmentation: Reproduction and Extension}
\fancyhead[R]{\small Ruizhe Zheng}
\fancyfoot[C]{\thepage}
\title{\LARGE\bfseries Does Side-Chain Geometry Improve Protein Motif Search?\\[5pt]\large Reproducing and Extending Match Augmentation}
\author{Ruizhe Zheng\\Department of Computer Science and Engineering, Lehigh University\\CSE 407 Structural Bioinformatics --- Course Project Report}
\date{28 November 2026}
\begin{document}
\maketitle
\thispagestyle{empty}
'''

def table(lines,index):
    rows=[[s.strip() for s in line.strip().strip('|').split('|')] for line in lines]
    rows=[r for r in rows if not all(re.fullmatch(r':?-+:?',c) for c in r)]
    n=len(rows[0]);assert all(len(r)==n for r in rows)
    if n==2:weights=[.46,.54] if index==7 else [.24,.76]
    elif n==3:weights=[.23,.37,.40]
    elif n==4:weights=[.19,.23,.23,.35]
    elif n==5:weights=[.16,.19,.15,.29,.21]
    elif n==7:weights=[.12]+[.88/6]*6
    else:weights=[1/n]*n
    cols=''.join(r'>{\RaggedRight\arraybackslash}p{'+f'{w:.5f}'+r'\dimexpr\textwidth-'+str(2*n)+r'\tabcolsep\relax}' for w in weights)
    header=' & '.join(r'\textbf{'+escape(c)+'}' for c in rows[0])+r' \\'
    if len(rows)<=9:
        out=[r'\begin{table}[htbp]\centering\small',r'\caption{'+escape(TABLE_TITLES[index])+'}',r'\begin{tabular}{'+cols+'}',r'\toprule',header,r'\midrule']
        out+=[' & '.join(escape(c) for c in row)+r' \\' for row in rows[1:]]
        return '\n'.join(out+[r'\bottomrule',r'\end{tabular}',r'\end{table}'])
    out=[r'\begin{small}',r'\begin{longtable}{'+cols+'}',r'\caption{'+escape(TABLE_TITLES[index])+r'}\\',r'\toprule',header,r'\midrule',r'\endfirsthead',r'\toprule',header,r'\midrule',r'\endhead']
    out+=[' & '.join(escape(c) for c in row)+r' \\' for row in rows[1:]]
    return '\n'.join(out+[r'\bottomrule',r'\end{longtable}',r'\end{small}'])

TABLE_TITLES=[
'Correspondence between the proposal and the completed experiments.',
'Frozen residue representations, applied to motif and target alike.',
'Original-target correspondence and separation. Identification ranges retain unknown truth.',
'Extended main and strict-positive cohorts. Raw cognate counts are distinct from cluster-weighted family estimates.',
'Secondary extension comparisons, with a separate three-test Holm correction.',
'Prespecified failure-case families. Original and extended AUCs use different negatives.',
'Sampling accuracy and individual rarity-threshold stability.',
'Comparison with the experiments reported by Chen et al. (2005).',
'LDH/MDH assay-to-structure mapping for the quantitative endpoint.',
'Reproducibility artifacts and their evidential roles.'
]

def main(here=HERE, study=ROOT):
    lines=(here/'COURSE_REPORT.md').read_text(encoding='utf-8').splitlines();out=[PREAMBLE];i=0;table_i=0;images=[];appendix=False
    while i<len(lines) and lines[i]!='## Abstract':i+=1
    while i<len(lines):
        s=lines[i].strip()
        if not s:i+=1;continue
        if s.startswith('## Abstract'):
            out.append(r'\begin{abstract}');i+=1
            while i<len(lines) and not lines[i].startswith('!['):
                if lines[i].strip():out.append(escape(lines[i].strip()))
                i+=1
            out.append(r'\end{abstract}');continue
        if s.startswith('## '):
            title=s[3:]
            if title.startswith('Appendix A.'):
                out.append(r'\FloatBarrier\clearpage\appendix\setcounter{figure}{0}\renewcommand{\thefigure}{S\arabic{figure}}');appendix=True
            if title=='References':out.append(r'\FloatBarrier\section*{References}\addcontentsline{toc}{section}{References}')
            else:
                title=re.sub(r'^(?:\d+\.|Appendix [AB]\.)\s*','',title)
                out.append((r'\clearpage' if title=='Results' else r'\FloatBarrier')+r'\section{'+escape(title)+'}')
            i+=1;continue
        if s.startswith('### '):
            title=re.sub(r'^\d+\.\d+\.\s*','',s[4:]);out.append(r'\subsection{'+escape(title)+'}');i+=1;continue
        if s.startswith('|'):
            block=[]
            while i<len(lines) and lines[i].strip().startswith('|'):block.append(lines[i]);i+=1
            out.append(table(block,table_i));table_i+=1;continue
        if s.startswith('$$'):
            out.append(r'\['+s.strip('$')+r'\]');i+=1;continue
        m=re.fullmatch(r'!\[(.*)\]\((.*)\)',s)
        if m:
            cap,path=m.groups();src=(here/path).resolve();assert src.exists(),src
            lineage=study/'pipeline_v5/figures'/src.name
            if src.parent==here/'figures' and src.name.startswith('Fig') and lineage.exists():src=lineage
            dest=here/'figures'/src.name
            reflow=(here/'layout_manifest.json').exists() and src.parent==study/'pipeline_v5/figures'
            if src!=dest and not reflow:shutil.copy2(src,dest)
            vector=src.with_suffix('.pdf');asset=dest
            if vector.exists():
                target=dest.with_suffix('.pdf')
                if vector!=target and not reflow:shutil.copy2(vector,target)
                asset=target
            images.append({'source':str(src),'source_sha256':sha(src),'copied':str(dest),'sha256':sha(dest),'reflowed':reflow,'caption':cap,'typeset':str(asset),'typeset_sha256':sha(asset)})
            graphical=cap.startswith('Graphical abstract.')
            cap=re.sub(r'^(?:Figure S?\d+\.|Graphical abstract\.)\s*','',cap)
            # Twelve-family panels get dedicated pages at maximum readable width.
            if graphical:
                out.append(r'\begin{figure}[H]\centering\includegraphics[width=\linewidth]{figures/'+asset.name+r'}\caption*{\textbf{Graphical abstract.} '+escape(cap)+r'}\end{figure}\clearpage')
            else:
                with fitz.open(vector) if vector.exists() else __import__('contextlib').nullcontext(None) as doc:
                    ratio=doc[0].rect.width/doc[0].rect.height if doc else 2.
                dedicated=asset.stem in {'Fig1_original_LRMSD','Fig3_reference_CDF','Fig4_original_pvalues','Fig4b_original_HP_NHP_pvalues','Fig4c_original_KDE','Fig6_extended_cognate','Fig7_release_date_CDF','Fig8_release_date_pvalues','Fig9_calibration'}
                if dedicated:
                    out.append(r'\begin{figure}[p]\centering\includegraphics[width=\linewidth,height=0.76\textheight,keepaspectratio]{figures/'+asset.name+r'}\caption{'+escape(cap)+r'}\end{figure}')
                else:
                    out.append(r'\begin{figure}[htbp]\centering\includegraphics[width=\linewidth,height=0.60\textheight,keepaspectratio]{figures/'+asset.name+r'}\caption{'+escape(cap)+r'}\end{figure}')
            i+=1;continue
        if re.match(r'^\[\d+\]',s):out.append(r'\begingroup\small\noindent '+escape(s)+r'\par\endgroup')
        else:out.append(escape(s)+'\n')
        i+=1
    assert table_i==len(TABLE_TITLES),(table_i,len(TABLE_TITLES))
    out.append(r'\end{document}');(here/'COURSE_REPORT.tex').write_text('\n\n'.join(out),encoding='utf-8')
    (here/'figure_manifest.json').write_text(json.dumps(images,indent=2),encoding='utf-8')
    print('Prepared',len(images),'figures and',table_i,'tables')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report-dir',type=Path,default=HERE)
    parser.add_argument('--study-dir',type=Path,default=ROOT)
    args=parser.parse_args()
    main(args.report_dir.resolve(),args.study_dir.resolve())
