"""Typeset the rehearsal script without changing the experiment or course report."""
from pathlib import Path
import re
from build_report import escape

HERE=Path(__file__).resolve().parent
PREAMBLE=r'''\documentclass[11pt,a4paper]{article}
\usepackage[margin=23mm,headheight=15pt]{geometry}
\usepackage{fontspec,amsmath,amssymb,fancyhdr}
\setmainfont{Times New Roman}
\setmonofont[Scale=.82]{Consolas}
\usepackage[unicode,colorlinks=true,urlcolor=blue]{hyperref}
\hypersetup{pdftitle={Dataset and Experimentation Review: Oral Exam Rehearsal},pdfauthor={Ruizhe Zheng}}
\setlength{\parindent}{0pt}\setlength{\parskip}{6pt}
\setlength{\emergencystretch}{3em}
\clubpenalty=10000\widowpenalty=10000
\pagestyle{fancy}\fancyhf{}
\fancyhead[L]{\small Dataset and Experimentation Review}
\fancyhead[R]{\small Oral Exam Rehearsal}
\fancyfoot[C]{\thepage}
\title{Dataset and Experimentation Review\\\large Oral Examination Rehearsal Script}
\author{Ruizhe Zheng\\CSE 407 Structural Bioinformatics}
\date{10 November 2026}
\begin{document}\maketitle
'''

def main():
    text=(HERE/'ORAL_EXAM_SCRIPT.md').read_text(encoding='utf-8');lines=text.splitlines();out=[PREAMBLE];i=6
    while i<len(lines):
        line=lines[i].strip()
        if not line:i+=1;continue
        if line.startswith('## '):
            title=line[3:]
            if title in ['Whiteboard implementation supplement','Likely examiner questions and defensible answers','Rehearsal checkpoints']:out.append(r'\clearpage')
            out.append(r'\section*{'+escape(title)+r'}\addcontentsline{toc}{section}{'+escape(title)+'}')
        elif line.startswith('### '):out.append(r'\subsection*{'+escape(line[4:])+'}')
        elif line.startswith('[Board:'):out.append(r'{\small\itshape '+escape(line)+'}\par')
        elif line.startswith('$$'):out.append(r'\['+line.strip('$')+r'\]')
        else:out.append(escape(line)+'\par')
        i+=1
    out.append(r'\end{document}')
    (HERE/'ORAL_EXAM_SCRIPT.tex').write_text('\n\n'.join(out),encoding='utf-8')
    print('Prepared oral-exam LaTeX')

if __name__=='__main__':main()
