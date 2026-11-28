from pathlib import Path
import re,json,hashlib
from bilingual_translation import ZH
from build_report import escape,TABLE_TITLES
P=Path(__file__).resolve().parent
HEAD={2:'摘要',5:'引言',10:'与proposal的对应关系',15:'材料与方法',16:'恢复的模体与原始队列',19:'完整本地参考及坐标处理',23:'表示与匹配算法',29:'扩展候选与相关性控制',33:'参考分布与几何罕见性',40:'端点、推断与补充实验',45:'结果',46:'全量覆盖与计算验证',48:'原始目标：较强分离与数值复现边界',54:'候选核验与扩展表示消融',63:'失败机制假设未得到一致支持',68:'参考罕见性、校准与抽样',76:'发布日期组成与实践成本',81:'讨论',82:'复现内容与扩展贡献',86:'为何更多参考结构不能修复全部失败',89:'敏感性与局限',93:'结论',95:'参考文献',103:'附录A：补充复现图',111:'附录B：可复现性与证据清单'}
CAP={4:'图形摘要：输入恢复、五表示消融及三个独立评价端点。AI辅助概念图不描绘实测蛋白坐标，实证结果来自保存的计算输出。',28:'图1：几何、独立真值和参考校准分开处理。结构分数不用于选择功能注释或MSA对应。此图是AI辅助示意，实际数据流以方法与记录为准。',51:'图2：按12家族重绘原始73目标的CA LRMSD；区分同源与其他家族目标。已知无匹配仅为显示置于3.3 Å，不是实测值，也不作为有限AUC分数。',52:'图3：五表示家族配对AUC。左为原始队列，以其他家族为阴性；右为扩展注释支持阳性对非同源参考。扩展点估计使用共同已解决队列；两图阴性不同，不能视作前后提升。',57:'图4：独立候选审核及对应覆盖。功能支持、较宽家族、冲突、未定不按几何分数选择；序列与链层面的分母不同。',62:'图5：扩展主阳性各家族的cognate恢复。实色为确认的簇加权率，斜线增加未知真值/搜索质量；误差线为保守簇事件包络，不是全成样本bootstrap产生的虚假确定性。标题n为原始候选数。',71:'图6：五表示两折条目独立校准。点形区分fold，斜线为名义阈值，区间为保守条目事件包络。纵轴对称对数包含零，不替换显示下限；跨条目相关性仍有限制。',74:'图7：3lzt选定CA/SC的5%与10%条目抽样CDF带和全参考。抽样单位为条目，范围保留未知质量；表中精确误差用全部分数跳点而非绘图网格。',75:'图8：实际SJ-DPI重拟合得到的有限匹配条件密度及抽样带，不含全体无匹配质量，不应当作主要混合p分数。带条件于拟合成功。',78:'图9：按初次发布日期分组的参考CDF，两组使用当前坐标和各模型自身几何，条目等权并排除模体同源体。这是组成对照，不是2003历史坐标重建。',80:'图10：四链长层预热后交错重复三次的新鲜耗时。排除几何缓存读取；配对比比较同一次重复的同一模体—目标，不用并行全库耗时代替。',105:'图S1：原始家族清单及全部minor标识符，共73个同源对。',106:'图S2：60个模型各自主要参考CDF。有限完整匹配子CDF保留正无穷处无匹配质量，上下界保留未知质量。',107:'图S3：五表示下原始同源目标几何罕见性。每模型自身参考，排除整个目标条目；区间是未知质量识别范围而非置信区间。',108:'图S4：经验参考下原始CA同源/非同源罕见性，对应原文统计图的显著性比较作用。阈值计数为描述性，不控制多目标功能发现错误率。',109:'图S5：原始CA目标的Gaussian/SJ-DPI积分。含同源体、链等权的有限条件密度从零积分，乘全链有限质量并加未知质量；排除源/目标条目。数值零不是真实零概率。',110:'图S6：原始目标早晚发布参考p分数比较。两组均用当前坐标，参考大小也改变经验尾部下限。'}
TABLE={
12:[['Proposal项目','实现及证据范围'],['R1：对应率','12模体×73目标全部运行；70对可评分、3对未定，未数值恢复69/73。'],['R2：68位锚点','V68N按标签拒绝指定cognate，仍允许链内其他替代匹配。'],['R3：分离度','重绘原始式散点并增加家族AUC，不宣称相同的九家族分类。'],['R4：参考显著性','全本地链分布、Gaussian/SJ-DPI与罕见性图；主分析另加保留混合质量的经验分数，非原始历史库。'],['R5：抽样有效性','5%/10%各5,000次，保存精确ECDF误差、条目随机化和逐目标p稳定性。'],['E1—E2：准确与分离','五表示一致作用于两侧，精确对应和家族配对AUC独立评价。'],['E3：失败案例','两队列均研究1amk、1f8eA和1finA，未发现统一修复。'],['E4：表示显著性','60模型独立建参考与目标分数，不借用CA零分布。'],['E5：成本','四链长层、单进程交错新鲜基准；不估渐近指数或复现GH加速。'],['X1：参考漂移','当前坐标的发布日期分组及链长/分辨率标准化，替代历史坐标重建。'],['X2：扩展准确率','224候选独立核验；389链/模型全部五表示评分，主/严格队列分开。'],['X3：扩展消融','150主阳性、125严格阳性对模体特定背景，采用序列簇权重。']],
24:[['表示','冻结定义'],['CA','每残基一个观测α 碳。'],['CB','观测β 碳，Gly由N/CA/C构造虚拟β 碳。'],['SC','完整侧链重原子等权质心，含Cβ；Gly/不完整侧链回退CA。'],['Atom','固定残基类型化学代表原子，缺失回退CA并标记，非逐位点催化角色。'],['Dual','每残基CA与SC；类型一致，同一模体残基双点绑定同一目标残基，不同残基映射单射。']],
50:[['表示','确认cognate/73','真值未知','准确率识别范围','原始宏AUC']],
58:[['表示','主队列宏AUC：12家族','严格宏AUC：11家族','主队列正确/错误/未知']],
60:[['相对CA次要比较','平均ΔAUC','模体bootstrap 95%区间','精确p','三项Holm p']],
64:[['家族','原始CA AUC','原始SC AUC','扩展阳性数','扩展CA AUC','扩展SC AUC','扩展Dual AUC']],
72:[['条目比例','各模型CDF误差95百分位范围','满足未知质量0.1界模型数','最低逐HP阈值一致率']],
113:[['保存文件','报告中的作用'],['','原始计划实验与源论文。'],['','冻结60模型及恢复作者模体证据。'],['','完整60×64,602矩阵与链/模型标识。'],['','4,380项当前原始队列比较。'],['','注释证据、原生编号映射、序列簇、操作性对应。'],['','1,945项扩展链—表示结果及失败诊断。'],['','逐参考链整条目留出范围与fold校准。'],['','主/次检验、家族端点和敏感性队列。'],['','留出诊断、重复抽样和日期组成。'],['','Gaussian/SJ-DPI对照与新鲜测时。'],['','输入输出哈希、完整矩阵核验和60项测试。'],['','输入核验、缓存复用、分析测试及实证图的顺序运行脚本。']]
}
OVERVIEW='''## Experiments I completed / 我完成了哪些实验

I recovered the original motif inputs and ran all 4,380 original-cohort comparisons across five representations. I confirmed 61/73 CA cognate correspondences and measured macro-AUC 0.9082; I did not claim exact numerical recovery of the published cognate result.

我恢复原始模体输入，完成五表示共4,380项原始队列比较。CA确认61/73个对应、宏AUC为0.9082；没有将方法复现夸大为原始数值完全恢复。

I constructed and searched the full local reference: 27,636 entries, 64,602 chain/model records and 3,876,120 comparisons. Every one of the sixty models received its own reference distribution and rarity calibration.

我构建并遍历全部本地参考：27,636条目、64,602链/模型、3,876,120项比较；60个模型分别重建参考分布与罕见性校准。

I independently validated 224 extended candidates, separated 150 main positives from 73 functional conflicts and one uncertain candidate, and scored all 389 associated chains with five representations. The strict-positive sensitivity retained 125 candidates.

我独立核验224个扩展候选，将150个主阳性、73个功能冲突和1个未定分开，完成389条关联链的五表示评分，并以125个严格功能阳性作敏感性分析。

I tested the representation hypothesis using family-paired AUC, exact signed-rank tests, bootstrap intervals and Holm correction. The primary extended SC-minus-CA effect was −0.0372, with adjusted p=0.3125, providing no support for a general improvement.

我用家族配对AUC、精确符号秩、bootstrap区间与Holm校正检验表示假设。扩展SC−CA主效应为−0.0372，校正p=0.3125，未支持普遍提升。

I performed two-fold entry-disjoint calibration, 5% and 10% entry sampling with 5,000 draws per condition, actual SJ-DPI refits, release-date composition analysis and fresh 720-search runtime measurements.

我完成两折条目独立校准、5%/10%每条件5,000次抽样、实际SJ-DPI重拟合、发布日期组成分析，以及720次新鲜运行时间测量。

I added hard-negative, repeated-chain, failure-mechanism and parameter/definition sensitivity analyses. I verified sixty automated tests and complete cache reuse. These strengthen the evidence while leaving original cognate gold-standard recovery and catalytic-atom curation explicitly unfinished.

我额外完成困难阴性、多链、失败机制和参数/定义敏感性分析，验证60项测试及完整缓存复用；同时明确原始cognate金标准和催化原子人工审定仍未完成。
'''

def main():
    source=P/'COURSE_REPORT.md';blocks=source.read_text(encoding='utf-8').strip().split('\n\n');assert len(blocks)==115
    out=[];covered=[]
    for i,b in enumerate(blocks):
        if i==0:out.append(b+'\n\n'+ZH[i]);continue
        if i in HEAD:out.append(b+' / '+HEAD[i]);continue
        if i in TABLE:
            rows=[r for r in b.splitlines() if not re.fullmatch(r'\|[\-:|]+\|',r.replace(' ',''))];z=TABLE[i];new=[]
            for j,row in enumerate(rows):
                cells=row.strip('|').split('|');trans=z[j] if j<len(z) else ['']*len(cells)
                if i==113 and j>0:trans[0]=''
                assert len(cells)==len(trans),(i,j)
                new.append('|'+ '|'.join(c.strip()+(' / '+t if t else '') for c,t in zip(cells,trans))+'|')
                if j==0:new.append('|'+'|'.join(['---']*len(cells))+'|')
            out.append('\n'.join(new));continue
        if i in CAP:
            m=re.fullmatch(r'!\[(.*)\]\((.*)\)',b);assert m
            out.append('!['+m[1]+' 中文：'+CAP[i]+']('+m[2]+')');continue
        if i in ZH:out.extend([b,ZH[i]]);covered.append(i)
        elif i==36 or 96<=i<=102:out.append(b)
        else:raise ValueError(('Untranslated',i))
        if i==3:out.append(OVERVIEW)
    md='\n\n'.join(out)+'\n';(P/'COURSE_REPORT_EN_ZH.md').write_text(md,encoding='utf-8')
    tex=[r'''\documentclass[11pt,a4paper]{article}
\usepackage[margin=22mm,headheight=15pt]{geometry}
\usepackage{fontspec,xeCJK,amsmath,amssymb,graphicx,longtable,array,ragged2e,booktabs,caption,fancyhdr}
\setmainfont{Times New Roman}\setCJKmainfont{SimSun}\setmonofont[Scale=.8]{Consolas}
\usepackage[unicode,colorlinks=true,urlcolor=blue]{hyperref}
\setlength{\parindent}{0pt}\setlength{\parskip}{6pt}\setlength{\emergencystretch}{3em}
\setlength{\tabcolsep}{4pt}\renewcommand{\arraystretch}{1.15}
\pagestyle{fancy}\fancyhf{}\fancyhead[L]{\small Match Augmentation: English / 中文}\fancyfoot[C]{\thepage}
\captionsetup{font=small,labelfont=bf}
\begin{document}
'''];lines=md.splitlines();i=0;table_no=0
    while i<len(lines):
        s=lines[i].strip()
        if not s:i+=1;continue
        if s.startswith('#'):
            level=len(s)-len(s.lstrip('#'));title=s[level:].strip();tex.append(('\n\\section*{' if level<=2 else '\n\\subsection*{')+escape(title)+'}')
        elif s.startswith('|'):
            rr=[]
            while i<len(lines) and lines[i].startswith('|'):
                cells=lines[i].strip('|').split('|')
                if not all(re.fullmatch(r':?-+:?',c.strip()) for c in cells):rr.append(cells)
                i+=1
            n=len(rr[0]);widths=(([.46,.54] if table_no==7 else [.27,.73]) if n==2 else [1/n]*n);cols=''.join(r'>{\RaggedRight\arraybackslash}p{'+str(w)+r'\dimexpr\textwidth-'+str(2*n)+r'\tabcolsep\relax}' for w in widths)
            head=' & '.join(escape(c) for c in rr[0])+r'\\\midrule'
            tex.extend([r'\begingroup\footnotesize\begin{longtable}{'+cols+r'}\caption{'+escape(TABLE_TITLES[table_no])+r' / 中英文对照}\\\toprule',head,r'\endfirsthead\toprule',head,r'\endhead']);table_no+=1
            tex.extend(' & '.join(escape(c) for c in r)+r'\\' for r in rr[1:]);tex.append(r'\bottomrule\end{longtable}\endgroup');continue
        elif s.startswith('!['):
            m=re.fullmatch(r'!\[(.*)\]\((.*)\)',s);path=P/m[2];v=path.with_suffix('.pdf');asset=v if v.exists() else path
            tex.append(r'\begin{figure}[p]\centering\includegraphics[width=\linewidth,height=.70\textheight,keepaspectratio]{'+asset.relative_to(P).as_posix()+r'}\caption*{'+escape(m[1])+r'}\end{figure}')
        elif s.startswith('$$'):tex.append(r'\['+s.strip('$')+r'\]')
        else:tex.append(escape(s)+'\par')
        i+=1
    tex.append(r'\clearpage\end{document}');(P/'COURSE_REPORT_EN_ZH.tex').write_text('\n'.join(tex),encoding='utf-8')
    proof={'source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'source_blocks':len(blocks),'coverage':'Every source block retained; paragraphs, headings, tables and captions translated; original bibliographic records and equation retained.','added_section':'Experiments I completed: bilingual contribution overview; no new experiments or results claimed.'}
    (P/'bilingual_manifest.json').write_text(json.dumps(proof,indent=2),encoding='utf-8');print('Prepared complete bilingual manuscript')
if __name__=='__main__':main()
