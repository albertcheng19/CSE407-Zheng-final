"""Chain-complete backgrounds, entry-cluster sampling, and paper-style plots."""
import json,sqlite3,csv,shutil
from collections import Counter
import numpy as np
from scipy import ndimage
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import fitz
from analyze_study import kde_model
from allchain_inventory import OUT
from run_pilot import ROOT


def main():
    db=sqlite3.connect(OUT/'chains.sqlite')
    inventory=json.loads((OUT/'inventory.json').read_text())
    progress=json.loads((OUT/'progress.json').read_text())
    assert progress['state']=='complete'
    n=inventory['protein_chain_records'];assert db.execute('SELECT COUNT(*) FROM results').fetchone()[0]==n*12
    motifs=json.loads((OUT/'motifs.json').read_text())
    chain_info=db.execute('SELECT target,entry,n FROM chains ORDER BY target').fetchall()
    entry_ids=sorted({r[1] for r in chain_info});entry_map={e:i for i,e in enumerate(entry_ids)}
    chain_entry={r[0]:entry_map[r[1]] for r in chain_info}
    E=len(entry_ids);grid=np.linspace(0,3,121);density_grid=np.linspace(0,3,241);edges=np.linspace(0,3,242)
    rng=np.random.default_rng(20261105);metrics=[];curves={};density_curves={};pvalues=[]
    original=[json.loads(s) for s in (ROOT/'study/searches.jsonl').read_text().splitlines()]
    summary_by_motif={}
    for m in motifs:
        mid=m['id'];rs=db.execute('SELECT target,status,lrmsd,homolog,retried FROM results WHERE motif=? ORDER BY target',(mid,)).fetchall()
        statuses=Counter(r[1] for r in rs);assert len(rs)==n
        unknown=sum(v for k,v in statuses.items() if k not in ('match','no_match'))
        finite=np.array([r[2] for r in rs if r[1]=='match']);cdf=np.searchsorted(np.sort(finite),grid,side='right')/n
        nonhom=[r for r in rs if not r[3]];nf=np.array([r[2] for r in nonhom if r[1]=='match'])
        cdf_nonhom=np.searchsorted(np.sort(nf),grid,side='right')/len(nonhom)
        values=np.array([r[2] if r[1]=='match' else 3.1 for r in rs])
        _,bw=kde_model(values,grid)
        entry_sizes=np.zeros(E);entry_hist=np.zeros((E,len(edges)-1));entry_cdf_counts=np.zeros((E,len(grid)))
        for r in rs:
            e=chain_entry[r[0]];entry_sizes[e]+=1
            if r[1]=='match':
                j=min(len(edges)-2,int(r[2]/3*(len(edges)-1)));entry_hist[e,j]+=1
                entry_cdf_counts[e]+=grid>=r[2]
        records=[]
        for fraction in (.05,.10):
            size=max(1,round(E*fraction));curves_sample=[];densities=[];errors=[];finite_counts=[]
            # Fixed full-reference ISJ bandwidth isolates sampling variation.
            # Keep clustering: select PDB entries, retain ALL chains in each draw.
            for _ in range(5000):
                selected=rng.choice(E,size,replace=False);total=entry_sizes[selected].sum()
                sampled=entry_cdf_counts[selected].sum(0)/total
                curves_sample.append(sampled);errors.append(float(np.max(np.abs(sampled-cdf))))
                if mid=='3lzt' and bw:
                    h=entry_hist[selected].sum(0);finite_counts.append(int(h.sum()))
                    if h.sum()>=2:
                        d=ndimage.gaussian_filter1d(h.astype(float),max(bw/(edges[1]-edges[0]),.01),mode='constant',truncate=5.)
                        area=np.trapezoid(d,density_grid)
                        if area>0:densities.append(d/area)
            low,high=np.quantile(curves_sample,[.025,.975],axis=0)
            row={'fraction_entries':fraction,'entries_per_draw':size,'replicates':5000,
                 'cdf_grid_sup_error_q95':float(np.quantile(errors,.95)),
                 'adequate_delta_0_10':bool(np.quantile(errors,.95)<=.1),
                 'band':'pointwise 95%, finite-population entry-cluster subsampling; not simultaneous'}
            if mid=='3lzt' and densities:
                dl,dh=np.quantile(densities,[.025,.975],axis=0)
                h=entry_hist.sum(0);d=ndimage.gaussian_filter1d(h,bw/(edges[1]-edges[0]),mode='constant',truncate=5.)
                d/=np.trapezoid(d,density_grid)
                density_curves[fraction]={'low':dl,'high':dh,'density':d}
                row.update(finite_count_mean=float(np.mean(finite_counts)),under10_finite_rate=float(np.mean(np.array(finite_counts)<10)),
                           density_usable_replicates=len(densities),density_method='binned Gaussian KDE, fixed full-chain ISJ, [0,3] renormalization')
            records.append(row)
            if fraction==.05:curves[mid]={'cdf':cdf,'secondary':cdf_nonhom,'low':low,'high':high}
        metric={'motif':mid,'all_chains':n,'statuses':dict(statuses),'unknown':unknown,'finite_matches':len(finite),
                'homolog_flagged':sum(r[3] for r in rs),'nonhomolog_chains':len(nonhom),'nonhomolog_finite_matches':len(nf),
                'retried':sum(r[4] for r in rs),'full_reference_ISJ_bandwidth':bw,
                'raw_vs_nonhomolog_CDF_grid_sup_distance':float(np.max(np.abs(cdf-cdf_nonhom))),'sampling':records}
        metrics.append(metric);summary_by_motif[mid]=metric
        sorted_finite=np.sort(finite);sorted_nf=np.sort(nf)
        for r in original:
            if r['motif']!=mid or r['vicinity']!=6 or r['group'] not in ('positive','negative'):continue
            if r['status']=='match':
                count=int(np.searchsorted(sorted_finite,r['lrmsd'],side='right'))
                nc=int(np.searchsorted(sorted_nf,r['lrmsd'],side='right'))
                lower=(1+count)/(n+1);upper=(1+count+unknown)/(n+1);secondary=(1+nc+unknown)/(len(nonhom)+1)
            else:lower=upper=secondary=1.
            pvalues.append({'motif':mid,'target':r['target'],'group':r['group'],'status':r['status'],
                            'p_raw_lower':lower,'p_raw_upper':upper,'p_nonhomolog_upper':min(1.,secondary)})
        print('Analyzed',mid,dict(statuses),flush=True)
    report={'inventory':inventory,'progress':progress,'reference_unit':'every deposited protein chain in every model; no deduplication',
            'sampling_unit':'PDB entry, all chains/models retained together','motifs':metrics,
            'positive_target_matching':'unchanged frozen 12 motifs x 73 original targets; see study/cognate_diagnostics.json',
            'HP_p_upper_le_0_01':float(np.mean([r['p_raw_upper']<=.01 for r in pvalues if r['group']=='positive'])),
            'NHP_p_upper_gt_0_1':float(np.mean([r['p_raw_upper']>.1 for r in pvalues if r['group']=='negative']))}
    (OUT/'analysis.json').write_text(json.dumps(report,indent=2))
    with (OUT/'pvalues.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(pvalues[0]));w.writeheader();w.writerows(pvalues)
    figs=OUT/'figures';figs.mkdir(exist_ok=True)
    plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    def save(fig,name):
        fig.savefig(figs/(name+'.pdf'),bbox_inches='tight');fig.savefig(figs/(name+'.png'),dpi=220,bbox_inches='tight');plt.close(fig)
    for name in ('Fig1_families','Fig2_LRMSD'):
        for ext in ('.pdf','.png'):shutil.copy2(ROOT/'study/paper_figures'/(name+ext),figs/(name+ext))
    fig,axes=plt.subplots(3,4,figsize=(12,8),sharex=True)
    for ax,m in zip(axes.flat,motifs):
        c=curves[m['id']];ax.fill_between(grid,c['low'],c['high'],color='#56B4E9',alpha=.3)
        ax.plot(grid,c['cdf'],color='#0072B2',label='All chains')
        ax.plot(grid,c['secondary'],color='#D55E00',ls='--',label='Homolog-flagged chains removed')
        ax.set_title(m['id'])
    axes.flat[0].legend(fontsize=6);fig.supxlabel('LRMSD (Å)');fig.supylabel('Unconditional match CDF; 5% entry-cluster sampling band')
    fig.tight_layout();save(fig,'all_chain_reference_CDF')
    fig,axes=plt.subplots(1,2,figsize=(10,4),sharey=True)
    for ax,fraction in zip(axes,[.05,.1]):
        d=density_curves.get(fraction)
        if d:
            ax.fill_between(density_grid,d['low'],d['high'],color='#56B4E9',alpha=.3)
            ax.plot(density_grid,d['density'],color='black')
        ax.set_title(f'3lzt: {fraction:.0%} entry-cluster samples');ax.set_xlabel('LRMSD (Å)')
    axes[0].set_ylabel('Conditional finite-match density (Å⁻¹)')
    fig.suptitle('Figure 3: all-chain reference; 5,000 draws; fixed full-reference ISJ bandwidth')
    fig.tight_layout();save(fig,'Fig3_allchain_density')
    order=[m['id'] for m in motifs];fig,axes=plt.subplots(2,1,figsize=(11,7),sharex=True)
    for i,mid in enumerate(order):
        for r in pvalues:
            if r['motif']!=mid:continue
            color='#0072B2' if r['group']=='positive' else '#D55E00';offset=-.1 if r['group']=='positive' else .1
            axes[0].plot(i+offset,r['p_raw_upper'],'_',color=color,alpha=.65)
            axes[1].plot(i+offset,r['p_nonhomolog_upper'],'_',color=color,alpha=.65)
    for ax,title in zip(axes,['All protein chains (primary)','Homolog-filtered chains (secondary)']):
        ax.set_yscale('log');ax.set_ylim(1e-5,1.2);ax.set_ylabel('Empirical p upper bound');ax.set_title(title)
        ax.axhline(.01,color='gray',ls=':');ax.axhline(.1,color='gray',ls=':')
    axes[-1].set_xticks(range(12),order,rotation=45);fig.tight_layout();save(fig,'Fig4_allchain_pvalues')
    text=f'''# 全文件、全蛋白链参考库

已纳入全部 **{inventory['input_files']:,}个文件、{n:,}条蛋白链记录**（所有模型）。未做链长截断或链级去重；不扩增晶体对称或生物组装中原文件未存储的副本。
共完成 **{n*12:,}项 motif–chain 任务**。状态：{progress['counts']}。
主参考分布包含全部链及同源结构；同源排除只用于次要敏感性分析，不从总库删除。
没有Cα坐标的链保留为不可计算；未解决/不可用结果不冒充no_match，p值报告保守上下界。

## 抽样和统计单位

同一个PDB条目的多条链/多个模型存在相关性。因此按条目进行5%和10%不放回抽样，每次保留该条目的所有链，重复5000次。
图带是有限总体抽样的逐点95%范围；CDF误差在121点网格上衡量，不冒充精确连续sup距离或同时置信带。
不对相关链直接套用独立连续样本KS的解析p值；小误差或“不显著”均不等于证明分布等效。
Figure 3使用固定完整参考带宽以隔离抽样变化，未包含带宽重估不确定性；旧25%面板报告中另有逐次重估版本，二者不能直接混称。
Gaussian ISJ是原始1991 SJ带宽的替代，分箱KDE是明确的数值近似；经验CDF与经验p值作为主要结果。

## 当前结果

HP中保守p≤1%的比例：{report['HP_p_upper_le_0_01']:.1%}；NHP中保守p>10%的比例：{report['NHP_p_upper_gt_0_1']:.1%}。
原文73对的精确对应仍为33/73：扩大参考库只改变背景分布和p值，不改变固定motif对固定目标的搜索结果。
原文55,305个链级结构与本轮38,621条链记录的分析单位更接近；数据库年代、构成、质量筛选和motif输入仍有差异，数量接近不能保证结论一致。

|Motif|有限匹配|不确定记录|标记同源链|5%条目抽样CDF误差95%分位|10%条目抽样CDF误差95%分位|
|---|---:|---:|---:|---:|---:|
'''
    for m in metrics:
        text+=f"|{m['motif']}|{m['finite_matches']}|{m['unknown']}|{m['homolog_flagged']}|{m['sampling'][0]['cdf_grid_sup_error_q95']:.4f}|{m['sampling'][1]['cdf_grid_sup_error_q95']:.4f}|\n"
    text+='''
## 方法实现和资料

Numba加速前，在960个真实链–motif搜索上与原NumPy实现逐项对照，状态一致，最优LRMSD差为0。该验证不等于全局最优性证明或与GH的60倍性能比较。
解析按polymer氨基酸识别，最高Cα占有率；微异质残基在同一位置保留一个构象，保留插入码和链标识。见 [Gemmi结构文档](https://gemmi.readthedocs.io/en/latest/mol.html)。
额外下载了作者博士论文供核查，文件及来源记录在additional_sources/；尚未据此恢复原始12个motif的完整ET标签和排名。

运行顺序：allchain_inventory.py → run_allchains.py → analyze_allchains.py。
数据：chains.sqlite保存全链特征及全部结果；chain_manifest.tsv为全量链清单；inventory.json、configuration.json、progress.json、analysis.json记录范围和进度。

![全链CDF](figures/all_chain_reference_CDF.png)
![Figure 3全链参考](figures/Fig3_allchain_density.png)
![Figure 4全链参考](figures/Fig4_allchain_pvalues.png)
'''
    text+='\n原文与全链新版图的交替对照见 original_vs_allchains.pdf（8页）。固定随机种子不消除数据依赖：同条目链相关性已通过条目成组抽样保留。\n'
    (OUT/'REPORT.md').write_text(text,encoding='utf-8')
    comparison=fitz.open()
    with fitz.open(ROOT/'chen-b.pdf') as source:
        for page,name in [(5,'Fig1_families'),(7,'Fig2_LRMSD'),(9,'Fig3_allchain_density'),(10,'Fig4_allchain_pvalues')]:
            comparison.insert_pdf(source,from_page=page,to_page=page)
            with fitz.open(figs/(name+'.pdf')) as new:comparison.insert_pdf(new)
    comparison.save(OUT/'original_vs_allchains.pdf');comparison.close()
    db.close();print(OUT/'REPORT.md',flush=True)


if __name__=='__main__':main()
