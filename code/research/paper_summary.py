"""Produce an explicit paper-claim audit and an original/new figure PDF."""
import json,hashlib,csv
from pathlib import Path
import fitz
from run_study import OUT,ROOT


def main():
    claims=json.loads((OUT/'paper_claims.json').read_text())
    analysis=json.loads((OUT/'analysis.json').read_text())
    diagnostics=json.loads((OUT/'cognate_diagnostics.json').read_text())
    sampling=claims['sampling']
    # Older in-flight runs used a misleading CPU name: `seconds` is measured
    # with perf_counter, so this is a replay of summed search wall durations.
    changed=False
    for row in sampling:
        if 'replayed_CPU_saving_median' in row:
            row['replayed_search_time_saving_median']=row.pop('replayed_CPU_saving_median')
            changed=True
    if changed:
        (OUT/'paper_claims.json').write_text(json.dumps(claims,indent=2))
        with (OUT/'paper_sampling.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(sampling[0]));w.writeheader();w.writerows(sampling)
    pbelow=claims['HP_p_below_0_01_fraction'];pabove=claims['NHP_p_above_0_1_fraction']
    n=claims['panel_n']
    text=f'''# 原论文结论与原图逐项复现：25%现代参考面板

## 本轮规模与验收口径

现有PDB子集共有17,121个结构文件；本轮固定参考面板 **{n:,}个条目，占{claims['fraction_of_subset']:.3%}**。
排除原文结构后，从可用条目按固定种子抽取，原2,048个面板为其前缀。参考面板采样比例与后续5%/10%重抽样比例是两个独立参数。
全部搜索任务 **{analysis['searches']:,}**；其中参考任务 **{claims['reference_tasks']:,}**，原文目标876次，vicinity敏感性146次。
状态：{analysis['statuses']}。

本轮保留先前冻结的motif、标签、排序和阈值，避免在看到原文结论后调参追逐相同结果。
“相同结论”需要实测支持；以下区分方向一致、部分一致、不同和未验证。图形形式相似本身不构成复现成功。

## 原论文主要结论对照

|原文结论|本轮证据|判断|
|---|---|---|
|69/73精确cognate匹配，原文写95.4%|{analysis['cognate_correct']}/73；原文69/73算术上约94.52%|未复现原准确率|
|两个V68N突变体在对应位标签不兼容|1m6c、1mno对应Asn与motif Val不兼容；仍存在其他位置的较差匹配|标签拒绝机制一致；不是完全无匹配|
|两个非cognate例来自1amk–1tpe、1f8eA–1nsbA且LRMSD更低|当前替代motif的输入不同，精确异常配对未重现|未复现指定异常案例|
|未返回比可行cognate更差的匹配|34对可行cognate：33精确，1为不劣替代，没有可行cognate遗漏|在本轮可行子集内一致|
|9/12 motifs中HP通常有更低LRMSD|{len(claims['auc_above_half'])}/12的AUC>0.5；但这不是原文视觉判断的严格等价定义|方向/数量近似，不是独立显著性证明|
|三个较差motif为1amk、1f8eA、1finA|本轮AUC：{claims['paper_exception_aucs']}|异常motif身份不同，未复现|
|5%抽样可近似全扫描分布|5000次重抽样，同时检查总体CDF误差、有限匹配密度及稀疏率|见下表；必须区分总体误差与尾部稳定性|
|KS没有显著差异|采用不相交5/95分割的KS距离置换检验，并作Holm校正；见analysis.json|即便未拒绝，也不等于证明等效|
|抽样节约约95%的CPU计算|根据perf_counter记录的逐搜索墙钟时长重放抽样总和，见下表|只检查搜索时长总和缩减；不是CPU测量或独立端到端墙钟基准|
|HP的p多数为0.01%–1%|本轮无条件经验p≤1%的HP比例为{pbelow:.1%}；经验分辨率不足以稳定验证0.01%尾部|{'仅部分方向一致' if pbelow>.5 else '未复现多数HP低p结论'}|
|NHP的p多数>10%|本轮无条件经验p>10%的NHP比例为{pabove:.1%}|{'多数方向一致' if pabove>.5 else '未复现'}；大量no_match取p=1对该比例有影响|
|MA较Geometric Hashing约快60倍|尚无独立GH实现，不能把其他MA参数设置冒充GH|未验证|
|非冗余PDB和完整PDB的分布无显著差异|现有库本身来自去冗余选取，没有匹配的原始冗余对照库|未验证|

“9/12的AUC>0.5”只有描述意义。当前每个motif只有12种家族块分配，最小原始p=1/12，经12重Holm校正不可能拒绝；检验分辨率不足，不能据此判断没有效应。

## Figure 1–4

- Figure 1：12个原文家族及73个minor结构清单。
- Figure 2：按原图的motif顺序绘制LRMSD；HP蓝色、NHP橙色。no_match另标，不删去。
- Figure 3：使用原图的3lzt示例，分别画5%和10%抽样的密度带，5000次重复。主图对每个可用子样本重新估计ISJ带宽；少于两个有限匹配或带宽估计失败的重复不画密度，并报告可用比例。该带仅描述可拟合子样本，不能隐藏稀疏或失败情况。
- Figure 4：原图的对数p值形式。上面板使用无条件背景（保留no_match质量），下面板使用有限匹配条件背景，两者回答不同问题，避免把条件化选择隐含在图中。

原文页与新图合并在 **original_vs_reproduction.pdf**，按原图页、新图页交替排列；原文页来自用户提供的chen-b.pdf，未将其数据替换为本轮数据。

## 5%与10%抽样比较

|Motif|比例|有限参考匹配|样本量|总体CDF误差95%分位|少于10个有效匹配比例|可拟合密度重复数/5000|重放搜索时长缩减中位数|
|---|---:|---:|---:|---:|---:|---:|---:|
'''
    for r in sampling:
        text+=f"|{r['motif']}|{r['fraction']:.0%}|{r['finite_n']}|{r['sample_size']}|{r['cdf_sup_error_q95']:.3f}|{r['under10_finite_rate']:.1%}|{r['density_replicates_usable']}|{r['replayed_search_time_saving_median']:.1%}|\n"
    text+='''
总体CDF的预先指定实用容差是sup误差0.10。低频匹配会使该指标较容易满足，而条件密度和极端尾部仍可能很不稳定。Figure 3不能只凭曲线外观判定成功。
全motif密度辅助图对其他motif固定完整面板ISJ带宽，用来隔离抽样变化，不能将其解释为带宽重估的总不确定性。
Gaussian kernel的ISJ带宽是对原论文1991 Sheather–Jones估计的明确替代；未宣称原带宽步骤已精确复现。

## 解释差异，而非追逐结论

当前35对标签不兼容、3对cognate几何不兼容、1对比对缺口，说明原始ET允许替代标签与motif选择仍是主要输入缺口。
扩大参考库能改善背景估计，但不会改变固定的原文正例匹配或修复错误功能位点。部分motif目前仍是几何对照或结晶添加剂位点，应继续与可信功能位点分开解释。
恢复独立序列家族与标签、可信催化位点及entity-to-chain对应，是进一步接近原始生物学结论的下一步；不能根据原文的异常motif名单反向选残基或阈值。

## 文件与复现

- 原始任务：searches.jsonl；配置：configuration.json；参考面板：reference_panel.json。
- 统计汇总：analysis.json；逐图数值：paper_pvalues.csv、paper_sampling.csv、density_bands.npz。
- 图文件：paper_figures/，均有PDF和PNG。
- 旧2,048条面板的报告与图保留在snapshot_2048/。
- 主程序：run_study.py → analyze_study.py → diagnose_cognate.py → write_study_report.py → paper_figures.py → paper_summary.py。

![Figure 2](paper_figures/Fig2_LRMSD.png)
![Figure 3](paper_figures/Fig3_density_sampling.png)
![Figure 4](paper_figures/Fig4_pvalues.png)
![5%与10%抽样诊断](paper_figures/sampling_5_vs_10.png)
'''
    (OUT/'PAPER_REPRODUCTION.md').write_text(text,encoding='utf-8')
    doc=fitz.open();source=fitz.open(ROOT/'chen-b.pdf')
    for page,name in [(5,'Fig1_families'),(7,'Fig2_LRMSD'),(9,'Fig3_density_sampling'),(10,'Fig4_pvalues')]:
        doc.insert_pdf(source,from_page=page,to_page=page)
        with fitz.open(OUT/'paper_figures'/(name+'.pdf')) as new:
            doc.insert_pdf(new)
    doc.save(OUT/'original_vs_reproduction.pdf');doc.close();source.close()
    names=['configuration.json','reference_panel.json','motifs.json','analysis.json','paper_claims.json','paper_sampling.csv','paper_pvalues.csv']
    (OUT/'provenance_sha256.json').write_text(json.dumps({name:hashlib.sha256((OUT/name).read_bytes()).hexdigest() for name in names},indent=2))
    print(OUT/'PAPER_REPRODUCTION.md')


if __name__=='__main__':main()
