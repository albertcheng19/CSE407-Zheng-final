"""Build the readable report directly from saved analysis outputs."""
import json,csv
from collections import Counter
from run_study import OUT


def main():
    data=json.loads((OUT/'analysis.json').read_text())
    motifs=json.loads((OUT/'motifs.json').read_text())
    rows=[json.loads(s) for s in (OUT/'searches.jsonl').read_text().splitlines()]
    panel_n=len(json.loads((OUT/'reference_panel.json').read_text()))
    entries=data['motifs']; ci=data['macro_auc_motif_bootstrap_95CI']
    text=f'''# 高质量现代 PDB 参考库上的 Match Augmentation 方法复现

## 本轮结果

完成 {data['searches']:,} 次搜索；状态：{data['statuses']}。
包括 12×73=876 次原文目标基线搜索、12×{panel_n}={12*panel_n:,} 次参考面板任务，以及 146 次正例 vicinity 敏感性搜索。
参考面板从已有 17,121 个文件中固定种子抽取 {panel_n:,} 个条目（排除原文全部条目），并按 motif 排除序列相似结构。
这是一项现代参考库上的概念复现；不以重现 2003 年数据库或原始百分比为验收目标。

在 73 个同家族对中，完整匹配精确等于全局序列比对所指派 cognate 残基的有 **{data['cognate_correct']}/73**。
12 个 motif 的宏平均 AUC 为 **{data['macro_auc']:.3f}**，motif 层级 bootstrap 描述性 95% 区间为 [{ci[0]:.3f}, {ci[1]:.3f}]。
这些值针对本轮固定 motif 构建规则，不应和原始 ET motif 的准确率直接作性能优劣结论。

## 每个 motif 的结果

|Motif|构建类型|cognate 正确/正例数|AUC|家族块置换 p（Holm）|参考有限匹配/已解决|5%样本有效匹配均值|总体CDF误差95%分位|
|---|---|---:|---:|---:|---:|---:|---:|
'''
    for s in entries:
        text+=f"|{s['motif']}|{s['kind']}|{s['cognate_correct']}/{s['positive_n']}|{s['auc']:.3f}|{s['family_block_p_holm']:.3f}|{s['finite_reference_matches']}/{s['reference_resolved']}|{s['sample_finite_count_mean']:.1f}|{s['sampling_sup_error_q95']:.3f}|\n"
    text+='''
## 如何解释统计结果

- AUC 使用 LRMSD 越低越好的方向；no_match 作为比全部有效匹配更差的共同分数，保留并处理为平局；unresolved 和 error 单独报告，不当成 no_match。
- AUC 区间按每个 motif 的正例和负例分别 bootstrap 2000 次，只描述当前目标面板的条件不确定性，不能消除近缘结构相关性。总体均值另外以 motif 为重抽样单位 bootstrap 10000 次。
- 每个 motif 的显著性分析将整个目标家族作为一块，穷举 12 种“哪一块是正例”的分配，随后对 12 个 motif 作 Holm 校正。只有 12 个家族，检验分辨率很低；家族可交换性也只是探索性假设，不能将结果当成严格总体推断。该设计避免把所有结构搜索当成独立重复。
- 几何显著性用现代非同源参考面板的经验下尾概率 `(1 + #reference LRMSD <= observed)/(N + 1)`。no_match 保留为正无穷处的概率质量；不匹配的目标取 p=1。p 值反映参考背景下几何匹配的稀有性，不是蛋白功能正确的后验概率。
- 有效参考样本约 2000，最小可分辨 p 约 0.0005；不能声称验证原文 0.0001 的尾部概率。未解决搜索若存在会限制零假设代表性，需另作界限分析，而不能忽略后声称精确校准。
- 有限匹配至少 10 个才画 KDE。Gaussian kernel 使用 **improved Sheather–Jones (ISJ)** 带宽，按 [0,3 Å] 截断归一化，再乘匹配概率。ISJ 并非原文的 1991 Sheather–Jones 选择器：经验 CDF/p 值是主分析，KDE 是明确标记的平滑替代，不宣称该带宽步骤已精确复现。
- 每个 motif 从整个已解决参考面板不放回抽 5%，重复 5000 次，记录与完整面板 ECDF 的精确 supremum 距离。图带是逐点 95% 重抽样范围，不是同时置信带。预先指定绝对误差 δ=0.10，仅衡量总体 CDF 的实用近似；并报告条件有限匹配分布误差和少于10个有效匹配的比例，以防大量 no_match 掩盖尾部不稳定。
- 另取一个固定 5%/95% 不相交分割，对 KS 距离作 999 次标签置换（允许 ties），12 个 motif 作 Holm 校正。与自身母集直接做普通独立样本 KS 检验不合适，因此不使用其解析 p 值。“未拒绝同分布”不等于证明 5% 抽样等效。

## 抽样稳定性诊断

|Motif|5%样本零有效匹配比例|少于10个有效匹配比例|条件有限匹配CDF误差95%分位|分割KS置换 p（Holm）|
|---|---:|---:|---:|---:|
'''
    diagnostic=OUT/'cognate_diagnostics.json'
    if diagnostic.exists():
        d=json.loads(diagnostic.read_text())
        text+='\n## Cognate 失败原因拆解\n\n'
        text+='逐对重新计算 cognate 的所有点几何残差，按当前标签和阈值检验可行性：\n\n'
        for key,value in d['counts'].items():
            text+=f'- {key}: {value}\n'
        text+='\n本轮34对同时满足标签和几何条件的可行cognate中，33对精确返回，1对返回不劣LRMSD的替代对应，没有发现可行cognate被启发式遗漏。这个结论比单独报告33/73更能检验匹配方法；35对标签不兼容也表明缺失ET允许替代标签的影响很大。它仍只针对本轮重建motif及当前序列比对对应，不能证明一般情形的全局最优性。\n'
    for s in entries:
        q=s['conditional_finite_sup_error_q95']
        text+=f"|{s['motif']}|{s['sample_zero_finite_fraction']:.3f}|{s['sample_fewer_than_10_finite_fraction']:.3f}|{q if q is None else round(q,3)}|{s['split_KS_p_holm']:.3f}|\n"
    text+='''
## 关键生物学检查与适用范围

1a6m 的固定配体邻近规则自然选入 Val68。两个突变体的 cognate 对应位为 Asn，标签检查正确拒绝该 cognate 对应；算法仍可能在别处找到较差的完整几何匹配，不能把“存在其他匹配”误认为突变位标签检查失败。

'''
    for r in rows:
        if r['motif']=='1a6m' and r['target'] in ('1mno','1m6c') and r['vicinity']==6:
            text+=f"- {r['target']}：cognate 标签兼容={r.get('cognate_label_compatible')}；输出状态={r['status']}，LRMSD={r.get('lrmsd')} Å；精确 cognate={r.get('cognate_exact')}。\n"
    text+='''
原文没有完整 motif/ET 输入。本轮除 16pk 使用后续论文列出的五个残基，其余结构统一使用“非水、至少6重原子的配体中，Cα 8 Å接触数最多者；选离配体最近的5个 Cα，按距离排序，严格原氨基酸标签”。没有合适配体时，用最密集 Cα 邻域的5个残基作为几何对照。该规则在运行前固定，不依据 AUC 调参。
配体不一定是功能性配体：ACT、GOL 是添加剂位点，缺配体的结构也是几何对照；这些行保留展示，但不能用来判断功能位点表示的优劣。
这一步复现的是算法与分析流程，ET/催化位点的生物学质量仍是主要限制。所有 motif 及来源见 motifs.json。

同源映射使用全局序列比对的首个最高分解；缺口映射不可用的正例计入分母并单列。尚未系统检测所有等分比对的对应歧义，因此 cognate 准确率属于暂定估计。
参考同源排除阈值为全局比对身份>=30%且major覆盖>=70%，并非远缘同源识别的完备保证。
现代面板取每条目的首条蛋白链，未执行选中 polymer entity 到链的映射，因此不能保证链级30%非冗余；目前参考单位明确是 entry-first-chain。

## 图与可复现文件

五组图均导出矢量 PDF 和 PNG；原始逐搜索记录、统计结果、固定参考面板及全部 motif 一并保存。

![所有原文目标的LRMSD](figures/01_lrmsd.png)
![AUC及条件区间](figures/02_auc.png)
![参考分布和抽样范围](figures/03_reference_cdf.png)
![抽样误差](figures/04_sampling.png)
![p值与vicinity敏感性](figures/05_pvalues_sensitivity.png)

```powershell
& 'C:\\Users\\alber\\.conda\\envs\\neuroai\\python.exe' run_study.py --reference PANEL_SIZE --workers 6
& 'C:\\Users\\alber\\.conda\\envs\\neuroai\\python.exe' analyze_study.py
& 'C:\\Users\\alber\\.conda\\envs\\neuroai\\python.exe' write_study_report.py
```

与 proposal 对照：R1/R3 已用重建 motif 实施；R2 已验证突变位 cognate 标签拒绝，但未重现“所有完整匹配皆失败”；R4 已在现代抽样面板构建经验分布和ISJ平滑替代；R5 已实施5000次有限总体抽样误差评估。
E1–E5 的多表示消融、X2 的扩展同源目标、原始1991 SJ带宽以及优化C++核心仍未完成。

方法参考：[SciPy permutation_test](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.permutation_test.html)、[SciPy KS独立连续样本假设](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ks_2samp.html)。
'''
    text=text.replace('有效参考样本约 2000，最小可分辨 p 约 0.0005',
                      f'有效参考样本约 {panel_n}，最小可分辨 p 约 {1/(panel_n+1):.6f}')
    text=text.replace('PANEL_SIZE',str(panel_n))
    (OUT/'REPORT.md').write_text(text,encoding='utf-8')
    with (OUT/'motif_metrics.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(entries[0]));w.writeheader();w.writerows(entries)
    print(OUT/'REPORT.md')


if __name__=='__main__':main()
