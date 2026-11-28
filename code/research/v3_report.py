"""Generate the final Chinese review from validated, saved experimental outputs."""
import json,hashlib
from v3_features import OUT

def main():
    read=lambda n:json.loads((OUT/n).read_text())
    a=read('analysis.json');v=read('verification.json');train=read('training_audit.json')
    audit=read('all_target_decontamination.json');sampling=read('sampling_summary.json');sensitivity=read('sensitivity.json')
    assert v['status']=='passed' and not audit['near_target_leaks']
    text='''# 本轮完整流程核查与复算

已在 neuroai 环境完成：27,636 个结构文件、64,602 条蛋白链/模型记录的合并参考库；不删除同源链、不限制链长，保留全部模型。旧实验单独保留。

## 核查后实际改动

1. 结构解析：统一同一残基的 altloc，保留作者编号、插入码和规范序列位置。侧链质心包含 CB，只在完整重原子侧链可用时计算；甘氨酸及缺侧链者保留 CA 并标记。修复了评估结构 1lz3 的聚合物注释异常，并记录修复依据。
2. 输入与算法分开控制：保存旧 CA 基线；只对 4 个能独立映射 M-CSA 注释的 motif 替换位点。主要 CA/侧链对照固定同一位点、标签、顺序和搜索参数。
3. 标签训练：独立下载 reviewed UniProt 序列，按预设序列身份、覆盖和频率规则训练。最终交叉核查发现 1amk 训练集中的 P36204 与另一家族的评估结构 1vpe 高度相似；已移除，并重新训练、复算。现在排除范围覆盖全部 73 个评估对象，不只同家族。排除规则为身份≥95%、评估序列覆盖≥90%；此规则仍不等于按进化支系完全隔离。
4. 正确对应关系：基于规范序列的独立比对，检查至多 128 个最优解；缺坐标、gap 和多解明确标记。SIFTS 同 UniProt 映射验证了 10 项，未额外救回对应，也未发现冲突。几何结果不参与挑选真值。
5. 统计：按 12 个 motif 做配对精确符号秩检验、motif bootstrap 区间；两项次要对照做 Holm 校正。无匹配与缺坐标分开；参考分布另外保存条目等权、旧/新增分层、排除源/目标条目的结果。
6. 密度与抽样：采用 Sheather–Jones 1991 的 DPI 分支，非 ISJ。5%/10% 各做 5,000 次按条目成组的不放回抽样；3lzt 每次可用抽样都重新拟合带宽。区间为逐点区间，不能解释为整条曲线的同时置信带。

MA 搜索保持前三位点三角形种子、标签兼容、边长差≤2ε、前 30 个种子与逐步扩展；默认 ε=3 Å，未由原文唯一确定的 vicinity 固定为 6 Å，并单独做敏感性分析。扩展后最终检查全部点的残差<ε与一对一对应。top-k 与 vicinity 仍是启发式，已解决状态不保证整个组合空间的全局最优。

## 重新实验结果

精确对应计数要求独立真值唯一且整组残基对应完全一致。分母仍为全部 73 个同家族目标；真值不明确者另列，不能自动算作算法的生物学错误。AUC 比较全部 73 个对象在每个 motif 下的 HP/NHP 排序。

|方案|精确对应 /73|真值不可判定|宏平均 AUC|
|---|---:|---:|---:|
'''
    names={'legacy_CA':'旧 CA 基线','hybrid_CA':'4 个注释替换 + CA','hybrid_SC':'相同输入 + 侧链质心','learned_CA':'学习标签 + CA','learned_SC':'学习标签 + 侧链质心','entropy_CA':'学习标签 + 熵顺序 CA'}
    for c in names:
        r=a['macro'][c];text+=f"|{names[c]}|{r['cognate']}|{r['truth_unavailable']}|{r['mean_auc']:.4f}|\n"
    c=a['contrasts'][0];ci=c['motif_bootstrap_95CI']
    text+=f"\n主要对照：侧链−CA 的平均 ΔAUC={c['mean_auc_difference']:.4f}，95% motif-bootstrap 区间 [{ci[0]:.4f}, {ci[1]:.4f}]，精确配对符号秩 p={c['exact_signed_rank_two_sided_p']:.4f}。**不能据此宣称侧链方法有统计显著的总体提升。** 仅 4 个注释覆盖 motif 的独立敏感性分析同样未达显著。\n"
    text+='\n旧基线的 876 次评估与既有实现状态、LRMSD 完全一致，最大差值为 0。扩大 k、放宽 vicinity 或 epsilon 的 730 次敏感性搜索没有带来稳定的精确对应提升；参数不能代替正确的 motif 定义。熵顺序是探索性替代，不是 Evolutionary Trace。\n'
    text+='\n## 抽样稳定性\n\n|表示|条目比例|3lzt 可用密度拟合 /5000|CDF 网格误差的95%分位|\n|---|---:|---:|---:|\n'
    for r in sampling:
        if r['motif']!='3lzt':continue
        for s in r['sampling']:text+=f"|{r['config']}|{s['fraction_entries']:.0%}|{s.get('density_refit_usable',0)}|{s['cdf_grid_sup_q95']:.4f}|\n"
    text+='\n所有 motif 的抽样 p 值区间和 0.01 阈值判定一致率保存在 sampling_summary.json；分布在粗网格上稳定，并不保证尾部 p 值判定稳定。密度只描述成功有限匹配的条件分布，不能替代含无匹配质量的全参考 CDF。\n'
    text+=f"\n## 缓存与完整性验证\n\n- 参考库完成 {v['unique_reference_searches']:,} 项不同模型–链搜索；相同语义模型共享缓存，等价于 {v['logical_reference_searches']:,} 项逻辑对照。没有错误或预算耗尽被当成阴性；每个参考模型有 1 条零 CA 链保留为未知。\n- 结构解析复用验证：重算文件 {v['feature_cache_verification']['recomputed_files']}。评估缓存复跑：重算 {v['evaluation_cache_verification']['computed']}，命中 {v['evaluation_cache_verification']['cache_hits']}。\n- 检查全部 {v['validated_evaluation_matches']} 项成功评估的标签、一对一映射、刚体旋转、全部残差<3 Å及 LRMSD 一致性。\n- 最终训练集 {audit['retained_family_sequences']} 条家族序列记录与全部 {audit['unique_eval_chain_targets']} 个目标交叉核查，规则内近重复泄漏为 0。\n"
    text+='''
缓存不只依赖文件名：绑定原始文件 SHA256、解析规则、坐标/标签/顺序、算法版本、参数/预算、数值环境。环境变化会停止复用；错误或预算耗尽会重试。features.sqlite 保存解析特征，cache.sqlite 保存成功和已解决的无匹配结果，NPZ 保存分布及抽样结果，provenance.json 保存输入、代码和结果摘要。缓存中的运行时是历史执行耗时，不能用于宣称新的速度提升。

在项目目录运行 `reproduce_v3.ps1` 可重新生成这轮实验与报告。会复用通过校验的中间结果；不会主动重新下载或替换已冻结的数据版本。请保留 pipeline_v3 文件夹及两个 PDB 数据目录。

## 下一步最值得做的工作

1. **优先恢复原始 ET motif 的残基、替代标签、排名和人工 cognate 真值。** 当前仍有 8 个位点集沿用替代输入；已覆盖的 4 个催化注释集也不等于原始 ET motif。只扩充现代参考库无法补足这些输入。原文 69/73 的历史结论不能由当前 35–37/73 直接替代。
2. 若原始输入无法取得，独立重建真正 ET：冻结同源序列集、MSA、树及 ET 版本，预先定义位点选择，再在隔离的序列支系和新结构上验证；将其报告为方法重建。
3. 对学习标签方案重新全库校准 null，不能沿用严格标签方案的 p 值；增加同家族困难阴性并考虑功能/结构域标签误差。
4. 独立实现并验证 Geometric Hashing 基线，使用相同输入、预算和硬件测时，才能讨论原文约 60 倍速度结论。目前 Numba 加速不是该比较的替代。
5. 若后续要推广侧链优势，用更多独立家族、预注册主要指标和按家族划分的外部测试集；本轮只有 12 个选定 motif，功效与外推范围均有限。

## 资料依据与图

流程核查结合[原论文](https://www.cse.lehigh.edu/~chen/papers/2005PSB/psb2005.pdf)、[M-CSA 注释说明](https://www.ebi.ac.uk/thornton-srv/m-csa/documentation/)、[Biopython 多重最优比对说明](https://biopython.org/docs/latest/Tutorial/chapter_pairwise.html)、[SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/)及 [R 的 SJ 两种分支说明](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/bandwidth.html)。现代输入允许数值不同，但不能以挑参数或改真值来保证与原文结论相同。

![配对效应](figures/paired_representation.png)
![输入与标签对照](figures/input_and_label_effects.png)
![全库参考分布](figures/union_reference_CDF.png)
![SJ 带宽逐次重拟合的抽样区间](figures/SJ_sampling.png)
'''
    (OUT/'SUMMARY_ZH.md').write_text(text,encoding='utf-8')
    report=OUT/'REPORT.md';body=report.read_text(encoding='utf-8').split('\n## Final audit and sampling update')[0]
    body=body.replace('to any held-out positive','to any of all 73 held-out targets across every family')
    body+='\n## Final audit and sampling update\n\nFinal labels exclude near sequences to all 73 held-out targets. One cross-family near-sequence was removed and dependent experiments re-run. The original finding is preserved in decontamination_initial_finding.json; the final all_target_decontamination.json must show zero leaks. See SUMMARY_ZH.md for complete audit, limitations and reproduction instructions.\n\nNew sampling_*.npz files and SJ_sampling.pdf re-fit SJ-DPI in each usable 3lzt draw; this supersedes only the old conditional fixed-bandwidth diagnostic.\n\n![SJ resampling](figures/SJ_sampling.png)\n'
    report.write_text(body,encoding='utf-8')
    provenance=read('provenance.json')
    for name in list(provenance['sha256']):
        from pathlib import Path
        p=Path(name)
        if p.exists():provenance['sha256'][name]=hashlib.sha256(p.read_bytes()).hexdigest()
    for p in (OUT/'SUMMARY_ZH.md',report,OUT.parent/'reproduce_v3.ps1',OUT.parent/'README.md'):
        provenance['sha256'][str(p)]=hashlib.sha256(p.read_bytes()).hexdigest()
    (OUT/'provenance.json').write_text(json.dumps(provenance,indent=2));print('Saved SUMMARY_ZH.md and final audit report')

if __name__=='__main__':main()
