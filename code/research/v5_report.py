"""Write a clean scientific report containing current validated results only."""
import json,hashlib,xml.etree.ElementTree as ET
from collections import Counter
import numpy as np
from v5_features import OUT
from v5_matrix import REPS,save,sha,evaluation_path
from run_pilot import ROOT

NAMES={'ca':'Cα','cb':'Cβ','sc':'侧链质心','tip':'代表原子','dual':'Cα＋质心双点'}
def read(n):return json.loads((OUT/n).read_text())
def num(x,d=4):return '—' if x is None or not np.isfinite(x) else f'{x:.{d}f}'
def interval(x,d=4):return '['+', '.join(num(v,d) for v in x)+']'
def main():
    manifest=read('matrix_manifest.json');a=read('extension_analysis.json');primary=read('primary_inference.json');validation=read('validation/metadata_validation_summary.json');truth=read('validation/truth_summary.json');quality=read('quality_inventory.json');date=read('date_analysis.json');sample=read('sampling_summary.json');cal=read('calibration.json');benchmark=read('benchmark.json');run=read('reference_run.json');verify=read('source_verification.json')
    assert manifest['logical_searches']==3876120 and manifest['chains']==64602 and verify['files']==27636 and not verify['mismatches']
    assert sha(OUT/'scores.npz')==manifest['matrix_sha256'] and sha(OUT/'chain_inventory.json')==manifest['inventory_sha256'] and sha(OUT/'extended_results.json')==manifest['extended_sha256']
    testroot=ET.parse(OUT/'tests.xml').getroot();assert not any(int(s.get('failures',0))+int(s.get('errors',0)) for s in testroot.iter('testsuite'));passed=sum(int(s.get('tests',0)) for s in testroot.iter('testsuite'))
    h1=primary['external_SC_CA'];x1=primary['release_date_CA'];mids=sorted({r['motif'] for r in a['metrics']});candidates=read('validation/clustered_candidates.json');all_ext=read('extended_results.json');cdf=read('reference_distributions.json')
    states=Counter()
    for r in manifest['status_counts']:
        for s in ('match','no_match','unresolved','unusable_coordinates'):states[s]+=r.get(s,0)
    assert sum(states.values())==3876120
    full_states=dict(states)
    text='''# Match Augmentation：全链参考校准与表示消融实验

## 研究问题与实验范围

本研究检验：在保持功能位点、原作者 ET 排名与替代标签、几何容差和搜索参数一致时，加入侧链几何是否比仅使用 Cα 更能区分功能同源与背景结构。五种表示同时作用于 motif 和 target；精确 cognate 对应、几何分离度及几何罕见性分别评价。

全库坐标计算使用 **27,636 个不重复 PDB 条目文件、64,602 条蛋白链/模型记录**。每条记录都与 12 个 motif 的五种表示搜索，得到 **3,876,120 项模型–链结果**。不截断链数，不在搜索阶段按同源性、日期或结构质量删去链。参考统计另提供明确的加权与排除视图。

## 数据与固定方法

|组成|PDB 条目文件|蛋白链/模型记录|
|---|---:|---:|
|高质量子集|17,121|38,621|
|不重复补充集|10,515|25,981|
|合计|27,636|64,602|

原始采集条件为 X-ray、分辨率≤2.0 Å、R-free≤0.25；实体代表分别来自 30% 和 90% 序列分组，并优先选择高分辨率条目。两个文件集合按 PDB ID 去重；取得条目后保留其全部蛋白链/模型，因此不能把它们称为“全部链在 30%/90% 阈值下无冗余”。本次是这些现有文件的完整遍历，尚受 legacy PDB 格式可用性及采集筛选条件限制。

蛋白 polymer 链在每个坐标模型内单独保留；同一条目的多链与多模型是相关观测。保留 author residue number、insertion code、canonical 序列与缺失坐标信息；残基内采用一致的 altloc。无侧链坐标时按冻结规则回退 Cα 并统计。水、离子、核酸与游离配体不具有本研究要求的氨基酸标签，不构成功能残基匹配点。

使用作者补充资料中的 12 套 motif、71 个源位点、ET 排名及允许标签。排名数值按重要性排序，同分保持作者列表顺序。搜索参数为 ε=3 Å、k=30、vicinity=6 Å；首次 50,000 节点/5 秒，预算耗尽后以 2,000,000 节点/30 秒重试。所有成功结果复核标签、一对一映射、刚体拟合及全部点残差。预算耗尽是未知，不计为无匹配；已解决结果也只是固定 top-k 启发式下的最优，不能声称全局最优。

几何搜索采用 Python 驱动与 Numba 编译数值核，刚体对齐使用保持正旋转的 Kabsch 拟合。

三点种子利用三角形的平面性，以解析 Procrustes 公式计算与三维 Kabsch 等价的最小残差；退化三角形回退 SVD，增广的三维拟合及所有搜索规则保持一致。该实现与 SVD 搜索对照验证了原始目标的全部 4,380 项和按链长预选的 7,680 项参考搜索，所有已解决输出的状态、残基索引与 LRMSD（容差 10⁻⁹ Å）一致；成功匹配均另外用完整三维拟合检查。数值实现与模型参数均纳入缓存指纹。

|表示|具体定义|
|---|---|
|Cα|每个残基的 alpha carbon|
|Cβ|观测 Cβ；Gly 按固定 N/CA/C 骨架公式构造虚拟 Cβ|
|侧链质心|完整侧链重原子质心，包含 Cβ；缺失或 Gly 回退 Cα|
|代表原子|每种氨基酸使用固定化学代表原子，缺失回退 Cα|
|双点|每个残基贡献 Cα 和质心；点类型必须相同，且同一源残基的两个点必须绑定同一目标残基|

代表原子条件是 proposal“功能原子”的固定规则近似，没有完成逐位点催化角色及对称原子人工审定。双点先用前三个 ET 残基的 Cα 建种子，再依固定顺序扩展；不能把它视为任意自由双点集合。

### 全库覆盖与坐标质量

'''
    text+=f"搜索状态：成功完整匹配 {states['match']:,}，已解决无匹配 {states['no_match']:,}，预算未解决 {states['unresolved']:,}，坐标不可用 {states['unusable_coordinates']:,}。所有状态均进入结果矩阵；后两类作为未知质量进入统计区间。原始文件 SHA256 核验 {verify['files']:,}/{verify['files']:,} 通过。\n\n"
    q=quality['residue_counts'];text+=f"共表示 {q['represented_residues']:,} 个残基坐标；{quality['chain_counts'].get('incomplete_nongly_sidechain',0):,} 条链含不完整的非 Gly 侧链。SC 因非 Gly 侧链不完整回退 {q.get('SC_incomplete_nongly',0):,} 个残基，Cβ 回退 {q.get('CB_CA_missing_backbone_or_CB',0):,} 个，代表原子回退 {q.get('TIP_CA_fallback',0):,} 个。Gly 的质心回退是定义的一部分，单独区别于缺失密度。\n\n"
    text+='''## 原始目标集：精确对应与分离度

原文的 73 个同家族目标均保留。Cognate 真值是独立于 MA 搜索分数构建的操作性对应：两个固定 MAFFT 加入模式在较晚的家族 MSA 上取一致位置，铜蛋白的特定位点再辅以独立配位角色证据。70 对有可评分对应，3 对仍存在缺口/坐标不确定；共同 MSA 的两模式一致不能等同于作者原始生物学金标准。

![原始家族与目标](figures/Fig0_original_families.png)

|表示|确认精确 cognate /73|真值未知|准确率识别范围|宏平均 AUC（其他家族为阴性）|
|---|---:|---:|---|---:|
'''
    for rep in REPS:
        rr=[r for r in a['original_metrics'] if r['representation']==rep];correct=sum(r['cognate'] for r in rr);unknown=sum(r['truth_unknown'] for r in rr);text+=f"|{NAMES[rep]}|{correct}/73|{unknown}|{interval([correct/73,(correct+unknown)/73])}|{num(np.mean([r['auc'] for r in rr]))}|\n"
    text+='\n原始目标集与扩展目标集分开报告，不能合并成一个独立样本量；二者阴性总体不同，跨队列 AUC 的差值不能解释成模型改进。精确残基对应、AUC 和小 p 值衡量不同性质：更小的几何背景概率并不证明找到了正确 cognate。\n\n![原始目标 LRMSD](figures/Fig1_original_LRMSD.png)\n\n![家族配对 AUC](figures/Fig2_AUC.png)\n\n'
    original=[json.loads(s) for s in evaluation_path().read_text().splitlines()];anchor=[r for r in original if r['motif']=='1a6m' and r['representation']=='ca' and r['identifier'] in ('1m6c','1mno')]
    text+='V68N 锚点：1m6c 与 1mno 的对应残基不满足源位点允许标签，不能作为正确 cognate；允许搜索其他位置时仍可能出现替代完整匹配。因此检验的是“不能返回该 cognate”，而不是强求整条链无匹配。'
    text+='''\n\n## 新模型的参考分布与 p 值

每种表示均用自身的新几何分数构建背景，没有跨表示借用分布。保存三种视图：全部参考链等权、条目等权（条目内链等权），以及排除检出的 motif 序列同源链后的条目等权。主视图采用第三种；源 PDB 条目预先排除，计算每个目标的 p 值时再排除目标的整个条目。

非同源背景不等同于经过实验验证的功能阴性，其中也可能包含功能类似物。背景 AUC 衡量同源阳性与规定背景的分离度；功能冲突同源体的困难阴性分析另行报告。

主统计量是有并列保守处理的经验几何罕见性分数：`p(r)=(1+Σw·I(R≤r))/(1+Σw)`。条目等权下每个条目总权重为 1。已解决无完整匹配置于 +∞，目标无匹配记 p=1。未知参考质量分别按全部大于/小于阈值构成 p 的上下界；目标未解决记 [0,1]。这是一项加权参考总体的几何秩统计，不是“功能正确概率”，也不宣称是精确的 conformal 检验。

经验 CDF 为主要结果；Gaussian KDE / Sheather–Jones direct plug-in 是有限匹配条件密度的补充。无匹配质量没有被密度归一化悄悄删去，平滑也不能创造极小尾概率的信息。

![全模型参考分布](figures/Fig3_reference_CDF.png)

![原始目标几何罕见性](figures/Fig4_original_pvalues.png)

![原始 HP/NHP 的 p 值](figures/Fig4b_original_HP_NHP_pvalues.png)

'''
    kde=read('kde_targets.json');text+='\n### Gaussian／Sheather–Jones 积分对照\n\n另按原文的 Gaussian KDE 与 SJ-DPI 方法，对每个模型重新估计有限匹配的条件密度，并计算从 0 到目标 LRMSD 的积分。每个目标均剔除其整个条目后重新拟合带宽。保存条件积分，以及按全链有限匹配比例缩放、再计入未知质量的积分范围；这一对照采用链等权、包含同源链的参考视图，与同视图的经验秩比较。\n\n|Cα 家族|HP 数|有限匹配 HP 条件积分中位数|全链经验 p 上界中位数|按全链匹配比例缩放的 KDE 上界中位数|\n|---|---:|---:|---:|---:|\n'
    for mid in ('1amk','1f8eA','1finA'):
        rr=[r for r in kde if r['motif']==mid and r['representation']=='ca' and r['group']=='HP'];finite=[r['finite_conditional_integral_0_r'] for r in rr if r['finite_conditional_integral_0_r'] is not None]
        text+=f"|{mid}|{len(rr)}|{num(np.median(finite)) if finite else '—'}（{len(finite)} 个有限匹配）|{num(np.median([r['allchain_empirical_bounds'][1] for r in rr]))}|{num(np.median([r['allchain_mixture_KDE_bounds'][1] for r in rr]))}|\n"
    text+='\nGaussian 核在负 LRMSD 区域的泄漏质量也逐目标保存，条件积分未作边界重归一化。KDE 尾部的零数值估计不能解释为真实概率为零；该平滑对照不替代经验解析度、未解决质量范围和留出校准诊断，也未将带宽估计误差包含在上述未知质量范围中。\n\n![Gaussian SJ-DPI 积分对照](figures/Fig4c_original_KDE.png)\n\n'
    text+='### 校准检查\n\n参考条目以预先固定的哈希分成两个互不重叠的 fold；轮流用一半构建参考、另一半检查 α=0.001、0.01、0.05 的事件率，同源排除规则两侧一致。按条目平均，不把同一结构的多链视为独立。提供 5,000 次条目 bootstrap 和基于“整个条目全发生/至少一链发生”的保守事件包络，避免零观察事件产生 [0,0] 的虚假确定性。\n\n'
    for alpha in (.001,.01,.05):
        rr=[d for m in cal['models'] for f in m['folds'] for d in f['diagnostics'] if d['alpha']==alpha];lo=[d['entry_balanced_event_bounds'][0] for d in rr];hi=[d['entry_balanced_event_bounds'][1] for d in rr]
        text+=f"- α={alpha:g}：60 模型×2 folds 的事件率下界范围 {interval([min(lo),max(lo)],5)}，上界范围 {interval([min(hi),max(hi)],5)}。\n"
    significance=read('significance_summary.json');text+='\n原始目标在主参考视图中的 Cα 几何罕见性按家族完整列出，使用上界作保守判断，不因结果选择目标或阈值。0.01 是逐项几何阈值；这些计数不构成多目标功能发现或 FDR 控制结论。正式方法比较采用家族配对检验和 Holm 校正。\n\n|家族|HP 数|p 上界中位数|最大 p 上界|确定 p≤0.01 数|\n|---|---:|---:|---:|---:|\n'
    for r in significance:
        if r['cohort']=='original' and r['representation']=='ca':text+=f"|{r['motif']}|{r['n']}|{num(r['median_upper_p'],5)}|{num(r['max_upper_p'],5)}|{r['definitely_p_le_0_01']}|\n"
    text+='\n该诊断检查规定参考总体中的几何罕见性秩，不是功能假阳性率验证。不同 PDB 条目仍可能有序列相关性；条目包络和 bootstrap 的总体推断需要相应独立/可交换近似。完整逐模型结果与尾部解析度保存在 `calibration.json`。\n\n![条目独立的校准诊断](figures/Fig9_calibration.png)\n\n## 224 个扩展候选的验证与 X2/X3\n\n'
    text+='候选来自全链 canonical 序列索引的 MMseqs2 检索（identity≥30%、query coverage≥70%、E≤10⁻⁵），排除原始条目以及与原始 major/minor 近乎相同的序列。序列去重只用于候选索引，没有从参考搜索中删去任何链。\n\n'
    counts=validation['candidate_status_counts'];text+=f"224 个家族–唯一序列候选涉及 232 个条目、389 条链/模型。功能核验得到：明确 EC 支持 {counts['function_supported_EC']}、名称支持 {counts['function_supported_name']}、较宽家族支持 {counts['broader_family_supported']}、功能冲突 {counts['function_conflict']}、功能未定 {counts['sequence_homolog_function_unresolved']}。原生 mmCIF 与 API 的修饰单体编码差异有逐位点证据，不作为普通氨基酸突变抹平。\n\n"
    strict_n=counts['function_supported_EC']+counts['function_supported_name'];positive_n=strict_n+counts['broader_family_supported']
    text+=f"主阳性包括明确功能支持及较宽家族支持，共 {positive_n} 个；严格功能敏感性仅含前两类，共 {strict_n} 个。较宽家族不等同于相同 EC/底物特异性。{counts['function_conflict']} 个功能冲突同源候选单独作为困难阴性；{counts['sequence_homolog_function_unresolved']} 个功能未定不并入阳性。元数据支持不是新的生化活性实验。\n\n"
    text+='对泛称或缺少功能名的实体，补充核查 UniProt 主记录及其 PDB–链范围，或单蛋白条目的明确标题。自动推断及家族级证据只进入较宽家族组，不扩大严格功能队列；外部通用注释不覆盖 PDB 中明确的设计/突变功能冲突。所有证据来源和判断与结构搜索结果分开保存。\n\n'
    text+=f"全部 389 条链的 native canonical 编号与冻结坐标作者编号已对应；224 个序列中，两个加入模式给出一致且无缺口位置的有 {truth['sequence_truth_states']['unique']} 个，模式分歧 {truth['sequence_truth_states']['msa_disagreement']} 个，一致但有缺口 {truth['sequence_truth_states']['sequence_gap']} 个。计入实际坐标可用性后，{truth['chain_truth_states']['unique']}/389 条链具有唯一可评分的操作性对应。未知真值保留在准确率分母和上下界中。\n\n"
    text+='每个候选在查看结构分数前，按注释支持程度、model1 优先、条目及链名选择一条代表链。70% identity、双向≥80% coverage 聚为 161 个序列簇。家族内每个簇等权、簇内序列等权，降低大量近重复同源体的影响。AUC 主点估计在五表示共同已解决的阳性和背景记录上计算，并另外给出全队列未知质量上下界。每个阳性与背景比较时排除其整个条目。\n\n![扩展候选证据](figures/Fig5_candidate_validation.png)\n\n|表示|扩展主队列宏平均 AUC|严格功能队列宏平均 AUC|主队列正确/错误/未知（原始计数）|\n|---|---:|---:|---:|\n'
    for rep in REPS:
        rr=[r for r in a['metrics'] if r['representation']==rep and r['cohort']=='main'];ss=[r for r in a['metrics'] if r['representation']==rep and r['cohort']=='strict' and r['auc'] is not None];states=Counter()
        for r in rr:
            if r['accuracy']:states.update(r['accuracy']['counts'])
        text+=f"|{NAMES[rep]}|{num(np.mean([r['auc'] for r in rr if r['auc'] is not None]))}|{num(np.mean([r['auc'] for r in ss]))}（{len(ss)} 家族）|{states['correct']} / {states['incorrect']} / {states['unknown']}|\n"
    text+='\n原始计数用于交代分母；图中的家族内准确率使用序列簇权重，阴影呈现未知质量范围，线段呈现保守的簇事件区间。序列簇 bootstrap 也完整保存；全成/全败的小队列中 bootstrap 可能退化，不能据此断言总体准确率精确为 0 或 1。全 389 链均已获得五表示结果，主统计只使用预先选择的代表链，避免重复链扩充样本量。\n\n![扩展对应率](figures/Fig6_extended_cognate.png)\n\n### 预先冻结的主要比较\n\n'
    diagnoses=Counter(r['diagnosis'] for r in all_ext if r['representative'] and r['representation']=='ca' and r['candidate_status'] in ('function_supported_EC','function_supported_name','broader_family_supported'))
    text+=f"主阳性代表的 Cα 失败机制分层：操作性对应未知 {diagnoses['truth_unknown']}，标签不兼容 {diagnoses['label_incompatible_cognate']}，cognate 几何不可行 {diagnoses['geometrically_infeasible_cognate']}，可行 cognate 未返回且无其他完整匹配 {diagnoses['feasible_cognate_not_returned']}，返回了比可行 cognate 更差的匹配 {diagnoses['higher_than_feasible_cognate_returned']}，返回更低 LRMSD 替代匹配 {diagnoses['lower_lrmsd_alternative_match_returned']}，并列替代匹配 {diagnoses['tied_alternative_match_returned']}，搜索未解决 {diagnoses['search_unresolved']}，正确 cognate {diagnoses['exact_cognate']}。前两种可行 cognate 遗漏应归于固定搜索启发式，不能全部归为表示问题。标签或几何不可行是给定操作性对应与固定模型下的判断，仍可能受 MSA 对应误差影响。\n\n"
    text+=f"扩展 H1（侧链质心−Cα）：平均配对 ΔAUC={num(h1['mean_difference'])}，10,000 次 motif bootstrap 95% 区间 {interval(h1['motif_bootstrap_95CI'])}，精确符号秩 p={num(h1['exact_signed_rank_p'],6)}，与 X1 两项主假设 Holm 校正 p={num(h1['Holm_primary_p'],6)}（{h1['n_motifs']} 个家族）。\n\n"
    text+=f"包含所有未知搜索质量后的全队列平均 ΔAUC 识别范围为 {interval(h1['full_cohort_mean_effect_bounds'])}（{len(h1['full_cohort_effect_motifs'])} 个家族）。这是未知质量的确定性范围，不是抽样置信区间；共同已解决子队列的检验不能替代该全队列范围。\n\n"
    if h1['Holm_primary_p']<.05 and h1['mean_difference']>0:text+='在共同已解决子队列上，侧链质心表现出总体分离度提升；结论限于该参考总体、覆盖范围及功能定义，全队列方向还需结合未知质量的识别范围判断。\n\n'
    elif h1['Holm_primary_p']<.05 and h1['mean_difference']<0:text+='在共同已解决子队列上，侧链质心的总体分离度较低，不支持 H1 的方向性预期；全队列解释仍需结合未知质量的识别范围。\n\n'
    else:text+='本实验没有获得侧链质心总体改善的统计证据；不能据此证明 Cα 与侧链等效，也不能把不显著写成 Cα 普遍足够。\n\n'
    text+='|次要比较（相对 Cα）|平均 ΔAUC|motif bootstrap 95% 区间|精确 p|三项 Holm p|\n|---|---:|---|---:|---:|\n'
    for r in a['contrasts']:
        if r['cohort']=='main' and r['representation'] in ('cb','tip','dual'):text+=f"|{NAMES[r['representation']]}|{num(r['mean_difference'])}|{interval(r['motif_bootstrap_95CI'])}|{num(r['exact_signed_rank_p'],6)}|{num(r['Holm_secondary_p'],6)}|\n"
    text+='\n检验单位是家族，未知对应不用于选择“好看”的阳性；不把百万次相关搜索当作百万次独立重复。精确符号秩采用零差值剔除、并列绝对差取平均秩、符号全枚举；其解释需要家族差值的符号可交换/对称近似。均值 bootstrap 区间与符号秩检验并非同一统计量。\n\n### H2/H3 与困难阴性\n\n|家族|扩展阳性数|Cα AUC|SC AUC|SC−Cα|Dual AUC|\n|---|---:|---:|---:|---:|---:|\n'
    for mid in ('1amk','1f8eA','1finA'):
        by={r['representation']:r for r in a['metrics'] if r['cohort']=='main' and r['motif']==mid};text+=f"|{mid}|{by['ca']['positive_sequences']}|{num(by['ca']['auc'])}|{num(by['sc']['auc'])}|{num(by['sc']['auc']-by['ca']['auc'])}|{num(by['dual']['auc'])}|\n"
    strict_cdk=next(r for r in a['metrics'] if (r['cohort'],r['motif'],r['representation'])==('strict','1finA','ca'))
    if strict_cdk['positive_sequences']==0:text+='\n扩展 1finA 阳性属于较宽 CDK 家族，严格 CDK2 队列没有符合扩展筛选条件的目标。因此扩展结果不能单独验证“同一 CDK2 蛋白构象柔性”的机制预期；该控制仍应结合原始目标集解释。\n'
    text+='\nH2/H3 以预指定案例效应量评估，不以“1finA 不显著”证明柔性无法修复。AUC 的变化可以来自背景匹配减少，必须同时看 cognate 对应及 p 值；不能将两者混称机制修复。\n\n|困难阴性家族|功能支持阳性|功能冲突阴性|Cα AUC|SC AUC|Dual AUC|\n|---|---:|---:|---:|---:|---:|\n'
    for mid in sorted({r['motif'] for r in a['hard_negative_metrics']}):
        by={r['representation']:r for r in a['hard_negative_metrics'] if r['motif']==mid};text+=f"|{mid}|{by['ca']['positive_sequences']}|{by['ca']['negative_sequences']}|{num(by['ca']['auc'])}|{num(by['sc']['auc'])}|{num(by['dual']['auc'])}|\n"
    text+='\n同序列多链/模型的补充检查按“家族内序列簇等权→簇内序列等权→同序列链等权”分层，不把复制链当作额外独立样本。主结果仍使用预选代表链。\n\n|表示|多链候选数|链间搜索状态不同|已知 cognate 正误链间不同|全部链嵌套加权宏平均准确率范围|\n|---|---:|---:|---:|---|\n'
    for rep in REPS:
        rr=[r for r in a['chain_robustness'] if r['representation']==rep];bounds=np.mean([r['nested_cluster_sequence_chain_accuracy_bounds'] for r in rr],axis=0)
        text+=f"|{NAMES[rep]}|{sum(r['multi_chain_candidates'] for r in rr)}|{sum(r['mixed_search_status_candidates'] for r in rr)}|{sum(r['mixed_known_cognate_candidates'] for r in rr)}|{interval(bounds)}|\n"
    text+='\n困难阴性结果是探索性功能特异性检查，不等同于随机背景 AUC；没有足够两类样本的家族不进行该比较。\n\n## X1：参考组成与发布日期分层\n\n'
    text+=f"按 RCSB initial release date 分为 ≤2003-08-17 的 {date['entry_counts']['pre2003']:,} 个条目与之后的 {date['entry_counts']['post2003']:,} 个条目。两组均使用当前冻结坐标，因此这是发布日期相关的参考组成对照，不是恢复 2003 年坐标快照，也不是数据库规模的因果实验。所有五表示都重建各自分层分布与原始目标 p 值。\n\n"
    text+=f"预指定 Cα 端点是 1 Å 处条目等权 CDF 的“晚期−早期”家族平均差：{num(x1['mean_difference'])}，motif bootstrap 95% 区间 {interval(x1['motif_bootstrap_95CI'])}，精确 p={num(x1['exact_signed_rank_p'],6)}，两主假设 Holm p={num(x1['Holm_primary_p'],6)}。全队列未知质量对应的平均差范围 {interval(x1['full_cohort_mean_difference_bounds'])}。\n\n"
    text+='另用预定的条目平均链长层（150/300/600 残基切点）及分辨率层（1.5/1.8 Å 切点）做探索性标准化。只保留每个时期至少 10 个条目的共同支持层，按两时期合并的条目比例赋相同层权重；没有增加主要假设检验。下表是未知搜索质量对应的识别范围，不是置信区间或因果效应。\n\n|表示|标准化晚期−早期 CDF 差范围|早期共同支持覆盖率最低值|晚期共同支持覆盖率最低值|\n|---|---|---:|---:|\n'
    for rep in REPS:
        rr=[r for r in date['standardization']['models'] if r['representation']==rep and r['difference_bounds'] is not None]
        if rr:text+=f"|{NAMES[rep]}|{interval(np.mean([r['difference_bounds'] for r in rr],axis=0))}|{min(r['early_common_support_fraction'] for r in rr):.3f}|{min(r['late_common_support_fraction'] for r in rr):.3f}|\n"
    text+='分布差异与目标是否跨过阈值应分别读图；更多结构本身不会机械地让经验 p 值变大，参考组成和权重才决定秩的变化。有限样本的 +1 校正也使两组可达的最小 p 值不同，因此日期主端点采用未加 +1 的 CDF 比例；极端尾部 p 的差异需同时查看各组解析度。当前数据来自规定高质量子集，并非整个 PDB 的无条件代表样本。\n\n![发布日期参考分布](figures/Fig7_release_date_CDF.png)\n\n![发布日期 p 值对照](figures/Fig8_release_date_pvalues.png)\n\n## 5% / 10% 抽样与非参数统计模型\n\n'
    text+='全部 60 个模型分别做 5,000 次条目无放回抽样（5% 和 10%），与全参考的经验 CDF 比较。预先排序并缓存条目内链权重，在全部实际得分跳点（完整保留并列值）计算精确的 CDF 最大差。另给出未知质量下的保守误差上界；实用误差界为 0.1。不把相关链当作独立抽样单位，也不把“不显著”解释成分布等价。\n\n|抽样比例|已知 CDF 最大误差 95% 分位范围|含未知质量的保守范围|达到 0.1 实用界的模型数|HP 阈值决策的最低一致率|\n|---|---|---|---:|---:|\n'
    for fraction in (.05,.10):
        rr=[r for m in sample for r in m['sampling'] if r['fraction_entries']==fraction];agreement=[v for r in rr for v in r['HP_upper_p_sampling']['decision_0_01_agreement']]
        text+=f"|{round(fraction*100)}%|{interval([min(r['exact_CDF_sup_error_q95'] for r in rr),max(r['exact_CDF_sup_error_q95'] for r in rr)])}|{interval([min(r['CDF_sup_error_with_unknown_upper_q95'] for r in rr),max(r['CDF_sup_error_with_unknown_upper_q95'] for r in rr)])}|{sum(r['practical_sup_margin_0_1_met'] for r in rr)}/60|{min(agreement):.3f}|\n"
    text+='\n3lzt 的逐抽样 SJ-DPI 拟合可用性如下；未成功拟合的抽样保留计数，没有用默认带宽替代。\n\n|表示|条目抽样比例|可用拟合 /5000|有限匹配数中位数|有限匹配不足 10 的比例|\n|---|---:|---:|---:|---:|\n'
    for m in sample:
        if m['motif']=='3lzt':
            for r in m['lysozyme_SJ_refits']:text+=f"|{NAMES[m['representation']]}|{round(100*r['fraction_entries'])}%|{r['usable_SJ_refits']}/5000|{r['median_finite_matches']:.0f}|{r['under10_finite_fraction']:.3f}|\n"
    text+='\n阈值决策按 α=0.01、有限匹配的原始 HP 逐目标比较，完整剔除目标自身条目；无匹配的 p 恒为 1。整体 CDF 稳定不能保证每个近阈值目标的尾部决策稳定。\n\n另对独立随机抽出的条目子集与其补集计算 K–S 统计量，用 5,000 次条目置换建立参考分布；不将抽样集与包含它的全集当作独立样本。统计量采用已知有限匹配的 CDF 下界，未知质量另有保守包络；该随机划分诊断不是生物学等价检验。3lzt 的五种表示各在每个抽样比例上实际重新拟合 5,000 次 SJ-DPI，报告可用拟合数与有限匹配数；图中只显示可拟合抽样的条件密度带。\n\n![抽样 CDF 稳定性](figures/Fig10_sampling_cdf.png)\n\n![SJ-DPI 重新拟合](figures/Fig10_sampling_density.png)\n\n## H4：运行时间与计算限制\n\n'
    text+='在四个链长层（80–149、150–299、300–599、600–999 残基）中按身份与长度预选 48 个 motif–target 对；五表示均预热，在单进程、数值库单线程下随机交错运行三遍，共 720 次新鲜测时。包括首次预算耗尽后的重试，没有读取几何结果缓存来充当耗时。\n\n|表示|相对 Cα 的配对中位耗时比|95% 分位配对比|最终未解决 /144|\n|---|---:|---:|---:|\n'
    for rep in REPS:
        r=benchmark['paired_ratios'].get(rep,{'median_paired_ratio':1.,'p95_paired_ratio':1.});text+=f"|{NAMES[rep]}|{num(r['median_paired_ratio'],2)}|{num(r['p95_paired_ratio'],2)}|{sum(r['unresolved'] for r in benchmark['summary'] if r['representation']==rep)}|\n"
    text+='\n这些是本机、固定启发式及约束下的经验耗时。双点具有类型与残基绑定约束，不能仅按点数翻倍推导巨大指数成本；预算截断保留为删失/未知。参考遍历期间记录的耗时受多进程资源竞争影响，不用它替代新鲜单进程比较。\n\n![新鲜链长测时](figures/Fig11_runtime.png)\n\n## 敏感性、局限与可复现性\n\n'
    sensitivity=json.loads((ROOT/'pipeline_v4/sensitivity.json').read_text());quality_s=json.loads((ROOT/'pipeline_v4/quality_sensitivity.json').read_text());definition=json.loads((ROOT/'pipeline_v4/centroid_definition.json').read_text())
    text+='原始目标集另有统一 k=300（所有表示、所有目标）、质心排除 Cβ、以及按源位点与目标侧链完整性定义的质量敏感性；这些是固定原始队列的补充，不能借其最优参数替换扩展主实验的 k=30。\n\n'
    text+=f"统一 k=300 的 SC−Cα 宏平均 ΔAUC={num(sensitivity['primary_SC_minus_CA']['mean_delta_auc'])}，精确 p={num(sensitivity['primary_SC_minus_CA']['exact_signed_rank_p'],6)}；质心排除 Cβ 的原始队列宏平均 AUC={num(definition['macro_auc_lower'])}。完整侧链子队列保留 {quality_s['eligible_selected_targets']}/73 个目标，队列组成较窄，应谨慎外推。\n\n"
    text+='主要局限包括：尚未获得作者原始 MSA/cognate 金标准；代表原子非逐位点角色审定；ET 同分排序与 vicinity 固定，未穷尽所有合理选择；参考库虽保留所有本地文件和链，仍受其采样与质量过滤条件限制；现代/早期发布日期对照不等于历史库重建；候选功能依赖条目注释、较宽家族与严格功能需分别解读；家族数仅 12，效应量和区间比单一显著性标签更重要。\n\n'
    text+='后续改进应由失败机制决定优先级：先独立核定未知的位点对应与催化角色，降低真值不确定性；对可行但被启发式遗漏的对应，预先固定更大的 k 或搜索预算，并在完整固定队列上比较；对更低 LRMSD 的错误替代匹配，增加独立的化学角色、局部环境或序列证据，而不能只扩大背景库。标签或几何本身不兼容的目标需要另行提出并冻结可解释的模型变体；不得在查看目标结果后修改允许标签或容差，再回报同一队列的验证成绩。新增模型也必须重新构建自身参考分布与留出校准。\n\n'
    text+=f"使用 neuroai Python，环境版本受锁文件检查；MAFFT 与 MMseqs2 使用现有 WSL 工具。{passed} 项测试通过。缓存键包含冻结模型、表示坐标、算法与预算相关代码；全参考矩阵、候选对应、校准、抽样及绘图输入均保存 SHA256。修改真值/注释可独立重评分；只有几何或模型变化才重新搜索。`reproduce_v5.ps1` 顺序验证输入、复用特征/几何缓存并生成本报告。\n\n"
    text+='主要可复用结果：`scores.npz`、`reference_pvalues.npz`、`chain_inventory.json`、`extended_results.json`、`calibrated_targets.json`、`reference_distributions.json`、`extension_analysis.json`、`calibration.json`、`date_analysis.json`、`sampling_summary.json` 和 `current_metrics.csv`。每条参考链的主视图整条目留出 p 上下界，以及两折校准的逐链结果均已保存。大 SQLite 文件保留用于断点续算；报告图均附矢量 PDF、300 dpi PNG 与生成脚本。\n\n资料：[MA 作者补充页](https://www.cse.lehigh.edu/~chen/papers/PSB2005/)、[RCSB Data API](https://data.rcsb.org/)、[MAFFT 加入序列与位置映射](https://mafft.cbrc.jp/alignment/software/addsequences.html)、[MMseqs2 文档](https://github.com/soedinglab/MMseqs2/wiki)、[ProteinMPNN 虚拟 Cβ 构造](https://github.com/dauparas/ProteinMPNN/blob/main/protein_mpnn_utils.py)。\n'
    (OUT/'REPORT_ZH.md').write_text(text,encoding='utf-8')
    README='''# Match Augmentation course project

当前完整结果见 [中文研究报告](pipeline_v5/REPORT_ZH.md)。

数据：27,636 个 PDB 条目文件、64,602 条蛋白链/模型记录；12 个原始 motif × 5 种表示，全链参考搜索 3,876,120 项。报告包含原始目标复现、224 个扩展候选验证、参考分布与 p 值校准、抽样稳定性、发布日期组成对照和表示消融。

- 运行：`reproduce_v5.ps1`（neuroai Python）。
- 图表：[当前图表目录](pipeline_v5/figures)。
- 数值：[家族指标 CSV](pipeline_v5/current_metrics.csv)、[主要统计检验](pipeline_v5/primary_inference.json)。
- 审计：[输入与输出 SHA256](pipeline_v5/provenance.json)、[测试结果](pipeline_v5/tests.xml)。

精确 cognate、AUC 与几何 p 值分别解释；未知真值和预算未解决均保留，不作为失败或阴性静默剔除。
'''
    (ROOT/'README.md').write_text(README,encoding='utf-8')
    paths=list(ROOT.glob('v5_*.py'))+[ROOT/'test_v5.py',ROOT/'test_v5_planar.py',ROOT/'reproduce_v5.ps1',ROOT/'proposal.tex',OUT/'REPORT_ZH.md',OUT/'tests.xml',OUT/'scores.npz',OUT/'reference_pvalues.npz',OUT/'current_metrics.csv',evaluation_path()]
    paths+=list(OUT.glob('*.json'))+list((OUT/'figures').glob('*.pdf'))+list((OUT/'figures').glob('*.py'))
    paths+=[ROOT/'pipeline_v4'/n for n in ('models.json','protocol.json','evaluation_results.jsonl','evaluation_features.json','operational_truth.json','sensitivity.json','quality_sensitivity.json','centroid_definition.json')]
    paths+=list((OUT/'validation').glob('*.json'))+list((OUT/'validation/msa').glob('*/manifest.json'))+list((OUT/'sampling').glob('*.json'))
    paths+=list((OUT/'kernel_checks').glob('*.json'))
    paths+=list((OUT/'kde').glob('*.json'))+[ROOT/'postprocess_v5.ps1']
    paths+=[ROOT.parent/'pdb_subset/search_query.json',ROOT.parent/'pdb_additional_90/configuration.json',ROOT.parent/'pdb_additional_90/selection/search_query.json']
    save(OUT/'provenance.json',{'scope':'current all-chain five-representation experiment and extensions','sha256':{str(p.resolve()):sha(p) for p in sorted(set(paths)) if p.exists() and p.name!='provenance.json'},'full_reference_status_counts':full_states,
        'allchain_geometry_cache':'reference_cache.sqlite verified row-by-row against model, geometry and engine keys during matrix extraction','source_inventory':verify,'environment':json.loads((ROOT/'pipeline_v3/environment.lock.json').read_text())})
    print('Saved clean current report, README, and provenance',flush=True)
if __name__=='__main__':main()
