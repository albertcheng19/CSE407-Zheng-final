"""Verified Chinese report and provenance for completed v4 experiments."""
import json,hashlib,sqlite3
from pathlib import Path
from collections import Counter
import xml.etree.ElementTree as ET
from v4_features import OUT
from v4_run import REPS,validate,geometry_feature,engine
from v3_features import digest
from run_pilot import ROOT

def main():
    read=lambda n:json.loads((OUT/n).read_text())
    a=read('analysis.json');run=read('run.json');sensitivity=read('sensitivity.json');quality=read('quality_sensitivity.json');definition=read('centroid_definition.json')
    msa=read('msa_summary.json');coord=read('coordination_audit.json');extended=read('extended/summary.json');benchmark=read('benchmark.json')
    models=read('models.json');features=read('evaluation_features.json');tasks=read('tasks.json');db=sqlite3.connect(OUT/'geometry_cache.sqlite')
    by={m['model_hash']:m for m in models};states=Counter();matches=0
    for task in tasks:
        m=by[task['model_hash']];c=features[task['target']]
        assert task['key']==digest([engine(m['representation']),m['model_hash'],digest(geometry_feature(c,m['representation']))])
        payload=db.execute('SELECT result FROM cache WHERE key=?',(task['key'],)).fetchone();assert payload
        r=json.loads(payload[0]);validate(m,c,r);states[r['status']]+=1;matches+=r['status']=='match'
    assert len(tasks)==4380 and set(states)<={'match','no_match'}
    old=[json.loads(s) for s in (ROOT/'proposal_audit_20261105/original_pilot/results.jsonl').read_text().splitlines()]
    new={(r['motif'],r['representation'],r['identifier']):r for r in [json.loads(s) for s in (OUT/'evaluation_results.jsonl').read_text().splitlines()]}
    for r in old:
        n=new[r['motif'],r['representation'],r['target']];assert r['status']==n['status'] and r['lrmsd']==n['lrmsd'] and r['indices']==n['indices']
    tree=ET.parse(OUT/'tests.xml');suites=list(tree.getroot().iter('testsuite'));passed=sum(int(s.attrib['tests'])-int(s.attrib.get('skipped',0)) for s in suites)
    assert not sum(int(s.attrib.get('failures',0))+int(s.attrib.get('errors',0)) for s in suites) and passed>=38
    assert run['computed']==0 and run['cache_hits']==4380
    (OUT/'verification.json').write_text(json.dumps({'status':'passed','geometry_tasks':len(tasks),'validated_matches':matches,'status_counts':dict(states),
        'CA_SC_frozen_original_equivalence_cases':len(old),'CA_SC_different_results':0,'tests_passed':passed,'cache_replay':run},indent=2))
    names={'ca':'Cα','cb':'Cβ（Gly 为虚拟 Cβ）','sc':'侧链质心（含 CB）','tip':'预设化学代表原子','dual':'Cα＋质心（绑定同一残基）'}
    text='''# 原始输入五表示实验：本轮完成结果

本轮使用已恢复的 12 个原始 motif（71 个位点、原始 ET rank 与允许标签），固定原始 73 个目标、ε=3 Å、k=30、V=6 Å。五种表示均应用到 motif 和 target；不运行 GH。历史 `pipeline_v3` 和此前原始输入试跑保持不变。

## 已完成

- 五表示×12 motif×73 目标 = **4,380 项主实验**。
- 全部五表示、全部目标统一的 k=300 敏感性 = **4,380 项**，没有只挑能修复的案例。
- 排除 CB 的质心定义敏感性 = **876 项**；含 CB 是主条件，两个定义不混称。
- 家族 MSA 的两种 MAFFT 加入方式、独立 Cu–S 配位证据及完整相同序列的结构交叉验证。
- 与输出无关的完整侧链队列敏感性、单进程预热后交错计时、全部参考链的扩展同源候选检索。

## Cognate 对应的证据与计数

原来的全局两两序列比对有 63/73 对唯一对应。固定较晚 UET MSA 后，`--add` 与 `--addfragments` 的共同对应为 65/73：补全了 8 个原先未知，同时暴露了一些旧的唯一比对并不稳定。

5 个铜蛋白的分歧集中于 source Met86。四个含铜结构以独立 Cu–S 配位证据支持 target Met98，而非不具备该角色的 Gly100；决定在 3.0/3.5/4.0 Å 三种接触阈值下相同。没有铜的结构只在与多个已验证结构具有完全相同 canonical 序列时传递对应。全程未使用 MA 最优匹配、LRMSD 或标签通过率来挑选对应。

据此形成 70/73 对有操作性证据的对应；剩余 3 对（1ukrA 的三个目标）仍保留为缺口或缺坐标。这是“MSA＋生化角色支持的 operational truth”，**不是恢复了作者原始 MSA，也不保证每个一致比对都必然是生物学真值**。特别是仍有标签不兼容的 neuraminidase/lysozyme 对应需要进一步查证。原两两比对、纯 MSA、加生化证据三套评分全部保存。

|表示|原两两比对精确对应 /73|纯 MSA 精确对应 /73|MSA＋角色证据精确对应 /73|宏平均 AUC|
|---|---:|---:|---:|---:|
'''
    for rep in REPS:
        r=a['macro'][rep];text+=f"|{names[rep]}|{r['pairwise_cognate']}|{r['msa_cognate']}|{r['operational_cognate']}|{r['auc_lower']:.4f}|\n"
    text+='\n三套真值的未知数分别为 10、8、3，始终保留完整 73 的分母。Cα 从 51 到 61 的变化来自对应核查后的重评分；它的 876 个几何搜索结果与上轮完全一致，不能把这 10 个计数的变化归功于搜索算法改进。原文 69/73 尚未复现。\n'
    text+='\n## 主要和次要统计比较\n\n以 motif 为统计单位；12 个配对差异，不将 4,380 次相关搜索当作独立重复。均值效应、motif bootstrap 95% 区间与精确符号秩检验并列；三个次要比较 Holm 校正。该分析在看过代理输入结果后修订，属于探索性研究；符号秩检验有差值对称/符号可交换假设。\n\n|对比（相对 Cα）|平均 ΔAUC|95% bootstrap 区间|精确 p|次要 Holm p|\n|---|---:|---|---:|---:|\n'
    for c in a['contrasts']:
        lo,hi=c['motif_bootstrap_95CI'];text+=f"|{names[c['representation']]}|{c['mean_delta_auc']:.4f}|[{lo:.4f}, {hi:.4f}]|{c['exact_signed_rank_p']:.5f}|{c.get('Holm_secondary_p','—')}|\n"
    text+='\n**当前不支持侧链表示有总体提升，也不能据未显著证明 Cα 等效或普遍足够。** 代表原子近似条件在这组固定输入下较弱，次要校正后 p<0.05；这不能外推为真正有位点角色注释的功能原子模板普遍较差。\n'
    text+='\n## H2/H3 的案例机制检查\n\n|案例 AUC|Cα|Cβ|侧链质心|代表原子|双点|\n|---|---:|---:|---:|---:|---:|\n'
    for mid in ('1amk','1f8eA','1finA'):
        vals=[next(m['auc_lower'] for m in a['metrics'] if (m['motif'],m['representation'])==(mid,rep)) for rep in REPS]
        text+='|'+mid+'|'+ '|'.join(f'{v:.4f}' for v in vals)+'|\n'
    text+='\n这些案例不能支持 H2/H3 整体成立。尤其双点的 1finA AUC 从 0.6571 增至 1.0000，与 H3 预期的“不改善”相反。但 AUC 可因非同源匹配减少而提高，并不等于柔性 cognate 几何被修复；因此另存 HP/NHP 的状态、预测 LRMSD 和 cognate LRMSD。每例只有 1/2/3 个 HP，不做伪精确的单案例显著性推断。\n\n![H2/H3 分数和对应诊断](figures/mechanism_cases.png)\n'
    text+='\n## 搜索启发式的诊断\n\n新增对应核查发现几项可行 cognate 被 top-30 排除了：1finA 的 SC/1hcl、SC/1b38 种子排名为 37、33；1f8eA 的 CA/1nsbA 与 CB/1nsbA 为 113、252。相同候选路径的 vicinity 不是这些案例的主要限制；仅放宽 V 未能修复。原 MA 含启发式，因此已解决状态不等于全局最优。\n\n'
    text+='|表示|k=30 AUC|统一 k=300 AUC|k=300 operational cognate /73|\n|---|---:|---:|---:|\n'
    for rep in REPS:text+=f"|{names[rep]}|{a['macro'][rep]['auc_lower']:.4f}|{sensitivity['macro'][rep]['auc_lower']:.4f}|{sensitivity['macro'][rep]['cognate']}|\n"
    c=sensitivity['primary_SC_minus_CA'];text+=f"\n统一 k=300 后，SC−Cα 的平均 ΔAUC={c['mean_delta_auc']:.4f}，精确 p={c['exact_signed_rank_p']:.5f}，仍不支持整体提升。增加 k 也可能找到比 cognate 更好的替代匹配，精确 cognate 数不会必然单调增加。主实验仍保留原文 k=30，不按结论选择参数。\n"
    text+=f"\n质心排除 CB 时，宏平均 AUC={definition['macro_auc_lower']:.4f}、operational cognate={definition['cognate']}/73；没有越过 CB 的侧链原子（Gly/Ala）及缺失者回退到 CA，规则明确记录。\n"
    q=quality['paired_SC_CA'];text+=f"\n完整侧链队列：按 source 位点与整条 target 链的非 Gly 侧链完整性筛选，与搜索结果无关；保留 {quality['eligible_selected_targets']}/73 个目标、{q['n_motifs']} 个可分析 motif。SC−CA 平均 ΔAUC={q['mean_delta_auc']:.4f}，精确 p={q['exact_signed_rank_p']:.4f}；均值 bootstrap 区间 {q['bootstrap_95CI']}。限制队列改变了组成；均值区间与符号秩检验统计量不同，不能只挑其中一个来宣称结论。该结果不替代全 73 目标分析。\n"
    text+='''
## 表示定义和实现验证

CB：有观测 CB 时直接使用；Gly 由 N/CA/C 按 ProteinMPNN 的确定性骨架公式构造虚拟 CB。验证刚体变换一致性、手性，并与大量真实 CB 比较；缺骨架或其他残基缺 CB 时保留并标记 CA 回退。

SC：沿用同一残基 coherent altloc、完整侧链重原子、包含 CB 的冻结定义。Tip：预先固定每种氨基酸的代表原子表，缺失回退 CA；不是已完成人工位点角色审定的“真实功能原子”。His NE2、Asp OD1 等选择有歧义，保持局限声明。

Dual：前三个 ET 残基的 CA 作种子，再按固定顺序扩展 SC 与剩余残基双点。点类型和同残基绑定同时实施，跨源残基保持一对一。小规模穷举对照、错误跨残基拼接拒绝、Gly 重合点和预算状态均已测试。不能以只增加点类型标签的自由双点搜索代替它。

'''
    text+='## 新鲜运行时间实验\n\n单进程、数值库单线程，五条件均预热后，在 48 个预先按身份和链长选定的 motif–target 对上做 3 次交错重复（总计 720 次）。没有读取搜索结果缓存，计入与主流程相同的预算耗尽后重试成本。\n\n|表示|中位耗时 ms|95%分位 ms|初始预算耗尽 /144|重试后未解决 /144|\n|---|---:|---:|---:|---:|\n'
    for rep in REPS:
        r=benchmark['summary'][rep];text+=f"|{names[rep]}|{1000*r['median_seconds']:.3f}|{1000*r['p95_seconds']:.3f}|{r['first_budget_exhausted']}|{r['unresolved']}|\n"
    text+='\n这只是原始小目标上的测时，不能外推为整个 PDB 的链长复杂度或原文 GH 加速比。双点的类型与残基约束限制了候选自由度；现有结果不支持 proposal 中由“点数翻倍”直接推出巨大指数成本的简化推断。\n'
    text+=f"\n## 扩展集：已完成候选检索，尚未完成外部验证\n\n全部 {extended['all_reference_chain_models']:,} 条参考链/模型已纳入序列盘点，{extended['unique_reference_sequences']:,} 个不同 canonical 序列仅作为检索索引，原始结构与链均保留。使用 MMseqs2、身份≥30%、query 覆盖≥70%、E≤10^-5；排除原始 85 个条目，以及对任一 major/minor 身份≥95%、原查询覆盖≥90%的近重复后，得到 **{extended['candidate_unique_sequence_family_pairs']} 个家族–唯一序列候选**。\n\n|家族|候选唯一序列|对应链/模型记录|\n|---|---:|---:|\n"
    for mid,r in extended['per_family'].items():text+=f"|{mid}|{r['unique_sequences']}|{r['chain_models']}|\n"
    text+='\n这不是已验证的新阳性测试集。功能元数据、结构域、序列簇隔离与独立 cognate 映射仍待完成，不能报告其准确率，更不能承诺每家族扩展几十倍。\n'
    text+=f"\n## 缓存、验证与重跑\n\n- 几何搜索与真值评分已分离。独立修订对应时只重评分；坐标、表示、标签、顺序或算法变化才失效对应几何缓存。\n- 完整复跑：{run['cache_hits']} 项命中、{run['computed']} 项重算；原始 CA/SC 的 {len(old)} 项结果状态、LRMSD、残基索引全部保持一致。\n- 验证全部 {matches} 项成功主搜索的标签、刚体变换、全部点残差及一对一/双点绑定；主实验无错误/预算未解决记录。\n- {passed} 项测试通过；测试 XML、模型、协议、来源与 SHA256 见本目录。\n- 通过 `reproduce_v4.ps1` 复现本阶段；Python 使用 neuroai，MAFFT/MMseqs2 运行于现有 ZebraheartBench WSL。环境锁、工具版本和参数保存，未安装新 Python 环境。\n"
    text+='''
## 本阶段仍未完成的工作

1. 用新原始 motif 和各表示重新计算全库或有足够尾部精度的 null、p 值与抽样稳定性（E4）。**没有借用旧代理 motif 的背景或 p 值**，本报告不声称已完成新模型的参考校准。
2. 将 224 个候选经过功能注释、同源簇隔离和映射核查变成扩展测试集，再做 X2/X3。当前只有候选清单。
3. 原 ET 同分种子选择的完整敏感性、尚不明确的 3 个对应、残余标签异常与位点角色化的功能原子表；当前“代表原子”仍是近似。
4. 更长参考链上的新鲜运行时扩展、严格定义的现代/历史参考视图及 X1 组成漂移。

本轮完成 E1/E2 五条件、E3 的初步案例诊断及 E5 小目标测时，并补充统一 k、质心定义、完整侧链与真值证据敏感性。上述后续工作不标成完成，不实现 GH，也不为复现 69/73 强行更改真值或标签。

![五表示配对效应](figures/five_representations.png)
![对应状态与不确定性](figures/correspondence_outcomes.png)

资料依据：[作者原补充页](https://www.cse.lehigh.edu/~chen/papers/PSB2005/)、[MAFFT 加入序列与位置映射](https://mafft.cbrc.jp/alignment/software/addsequences.html)、[ProteinMPNN 骨架 Cβ 构造](https://github.com/dauparas/ProteinMPNN/blob/main/protein_mpnn_utils.py)、[1BQK 结构资料](https://www.rcsb.org/structure/1BQK)、[MMseqs2 官方文档](https://github.com/soedinglab/MMseqs2/wiki)。
'''
    (OUT/'REPORT_ZH.md').write_text(text,encoding='utf-8')
    paths=list(ROOT.glob('v4_*.py'))+[ROOT/'test_v4.py',ROOT/'reproduce_v4.ps1',ROOT/'proposal.tex']
    paths+=list(OUT.glob('*.json'))+[OUT/'tests.xml',OUT/'evaluation_results.jsonl',OUT/'REPORT_ZH.md']
    paths+=list((OUT/'figures').glob('*.pdf'))+[OUT/'extended'/n for n in ('summary.json','search_manifest.json','sequence_manifest.json','candidates.json','hits.tsv')]
    paths+=[p for p in (OUT/'msa').rglob('*') if p.is_file() and p.suffix in ('.json','.map','.fasta')]
    (OUT/'provenance.json').write_text(json.dumps({'stage':'v4 five-representation experiments, independent operational truth; new null and external accuracy not yet completed',
        'sha256':{str(p.resolve()):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths if p.name!='provenance.json'}},indent=2))
    print('Verified',len(tasks),'searches;',passed,'tests; saved REPORT_ZH.md and provenance',flush=True)

if __name__=='__main__':main()
