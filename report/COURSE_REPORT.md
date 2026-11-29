# Does Side-Chain Geometry Improve Protein Motif Search?
## Reproducing and Extending Match Augmentation

Ruizhe Zheng  
Department of Computer Science and Engineering, Lehigh University  
CSE 407 Structural Bioinformatics — Course Project Report  
28 November 2026

## Abstract

Match Augmentation (MA) combines evolutionary residue rankings, amino-acid compatibility and local structural alignment to search for protein functional motifs. We recovered twelve published motifs, comprising 71 residues with original Evolutionary Trace ranks and alternate labels, and evaluated five representations on the original 73 homolog targets. Alpha-carbon matching recovered 61 confirmed cognate correspondences and achieved a family macro-AUC of 0.9082. Using 3,876,120 searches over every protein chain/model in 27,636 local PDB entries, we reconstructed the reference distributions, sampling experiments and match rarity comparisons. Among finite matches, 57 of 71 homolog p values lay between 0.01% and 1%, while 352 of 365 other-family p values exceeded 10%. With the same search engine, evolutionary ordering reduced counted search nodes by 58.1% relative to eight shuffled orders per motif (Holm-adjusted p=0.0015). The proposal extension examined 224 sequence–family candidates, including 150 annotation-supported positives and 73 functional conflicts. Its primary centroid-minus-alpha-carbon macro-AUC difference was −0.0372 (Holm-adjusted p=0.3125). These results support the original paper's separation and computational-efficiency mechanisms in the evaluated families. The proposed general separation gain from side-chain centroids was unsupported.

![Graphical abstract. Recovered inputs, representation ablation and the three distinct evaluation endpoints. This AI-assisted conceptual illustration does not depict measured protein coordinates; all empirical results below come from saved computational outputs.](figures/graphical_abstract.png)

## 1. Introduction

Local structural similarity is useful for recognizing protein functional sites when whole-protein similarity is insufficient. It also creates an interpretation problem: an apparently convincing local arrangement can occur in proteins that do not share the relevant activity. Chen and colleagues addressed these two problems with Match Augmentation and a nonparametric reference model for match quality [1]. MA first matches a small set of highly ranked motif residues, then extends the correspondence in evolutionary-importance order. Its statistical component compares the resulting least root-mean-square deviation (LRMSD) with a reference distribution of structural matches. Searching for a site and interpreting its rarity are therefore separate computational tasks.

The proposal asks whether this framework is limited by its representation of each residue as a single alpha carbon. A backbone coordinate identifies where a residue is located but contains little direct information about the orientation of its chemical groups. Side-chain coordinates could improve specificity, yet they can also introduce rotamer variation, unresolved density and additional geometric constraints. The appropriate experiment changes the representation on both motif and target while holding residue selection, ranks, alternate labels and search parameters fixed.

The proposal specifies four hypotheses. H1 predicts better homolog/background separation with side-chain geometry. H2 predicts that improvement should be concentrated in the problematic motifs 1amk and 1f8eA. H3 predicts a smaller improvement for the conformationally flexible 1finA site. H4 predicts a disproportionate computational cost for the two-point representation. We evaluate these hypotheses using family-paired comparisons and explicit failure analysis. A negative outcome is informative, but failure to reject H1 cannot establish representation equivalence or universal alpha-carbon sufficiency.

This report contains only the current validated experiment. Its contributions are a reproduction of the MA workflow using recovered author inputs, a controlled five-representation ablation, and a modern all-chain reference analysis with an independently reviewed extension cohort. The historical dataset and original cognate gold standard were not fully recovered. These limits constrain numerical reproduction claims without making the controlled representation comparison meaningless.

## 2. Correspondence with the Proposal

The proposal uses R1–R5 for reproduction experiments, E1–E5 for representation ablations and X1–X3 for graduate extensions. These experiment identifiers are distinct from its R0–R4 representation identifiers; this report names the representations directly to avoid ambiguity. Table 1 states what was performed and what each result can establish.

|Proposal item|Implementation and evidential status|
|---|---|
|R1: cognate match rate|All twelve motifs were searched against all 73 original targets. Independent operational correspondence supports scoring 70 homolog pairs; three remain uncertain. The published 69/73 result was not numerically recovered.|
|R2: residue-68 anchor|The V68N substitutions in 1m6c and 1mno reject the specified cognate mapping by label incompatibility. An alternative match elsewhere in the chain is still permitted.|
|R3: LRMSD separability|The original-style homolog/non-homolog scatter was reconstructed, with per-family AUC added. Qualitative separation and difficult motifs are assessed without claiming an identical nine-family partition.|
|R4: reference significance|All local chains were searched; Gaussian/SJ-DPI integration and original-target rarity plots were produced. The primary analysis adds an empirical mixture-aware reference score. This is a methodological reproduction on a defined modern subset, not the original historical reference.|
|R5: sampling validity|Both 5% and 10% entry samples were compared with the complete reference, with 5,000 draws per model/condition. Exact ECDF maximum errors, entry randomization diagnostics and individual p-score stability were saved.|
|E1–E2: accuracy and separation|Five representations were applied consistently to both motif and target; exact correspondence and family-paired AUC were evaluated separately.|
|E3: failure cases|1amk, 1f8eA and 1finA were examined in both cohorts. Representation changes do not supply a uniform repair mechanism.|
|E4: significance by representation|Each of the sixty motif/representation models has its own full reference distribution and target scores; no representation borrows the alpha-carbon null.|
|E5: computational cost|A fresh, interleaved, single-process benchmark compared the five representations over four chain-length strata. It does not estimate an asymptotic exponent or reproduce the original GH speedup.|
|X1: reference drift|Initial-release-date strata and length/resolution standardization were analyzed using current coordinates. This replaces the planned historical-coordinate reconstruction with a narrower composition contrast.|
|X2: extended accuracy|224 candidates were checked independently of structural scores; all 389 associated chain/model records received five-representation results. Main and strict-positive cohorts are reported separately.|
|X3: extended ablation|The main 150-positive cohort and the strict 125-positive sensitivity cohort were compared with motif-specific reference backgrounds. Sequence-cluster weighting limits replication by close homologs.|

The project also goes beyond the proposal in several ways. It distinguishes functional conflicts from uncertain annotations, separates unknown truth from known incorrect correspondence, diagnoses geometrically feasible search omissions, and validates per-target rarity with whole-entry exclusion. It retains no-match and unresolved probability mass, examines two reference-weighting alternatives, tests repeated-chain robustness, and verifies complete cache replay. These additions improve the interpretation of the experiments rather than simply increasing the nominal number of comparisons.

Several planned details remain incomplete or were changed deliberately. The current implementation uses Python and Numba rather than a C++ core. The main side-chain centroid includes C-beta; the proposal's beyond-C-beta convention is evaluated as an original-cohort sensitivity. The fixed representative-atom condition approximates the planned manually curated functional-atom condition. The reference acquisition is X-ray-only, with resolution at most 2.0 Å and R-free at most 0.25, rather than the proposed X-ray/cryo-EM 2.5 Å definition. Vicinity and tolerance sweeps, a catalytic-role-curated atom condition and a container image are not delivered here. The environment lock, configuration fingerprints and reproduction driver provide the current reproducibility mechanism. The independent Geometric Hashing baseline remains outside scope, as authorized in the project plan.

## 3. Materials and Methods

### 3.1. Recovered motifs and original evaluation cohort

The authors' supplementary material supplied twelve motif definitions, containing 71 source residues with original ET ranks and allowed amino-acid alternatives [2]. Thus, the principal motif-input risk identified in the proposal was resolved without substituting a new evolutionary ranking. Equal ranks retain the author's list order. The original 73 minor structures are retained as homolog targets, and each motif is also searched against the other families' targets, giving 876 comparisons per representation and 4,380 comparisons across five representations.

Exact cognate evaluation requires a residue correspondence that is independent of the returned geometric match. The original family MSA and original author-scored cognate truth were not recovered. We therefore constructed an operational correspondence by adding target sequences to fixed, later family alignments using MAFFT in two modes, `--add` and `--addfragments`, preserving reference alignment coordinates with `--keeplength` and `--mapout` [3,4]. Agreement without a gap is required; copper-site ambiguities additionally use independent coordination-role evidence. This produces 70 scoreable original pairs and three uncertain pairs. Agreement between two modes on one shared MSA is a consistency check, not independent recovery of the original biological gold standard.

### 3.2. Complete local reference and coordinate handling

The reference contains 17,121 files from the initial high-quality subset and 10,515 non-overlapping supplementary PDB entries. All 27,636 raw coordinate files passed SHA256 verification. Every protein chain in every available coordinate model was retained, yielding 64,602 chain/model records and 13,976,082 represented residues. The model-1 subset contains 64,399 records; the remaining 203 records belong to higher coordinate models. No chain-length cap was applied. Coordinate lengths have median 202 residues, 95th percentile 483 and maximum 1,491.

Entry acquisition used entity representatives from 30% and 90% sequence groupings, X-ray diffraction, resolution at most 2.0 Å and R-free at most 0.25. Once an entry was selected, all its protein chains/models were included. These data are therefore neither a chain-level nonredundant library nor the entire current PDB. They also retain a legacy-format availability bias. The original study's 55,305 chain-split structures are a different unit from unsplit entry files and are not directly comparable with our 27,636-entry count.

Residue parsing preserves author numbering and insertion codes, normalizes documented modified monomers, and resolves altlocs coherently within a residue. Protein polymer residues supply amino-acid labels; water, ions, nucleic acids and free ligands do not become candidate amino-acid match points. Missing-coordinate handling is recorded rather than silently dropping difficult chains. One chain has no usable alpha-carbon coordinates and remains explicitly unusable. A total of 23,477 chains contain at least one incomplete non-glycine side chain. The centroid condition falls back to alpha carbon for 133,687 such residues; beta-carbon and representative-atom fallbacks occur at 4,965 and 130,065 residues, respectively. Glycine handling is part of the representation definition and is counted separately from incomplete density.

### 3.3. Representations and matching algorithm

|Representation|Frozen definition|
|---|---|
|CA|One observed alpha carbon per residue.|
|CB|Observed beta carbon; glycine receives a virtual beta carbon derived from N, CA and C backbone coordinates.|
|SC|Unweighted centroid of a complete heavy-atom side chain, including beta carbon; glycine or incomplete side chains fall back to CA.|
|Atom|One fixed residue-type-specific chemical representative atom, with a flagged CA fallback when absent. It is not a site-specific catalytic-role annotation.|
|Dual|CA and SC per residue. Point types must agree and the two points of a motif residue must bind the same target residue; different motif residues map injectively.|

All representations use the same source residues, ET labels and ranks. The main search fixes epsilon at 3 Å, the number of seed matches k at 30 and the augmentation vicinity radius at 6 Å. Ranked three-residue seeds are screened by compatible labels and pairwise-distance windows of twice epsilon, then extended in rank order with rigid realignment. The dual condition seeds on the first three ranked residues' alpha carbons and follows a fixed typed-point layout. It is consequently a constrained residue search, not an unrestricted doubling of independent points.

Searches receive 50,000 nodes and five seconds initially, followed by a uniform retry at two million nodes and thirty seconds if necessary. A budget-exhausted search is unresolved, not a known no-match. A resolved no-match is conditional on this fixed top-k heuristic, not proof that no feasible mapping exists anywhere in the complete combinatorial space. Successful mappings are independently checked for labels, residue injectivity, proper rigid rotation and all-point residuals.

The numerical core uses Numba-compiled searches. For nondegenerate three-point seeds, a planar Procrustes calculation replaces the equivalent three-dimensional SVD calculation; degenerate seeds fall back to SVD and augmented alignments retain the three-dimensional fit. Comparison with the SVD search covered all 4,380 original comparisons and 7,680 length-stratified reference comparisons. All resolved outputs agreed in status, residue indices and LRMSD within 10^-9 Å. This is an implementation validation, not a biological accuracy estimate.

![Figure 1. Separation of the geometry, independent-truth and reference-calibration workflows. Structural scores are not used to choose functional annotations or MSA correspondences. This is an AI-assisted conceptual schematic; the formal methods and saved records define the actual data flow.](figures/workflow.png)

### 3.4. Extended candidates and dependence control

MMseqs2 queried all indexed canonical protein sequences using identity at least 30%, query coverage at least 70% and E-value at most 10^-5 [5]. Original entries and sequences nearly identical to the original major/minor cohort were excluded from this extension. The 224 unique sequence–family candidates occur in 232 entries and 389 chain/model records. Sequence deduplication affects the candidate index, not inclusion in the complete reference search.

Functional assessment uses RCSB entity annotations, EC numbers, names and, where needed, chain-linked UniProt evidence [6]. Explicit alternative kinase activities, designed enzymes and other functional conflicts are not promoted to positives merely because they share sequence similarity. Broader-family evidence enters the main cohort but not the strict-functional cohort. Documented modified-monomer differences between native mmCIF canonical sequences and frozen coordinate sequences are reconciled using position-specific evidence; ordinary substitutions are not masked. All associated native coordinates and metadata were acquired successfully.

A representative chain for each sequence–family candidate is chosen using annotation support, model-1 preference and deterministic identifier order before examining geometry scores. Candidates are grouped into 161 sequence clusters at 70% identity and at least 80% coverage in both directions. Within each family, clusters are weighted equally and accepted sequences within a cluster share that weight. A supplementary analysis nests cluster, sequence and all associated chains. This prevents a highly replicated protein from providing many nominally independent confirmations.

### 3.5. Reference distributions and geometric rarity

Every motif/representation model has its own 64,602-record score distribution. We save three views: chain-equal, entry-equal, and entry-equal after removing detected motif sequence homologs. The last is primary. Source entries are excluded in advance; each target is evaluated after removing its entire entry. Entry weights are recalculated over retained chains so each included entry contributes total weight one. The background is a sequence-filtered structural population, not a collection of experimentally verified functional negatives.

For a finite target LRMSD r, the primary empirical score is

$$p(r)=\frac{1+\sum_j w_j\,\mathbf{1}(R_j\leq r)}{1+\sum_j w_j}.$$

The less-than-or-equal comparison treats ties conservatively. Known no-matches are represented at positive infinity and a no-match target receives p=1. Unknown reference mass gives lower and upper bounds by assigning it above or below the target threshold; an unresolved target receives [0,1]. These bounds express missing computational information and are not sampling confidence intervals. The score measures geometric rarity under a stated weighted reference. It is neither a probability of correct function nor a claim of exact conformal validity.

To reproduce the original smoothing approach, Gaussian KDE with a Sheather–Jones direct plug-in bandwidth estimates the finite-match conditional density [7]. Its integral from zero to r is saved both conditionally and after scaling by the full-reference finite-match fraction, with unknown mass added to the upper bound. This supplementary comparison uses a chain-equal inclusive background and excludes source/target entries before refitting. Negative-support kernel leakage is recorded without boundary renormalization. A numerically zero KDE tail is not evidence of a truly zero probability.

Calibration uses two deterministic, disjoint entry folds. One fold supplies the reference and the other supplies queries, then roles reverse. Event rates at alpha=0.001, 0.01 and 0.05 are averaged by entry. We save 5,000 entry-bootstrap replicates and a conservative event envelope based on the fractions of entries in which all chains or at least one chain satisfy the event. These intervals avoid presenting [0,0] as population certainty when no event is observed, although interpretation still relies on approximate entry independence or exchangeability.

### 3.6. Endpoints, inference and supplementary experiments

Cognate accuracy requires every motif residue to map to its operational cognate. Unknown truth stays in the denominator and expands an identification interval. AUC uses negative LRMSD, half credit for ties and the representation-specific no-match mass. Original-cohort negatives are targets from the other eleven families; extension negatives are the specified reference background. These different negative populations prevent direct interpretation of a cross-cohort AUC change as a model improvement.

The extension's primary H1 comparison is the per-family SC-minus-CA AUC difference on a common resolved subset across all five representations. Full-cohort bounds additionally propagate unknown searches. The second primary endpoint is the late-minus-early CA reference CDF at 1 Å. The two primary tests receive Holm adjustment. CB, Atom and Dual comparisons against CA form a separate three-test secondary family. Exact two-sided signed-rank tests enumerate sign assignments after removing numerical zero differences and average tied absolute ranks. Ten thousand motif-bootstrap replicates describe uncertainty in the mean effect. A bootstrap interval for a mean and a signed-rank test concern different statistics and need not give identical significance decisions.

For each of sixty models, 5% and 10% entry samples are drawn without replacement 5,000 times. Exact ECDF maximum errors are computed at all finite-score jump endpoints, retaining ties; unknown mass supplies an additional conservative error envelope. The practical maximum-error margin is fixed at 0.1. An independent random entry partition is compared with its complement using a 5,000-permutation K–S-style diagnostic, rather than treating a sample and its containing full set as independent. For the 3lzt motif, SJ-DPI is actually refitted for every sample and representation. Failed bandwidth fits remain counted.

Release dates come from the RCSB initial-release field. The cutoff is 17 August 2003, but both strata use current frozen coordinates. An exploratory standardization uses mean entry chain length with cutpoints 150/300/600 and resolution with cutpoints 1.5/1.8 Å. Common-support strata must contain at least ten entries from each period and receive pooled entry weights. Finally, fresh timing uses 48 identity/length-selected motif–target pairs across four length strata, all five representations and three interleaved repeats: 720 searches in one process after warmup, without geometry-cache reads.

## 4. Results

### 4.1. Complete reference coverage and computational validation

All 3,876,120 intended model–chain comparisons are present. They comprise 1,399,723 complete matches, 2,476,326 resolved no-matches, eleven budget-unresolved searches and sixty unusable-coordinate results. The sixty unusable results arise from applying sixty models to the single unusable chain. No unknown result is recoded as a no-match. The full matrix was checked against current model, geometry and engine fingerprints; SQLite integrity checks and all sixty automated tests passed. A complete replay computed zero new geometry results and reused all 3,876,120 cached comparisons.

### 4.2. Original targets: substantial separation without exact numerical recovery

CA confirms 61 exact cognate matches among 73 homolog pairs. With three uncertain pairs, the corresponding identification range is 83.56%–87.67%. This does not reproduce the original 69/73 claim, and the difference cannot be attributed solely to the reference library: exact cognate recovery is determined by the correspondence, labels, geometry and search, whereas the reference distribution changes interpretation of a returned score. The paper prints 95.4% alongside 69/73; we retain its stated count, whose arithmetic percentage is approximately 94.5%. Figure 2 reconstructs the original-style LRMSD comparison. Figure 3 adds the paired representation endpoint required by the proposal.

|Representation|Confirmed cognate /73|Unknown truth|Accuracy identification range|Original macro-AUC|
|---|---:|---:|---|---:|
|CA|61|3|0.8356–0.8767|0.9082|
|CB|54|3|0.7397–0.7808|0.8743|
|SC|58|3|0.7945–0.8356|0.8746|
|Atom|54|3|0.7397–0.7808|0.8043|
|Dual|61|3|0.8356–0.8767|0.8393|

![Figure 2. Reproduction of the original evaluation's LRMSD presentation: CA results for all 73 original target identifiers, faceted by motif family. Homologs and other-family targets are distinguished. Known no-matches are placed at 3.3 Å solely for display; that ordinate is not a measured LRMSD and does not enter AUC as a finite score.](figures/Fig1_original_LRMSD.png)

![Figure 3. Family-paired AUC across all five representations. Left: original targets, with other-family targets as negatives. Right: extended annotation-supported positives versus the specified nonhomolog reference. Extension point estimates use a common resolved cohort across representations. The two panels have different negative populations and must not be compared as a before/after gain.](figures/Fig2_AUC.png)

The V68N anchor behaves as required at the cognate residue: the asparagine substitution is incompatible with the motif's allowed label at residue 68. An alternative complete site can still be returned elsewhere in the target. Accordingly, the correct regression criterion is rejection of that cognate mapping, not rejection of every possible complete mapping in the chain. More generally, the original 1f8eA homologs have no complete CA matches under the frozen implementation, while 1amk returns a noncognate alternative. These outcomes explain why visual separation, exact correspondence and reference significance must be read separately.

### 4.3. Candidate validation and representation ablation at scale

Annotation review yielded 108 EC-supported candidates, seventeen supported by functional names, twenty-five supported at a broader-family level, seventy-three functional conflicts and one unresolved candidate (Figure 4). The main positive cohort therefore contains 150 candidates and the strict sensitivity contains 125. The expanded positive set is approximately twice the original cohort, not the one-to-two orders of magnitude anticipated in the proposal. It adds diversity without making an unsupported sample-size claim.

Two fixed MSA-add modes agree without sequence gaps for 181/224 candidate sequences; 26 disagree and seventeen contain a gap. After coordinate availability is considered, 292/389 chain/model records have a unique scoreable operational correspondence. Among the 150 preselected main-positive representatives, 28 remain uncertain for cognate scoring. All candidates, including functional conflicts and uncertainty, retain their geometric results.

![Figure 4. Independent candidate validation and correspondence coverage. Functional support, broader-family evidence, conflict and unresolved annotation are distinct outcomes, not categories selected by geometric score. Sequence-level and chain-level mapping counts have different denominators.](figures/Fig5_candidate_validation.png)

|Representation|Main macro-AUC, 12 families|Strict macro-AUC, 11 families|Main correct / incorrect / unknown|
|---|---:|---:|---|
|CA|0.9036|0.9262|72 / 50 / 28|
|CB|0.8600|0.8723|69 / 53 / 28|
|SC|0.8664|0.8724|71 / 51 / 28|
|Atom|0.7930|0.7995|63 / 59 / 28|
|Dual|0.8160|0.8070|76 / 46 / 28|

The main H1 effect is mean paired delta-AUC=−0.037210, with motif-bootstrap 95% interval [−0.079594, −0.001234], exact signed-rank p=0.233398 and primary-family Holm p=0.312500. Unknown-search identification bounds for the full-cohort mean effect are [−0.037227, −0.037192], so missing searches have negligible influence on its descriptive direction. Nevertheless, the planned signed-rank test does not support a general improvement, and its nonsignificance is not an equivalence result. The mean-bootstrap interval and the rank test are reported together without treating them as interchangeable inferential procedures.

|Secondary contrast against CA|Mean delta-AUC|Motif-bootstrap 95% interval|Exact p|Holm p, three tests|
|---|---:|---|---:|---:|
|CB|−0.0436|[−0.0888, −0.0043]|0.042480|0.084961|
|Atom|−0.1106|[−0.1888, −0.0387]|0.018555|0.055664|
|Dual|−0.0876|[−0.1753, −0.0068]|0.203613|0.203613|

The raw cognate totals favor Dual slightly over CA, whereas its macro-AUC is lower. This is not a contradiction: a model can improve exact mapping for some positives while returning tied no-matches for other positives and much of the background. Family weighting also differs from pooling all raw candidates. Figure 5 reports family-level, sequence-cluster-weighted cognate intervals instead of presenting repeated chains as extra successes.

![Figure 5. Extended main-positive cognate recovery by family and representation. Solid height denotes confirmed cluster-weighted accuracy; hatching adds unknown-truth/search mass. Whiskers show conservative cluster-event envelopes, not certainty from a possibly degenerate all-success bootstrap. Titles give raw candidate counts.](figures/Fig6_extended_cognate.png)

### 4.4. The proposed failure-case mechanism is not consistently supported

|Family|Original CA AUC|Original SC AUC|Extended positives|Extended CA AUC|Extended SC AUC|Extended Dual AUC|
|---|---:|---:|---:|---:|---:|---:|
|1amk|0.9306|0.8750|40|0.9088|0.7720|0.7383|
|1f8eA|0.4859|0.5000|10|0.7230|0.5677|0.5499|
|1finA|0.6571|0.5571|9|0.8174|0.8614|0.9629|

The extended SC effects for 1amk and 1f8eA are negative, contrary to H2. For 1finA, SC improves the extended background AUC by 0.0440 and Dual has high separation, but the extension positives are broader CDK-family members; no candidate satisfies the strict CDK2 extension definition. This is not a controlled test of identical CDK2 proteins in different conformations. The original cohort, where SC lowers AUC and cognate recovery, also does not establish that flexibility is the unique cause. Thus, the predicted H2/H3 contrast is not demonstrated, and increased AUC alone cannot be described as repair of a cognate site.

The functional-conflict candidates supply a different, exploratory specificity test. In 1finA, CA, SC and Dual AUCs against the 65 conflict candidates are 0.5923, 0.6471 and 0.6614, respectively. Such modest values show why strong separation from a broad structural background is not sufficient evidence of fine functional specificity. Most other conflict families have only one to three negatives, limiting stable interpretation.

The all-chain sensitivity identifies 85 main-positive candidates with multiple associated chains/models. Known cognate correctness differs across those chains for three CA candidates, twelve SC candidates and eleven Dual candidates. Representation performance can therefore depend on the chosen observed conformation even at the same sequence. These observations motivate conformer-aware follow-up but do not by themselves identify a causal mechanism.

### 4.5. Reference rarity, calibration and sampling

The primary reference distributions and original-target rarity scores are provided in Appendix A. CA's inclusive chain-equal median empirical upper p is 0.1836 for the original 1amk homolog and 0.3064 across original 1finA homologs. Their mixture-scaled KDE medians are similar, 0.1843 and 0.3075. The original 1f8eA homologs are no-matches and receive p=1, so there is no finite conditional KDE integral for them. This reproduces the need to distinguish problematic motifs, but not every original numerical tail probability.

At nominal alpha=0.001, held-out entry-balanced event bounds across sixty models and two folds range from zero to 0.001909. The corresponding maximum upper rates at alpha=0.01 and 0.05 are 0.011683 and 0.055903. Figure 6 shows model/fold-specific diagnostics and conservative intervals. Some Dual models are strongly conservative because nearly all retained background targets have no complete match. A calibrated geometric rarity event is still not a validated functional false-positive rate.

![Figure 6. Two-fold, entry-disjoint calibration for all five representations. Marker shapes distinguish folds; the diagonal denotes the nominal threshold. Intervals are conservative entry-event envelopes. The vertical symmetric-log scale includes zero rather than replacing it with a positive display floor. Dependence between different PDB entries remains a limitation.](figures/Fig9_calibration.png)

|Entry fraction|Across-model range of 95th-percentile exact CDF error|Models meeting 0.1 unknown-aware margin|Lowest individual HP threshold agreement|
|---|---|---:|---:|
|5%|0.0000–0.0330|60/60|0.6736|
|10%|0.0000–0.0227|60/60|0.6796|

All models satisfy the stated overall CDF approximation criterion. However, near-threshold original homologs can change their alpha=0.01 classification in roughly one third of samples. Figures 7 and 8 therefore distinguish global distribution stability from individual decision stability. The 3lzt SJ-DPI refits succeed in all 5,000 draws per fraction for CA, CB, SC and Atom. For Dual, the filtered reference supplies essentially no finite matches and zero of the 5,000 draws at either fraction can fit SJ-DPI. An apparently stable near-zero sub-CDF is not evidence that a conditional density is estimable. Failed fits were not replaced with arbitrary bandwidths.

![Figure 7. Entry-sampling CDF bands for selected CA and SC 3lzt models, comparing 5% and 10% samples with the full reference. Sampling is by entry, not by independent chain. Bands include retained unknown mass; the tabulated exact maximum errors use all actual score jumps, not merely this display grid.](figures/Fig10_sampling_cdf.png)

![Figure 8. Supplementary finite-match conditional densities and sampling bands from actual Sheather–Jones direct plug-in refits. These densities do not contain the full no-match probability mass and must not be interpreted as the primary mixture-aware p score. Bands are conditional on successful fitting.](figures/Fig10_sampling_density.png)

### 4.6. Release-date composition and empirical cost

The early release stratum contains 1,407 entries and the late stratum 26,229. At 1 Å, the CA late-minus-early CDF difference averages −0.004094 across twelve motifs (exact p=0.156250; primary Holm p=0.312500). The full-cohort unknown-quality bounds are [−0.004097, −0.004077]. Length/resolution standardization gives a mean CA difference near −0.0053, with at least 99.6% entry coverage in common-support strata. The direction is a small reduction in low-LRMSD background mass, not the mechanically inflated rarity probabilities anticipated from database growth alone. Since the reference statistic is a proportion, adding entries does not necessarily increase it; composition, weighting and tail resolution matter.

![Figure 9. Initial-release-date reference CDFs, using current coordinates in both periods and each model's own geometry. The early/late contrast is a retrospective composition analysis, not a reconstruction of the original 2003 coordinate snapshot. Whole-entry weights and motif-specific homolog exclusions apply.](figures/Fig7_release_date_CDF.png)

The fresh benchmark contains 144 searches per representation. Median paired time ratios relative to CA are 0.97 for CB, 1.05 for SC, 0.89 for Atom and 1.13 for Dual; Dual's 95th-percentile paired ratio is 2.38. None of these 720 searches remains unresolved. Figure 10 shows timings across chain-length bins. The experiment does not support a disproportionate median-cost explosion for this constrained Dual implementation. It also cannot refute a theoretical worst-case bound: typed-residue binding, CA seeding, pruning and the finite selected targets do not follow an unrestricted independent-point doubling argument.

![Figure 10. Fresh runtime distributions in four metadata-selected chain-length strata, with warmup and three interleaved repeats. Geometry-result cache reads are excluded. Paired ratios compare the same motif–target pair within a repeat; simultaneous full-reference traversal times are not substituted for these measurements.](figures/Fig11_runtime.png)

### 4.7. Direct comparisons with the published experiments

| Published experiment | This reproduction | Main result |
|---|---|---|
| Figure 1, original family inventory | Recovered all twelve source motifs, 71 ranked sites and the same 73 homolog target identifiers. | Same test panel; cognate truth uses independent positional evidence. |
| Figure 2, LRMSD and cognate recovery | Repeated all 876 original Cα comparisons and plotted finite LRMSDs. | 61/73 confirmed cognates versus 69/73 reported; macro-AUC 0.9082 on the full resolved panel. |
| Figure 3, reference sampling | Repeated 5% sampling 5,000 times and refitted the Gaussian/SJ-DPI density for 3lzt. | The worst across-model 95th-percentile CDF error was 0.0330 at 5% and 0.0227 at 10%. |
| Figure 4, rarity of finite matches | Recomputed the per-motif finite-match KDE integral with the modern reference. | 57/71 homolog p values in 0.01%–1%; 352/365 other-family p values above 10%. |
| Section 3.2, reference redundancy | Reweighted the same modern Cα searches so each exact canonical sequence had equal total mass. | Largest absolute finite CDF change including the upper uncertainty bound was 0.0237. |
| Section 2.4, search efficiency | Compared ET and shuffled motif orders within MA with fixed coordinates, labels and budgets. | ET used fewer counted search nodes in all twelve motifs. The independent GH comparison was outside scope. |

The original Figure 2 describes nine of twelve motifs as separating homologs from most other-family matches. Using AUC above 0.5 as our explicit descriptive criterion among finite matches, lower homolog LRMSDs prevailed for all eleven evaluable motifs. The twelfth, 1f8eA, returned no complete homolog match. This denominator conditions on finding a match. The full-panel macro-AUC of 0.9082 instead includes resolved no-matches as ties at positive infinity. The published exceptions also warrant individual interpretation. The single 1amk homolog match was noncognate and had conditional p=0.283. The three 1finA homolog matches were cognate, with conditional p values of 0.281–0.518. The two 1f8eA targets contributed no finite p values. Thus the original weak motif specificity persists in different forms across these families.

For Figure 4 we integrated the chain-equal Gaussian/SJ-DPI density from zero to each finite observed LRMSD, conditional on a complete match. We excluded the motif-source and target entries before fitting. Among 73 homolog comparisons there were 71 finite matches and two no-matches. Among 803 other-family comparisons there were 365 finite matches and 438 no-matches. The binned comparison in the table uses the 436 finite fits. The empirical calibration in §4.5 also accounts for the mass of no-matches and unknowns.

![Figure 11. Finite-match geometric rarity in the format of the published Figure 4. Shading marks 0.01%–1% and the dashed line marks 10%. These conditional estimates use the modern reference. No-matches contribute to the reported status totals.](figures/PaperStyle_Rarity.png)

### 4.8. Effects of motif order and reference weighting

The paper's Geometric Hashing (GH) comparison motivates a within-engine test of the effect of residue order. For each motif we kept the ranked order as a control and drew eight distinct shuffled orders with a fixed generator seed. The search carries coordinates and allowed labels with each residue. We restored the original residue order before scoring cognate correspondence. All 7,884 searches use the same original targets, engine, thresholds and retry policy. The workload measure sums the engine's counted candidate seed and augmentation nodes, including any retry work. It omits some distance and candidate operations and is distinct from wall-clock time.

The original ordering required 2.74 million counted nodes compared with 6.55 million for the average shuffled condition, a 58.1% reduction. All twelve families favored ET in counted nodes. Macro-AUC was 0.9082 with ET and 0.8408 averaged over shuffles. The exact cognate totals were 61/73 with ET and 57.625/73 averaged over shuffles. Family-level two-sided sign flips were applied to the log node ratios (with one added to each count), differences in AUC and differences in cognate counts. Holm-adjusted p values were 0.0015, 0.2188 and 0.2500, respectively. This follow-up uses family-level paired contrasts conditional on the sampled orders. It gives clear evidence of lower node counts and much weaker evidence for accuracy effects.

For the reference-weighting comparison, we excluded the source entry and grouped chains by identical canonical sequences from the frozen chain inventory. Within each sequence, weight was divided equally among all its structures and models, retaining structural variability. This yielded approximately 31,615 sequence units per motif. Over all finite LRMSD jumps, the maximum absolute change between chain- and sequence-equal lower CDFs ranged from 0.00054 to 0.02365 across motifs. Propagating unresolved and unusable scores into matched upper CDF bounds gave a maximum difference of 0.02367. The original nonredundant subset membership and redundancy cutoff were unavailable. This sensitivity addresses repeated exact sequences in the modern archive, while near-identical sequences and rare-tail decisions warrant separate checks.

### 4.9. Testing ligand-pose transfer in muconate lactonizing enzymes

The same overall reaction can proceed through different stereochemical mechanisms. We evaluated two homologous muconate lactonizing enzymes (MLEs) whose mechanistic labels came from deuterium incorporation and NMR measurements [15]. Both form (4S)-muconolactone. The Pf-5 enzyme follows a syn course and the M. smegmatis enzyme follows an anti course. This gives an experimentally established distinction even when the catalytic residue identities and reaction product agree.

We used the product-bound structures 3DGB and 3DG6 as templates, and 3FJ4 and 3DG7 as held-out crystal entries. The motif comprises two lysines and three magnesium-coordinating acidic residues. We searched each chain using Cα and a functional-center representation with lysine NZ and acidic carboxylate midpoints. A protein-only rigid fit transferred the template product. The target product oxygen O6 was reserved for scoring. Metal-only and product-free structures supplied additional correspondence controls, for 48 total searches across 13 chains from seven entries.

![Figure 12. Protein-only motif LRMSD versus the position error of the transferred lactone carbonyl oxygen. Each point represents one chain and template pair. The two shapes denote separate target crystal entries.](figures/mle_product_transfer.png)

On the product-bound test chains, both methods recovered all five catalytic residues in all 24 searches. Across mechanisms, Cα LRMSD was 0.254–0.269 Å, while the transferred carbonyl oxygen missed by 8.50–8.64 Å. Transfers between crystals of the same enzyme missed by 0.11–0.20 Å. Using functional centers left a cross-mechanism error of 8.02–8.14 Å. The transferred carbonyl also moved away from the experimentally discussed contact nitrogen, changing cross-mechanism Cα transfer distances from the observed 2.97–3.98 Å to 9.71–11.43 Å. These values show that the local alignment alone was insufficient for successful product-pose transfer. The repeating chain observations describe two proteins with product structures, and the NMR evidence establishes the stereochemical courses independently of the coordinate analysis.

### 4.10. Predicting measured substrate preference in LDH and MDH

This extension used measured turnover of two alternative substrates as the outcome. We curated four wild-type enzymes for which pyruvate and oxaloacetate efficiencies could be paired under the same conditions within an assay [10–13]. The response was the base-10 log of their efficiency ratio. The common mass normalization cancels for the Vmax/Km ratio of L. pentosus. We defined near-balanced activity as measured turnover on both substrates and efficiencies within fivefold (absolute log ratio ≤0.699). Assay conditions differ across proteins, so the response is specific to the reported conditions. In particular, the older L. casei measurements used a different pH for each substrate. We used the two pH 4.8 measurements in Mori et al. instead.

| Wild-type protein | UniProt | Primary PDB and complete chains | Pyruvate/oxaloacetate efficiency ratio | Assay source |
|---|---|---|---:|---|
| E. coli MDH | P61889 | 3HHP A, C | 6.09 × 10⁻⁹ | Yin and Kirsch, Table 1 [10] |
| G. stearothermophilus LDH | P00344 | 1LDN A–H | 1,050 | Wilks et al. [11] |
| L. pentosus LDH | P56511 | 1EZ4 B, D | 2.19 | Arai et al., Table 1 [12] |
| L. casei LDH | P00343 | 2ZQZ B, E, F | 129.7 | Mori et al., Table S7 [13] |

We checked deposited polymer sequences against UniProt and accepted only exact aligned sequences with the documented terminal omissions. 1EMD differs from the E. coli reference at two positions, including residue 80 beside the specificity loop. We used sequence-matched 3HHP instead. All structural comparisons used chains with complete core and pocket atoms, taking the median distance across chain pairs. A chain was never an independent kinetic observation. H. marismortui 4JCO provided a separate directional control. Pyruvate activity was undetected in its source study [14], so we kept the response out of numerical fitting and scoring.

We compared full-length global sequence distance, a five-site Cα fit, and a combined distance with specificity-pocket side-chain geometry and residue identity. Global BLOSUM62 alignment defined corresponding sites in E. coli numbering. Core positions were 117, 146, 150, 153 and 177. Pocket positions were 81, 85, 87, 210 and 214. The combined distance averaged the core LRMSD in units of 1 Å, the median side-chain centroid RMSD in units of 2 Å after the core fit, and the fraction of pocket labels that differed. These distances were calculated from protein residues alone. The same exponential distance-weighted predictor was used for all three comparisons, with bandwidth equal to the median between-cluster distance in the training fold and equal prior weight per cluster. At the primary threshold of 60% global identity with 80% alignment coverage, L. pentosus and L. casei (67.5% identity) belonged to the same held-out cluster. The other two proteins formed singleton clusters.

![Figure 13. LDH/MDH substrate preference measured kinetically and predicted with complete 60%-identity sequence clusters held out. Each protein contributes one measured value and one prediction per method. The shaded range marks efficiencies within fivefold.](figures/ldh_specificity.png)

The cluster-balanced mean absolute errors on the log10 scale were 6.32 for sequence, 7.93 for the Cα core, and 6.42 for Cα plus pocket. The held-out training-mean baseline was 6.89. The pocket reduced error by 1.52 log units relative to the Cα core and increased it by 0.10 relative to sequence. Two-sided paired sign tests on three cluster-level error differences gave Holm-adjusted p=1.00 for both contrasts. The tests are exploratory because there are three clusters and their cross-validation training sets overlap. When the only quantitative MDH was held out, its measured outcome was outside the training response range. The interpolating predictor therefore could not recover this extreme.

The measured L. pentosus ratio was 2.19. Its predicted log10 ratios were −1.74 (sequence), −4.83 (Cα) and −2.28 (Cα plus pocket). All three missed the near-balanced sample at the primary threshold. The five pocket residue identities were identical in L. pentosus and L. casei. At the looser 70% threshold, their folds split and sequence and Cα plus pocket returned L. pentosus to the near-balanced band, with predictions of −0.15 and −0.06. They simultaneously missed the measured pyruvate preference of L. casei. The better prediction for L. pentosus under that split therefore has limited value as evidence of generalization to a new clade. Substituting the T-state structure 2ZQY for the R-state 2ZQZ shifted the L. casei Cα prediction by 0.63 log units and the pocket prediction by 0.02. All three models assigned the direction-only H. marismortui control to the oxaloacetate side.

## 5. Discussion

### 5.1. What was reproduced, and what the extension adds

The reproduction covers the original motif inventory and all three computational result figures. The finite-match LRMSD and rarity distributions support the paper's principal separation result, and the repeated entry draws support the practical stability of the reference distribution. The exact cognate tally is lower, the 1f8eA exception changes form, and the 2003 coordinate snapshot and original family truth remain unavailable. The within-engine order experiment supports the paper's efficiency mechanism within MA. The historical comparison with a separate GH implementation remains outside the project scope.

The five-representation experiment provides a substantive answer within this scope. SC does not improve the mean family AUC in either original or extended point estimates; the planned extension test does not support H1. H2's predicted rescue is absent in the extended 1amk and 1f8eA cohorts. H3 remains underdetermined because broader-family CDKs do not isolate CDK2 conformational flexibility. H4's predicted practical cost explosion is not observed in the constrained benchmark. These outcomes are reported as limits on the proposed mechanisms, without replacing the hypotheses after seeing the results.

The additional contribution is statistical and biological bookkeeping that changes what the results mean. Entry-balanced references reduce duplication effects; source/target exclusion prevents direct self-comparison; sequence clustering limits near-replicate positives; functional conflicts test a harder notion of specificity; and unknown-mass bounds avoid converting a computational or annotation gap into a clean negative. None makes the reference a perfect functional null, but together they make the evidence substantially more auditable than a single match rate or p-value plot.

### 5.2. Why more reference structures do not repair every failure

Independent fitting of the operational CA cognate sites shows the constraints directly. Among 150 main-positive representatives, 28 have unknown truth, eleven have incompatible labels and twenty have geometrically infeasible cognates. Of the remaining 91 feasible cases, 72 return the exact cognate, eighteen return a different correspondence with a lower LRMSD, and one returns no complete match under the heuristic. Enlarging the reference population can calibrate the rarity of each returned score; it cannot change these labels, coordinates or candidate correspondences.

This decomposition also separates different improvement strategies. A feasible but missed mapping calls for a search-budget or seed-selection study. A lower-LRMSD wrong mapping calls for information that better expresses the biological objective, rather than simply more computation optimizing the same geometric score. Unknown correspondences require independent sequence or catalytic-role curation. Label-incompatible or geometrically infeasible cognates require a newly justified model definition, with new validation data and a new reference distribution. Their causes should not all be labeled an algorithm failure or a representation failure.

### 5.3. Sensitivity analyses and limits

Original-cohort sensitivities increase k uniformly to 300, change the centroid to exclude beta carbon, and restrict to 58/73 targets passing a source/target side-chain-quality criterion. The uniform k=300 SC-minus-CA macro-AUC difference is −0.0184 (exact p=0.460938), while the beyond-beta-carbon centroid's macro-AUC is 0.8199. These analyses show that plausible definitions and heuristics matter; they do not justify selecting the best post hoc setting for the extension. The main extension remains the frozen k=30 comparison.

The twelve motifs limit external validity, and motif-wise inference has low power. Closely related motifs and different PDB entries need not be independent. The operational MSA truth can be wrong even when its two add modes agree. Alpha-carbon fallbacks dilute the side-chain contrast, and the representative-atom definition is not a manually audited catalytic-atom template. The fixed 3 Å tolerance may affect representations differently. Date strata confound acquisition history with reference composition and use current coordinates throughout. Annotation-supported function is not a new biochemical assay. Finally, runtime results are specific to this implementation, machine and selected targets, and the environment lock is not a portable container.

The immediate priority is to resolve uncertain correspondences and curate site-specific chemical roles using evidence independent of geometric scores. A subsequent, predeclared study could compare complete fixed cohorts under larger k, explicit conformational ensembles, or chemically informed correspondence scores. Any new representation must have its own recalculated reference and held-out diagnostics. Retuning labels or tolerances on the same evaluated targets and reporting the resulting gains as independent validation would not resolve the present limitations.

### 5.4. What related studies suggest about the negative centroid result

Chen et al. introduced Cavity-Aware Match Augmentation (CAMA) in 2006 [8]. The experiment adds geometric tests for the unoccupied space needed for ligand binding. Across their eighteen motifs, the reported operating point removed 80% of the false positives and retained 87% of the true positives found by the corresponding point-based motifs. Our centroid experiment adds information about occupied positions. Its global AUC addresses a different question from choosing an operating point for a cavity constraint. Our functional-conflict cohort offers a concrete setting to test whether a cavity-aware criterion improves discrimination while preserving confirmed cognates. A fair evaluation would define ligand and cavity evidence independently of score outcomes and report positive retention and conflict rejection at fixed operating points on held-out families.

Kristensen et al. reused ET in template construction, structural search and post-match discrimination [9]. Our order ablation holds motif sites and labels fixed, so it isolates search prioritization within MA. It gives no estimate of the separate benefits of choosing which sites enter the motif or using evolutionary agreement after the structural fit. Their study suggests a complementary test for the feasible cognate cases that lost to lower-LRMSD alternatives. Adding independently defined evolutionary agreement to the ranking criterion could be compared with LRMSD alone on the same candidates, with the scoring rule fixed before testing.

## 6. Conclusion

This project reproduces the operational structure of MA and its reference-statistical workflow, and extends both to every protein chain/model in the available high-quality library. It recovers the authors' motif inputs and provides a controlled five-representation comparison, but does not recover every original numerical conclusion. In the tested families, adding side-chain geometry does not consistently improve homolog/background separation. The expanded experiments further show that exact cognate correspondence, broad-background AUC, hard-negative specificity and geometric rarity answer different questions. The defensible course-project outcome is therefore a reproducible computational study with qualified biological conclusions, rather than a claim that one coordinate representation universally solves functional-site recognition.

## References

[1] Chen BY, Fofanov VY, Kristensen DM, Kimmel M, Lichtarge O, Kavraki LE. Algorithms for Structural Comparison and Statistical Analysis of 3D Protein Motifs. Pacific Symposium on Biocomputing. 2005;10:334–345. https://psb.stanford.edu/psb-online/proceedings/psb05/chen-b.pdf

[2] Chen BY and colleagues. Supplementary motif definitions for PSB 2005. Author-hosted resource. https://www.cse.lehigh.edu/~chen/papers/PSB2005/

[3] Katoh K, Standley DM. MAFFT Multiple Sequence Alignment Software Version 7: Improvements in Performance and Usability. Molecular Biology and Evolution. 2013;30:772–780. https://doi.org/10.1093/molbev/mst010

[4] MAFFT documentation. Adding unaligned sequences into an existing alignment; fixed-length mapping and correspondence output. https://mafft.cbrc.jp/alignment/software/addsequences.html

[5] Steinegger M, Söding J. MMseqs2 enables sensitive protein sequence searching for the analysis of massive data sets. Nature Biotechnology. 2017;35:1026–1028. https://doi.org/10.1038/nbt.3988

[6] RCSB Protein Data Bank. Data API and Search API documentation. https://data.rcsb.org/ and https://search.rcsb.org/

[7] Sheather SJ, Jones MC. A Reliable Data-Based Bandwidth Selection Method for Kernel Density Estimation. Journal of the Royal Statistical Society, Series B. 1991;53:683–690. https://doi.org/10.1111/j.2517-6161.1991.tb01857.x

[8] Chen BY, Bryant DH, Fofanov VY, Kristensen DM, Cruess AE, Kimmel M, Lichtarge O, Kavraki LE. Cavity-aware motifs reduce false positives in protein function prediction. Computational Systems Bioinformatics Conference. 2006;5:311–323. https://www.cse.lehigh.edu/~chen/papers/pdfs/csb2006.pdf

[9] Kristensen DM, Chen BY, Fofanov VY, Ward RM, Lisewski AM, Kimmel M, Kavraki LE, Lichtarge O. Recurrent use of evolutionary importance for functional annotation of proteins based on local structural similarity. Protein Science. 2006;15:1530–1536. https://www.kavrakilab.rice.edu/publications/kristensen-chen2006recurrent-use-of.pdf

[10] Yin Y, Kirsch JF. Identification of functional paralog shift mutations: conversion of Escherichia coli malate dehydrogenase to a lactate dehydrogenase. PNAS. 2007;104:17353–17357. https://doi.org/10.1073/pnas.0708265104

[11] Wilks HM, Hart KW, Feeney R, et al. A specific, highly active malate dehydrogenase by redesign of a lactate dehydrogenase framework. Science. 1988;242:1541–1544. https://doi.org/10.1126/science.3201242

[12] Arai K, Kamata T, Uchikoba H, Fushinobu S, Matsuzawa H, Taguchi H. Some Lactobacillus L-lactate dehydrogenases exhibit comparable catalytic activities for pyruvate and oxaloacetate. Journal of Bacteriology. 2001;183:397–400. https://doi.org/10.1128/JB.183.1.397-400.2001

[13] Mori S, Niide T, Toya Y, Shimizu H. A method for predicting enzyme substrate specificity residues using homologous sequence information. Protein Science. 2025;34:e70318. https://doi.org/10.1002/pro.70318

[14] Cendrin F, Chroboczek J, Zaccai G, Eisenberg H, Mevarech M. Cloning, sequencing, and expression in Escherichia coli of the gene coding for malate dehydrogenase of the extremely halophilic archaebacterium Haloarcula marismortui. Biochemistry. 1993;32:4308–4313. https://doi.org/10.1021/bi00067a020

[15] Sakai A, Fedorov AA, Fedorov EV, et al. Evolution of enzymatic activities in the enolase superfamily: stereochemically distinct mechanisms in two families of cis,cis-muconate lactonizing enzymes. Biochemistry. 2009;48:1445–1453. https://doi.org/10.1021/bi802277h

## Appendix A. Supplementary Reproduction Figures

The supplementary figures retain the complete twelve-family views. They are regenerated experimental plots, not copies of the published figures. All plotted points and distributions correspond to the current frozen experiment. The empirical and smoothed reference conventions are stated separately to avoid attributing a weighting or no-match-handling change to a biological effect.

![Figure S1. Original family inventory and all minor target identifiers, reconstructed from the original evaluation specification. The family total is 73 homolog pairs.](figures/Fig0_original_families.png)

![Figure S2. All sixty model-specific primary reference CDFs. Finite complete-match sub-CDFs preserve their no-match mass at positive infinity; upper/lower ranges retain unknown mass.](figures/Fig3_reference_CDF.png)

![Figure S3. Original homolog geometric rarity across five representations, using each model's own primary reference and removing the whole target entry. Intervals denote unknown-quality identification bounds, not confidence intervals.](figures/Fig4_original_pvalues.png)

![Figure S4. Original homolog/non-homolog CA rarity under the empirical reference model, corresponding to the significance-comparison role of the original paper's statistical figure. Threshold counts are descriptive and do not provide multiple-target functional-discovery control.](figures/Fig4b_original_HP_NHP_pvalues.png)

![Figure S5. Gaussian/SJ-DPI integral counterpart for original CA targets. The inclusive chain-equal finite-match conditional density is integrated from zero, scaled by full-chain finite-match mass and supplemented with unknown mass. Source and target entries are excluded. Zero numerical tail estimates are not true zero probabilities.](figures/Fig4c_original_KDE.png)

![Figure S6. Early/late release-date p-score comparison for original targets. Both strata use current coordinates; differences in reference size also change the empirical tail floor.](figures/Fig8_release_date_pvalues.png)

## Appendix B. Reproducibility and Evidence Inventory

The numerical analysis uses neuroai Python 3.11.15, NumPy 2.4.6, SciPy 1.17.1, Gemmi 0.7.5, Biopython 1.88 and Numba 0.65.1. MAFFT 7.505 and MMseqs2 15-6f452+ds-2 run through the available WSL environment. Search fingerprints include model definitions, represented coordinates and budget-relevant engine code. Geometric outputs, annotation decisions, correspondence maps and downstream statistics are separate cached objects, allowing rescoring without repeating unchanged geometry.

|Saved artifact|Role in this report|
|---|---|
|proposal.tex; chen-b.pdf|Original planned experiments and source paper.|
|pipeline_v4/models.json; proposal_audit_20261105/original_pilot/author_motifs.json|Frozen sixty models and recovered source motif evidence.|
|pipeline_v5/scores.npz; chain_inventory.json|Complete 60 by 64,602 score matrix and chain/model identities.|
|pipeline_v5/evaluation_results.jsonl|All 4,380 current original-cohort comparison records.|
|pipeline_v5/validation/|Annotation evidence, native numbering maps, sequence clusters and operational correspondence.|
|pipeline_v5/extended_results.json|1,945 extended chain-by-representation results with failure diagnosis.|
|pipeline_v5/reference_pvalues.npz|Per-reference-chain whole-entry-leaveout bounds and fold calibration results.|
|pipeline_v5/primary_inference.json; extension_analysis.json|Primary/secondary tests, family endpoints and sensitivity cohorts.|
|pipeline_v5/calibration.json; sampling_summary.json; date_analysis.json|Held-out diagnostics, repeated sampling and date-composition results.|
|pipeline_v5/kde_targets.json; benchmark.json|Gaussian/SJ-DPI counterparts and fresh runtime measurements.|
|pipeline_v5/provenance.json; verification.json; tests.xml|Input/output hashes, complete matrix checks and sixty passing tests.|
|reproduce_v5.ps1|Ordered input verification, cache reuse, analysis, tests and empirical figures.|

The report-specific manifest records the manuscript, figure inputs and statistical source hashes. The complete empirical figure set is available as vector PDF and 300 dpi PNG. The two conceptual illustrations are AI-assisted and are not used as numerical evidence. No measurements were inferred from their visual content. The report is accompanied by editable Markdown and LaTeX sources so that course-specific formatting can be changed without modifying the numerical experiment.
