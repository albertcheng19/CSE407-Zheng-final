# Reproducing Match Augmentation
Ruizhe Zheng · CSE 407 · 15 minutes

## 1. Opening | 0:00–0:40

A low structural alignment error is easy to report. The hard question is what decision it supports. This project reproduces a method from Chen and colleagues that searches for a small active-site motif inside a protein structure. I first ask whether I can recover the original evidence for this method. Then I change the residue representation and test whether the geometry helps predict two outcomes with independent biochemical evidence. The key distinction throughout is between finding a site and making a prediction about what that site does.

## 2. Hypotheses | 0:40–2:00

The original paper relies on two hypotheses. The first is that the residues in a functional motif have a hierarchy of importance. Evolutionary Trace, or ET, supplies a rank. If I start with the most informative residues, I should do less search work while still recovering cognate sites. The competing explanation is that rank provides no meaningful search advantage once geometry and amino acid labels are held fixed. I isolate ordering by comparing the authors' order with eight shuffled orders in the same engine.

The second hypothesis is that a truly corresponding active site should fit unusually well relative to chance structural matches. Its null is that cognate and background matches have similar score distributions. I assess this with the original same-family versus other-family comparisons and the rarity of each LRMSD in a broader reference. These are testable formulations of the authors' claims. My separate extension asks whether a residue representation with more chemical detail improves these predictions.

## 3. Original method workflow | 2:00–4:05

Start with a major structure and a family alignment of homologs identified by sequence. Evolutionary Trace ranks the residues and assigns allowed amino acid labels. The paper selected four to nine high-ranked residues around the known site and took their alpha carbons as the motif points.

The target is the whole protein chain. First, take the three best-ranked motif positions. Enumerate distinct target triples whose labels are allowed. Each of their three pairwise distances must be within twice the residual tolerance of the corresponding motif distance. This is a geometric graph triangle search in the original paper. For each candidate triangle, estimate the rotation and translation that minimize the root mean square displacement. Reject a seed if any of its fitted points is more than three angstroms away. Keep the thirty seeds with the lowest LRMSD.

For each seed, predict the next residue's position with the current transform, gather nearby label-compatible target points, add one and refit. The original accepts the new correspondence if it is within three angstroms after refitting. A stack stores remaining choices so the search can backtrack. At the end, return the lowest-LRMSD explored complete correspondence. Our implementation also enforces the full-site residual check and records an exhausted budget separately.

For validation, compare the returned indices with independently mapped cognate residues. Separately, search the PDB reference, smooth each motif's match-score distribution using a Gaussian kernel and a Sheather–Jones bandwidth, and integrate the low-score tail. That tells us how rare an observed geometry is for that motif.

## 4. Dataset and exclusions | 4:05–5:30

I recovered the authors' twelve motif definitions, including the seventy-one positions, ranks and alternate amino acid labels. I kept all seventy-three original homolog targets and used the other families as a comparison. The original residue-level answer key and family alignments were unavailable. I fixed later alignments and independent positional evidence before searching, so a high-scoring answer could not determine its own ground truth.

The historical background had about fifty-five thousand three hundred split structures from the August 2003 PDB snapshot. I could not recover that byte-level collection. I froze twenty-seven thousand six hundred thirty-six contemporary entries with X-ray resolution of two angstroms or better and R-free at or below point two five. These filters support comparing side chains, whose coordinates depend on structure quality. Lower-quality or unavailable entries are outside that reference. I retained every protein chain and model within the selected files, giving sixty-four thousand six hundred two records. This is the population to which our geometric rarity statements refer.

## 5. LRMSD reproduction | 5:30–6:50

On the left is Figure Two from the paper. On the right I plotted the original targets after running our C-alpha search, using the same finite-match comparison. In both panels, many homolog hits sit toward the low end of the LRMSD axis. The amount of overlap varies across families, so I compute AUC within each family and average those family AUCs. The result is point nine zero eight two.

The paper reports sixty-nine out of seventy-three exact cognate matches. I confirmed sixty-one out of seventy-three under our independent answer key. Exact means that the full returned residue mapping agrees. It is stricter than a low LRMSD. The plotted separation is the conclusion that carried over, and the exact-match count quantifies the difference. No-match cases are handled explicitly in the quantitative analysis, while this particular comparison shows finite matches to mirror Figure Two.

## 6. Sampling and rarity | 6:50–8:25

The top row is the five-percent reference sampling result. I repeated the experiment with whole entries so that chains deposited together stay together. At each fraction I drew five thousand subsamples. The largest across-model ninety-fifth-percentile CDF error was about point zero three three for five percent and point zero two three at ten percent. The broad density profile survives subsampling. A decision very close to a tail cutoff can still change.

The bottom row compares the geometric rarity results from Figure Four with my finite-match density calculation. For each target, I removed both its entry and the motif source entry before estimating the tail. Fifty-seven of the seventy-one evaluable homolog matches fell between one hundredth of a percent and one percent. Three hundred fifty-two of the three hundred sixty-five evaluable other-family matches were above ten percent. This agrees with the paper's broad separation between low-rarity-probability homolog matches and ordinary background matches. The p value here refers to a score in a particular geometric reference population. The exact residue mapping is evaluated independently.

## 7. Algorithm and representation extensions | 8:25–10:05

First, I tested how much of the search advantage comes specifically from ET ordering. With the same data and engine, the ET order visited two point seven four million nodes versus six point five six million for the average of the eight shuffled orders. A family-paired test gave an adjusted p value of point zero zero one five. This measures search work inside one engine.

Next I changed the motif and the target to matched representations: C-alpha, C-beta, a side-chain centroid, one representative side-chain atom, and a combined C-alpha plus centroid. I kept the residues, allowed labels and ranks fixed. I curated two hundred twenty-four modern sequence-family candidates and built sixty score distributions across three point eight eight million searches. Candidate grouping controls repeated sequences and structures.

In the modern cohort, C-alpha macro-AUC was point nine zero three six and centroid macro-AUC was point eight six six four. The paired difference was minus point zero three seven two. With Holm adjustment, the p value was point three one two five. Across these families there was no clear evidence that adding centroid geometry improved separation.

## 8. 3D MLE case | 10:05–12:05

The question here is whether a correct catalytic-site match also transfers the experimental product pose. These muconate lactonizing enzymes form the same product through different stereochemical mechanisms supported by NMR. I match five catalytic residues using protein coordinates alone. Then I apply the same transform to the product coordinates from the source structure and compare the predicted position with the observed target crystal product.

[Point to the overlay. If Chrome is already open, spend at most 25 seconds rotating the cross-mechanism case and selecting the same-enzyme control.]

Teal is the product observed in the target. Orange is the source product after rigid transfer. The small paired spheres are the five coordinates that drive the fit. The dashed line connects the two positions of the carbonyl oxygen. In the cross-mechanism comparisons, the C-alpha site LRMSD is about a quarter of an angstrom, while the carbonyl error is about eight and a half angstroms. In same-enzyme crystal controls, the error is only about one or two tenths. Fitting functional centers still leaves an error above eight angstroms across mechanisms. This gives a measured case where we can recover the mapped site and still fail to place a chemically important product atom.

## 9. LDH and MDH substrate preference | 12:05–13:55

Here the outcome is kinetic. I linked four wild-type enzymes to deposited structures and paired experimentally measured efficiencies for pyruvate and oxaloacetate under the same conditions within each enzyme. I took the log ratio and defined near-balanced activity as turnover on both substrates with a ratio within fivefold. One protein, L. pentosus LDH, met that definition.

I compared global sequence, a five-position C-alpha core and the same core plus a specificity pocket described by geometry and identity. At sixty percent sequence identity, both Lactobacillus proteins were held out together. Each predictor was trained on the remaining clusters. This tests whether a call survives removal of the closest relative. The cluster-weighted mean absolute errors were six point three two, seven point nine three and six point four two log units. The pocket gave a lower error than the C-alpha core. Both pocket comparisons had a Holm-adjusted p value of one with just three clusters. All three methods missed the one balanced case. This is evidence about the limits of the model on this small dataset, which includes one quantitative MDH and one near-balanced enzyme.

## 10. Takeaways | 13:55–15:00

I reproduced three primary observations: homologs generally show better geometric fits, five-percent sampling largely preserves the shape of the reference, and homolog fits occupy rarer parts of the background distribution. I confirmed sixty-one original correspondences and observed lower search work for ET ordering in the same engine.

I extended the design to all chains and models in a contemporary high-quality reference, compared five representations with family-paired statistics, and evaluated geometry against two biochemical outcomes. We saw a large product placement error after an exact MLE site match. In LDH and MDH, a pocket description improved the error relative to the C-alpha core but missed the dual-activity case under strict holdout. A match score is useful for finding where to look. The intended functional prediction needs its own ground truth and evaluation.

The repository generates the figures and the viewer. Thank you.
