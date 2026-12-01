# Reproducing Match Augmentation
Ruizhe Zheng · CSE 407 · 15 minutes

Bracketed lines are stage directions. Say the remaining text aloud.

## 1. Opening | 0:00–0:40

[Before presenting, open mle_viewer.html in Chrome, select 3DGB/A → 3DG7/A and Cα, and click Reset view.]

Hi, I’m Ruizhe Zheng. Imagine we have a new protein structure and we want to know where its active site might be. Can we take a small piece of a known active site and find it inside that protein?

That’s what Match Augmentation tries to do. I rebuilt the original search, checked which results carried over, and then asked how much a good match can tell us about what the protein actually does.

## 2. What the original paper predicts | 0:40–2:00

[Point to H₁ for each prediction and to H₀ for the corresponding null.]

The paper makes two predictions. The first is about search. Some residues tell us more about a functional site than others. Evolutionary Trace gives those residues a rank. If the ranking is useful, starting with the top-ranked residues should save work and still let us recover the right site. The null is that the order makes no systematic difference once we keep the coordinates and allowed amino acids fixed.

The second prediction is about the score. If the search finds a truly corresponding site, we expect a tighter fit than we’d usually see in background structures. The null is that cognate sites show no systematic shift toward better or rarer scores.

I wrote these as H-one and H-zero so we can be clear about what the experiments test. One asks how much work the search does. The other asks how much evidence the resulting score gives us.

## 3. Walk through the original workflow | 2:00–4:05

[Trace boxes 1 through 3, then 4 through 6.]

Let’s follow one motif through the workflow. Start with a family of related proteins and align their sequences. Evolutionary Trace ranks the residues and gives each motif position a list of amino acids it can accept. The authors picked four to nine positions near a known active site and represented each one by its C-alpha atom.

Now take the three highest-ranked positions. They form a triangle. Search the target chain for triangles made from three distinct residues with compatible labels. For each of the three edges, the target length can differ from the motif length by at most twice the fit tolerance. Then rotate and translate the seed to get the best fit. If every fitted point is within three angstroms, it can go on the list. Keep the best thirty by LRMSD, the root mean square error after fitting.

Next, use the current fit to predict where the next motif point should land. Try a nearby target residue with an allowed label, refit, and check that the new point is within three angstroms. If a choice leads to a dead end, backtrack and try the next candidate. Pick the complete mapping with the lowest error out of the ones you explored.

Then check those positions against the known correspondences. To interpret the score, run the motif across a PDB reference, smooth the scores with a Gaussian kernel and a Sheather–Jones bandwidth, and take the probability below the observed score.

## 4. What I kept and what I replaced | 4:05–5:30

I recovered all twelve original motifs, including seventy-one positions with their ranks and allowed amino acids. I also kept all seventy-three homolog targets. For comparison, I searched each motif against targets from the other families.

Two things needed rebuilding. First, I couldn’t recover the original residue-by-residue answer key. So I fixed the expected correspondences using later family alignments and independent positional evidence before I ran the search.

Second, the paper used a 2003 PDB snapshot with about fifty-five thousand split structures. I couldn’t reconstruct that exact collection. I froze a modern X-ray reference using a resolution cutoff of two angstroms and an R-free cutoff of point two five. That gave me better-defined coordinates for testing side chains. Within those files, I kept every protein chain and model. In the end, the background covered more than twenty-seven thousand entries and about sixty-five thousand chain and model records.

## 5. Did the original geometry result carry over? | 5:30–6:50

[Point left for the published plot and right for the reproduction.]

Here’s Figure Two from the paper, next to my rerun. Move your eye to the low-error end of each plot. That’s where many of the homolog matches land. Some families overlap more than others, so I scored separation within each family and then averaged. That gave me an AUC of about point nine one.

The authors reported sixty-nine exact matches out of seventy-three. I confirmed sixty-one with my independently mapped answer key. For a match to count as exact, every returned residue had to agree with the expected position.

So the main pattern carried over. Homologs generally produced tighter fits, and the exact-match count shows how much of the original correspondence result I recovered.

## 6. What happened to sampling and rarity? | 6:50–8:25

[Point to the top row first. Move to the bottom row for the p values.]

The paper also asked whether a small sample could recover the shape of the reference. I drew five thousand samples at each fraction and kept chains from the same PDB entry together. In the top row, the shaded band shows what happens when we repeatedly take just five percent. The overall shape is still there. The error got smaller at ten percent. Close to a cutoff, a particular decision can still change.

In the bottom row I repeated the rarity comparison. For each query I left its own entry and the motif’s source entry out of the reference. Fifty-seven of seventy-one evaluable homolog matches had p values between one hundredth of a percent and one percent. For the other families, most were above ten percent.

Here’s how I read that p value. Among the scored matches for this motif in the reference, how often is the fit at least this tight? It’s a statement about geometric rarity. The residue-level check is a separate measurement.

## 7. Two experiments I added | 8:25–10:05

[Point right for the ordering experiment, then left for the representation experiment.]

First I changed the order and held everything else fixed. I ran the authors’ ET order and eight shuffled orders through the same search engine. The ET order visited about two point seven million nodes. The shuffled orders averaged about six and a half million. With families as the paired units, the adjusted p value was about point zero zero one five. That’s the clearest evidence here that the ordering saves search work.

Then I changed the coordinates the search could see. I compared C-alpha, C-beta, the side-chain centroid, one representative side-chain atom, and a combination of C-alpha and centroid. I used the same motif residues and labels and applied each representation to both the motif and the target. I evaluated two hundred twenty-four sequence-family candidates and ran about three point nine million reference comparisons.

On the left, the centroid comes in below C-alpha, about point eight seven versus point nine zero. The paired comparison gave an adjusted p value of about point three one. I didn’t find clear evidence that centroids improve separation.

## 8. MLE live 3D demo | 10:05–12:05

[10:05–10:33 · Stay on slide 8. Point to the names of the two structures and then to the two numbers.]

Now I’ll show what can happen even when the search finds the right residues. These two enzymes make the same product through different mechanisms. I fit five catalytic residues, then used that same rotation and translation to move the source product into the target structure.

[10:33–11:04 · Alt+Tab to Chrome. Start at 3DGB/A → 3DG7/A with Fit set to Cα. Point to teal, orange, and the dashed line. Drag once, then stop.]

Teal is where the product was observed in the target crystal. Orange is where it lands if I transfer it from the source. The small paired dots show the five residue positions I fitted. Watch the dashed line as I rotate. It connects the two positions of the product’s carbonyl oxygen.

[11:04–11:39 · Point to the metrics below the viewer. Say the cross-mechanism numbers before switching structures.]

The site fits to zero point two seven angstroms, but that oxygen misses by eight point five two.

[As you say “Now I’ll keep the same source,” choose 3DGB/A → 3FJ4/A under Source → target. Leave Fit set to Cα.]

Now I’ll keep the same source and switch to a different crystal of the same enzyme. The two product poses nearly overlap. The oxygen error drops to zero point one four angstroms.

[11:39–12:05 · Alt+Tab back to slide 8. Point to the dashed gap in the screenshot and finish on the slide.]

The product coordinates were held out of the fit. They were my check on whether the pose transferred. In this case, I could find the correct catalytic residues and still make a large error about where the product sits.

[If Chrome is unavailable, stay on slide 8. Point to the dashed line in the screenshot. Replace the lines about switching crystals with “For the same-enzyme control, I measured a gap of just zero point one four angstroms.”]

## 9. Can geometry predict substrate preference? | 12:05–13:55

[Point to the measured L. pentosus value in the green band, then to the three predictions for that enzyme.]

For the second case, I wanted a measured outcome I could predict. I matched four wild-type enzymes to deposited structures and found paired kinetic measurements for pyruvate and oxaloacetate. For each enzyme, I took the ratio of the two catalytic efficiencies measured under the same assay conditions. I called activity near-balanced if the enzyme used both substrates and the two efficiencies were within a factor of five.

I compared global sequence, five C-alpha positions, and those same positions plus the specificity pocket. The pocket model added side-chain geometry and residue identity. I grouped related proteins at sixty percent sequence identity and held out whole clusters. That put both Lactobacillus proteins in the same held-out group.

The pocket lowered the error compared with the C-alpha core. Sequence gave the lowest error of the three. Both pocket comparisons had an adjusted p value of one, and we only had three clusters. Look at the green band. That’s where the one near-balanced enzyme, L. pentosus, lands. All three predictors missed it.

## 10. What I reproduced and what I added | 13:55–15:00

[Point left for the reproduction and right for the extensions.]

So what did I reproduce? Homologs tended to fit more closely, the broad reference shape survived five-percent sampling, and the homolog fits were usually rarer in the background. I confirmed sixty-one original site correspondences.

Then I used a modern all-chain reference to test what the ET order and each residue representation contributed. I also checked geometry against two experimental outcomes. In MLE, I found the right catalytic residues and misplaced the product. In LDH and MDH, all three models missed the near-balanced case under cluster holdout.

The way I’d use Match Augmentation is to find a site worth investigating. I’d validate the particular biochemical prediction with its own measurements. Thank you.
