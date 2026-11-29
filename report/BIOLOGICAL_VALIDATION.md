# Biological validation beyond residue correspondence

## Experiment 1. Same reaction, different catalytic mechanism

The 2005 Match Augmentation study evaluated residue correspondence and separation between homologous and nonhomologous targets. This extension asks whether an accurate local match is sufficient to transfer a chemically meaningful ligand pose. The benchmark uses two homologous cis,cis-muconate lactonizing enzymes (MLEs, EC 5.5.1.1) that make the same (4S)-muconolactone product. Deuterium-labeling NMR established opposite stereochemical courses for the Pf-5 syn enzyme and the *Mycobacterium smegmatis* anti enzyme. The publication calls the Pf-5 isolate *Pseudomonas fluorescens*. RCSB currently identifies it as *Pseudomonas protegens* Pf-5. The structures and evidence are from a later study. These enzymes were absent from the 2005 motif/target evaluation. [Sakai et al., 2009](https://doi.org/10.1021/bi802277h) · [Original Match Augmentation paper](../OriginalPaper.pdf)

### Panel and test

| Role | Syn | Anti |
|---|---|---|
| Product-bound motif and ligand templates | [3DGB](https://www.rcsb.org/structure/3DGB), chain A | [3DG6](https://www.rcsb.org/structure/3DG6), chain A |
| Held-out product-bound crystals | [3FJ4](https://www.rcsb.org/structure/3FJ4), A–B | [3DG7](https://www.rcsb.org/structure/3DG7), A–D |
| Metal-only structural controls | [3CT2](https://www.rcsb.org/structure/3CT2), A–B | [3DG3](https://www.rcsb.org/structure/3DG3), A |
| Additional syn sequence with no product geometry endpoint | [1MUC](https://www.rcsb.org/structure/1MUC), A–B | |

1. Declare five positions from known catalytic roles. The templates use the protonating lysine, the three magnesium-coordinating Asp/Glu/Asp residues, and the second lysine associated with stabilization of the enolate intermediate. Their amino-acid labels are identical between enzymes. The [frozen panel](../data/biological_validation/mle/panel.json) records author residue numbers, roles and file checksums.
2. Search each full target chain separately with each template, excluding its own source entry. Use the same Match Augmentation kernel in two representations. The first uses Cα. The second uses lysine NZ and the midpoint of the two acidic carboxylate oxygens. Both use identical residue identities, order and search thresholds. Compare the returned residue indices with the independently curated mapping. The three entries without the common product contribute only to this correspondence analysis.
3. Rigidly transfer the template product using only the returned protein alignment. Neither the target product nor the target carbonyl-contact residue participates in the fit. The primary geometric endpoint is the distance from the transferred lactone carbonyl oxygen to the observed oxygen O6 of MUC. The full ten-heavy-atom product RMSD and the distance to the published contact nitrogen, His24 NE2 or Gln294 NE2, are secondary checks. Refit the curated mapping as a diagnostic if the search returns a different match. [PDB Chemical Component Dictionary for MUC](https://www.rcsb.org/ligand/MUC) · [Sakai et al., 2009, Figure 5](https://pmc.ncbi.nlm.nih.gov/articles/PMC2746992/#F5)
4. Compare the two template predictions on each held-out target. Transfer from the same enzyme across crystal entries controls for ordinary coordinate and packing variation. Transfer from the other enzyme keeps the product and overall reaction fixed and changes the mechanistic family. Chains of a single crystal and reciprocal comparisons are dependent observations. Report crystal-specific or descriptive ranges. A population-level p value would require additional independently characterized protein sequences.

### Pilot result

The packaged run comprises 48 searches on 13 chains from seven PDB entries. On the six held-out product-bound chains, both representations recovered the full five-residue mapping in both directions (24 of 24 searches). Across all targets, including the additional protein and the metal-only crystals, Cα recovered 23/24 exact mappings and the functional-center representation recovered 16/24. The additional errors illustrate sensitivity to structure state and alternative sites. The table reports the min–max across the six held-out chains for each contrast.

| Coordinates | Template relationship | Motif LRMSD (Å) | Carbonyl transfer error (Å) | Product heavy-atom RMSD (Å) |
|---|---|---:|---:|---:|
| Cα | Same enzyme, different crystal | 0.034–0.083 | 0.11–0.20 | 0.13–0.21 |
| Cα | Different enzyme and mechanism | 0.254–0.269 | 8.50–8.64 | 4.81–4.97 |
| Functional centers | Same enzyme, different crystal | 0.082–0.391 | 0.30–0.59 | 0.23–0.36 |
| Functional centers | Different enzyme and mechanism | 0.333–0.475 | 8.02–8.14 | 4.44–4.52 |

![Per-chain catalytic-core LRMSD versus held-out product carbonyl error. Circles and triangles identify the two target crystals.](figures/mle_product_transfer.png)

Cross-mechanism pairs retain almost identical Cα catalytic cores while placing the product carbonyl more than 8 Å from its observed position. The functional centers leave this displacement largely intact. The observed oxygen is 2.97–3.98 Å from the published contact nitrogen in the held-out chains. Under cross-mechanism Cα transfer that distance rises to 9.71–11.43 Å. Thus the geometric error affects an interaction implicated in the known difference in binding modes. In this panel the Cα scores still rank the same-enzyme template ahead of the other enzyme. The pilot shows that a small absolute motif LRMSD cannot establish ligand-pose transferability. It uses two distinct protein sequences with complete held-out product geometry. It gives no estimate of mechanism prediction accuracy in unseen enzymes, and the static product pose alone cannot establish a reaction pathway.

Run the packaged analysis with `python code/mle_validation.py`. The per-comparison CSV preserves template and target identities, both mappings, curated-fit diagnostics and product/contact errors. The command also writes PDF and PNG plots. `runProject.py` runs the same experiment automatically. Two entries also occur in the broader reference collection. This analysis uses neither reference scores nor fitted rarity thresholds.

## Experiment 2. Predict measured substrate preference in the LDH/MDH family

This completed experiment compared full-length sequence, a five-residue catalytic Cα core, and the same core with five specificity-pocket side chains. The outcome was log10 of the pyruvate-to-oxaloacetate efficiency ratio from a paired assay. The quantitative panel held four wild types in three sequence clusters at 60% identity and 80% alignment coverage. The 67.5%-identical *L. casei* and *L. pentosus* proteins were held out together. Each protein contributed one observation. Experimental crystal chains were used only to estimate each protein pair’s distance.

| Protein and matched structure | Reported efficiencies, pyruvate / oxaloacetate | Observed ratio | Kinetic evidence |
|---|---:|---:|---|
| *E. coli* MDH, [3HHP](https://www.rcsb.org/structure/3HHP) | 0.14 / 2.3 × 10⁷ M⁻¹ s⁻¹ | 6.09 × 10⁻⁹ | [Yin and Kirsch, Table 1](https://doi.org/10.1073/pnas.0708265104) |
| *G. stearothermophilus* LDH, [1LDN](https://www.rcsb.org/structure/1LDN) | 4.2 × 10⁶ / 4.0 × 10³ M⁻¹ s⁻¹ | 1,050 | [Wilks et al.](https://doi.org/10.1126/science.3201242), values reproduced in Yin and Kirsch Table 1 |
| *L. pentosus* LDH, [1EZ4](https://www.rcsb.org/structure/1EZ4) | 690 / 315 (U/mg)/mM | 2.19 | [Arai et al., Table 1](https://doi.org/10.1128/JB.183.1.397-400.2001) |
| *L. casei* LDH, [2ZQZ](https://www.rcsb.org/structure/2ZQZ) | 220.5 / 1.7 mM⁻¹ s⁻¹ | 129.7 | [Mori et al.](https://doi.org/10.1002/pro.70318), [Table S7](https://pmc-oa-opendata.s3.amazonaws.com/PMC12461433.1/PRO-34-e70318-s001.pdf) |

The earlier *L. casei* assays used different pH values for the two substrates. The selected Mori values both use pH 4.8, 0.3 mM NADH, and 3 mM FBP. The common mass normalization cancels for *L. pentosus*. The 1EMD deposited sequence has A80R and E307Q differences against P61889 despite its wild-type database label. We used 3HHP and checked an independent conformation with 2PWZ. We also compared 2ZQZ with the same-sequence T-state crystal 2ZQY. Terminal omissions in 1LDN and 1EZ4 were verified by alignment. Assay conditions, aligned construct sequences, PDB checksums and the two sets of mapped residue positions are recorded in the [frozen panel](../data/biological_validation/ldh_mdh/panel.json). *H. marismortui* [4JCO](https://www.rcsb.org/structure/4JCO) has qualitative oxaloacetate preference and no numeric pyruvate detection limit in the curated evidence. It was an external direction check outside fitting and quantitative scoring. [Cendrin et al.](https://doi.org/10.1021/bi00067a020)

We used an exponential distance-weighted predictor with equal prior weight per training cluster and the same train-only bandwidth rule for all three representations. For the structural measures, corresponding positions come from BLOSUM62 alignments. The pocket measure adds label mismatch and side-chain centroid displacement after a Cα-core fit. Bound ligand coordinates are absent from all input scores. Kinetic values are used only for training labels or for evaluating held-out predictions.

![All methods miss the near-balanced L. pentosus sample when its entire sequence cluster is held out.](figures/ldh_specificity.png)

The cluster-balanced log-scale mean absolute errors were 6.32 (sequence), 7.93 (Cα) and 6.42 (Cα plus pocket). The training-mean baseline was 6.89. The pocket reduced error by 1.52 log units versus Cα. It increased error by 0.10 log units versus sequence. Two paired cluster-level sign tests both gave Holm-adjusted p=1.00. Three clusters and overlapping cross-validation training sets limit these tests to exploratory evidence.

All strict-holdout models missed the dual-activity *L. pentosus* example. Predictions on the log scale were −1.74, −4.83 and −2.28 for sequence, Cα and pocket. At 70% identity, the 67.5%-identical homolog could be used for training. Sequence and pocket then called *L. pentosus* near-balanced (−0.15 and −0.06), but they still missed the measured pyruvate preference of *L. casei*. The five pocket residue identities are identical in these two proteins. Swapping the R and T state inputs changed the *L. casei* Cα and pocket predictions by 0.63 and 0.02 log units, respectively. All three methods put the direction-only control on the oxaloacetate side. The result identifies a limit of this local descriptor and small training panel. It does not estimate dual-substrate detection performance across the family.

Run `python code/ldh_specificity.py` or the full project entry point. The run checks all coordinate-file hashes and sequences, saves per-chain completeness, fold predictions and tests, and regenerates the figure.
