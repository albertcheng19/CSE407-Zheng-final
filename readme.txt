CSE 407 Structural Bioinformatics Final Project
Ruizhe Zheng
Reproducing and extending Match Augmentation (Chen et al., PSB 2005)

QUICK START

Clone the public GitHub repository and run these commands from its root, where
runProject.py, code/ and data/ are located:

    conda env create -f environment.yml
    conda activate cse407-match-augmentation
    python runProject.py

With a Python 3.11 virtual environment, the equivalent dependency command is:

    python -m pip install -r requirements.txt
    python runProject.py

The default run takes no arguments, prompts, credentials or manually selected
files. It rebuilds the original comparison searches, verifies and parses all
27,636 frozen coordinate files and searches all 64,602 protein chain/model
records with all 60 models. It then computes the analyses and renders figures.
The first run downloads around 4.1 GB from the public GitHub dataset-v1 release.
Reserve about 10 GB of free disk space. The full reference search previously
took about 2.7 hours on the development workstation with 20 workers. Allow
longer on a laptop, especially with fewer cores. Wall-clock budget outcomes
and timing benchmarks can vary across machines. A rerun can resume completed
feature and search tasks from outputs/full. Removing outputs and running the
same command starts again from the packaged inputs. Git starts with only a
placeholder in outputs; generated files will not be added to the repository.

For a shorter review that still recomputes the 4,380 original-target searches,
the 7,884 motif-order comparisons, statistical analysis, figures and
benchmark, run:

    python runProject.py --from-frozen-scores

That mode uses the measured 60-by-64,602 reference scores and extended matching
records in data/frozen_search. It writes outputs/quick and needs no coordinate
release download. It is a separate analysis route. To use previously acquired
raw coordinates, run the full mode with --local-coordinates PATH, where PATH
contains pdb_subset/ and pdb_additional_90/. The SHA-256 checks are the same.
The optional --workers N controls CPU parallelism. The default is up to 20.

DATA AND EXPERIMENT DESIGN

OriginalPaper.pdf is the PSB proceedings copy. The twelve original author
motifs, 71 source residues, ET ranks, alternate labels and 73 original target
identifiers are preserved. The original family alignments and cognate scoring
records are unavailable. Independent frozen positional evidence combines fixed
later family alignments and copper coordination roles. The reference archive
is a selected contemporary X-ray subset, with resolution <=2.0 Angstrom and
R-free <=0.25. It differs from the 2003 snapshot because the historical byte
inventory and coordinates could not be reconstructed. After entry selection,
the run retains all protein chains and models and uses no chain-length cap.

data/study contains the small frozen inputs used at runtime. It includes native
original mmCIF coordinates, the deterministic normalized original features,
original author motif definitions, independently prepared truth, MMseqs2
homology hits, candidate labels and initial-release dates. The original models
are rebuilt from motif definitions and normalized coordinates and checked
against the frozen model specifications. Frozen annotations and alignments
are input data rather than values optimized from the MA search outcomes.

data/evidence contains the evidence used to prepare these inputs: source
alignments and summaries, candidate native mmCIF, RCSB/UniProt metadata,
alignment outputs and candidate decisions. The run reads frozen snapshots of
the classifications and positional mappings so contemporary API changes and
MAFFT/MMseqs2 version drift cannot alter the evaluation cohort. The historical
preparation scripts and their dependencies are described in the appendix.

data/reference_files.json lists every selected coordinate file, its byte count
and SHA-256. data/release_archives.json lists the six coordinate ZIPs, their
members and SHA-256, plus checksums for the smaller transport parts. The 4.1 GB
of frozen coordinates is distributed as GitHub Release assets. runProject
downloads the parts anonymously, checks every part, reassembles each ZIP and
unpacks its validated entries under outputs/full/coordinates. For an offline
run, place the six complete ZIPs in data/archives before running the script.
data/benchmark_coordinates contains the coordinate files for the 48 selected
motif/target pairs used by the quick benchmark.
data/frozen_search contains optional measured score inputs and an archived
primary effect for comparison. It is used only for explicit quick review and
static presentation generation. The default path recomputes reference geometry.

PAPER REPRODUCTION AND EXPECTED OUTPUTS

The following paths are relative to outputs/full/pipeline_v5 (replace full
with quick for fast review). Labels CA, CB, SC, Atom and Dual denote the five
representations in the slides and report. The paper prints 95.4 percent beside
69/73. The fraction equals approximately 94.5 percent. The expected C-alpha result is
61/73 confirmed exact correspondences and macro-average AUC approximately
0.9082. Method inputs and output shapes matter when comparing the experiments.

* paper_comparison.md is a side-by-side map from published results and figures
  to run-specific figures and metrics. figures/PaperStyle_LRMSD.pdf shows the
  same type of homolog/other-family finite LRMSD comparison as published Fig. 2.
  figures/Fig1_original_LRMSD.pdf adds an explicit no-match display position.
* evaluation_results.jsonl contains 4,380 original results and independent
  cognate comparisons. original_execution.json records the cache fingerprint.
  A match is exact only when all returned target residue indices match the
  independent positional mapping. AUC ranks lower LRMSD first, treating ties
  with half credit. In the original cohort the negatives are other families.
* features.sqlite contains the computed coordinate representations.
  reference_cache.sqlite (full mode) holds all geometry statuses and mappings,
  and reference_progress.json and reference_run.json describe traversal.
  scores.npz and chain_inventory.json align the 60 model rows with the 64,602
  target columns. In scores.npz finite values represent complete matches,
  positive infinity denotes known no-match, and NaN denotes unavailable score.
  matrix_manifest.json records exact row/column interpretation and hashes.
* reference_distributions.json and figures/Fig3_reference_CDF.pdf contain
  model-specific reference distributions. calibrated_targets.json contains the
  target scores in three reference views. figures/Fig4_original_pvalues.pdf
  and Fig4b_original_HP_NHP_pvalues.pdf show empirical geometric rarity.
  figures/Fig4c_original_KDE.pdf recreates the role of published Fig. 4 with
  Gaussian/SJ-DPI integration using our reference. kde_targets.json provides
  conditional integrals and their full-reference mixture counterparts.
* paper_followup.json contains the finite-match comparison for Figures 2 and
  4, the ranking experiment, and the exact-sequence weighting comparison.
  figures/PaperStyle_Rarity.pdf plots the Figure 4 conditional counterpart.
  Of the finite matches, 57 of 71 homolog p values fall between 0.01% and
  1%, while 352 of 365 other-family p values exceed 10%. No-match cases
  remain in the accompanying status totals.
* rank_order_searches.json records the fixed ET order and eight shuffled
  orders per motif, with all 73 targets scored under every order (7,884
  searches). The node counts include retry work and quantify operations in
  the same search engine. The independent Geometric Hashing comparison was
  outside this submission's scope. The exact-sequence analysis retains all
  chain scores and gives each canonical sequence equal total weight. The
  greatest change in the finite CDF across the twelve C-alpha motifs is
  approximately 0.0237.
* reference_pvalues.npz contains leave-target-entry-out and held-out rarity
  arrays. calibration.json and figures/Fig9_calibration.pdf show the rate of
  geometric rarity events in two independent entry folds. Whole-entry weights
  handle repeated chains/models. The p scores measure geometric rarity in the
  indicated reference population, so interpret them separately from cognate
  correctness and functional annotation.
* sampling_summary.json and figures/Fig10_sampling_cdf.pdf repeat the logic of
  published Fig. 3 with full empirical distributions, at 5% and 10% by entry,
  each with 5,000 replicates per model. The 95th-percentile maximum CDF errors
  peak near 0.0330 and 0.0227 across models. Fig10_sampling_density.pdf shows
  successful actual SJ-DPI refits for selected 3lzt representations. Examine
  per-target threshold agreement separately from global CDF stability.
* extension_analysis.json, current_metrics.csv and figures/Fig2_AUC.pdf show
  the five-representation paired comparisons. primary_inference.json records
  exact signed-rank tests and Holm adjustments. Expected extended SC−CA mean
  delta-AUC is approximately -0.0372 (adjusted p=0.3125). The proposed general
  improvement is unsupported in these twelve families and fixed representations.
* extended_results.json contains 1,945 own-family results across 389 candidate
  chains and five representations. Fig5_candidate_validation.pdf and
  Fig6_extended_cognate.pdf show 224 candidate decisions and cognate outcomes.
  The 150 main positives include 125 strict positives. The 73 functional
  conflicts supply a harder negative cohort and one candidate remains unclassified.
* date_analysis.json and figures/Fig7_release_date_CDF.pdf and
  Fig8_release_date_pvalues.pdf compare early and late released structures
  using current coordinates. benchmark.json and figures/Fig11_runtime.pdf
  report fresh implementation timing across four metadata-selected length bins.
* figures/Fig0_original_families.pdf lists original family membership. Each
  principal figure has a 300 dpi PNG counterpart. The full technical report
  accompanies the package under report/COURSE_REPORT.pdf.

BIOLOGICAL VALIDATION PILOT

The runner also evaluates a separate muconate lactonizing enzyme (MLE) case
on seven frozen entries in data/biological_validation/mle. It writes
mle_comparisons.csv, mle_product_transfer.pdf/.png, and mle_viewer.html in
outputs/full/biological-validation (or outputs/quick/biological-validation).
Open mle_viewer.html with Google Chrome. The HTML is self-contained and
renders the 24 exact product transfers with native WebGL. Select a
source/target pair and C-alpha or functional-center fit. Compare the teal
deposited target ligand with the orange transferred source ligand. The
dashed line measures the O6 separation. Hidden layers can be toggled, and
dragging or the arrow keys rotate the overlay. The displayed LRMSD and O6
gap come from the same protein-only fit as mle_comparisons.csv.
This case tests whether a correct five-residue match can transfer the
observed product geometry between enzymes with an identical overall reaction
and different experimentally established mechanisms. See
report/BIOLOGICAL_VALIDATION.md for the experimental evidence, interpretation,
and a paired-kinetic test of LDH/MDH substrate preference. The latter matches
four quantitative wild types and one directional control to deposited
structures, verifies their deposited polymer sequences, and compares three
predictors with whole-sequence-cluster holdout. The LDH/MDH run writes
ldh_predictions.csv, ldh_specificity.json, and ldh_specificity.pdf/.png in
the same directory. The JSON includes 60%/70% cluster thresholds, alternate
structures, pairwise scores, per-chain coverage, and corrected sign tests.
Both cases also run standalone, with no coordinate download:

    python code/mle_validation.py
    python code/mle_viewer.py
    python code/ldh_specificity.py

HOW THE CODE IS USED

The next appendix lists every source file, including earlier research and
authoring code kept for traceability. The top-level runProject.py is the
submission entry point. Reading its numbered comments gives the exact order
and flags it uses. Early study-specific scripts expect the former directory
layout and their historical working inputs. The appendix distinguishes those
scripts from the portable reproducibility path and gives import examples for
library modules. The final presentation is the PDF at the repository root.

MANUSCRIPT AND SLIDES

The full English report is report/COURSE_REPORT.pdf. Section 4.7 compares
Figures 1–4 and the secondary findings with this project. Section 4.8 gives
the new order and sequence-weighting experiments. Section 5.4 discusses the
two 2006 follow-up papers and how they inform the proposal extension.

The ten-slide Lehigh-template presentation compares published Figures 2, 3
and 4 with the reproduction and presents the two biochemical extensions.
Slide 8 shows the default 3D product transfer. Its live view is generated at
outputs/quick/biological-validation/mle_viewer.html (or outputs/full with a
full run). The English notes in code/presentation/lehigh_talk.md cover all
slides in 15 minutes.

To refresh the slide comparison figures, install PyMuPDF and run:

    python code/presentation/prepare_assets.py outputs/quick

To rebuild the editable deck, use the supplied Lehigh PowerPoint template and
save a Chrome screenshot of the viewer URL with ?poster appended. Install
PyMuPDF, Pillow and python-pptx in a separate authoring environment and run:

    python code/presentation/build_lehigh_deck.py --template "Lehigh University Presentation Template.pptx" --poster outputs/mle-poster.png --output outputs/CSE407-Zheng-finalPresentation.pptx --speaker-pdf outputs/CSE407-Zheng-15minute-speaker-script.pdf

Export the resulting deck to PDF from PowerPoint. The template and these
authoring libraries are only required for slide editing. To recreate the
technical report PDF, install PyMuPDF and run:

    python code/research/course_report/build_report.py --report-dir report
    cd report
    xelatex COURSE_REPORT.tex
    xelatex COURSE_REPORT.tex

APPENDIX: SOURCE FILE INDEX

code/comparison_plot.py
  Command: python code/comparison_plot.py outputs/full/pipeline_v5/evaluation_results.jsonl outputs/full/pipeline_v5/figures/PaperStyle_LRMSD.pdf
  Role and output: Renders the direct counterpart of published Fig. 2 from the run.

code/describe_sources.py
  Command: python code/describe_sources.py
  Role and output: Refreshes this source-file appendix.

code/ldh_specificity.py
  Command: python code/ldh_specificity.py
  Role and output: Compares sequence, C-alpha core and pocket predictors against curated paired kinetic efficiencies. Writes the leave-cluster-out predictions, statistics and figure under outputs/biological-validation. Also invoked by runProject.py.

code/mle_validation.py
  Command: python code/mle_validation.py
  Role and output: Runs the separate MLE mechanistic case study on seven packaged PDB entries. Writes the per-comparison CSV and product-transfer plot under outputs/biological-validation. Also invoked by runProject.py.

code/mle_viewer.py
  Command: python code/mle_viewer.py --output outputs/quick/biological-validation
  Role and output: Verifies fitted and deposited MUC coordinates against the computed MLE CSV and generates mle_viewer.html in the same directory. Also invoked by runProject.py.

code/mle_viewer_template.html
  Command: python code/mle_viewer.py --output outputs/quick/biological-validation
  Role and output: Provides the native WebGL rendering and controls for the generated offline HTML opened in Chrome.

code/package_sources.py
  Command: python code/package_sources.py PATH_TO_STUDY --archives
  Role and output: Maintainer command. Populates frozen study inputs and six local ZIP shards from the source workspace.

code/paper_followup.py
  Command: python runProject.py --from-frozen-scores
  Role and output: Runs the matched-only comparisons, equal-sequence CDF sensitivity and within-MA rank perturbations. Writes paper_followup.json, rank_order_searches.json and figures/PaperStyle_Rarity.pdf. Also invoked by the no-argument entry point.

code/presentation/build_lehigh_deck.py
  Command: python code/presentation/build_lehigh_deck.py --template "Lehigh University Presentation Template.pptx" --poster outputs/mle-poster.png --output outputs/CSE407-Zheng-finalPresentation.pptx
  Role and output: Assembles the current Lehigh-template slide deck from comparison figures, the Chrome poster, and timed speaker notes. The optional --speaker-pdf also exports the timed manuscript.

code/presentation/lehigh_talk.md
  Command: python code/presentation/build_lehigh_deck.py --template "Lehigh University Presentation Template.pptx" --poster outputs/mle-poster.png --output outputs/CSE407-Zheng-finalPresentation.pptx --speaker-pdf outputs/CSE407-Zheng-15minute-speaker-script.pdf
  Role and output: The editable 15-minute manuscript and source of the slide-specific presenter notes.

code/presentation/finalPresentation.tex
  Command: xelatex -jobname=CSE407-Zheng-finalPresentation code/presentation/finalPresentation.tex
  Role and output: Compiles the earlier Beamer slide layout with screenshots and comparison figures. The current submission uses the Lehigh PowerPoint template.

code/presentation/prepare_assets.py
  Command: python code/presentation/prepare_assets.py outputs/quick
  Role and output: Maintainer command. Requires PyMuPDF. Regenerates the local presentation assets from the publication and a completed project run.

code/research/acquisition/build_pdb_subset.py
  Command: python build_pdb_subset.py (from the original study working directory)
  Role and output: Query RCSB and download high-quality representative entries for the initial archive. Retained as research history for traceability.

code/research/acquisition/download_pdb_additional.py
  Command: python download_pdb_additional.py (from the original study working directory)
  Role and output: Download distinct complementary representative entries after excluding existing PDB IDs. Retained as research history for traceability.

code/research/acquisition/resume_pdb_download.ps1
  Command: pwsh -File ./resume_pdb_download.ps1 (from the original Windows study directory)
  Role and output: Historical orchestration script for resume pdb download. It documents the old command order and requires the original Windows input and environment paths. Retained as research history for traceability.

code/research/allchain_inventory.py
  Command: python allchain_inventory.py (from the original study working directory)
  Role and output: Inventory the initial coordinate archive by chain/model and save chains.sqlite and inventory summaries. Retained as research history for traceability.

code/research/analyze_allchains.py
  Command: python analyze_allchains.py (from the original study working directory)
  Role and output: Summarize the earlier full-local-union scoring pass. Retained as research history for traceability.

code/research/analyze_study.py
  Command: python analyze_study.py (from the original study working directory)
  Role and output: Compute metrics from the earlier subset experiment. Retained as research history for traceability.

code/research/course_report/bilingual_translation.py
  Command: python bilingual_translation.py (from the original study working directory)
  Role and output: Stores paragraph-indexed Chinese translations of the course report. Retained as research history for traceability.

code/research/course_report/build_bilingual.py
  Command: python build_bilingual.py (from the original study working directory)
  Role and output: Generate the bilingual report Markdown and LaTeX with paired captions and tables. Retained as research history for traceability.

code/research/course_report/build_oral_exam.py
  Command: python build_oral_exam.py (from the original study working directory)
  Role and output: Typeset the separate oral-exam practice script. Retained as research history for traceability.

code/research/course_report/build_report.py
  Command: python code/research/course_report/build_report.py --report-dir report
  Role and output: Maintainer command. Requires PyMuPDF. Generates report/COURSE_REPORT.tex from the submitted manuscript and figures. Compile via XeLaTeX in report/.

code/research/course_report/COURSE_REPORT.tex
  Command: python code/research/course_report/build_report.py --report-dir report
  Role and output: Typeset source for the submitted English manuscript. The report build command stages current figures and writes a copy to report/.

code/research/course_report/COURSE_REPORT_EN_ZH.tex
  Command: xelatex COURSE_REPORT_EN_ZH.tex (from the original authoring directory)
  Role and output: LaTeX source for COURSE REPORT EN ZH. Section-only sources are included by the main document. Build the required slides via code/presentation/finalPresentation.tex. Retained as research history for traceability.

code/research/course_report/gen_report_figures.py
  Command: python gen_report_figures.py (from the original study working directory)
  Role and output: Generate the A4-layout variants of the finished result figures. Retained as research history for traceability.

code/research/course_report/ORAL_EXAM_SCRIPT.tex
  Command: xelatex ORAL_EXAM_SCRIPT.tex (from the original authoring directory)
  Role and output: LaTeX source for ORAL EXAM SCRIPT. Section-only sources are included by the main document. Build the required slides via code/presentation/finalPresentation.tex. Retained as research history for traceability.

code/research/course_report/prepare_figures.py
  Command: python prepare_figures.py (from the original study working directory)
  Role and output: Reflow paper-sized empirically plotted figures for the technical report. Retained as research history for traceability.

code/research/course_report/validate_report.py
  Command: python validate_report.py (from the original study working directory)
  Role and output: Compare the report claims, figure assets and source data hashes. Retained as research history for traceability.

code/research/diagnose_cognate.py
  Command: python diagnose_cognate.py (from the original study working directory)
  Role and output: Diagnose earlier independently proposed cognate alignments. Retained as research history for traceability.

code/research/fast_ma.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import fast_ma"
  Role and output: Provides the original Numba single-point MA search and proper Kabsch alignment. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/fetch_reproduction_resources.py
  Command: python fetch_reproduction_resources.py (from the original study working directory)
  Role and output: Fetch public primary-paper and evaluation resources into the source study layout. Retained as research history for traceability.

code/research/fetch_uniprot_sites.py
  Command: python fetch_uniprot_sites.py (from the original study working directory)
  Role and output: Fetch UniProt feature evidence for exploratory catalytic templates. Retained as research history for traceability.

code/research/finalize_pdb_additional.py
  Command: python finalize_pdb_additional.py (from the original study working directory)
  Role and output: Produce the final unique-entry acquisition inventory and download summary. Retained as research history for traceability.

code/research/inventory_additional.py
  Command: python inventory_additional.py (from the original study working directory)
  Role and output: Inventory the complementary selected archive before union traversal. Retained as research history for traceability.

code/research/ma_baseline.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import ma_baseline"
  Role and output: Provides the earlier direct Python matching and coordinate utilities. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/main.tex
  Command: xelatex main.tex (from the original authoring directory)
  Role and output: LaTeX source for main. Section-only sources are included by the main document. Build the required slides via code/presentation/finalPresentation.tex. Retained as research history for traceability.

code/research/map_mcsa_candidates.py
  Command: python map_mcsa_candidates.py (from the original study working directory)
  Role and output: Map M-CSA candidate annotations to evaluable source and target structures. Retained as research history for traceability.

code/research/mcsa_pilot.py
  Command: python mcsa_pilot.py (from the original study working directory)
  Role and output: Evaluate exploratory M-CSA-derived candidate templates. Retained as research history for traceability.

code/research/original_motif_recheck.py
  Command: python original_motif_recheck.py (from the original study working directory)
  Role and output: Recover exact motif definitions from cached author HTML and run the original-target pilot. Retained as research history for traceability.

code/research/paper_figures.py
  Command: python paper_figures.py (from the original study working directory)
  Role and output: Render preliminary paper-format comparison panels. Retained as research history for traceability.

code/research/paper_summary.py
  Command: python paper_summary.py (from the original study working directory)
  Role and output: Summarize earlier reproduced comparisons against paper claims. Retained as research history for traceability.

code/research/pipeline_v5/figures/gen_fig_results.py
  Command: python runProject.py
  Role and output: Automatically invoked in numbered pipeline order. computed analyses to the 15 standard PDF/PNG figures and current_metrics.csv.

code/research/plot_recovered_motifs.py
  Command: python plot_recovered_motifs.py (from the original study working directory)
  Role and output: Plot the recovered author-motif pilot results. Retained as research history for traceability.

code/research/postprocess_v5.ps1
  Command: pwsh -File ./postprocess_v5.ps1 (from the original Windows study directory)
  Role and output: Historical orchestration script for postprocess v5. It documents the old command order and requires the original Windows input and environment paths. Retained as research history for traceability.

code/research/proposal.tex
  Command: xelatex proposal.tex (from the original authoring directory)
  Role and output: LaTeX source for proposal. Section-only sources are included by the main document. Build the required slides via code/presentation/finalPresentation.tex. Retained as research history for traceability.

code/research/recover_et_sources.py
  Command: python recover_et_sources.py (from the original study working directory)
  Role and output: Acquire the author supplement and surviving ET/UET data sources. Retained as research history for traceability.

code/research/references.bib
  Command: bibtex main (from the original authoring directory after compiling main.tex)
  Role and output: Bibliography input for the proposal LaTeX source. Retained as research history for traceability.

code/research/reproduce_allchains.ps1
  Command: pwsh -File ./reproduce_allchains.ps1 (from the original Windows study directory)
  Role and output: Historical orchestration script for reproduce allchains. It documents the old command order and requires the original Windows input and environment paths. Retained as research history for traceability.

code/research/reproduce_paper.ps1
  Command: pwsh -File ./reproduce_paper.ps1 (from the original Windows study directory)
  Role and output: Historical orchestration script for reproduce paper. It documents the old command order and requires the original Windows input and environment paths. Retained as research history for traceability.

code/research/reproduce_recovered_pilot.ps1
  Command: pwsh -File ./reproduce_recovered_pilot.ps1 (from the original Windows study directory)
  Role and output: Historical orchestration script for reproduce recovered pilot. It documents the old command order and requires the original Windows input and environment paths. Retained as research history for traceability.

code/research/reproduce_v3.ps1
  Command: pwsh -File ./reproduce_v3.ps1 (from the original Windows study directory)
  Role and output: Historical orchestration script for reproduce v3. It documents the old command order and requires the original Windows input and environment paths. Retained as research history for traceability.

code/research/reproduce_v4.ps1
  Command: pwsh -File ./reproduce_v4.ps1 (from the original Windows study directory)
  Role and output: Historical orchestration script for reproduce v4. It documents the old command order and requires the original Windows input and environment paths. Retained as research history for traceability.

code/research/reproduce_v5.ps1
  Command: pwsh -File ./reproduce_v5.ps1 (from the original Windows study directory)
  Role and output: Historical orchestration script for reproduce v5. It documents the old command order and requires the original Windows input and environment paths. Retained as research history for traceability.

code/research/run_allchains.py
  Command: python run_allchains.py (from the original study working directory)
  Role and output: Execute the earlier original-plus-additional all-chain stage. Retained as research history for traceability.

code/research/run_pilot.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import run_pilot"
  Role and output: Provides relocatable study paths and original family identifiers. Its main block is the earlier 16pk pilot. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/run_study.py
  Command: python run_study.py (from the original study working directory)
  Role and output: Execute the earlier bounded local reference experiment. Retained as research history for traceability.

code/research/sj_bandwidth.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import sj_bandwidth"
  Role and output: Implements the Sheather–Jones direct plug-in bandwidth used by KDE and sampling. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/test_allchains.py
  Command: python -m pytest code/research/test_allchains.py
  Role and output: Development regression suite for allchains. Requires pytest. Tests referencing frozen development fixtures require the original study layout.

code/research/test_baseline.py
  Command: python -m pytest code/research/test_baseline.py
  Role and output: Development regression suite for baseline. Requires pytest. Tests referencing frozen development fixtures require the original study layout.

code/research/test_expansion_resources.py
  Command: python -m pytest code/research/test_expansion_resources.py
  Role and output: Development regression suite for expansion resources. Requires pytest. Tests referencing frozen development fixtures require the original study layout.

code/research/test_fast_ma.py
  Command: python -m pytest code/research/test_fast_ma.py
  Role and output: Development regression suite for fast ma. Requires pytest. Tests referencing frozen development fixtures require the original study layout.

code/research/test_original_recovery.py
  Command: python -m pytest code/research/test_original_recovery.py
  Role and output: Development regression suite for original recovery. Requires pytest. Tests referencing frozen development fixtures require the original study layout.

code/research/test_statistics.py
  Command: python -m pytest code/research/test_statistics.py
  Role and output: Development regression suite for statistics. Requires pytest. Tests referencing frozen development fixtures require the original study layout.

code/research/test_v3.py
  Command: python -m pytest code/research/test_v3.py
  Role and output: Development regression suite for v3. Requires pytest. Tests referencing frozen development fixtures require the original study layout.

code/research/test_v4.py
  Command: python -m pytest code/research/test_v4.py
  Role and output: Development regression suite for v4. Requires pytest. Tests referencing frozen development fixtures require the original study layout.

code/research/test_v5.py
  Command: python -m pytest code/research/test_v5.py
  Role and output: Development regression suite for v5. Requires pytest. Tests referencing frozen development fixtures require the original study layout.

code/research/test_v5_planar.py
  Command: python -m pytest code/research/test_v5_planar.py
  Role and output: Development regression suite for v5 planar. Requires pytest. Tests referencing frozen development fixtures require the original study layout.

code/research/v3_analyze.py
  Command: python v3_analyze.py (from the original study working directory)
  Role and output: Analyze the v3 reference, held-out targets and motif configurations. Retained as research history for traceability.

code/research/v3_decontamination.py
  Command: python v3_decontamination.py (from the original study working directory)
  Role and output: Find near-duplicates when constructing the v3 training and held-out sets. Retained as research history for traceability.

code/research/v3_environment.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import v3_environment"
  Role and output: Inspects numerical package versions and records the run environment in pipeline_v3/environment.lock.json. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/v3_feature_qc.py
  Command: python v3_feature_qc.py (from the original study working directory)
  Role and output: Check v3 records for altloc, C-alpha and side-chain completeness. Retained as research history for traceability.

code/research/v3_features.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import v3_features"
  Role and output: Parses coherent protein residues, author numbering, canonical sequences, C-alpha and side-chain centroid coordinates. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/v3_prepare.py
  Command: python v3_prepare.py (from the original study working directory)
  Role and output: Prepare earlier models, canonical maps and evaluation truth. Retained as research history for traceability.

code/research/v3_report.py
  Command: python v3_report.py (from the original study working directory)
  Role and output: Render historical v3 project reports. Retained as research history for traceability.

code/research/v3_run.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import v3_run"
  Role and output: Supplies the source and package fingerprint for the original search engine. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/v3_sampling.py
  Command: python v3_sampling.py (from the original study working directory)
  Role and output: Estimate earlier reference sampling error and confidence bands. Retained as research history for traceability.

code/research/v3_sensitivity.py
  Command: python v3_sensitivity.py (from the original study working directory)
  Role and output: Run earlier reference-panel and model sensitivities. Retained as research history for traceability.

code/research/v3_sifts_truth.py
  Command: python v3_sifts_truth.py (from the original study working directory)
  Role and output: Investigate independent SIFTS positional evidence. Retained as research history for traceability.

code/research/v3_training.py
  Command: python v3_training.py (from the original study working directory)
  Role and output: Build and map the exploratory v3 position-label training records. Retained as research history for traceability.

code/research/v3_training_audit_all.py
  Command: python v3_training_audit_all.py (from the original study working directory)
  Role and output: Check all v3 motif training inputs for held-out sequence contamination. Retained as research history for traceability.

code/research/v3_verify.py
  Command: python v3_verify.py (from the original study working directory)
  Role and output: Check earlier caches, invariants and v3 output provenance. Retained as research history for traceability.

code/research/v4_analyze.py
  Command: python v4_analyze.py (from the original study working directory)
  Role and output: Score earlier five-representation computations using independently constructed truth. Retained as research history for traceability.

code/research/v4_benchmark.py
  Command: python v4_benchmark.py (from the original study working directory)
  Role and output: Benchmark earlier equal-budget representation kernels. Retained as research history for traceability.

code/research/v4_case_plot.py
  Command: python v4_case_plot.py (from the original study working directory)
  Role and output: Plot designated 1amk, 1f8eA and 1finA cases. Retained as research history for traceability.

code/research/v4_centroid_sensitivity.py
  Command: python v4_centroid_sensitivity.py (from the original study working directory)
  Role and output: Evaluate the original cohort with centroid excluding C-beta. Retained as research history for traceability.

code/research/v4_coordination_truth.py
  Command: python v4_coordination_truth.py (from the original study working directory)
  Role and output: Resolve documented copper-site positional ambiguity independently of MA score. Retained as research history for traceability.

code/research/v4_dual.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import v4_dual"
  Role and output: Defines typed-point order, residue binding and the SVD-based dual-point search. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/v4_extended_candidates.py
  Command: python v4_extended_candidates.py (from the original study working directory)
  Role and output: Index canonical sequences, run MMseqs2 and record the 224-candidate screen. Retained as research history for traceability.

code/research/v4_features.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import v4_features"
  Role and output: Defines representative atoms and virtual beta-carbon construction. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/v4_heuristic_audit.py
  Command: python v4_heuristic_audit.py (from the original study working directory)
  Role and output: Inspect fixed-search failures and compare feasible mapped matches. Retained as research history for traceability.

code/research/v4_quality.py
  Command: python v4_quality.py (from the original study working directory)
  Role and output: Compute original-cohort complete-side-chain sensitivities. Retained as research history for traceability.

code/research/v4_report.py
  Command: python v4_report.py (from the original study working directory)
  Role and output: Generate the earlier five-representation report. Retained as research history for traceability.

code/research/v4_run.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import v4_run"
  Role and output: Builds author motif models and verifies every successful search by independent SVD, labels and residue injectivity. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/v4_sensitivity.py
  Command: python v4_sensitivity.py (from the original study working directory)
  Role and output: Run uniform k=300 original-target comparisons. Retained as research history for traceability.

code/research/v4_truth.py
  Command: python v4_truth.py (from the original study working directory)
  Role and output: Add original targets to fixed later UET alignments in two MAFFT modes. Retained as research history for traceability.

code/research/v5_adopt_backend.py
  Command: python v5_adopt_backend.py (from the original study working directory)
  Role and output: One-time development migration of checked engine state and caches. Retained as research history for traceability.

code/research/v5_analysis.py
  Command: python runProject.py
  Role and output: Automatically invoked in numbered pipeline order. score matrix and independent truth to extension_analysis.json, calibrated_targets.json, reference_distributions.json and significance_summary.json.

code/research/v5_archive.py
  Command: python v5_archive.py (from the original study working directory)
  Role and output: Move superseded development reports into archival storage. Retained as research history for traceability.

code/research/v5_backend.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import v5_backend"
  Role and output: Selects the current matching engine for all searches. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/v5_benchmark.py
  Command: python runProject.py
  Role and output: Automatically invoked in numbered pipeline order. metadata-selected feature records to benchmark.json with 720 fresh timing records.

code/research/v5_calibration.py
  Command: python runProject.py
  Role and output: Automatically invoked in numbered pipeline order. reference, release dates and original targets to calibration.json, reference_pvalues.npz, date_analysis.json and primary_inference.json.

code/research/v5_candidates.py
  Command: python v5_candidates.py (from the original study working directory)
  Role and output: Download and reconcile RCSB and UniProt annotations for the extended candidates. Retained as research history for traceability.

code/research/v5_check_backend.py
  Command: python v5_check_backend.py (from the original study working directory)
  Role and output: Measure and check the analytical seed backend against the SVD version. Retained as research history for traceability.

code/research/v5_cognate_geometry.py
  Command: python runProject.py
  Role and output: Automatically invoked in numbered pipeline order. mapped candidate residues and features to validation/cognate_geometry.json.

code/research/v5_dates.py
  Command: python v5_dates.py (from the original study working directory)
  Role and output: Fetch initial-release dates and resolution from RCSB GraphQL. Retained as research history for traceability.

code/research/v5_design.py
  Command: python v5_design.py (from the original study working directory)
  Role and output: Freeze the test plan, choose candidate representatives and generate the MMseqs2 clusters. Retained as research history for traceability.

code/research/v5_dual_planar.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import v5_dual_planar"
  Role and output: Implements current typed, residue-bound dual-point search. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/v5_extended_truth.py
  Command: python v5_extended_truth.py (from the original study working directory)
  Role and output: Map canonical indices to native coordinates and project fixed MAFFT correspondences. Retained as research history for traceability.

code/research/v5_fast_planar.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import v5_fast_planar"
  Role and output: Implements current single-point search including seed filtering and depth-first augmentation. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/v5_features.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import v5_features"
  Role and output: Adds beta-carbon and representative-atom features and serializes reference chain payloads. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/v5_figures.py
  Command: python v5_figures.py (from the original study working directory)
  Role and output: Invoke the final plotting source from the development layout. Retained as research history for traceability.

code/research/v5_kde.py
  Command: python runProject.py
  Role and output: Automatically invoked in numbered pipeline order. finite reference score distributions to kde_targets.json and per-model bandwidth/integral records.

code/research/v5_matrix.py
  Command: python runProject.py
  Role and output: Automatically invoked in numbered pipeline order. verified reference result rows to scores.npz, chain_inventory.json, extended_results.json and matrix_manifest.json.

code/research/v5_planar_run.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import v5_planar_run"
  Role and output: Dispatches the accelerated single- and dual-point searches and fingerprints their code. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/v5_planar_seed.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import v5_planar_seed"
  Role and output: Implements equivalent planar Procrustes seed fitting and degenerate fallback. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/v5_quality.py
  Command: python runProject.py
  Role and output: Automatically invoked in numbered pipeline order. features.sqlite to quality_inventory.json, with missing-coordinate and fallback counts.

code/research/v5_reference.py
  Command: python runProject.py
  Role and output: Automatically invoked in numbered pipeline order. features.sqlite to reference_cache.sqlite, reference_run.json and reference_progress.json.

code/research/v5_report.py
  Command: python v5_report.py (from the original study working directory)
  Role and output: Assemble the final research report from complete development artifacts. Retained as research history for traceability.

code/research/v5_sampling.py
  Command: python runProject.py
  Role and output: Automatically invoked in numbered pipeline order. reference distributions to sampling_summary.json and per-model repeated sampling traces.

code/research/v5_sources.py
  Command: python v5_sources.py (from the original study working directory)
  Role and output: Check original raw files against the development feature inventory hashes. Retained as research history for traceability.

code/research/v5_statistics.py
  Command: python -c "import sys; sys.path.insert(0, 'code/research'); import v5_statistics"
  Role and output: Implements weighted ECDF ranks, tie-aware AUC, label uncertainty, signed ranks, bootstrap and Holm correction. The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.

code/research/v5_validate_backend.py
  Command: python v5_validate_backend.py (from the original study working directory)
  Role and output: Compare original and length-stratified reference searches against the prior engine. Retained as research history for traceability.

code/research/v5_verify.py
  Command: python v5_verify.py (from the original study working directory)
  Role and output: Check the completed development run across matrix, score, sampling and cache outputs. Retained as research history for traceability.

code/research/write_study_report.py
  Command: python write_study_report.py (from the original study working directory)
  Role and output: Assemble the earlier subset experimental report. Retained as research history for traceability.

code/submission_stages.py
  Command: python runProject.py
  Role and output: Called by the entry point to regenerate original geometries, reference features and paper_comparison.md.
