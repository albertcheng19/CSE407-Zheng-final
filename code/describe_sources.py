"""Build the per-file README inventory and identify supported commands."""
import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
START = 'APPENDIX: SOURCE FILE INDEX\n'
STAGES = {
    'v5_reference':'features.sqlite to reference_cache.sqlite, reference_run.json and reference_progress.json',
    'v5_quality':'features.sqlite to quality_inventory.json, with missing-coordinate and fallback counts',
    'v5_cognate_geometry':'mapped candidate residues and features to validation/cognate_geometry.json',
    'v5_matrix':'verified reference result rows to scores.npz, chain_inventory.json, extended_results.json and matrix_manifest.json',
    'v5_analysis':'score matrix and independent truth to extension_analysis.json, calibrated_targets.json, reference_distributions.json and significance_summary.json',
    'v5_kde':'finite reference score distributions to kde_targets.json and per-model bandwidth/integral records',
    'v5_calibration':'reference, release dates and original targets to calibration.json, reference_pvalues.npz, date_analysis.json and primary_inference.json',
    'v5_sampling':'reference distributions to sampling_summary.json and per-model repeated sampling traces',
    'v5_benchmark':'metadata-selected feature records to benchmark.json with 720 fresh timing records',
    'gen_fig_results':'computed analyses to the 15 standard PDF/PNG figures and current_metrics.csv',
}
PORTABLE_LIBRARY = {
    'run_pilot':'Provides relocatable study paths and original family identifiers. Its main block is the earlier 16pk pilot.',
    'v3_environment':'Inspects numerical package versions and records the run environment in pipeline_v3/environment.lock.json.',
    'v3_features':'Parses coherent protein residues, author numbering, canonical sequences, C-alpha and side-chain centroid coordinates.',
    'v4_features':'Defines representative atoms and virtual beta-carbon construction.',
    'v4_run':'Builds author motif models and verifies every successful search by independent SVD, labels and residue injectivity.',
    'v3_run':'Supplies the source and package fingerprint for the original search engine.',
    'fast_ma':'Provides the original Numba single-point MA search and proper Kabsch alignment.',
    'ma_baseline':'Provides the earlier direct Python matching and coordinate utilities.',
    'v4_dual':'Defines typed-point order, residue binding and the SVD-based dual-point search.',
    'v5_features':'Adds beta-carbon and representative-atom features and serializes reference chain payloads.',
    'v5_backend':'Selects the current matching engine for all searches.',
    'v5_planar_run':'Dispatches the accelerated single- and dual-point searches and fingerprints their code.',
    'v5_planar_seed':'Implements equivalent planar Procrustes seed fitting and degenerate fallback.',
    'v5_fast_planar':'Implements current single-point search including seed filtering and depth-first augmentation.',
    'v5_dual_planar':'Implements current typed, residue-bound dual-point search.',
    'v5_statistics':'Implements weighted ECDF ranks, tie-aware AUC, label uncertainty, signed ranks, bootstrap and Holm correction.',
    'sj_bandwidth':'Implements the Sheather–Jones direct plug-in bandwidth used by KDE and sampling.',
}
LEGACY = {
    'allchain_inventory':'Inventory the initial coordinate archive by chain/model and save chains.sqlite and inventory summaries.',
    'analyze_allchains':'Summarize the earlier full-local-union scoring pass.',
    'analyze_study':'Compute metrics from the earlier subset experiment.',
    'diagnose_cognate':'Diagnose earlier independently proposed cognate alignments.',
    'fetch_reproduction_resources':'Fetch public primary-paper and evaluation resources into the source study layout.',
    'fetch_uniprot_sites':'Fetch UniProt feature evidence for exploratory catalytic templates.',
    'finalize_pdb_additional':'Produce the final unique-entry acquisition inventory and download summary.',
    'inventory_additional':'Inventory the complementary selected archive before union traversal.',
    'map_mcsa_candidates':'Map M-CSA candidate annotations to evaluable source and target structures.',
    'mcsa_pilot':'Evaluate exploratory M-CSA-derived candidate templates.',
    'original_motif_recheck':'Recover exact motif definitions from cached author HTML and run the original-target pilot.',
    'paper_figures':'Render preliminary paper-format comparison panels.',
    'paper_summary':'Summarize earlier reproduced comparisons against paper claims.',
    'plot_recovered_motifs':'Plot the recovered author-motif pilot results.',
    'recover_et_sources':'Acquire the author supplement and surviving ET/UET data sources.',
    'run_allchains':'Execute the earlier original-plus-additional all-chain stage.',
    'run_study':'Execute the earlier bounded local reference experiment.',
    'v3_analyze':'Analyze the v3 reference, held-out targets and motif configurations.',
    'v3_decontamination':'Find near-duplicates when constructing the v3 training and held-out sets.',
    'v3_feature_qc':'Check v3 records for altloc, C-alpha and side-chain completeness.',
    'v3_prepare':'Prepare earlier models, canonical maps and evaluation truth.',
    'v3_report':'Render historical v3 project reports.',
    'v3_sampling':'Estimate earlier reference sampling error and confidence bands.',
    'v3_sensitivity':'Run earlier reference-panel and model sensitivities.',
    'v3_sifts_truth':'Investigate independent SIFTS positional evidence.',
    'v3_training_audit_all':'Check all v3 motif training inputs for held-out sequence contamination.',
    'v3_training':'Build and map the exploratory v3 position-label training records.',
    'v3_verify':'Check earlier caches, invariants and v3 output provenance.',
    'v4_analyze':'Score earlier five-representation computations using independently constructed truth.',
    'v4_benchmark':'Benchmark earlier equal-budget representation kernels.',
    'v4_case_plot':'Plot designated 1amk, 1f8eA and 1finA cases.',
    'v4_centroid_sensitivity':'Evaluate the original cohort with centroid excluding C-beta.',
    'v4_coordination_truth':'Resolve documented copper-site positional ambiguity independently of MA score.',
    'v4_extended_candidates':'Index canonical sequences, run MMseqs2 and record the 224-candidate screen.',
    'v4_heuristic_audit':'Inspect fixed-search failures and compare feasible mapped matches.',
    'v4_quality':'Compute original-cohort complete-side-chain sensitivities.',
    'v4_report':'Generate the earlier five-representation report.',
    'v4_sensitivity':'Run uniform k=300 original-target comparisons.',
    'v4_truth':'Add original targets to fixed later UET alignments in two MAFFT modes.',
    'v5_adopt_backend':'One-time development migration of checked engine state and caches.',
    'v5_archive':'Move superseded development reports into archival storage.',
    'v5_candidates':'Download and reconcile RCSB and UniProt annotations for the extended candidates.',
    'v5_check_backend':'Measure and check the analytical seed backend against the SVD version.',
    'v5_dates':'Fetch initial-release dates and resolution from RCSB GraphQL.',
    'v5_design':'Freeze the test plan, choose candidate representatives and generate the MMseqs2 clusters.',
    'v5_extended_truth':'Map canonical indices to native coordinates and project fixed MAFFT correspondences.',
    'v5_figures':'Invoke the final plotting source from the development layout.',
    'v5_report':'Assemble the final research report from complete development artifacts.',
    'v5_sources':'Check original raw files against the development feature inventory hashes.',
    'v5_validate_backend':'Compare original and length-stratified reference searches against the prior engine.',
    'v5_verify':'Check the completed development run across matrix, score, sampling and cache outputs.',
    'write_study_report':'Assemble the earlier subset experimental report.',
    'build_pdb_subset':'Query RCSB and download high-quality representative entries for the initial archive.',
    'download_pdb_additional':'Download distinct complementary representative entries after excluding existing PDB IDs.',
    'bilingual_translation':'Stores paragraph-indexed Chinese translations of the course report.',
    'build_bilingual':'Generate the bilingual report Markdown and LaTeX with paired captions and tables.',
    'build_oral_exam':'Typeset the separate oral-exam practice script.',
    'build_report':'Generate the English technical report LaTeX from the Markdown manuscript.',
    'gen_report_figures':'Generate the A4-layout variants of the finished result figures.',
    'prepare_figures':'Reflow paper-sized empirically plotted figures for the technical report.',
    'validate_report':'Compare the report claims, figure assets and source data hashes.',
}
COMMANDS = {
    'describe_sources':('python code/describe_sources.py','Refreshes this source-file appendix.'),
    'package_sources':('python code/package_sources.py PATH_TO_STUDY --archives','Maintainer command. Populates frozen study inputs and six local ZIP shards from the source workspace.'),
    'submission_stages':('python runProject.py','Called by the entry point to regenerate original geometries, reference features and paper_comparison.md.'),
    'comparison_plot':('python code/comparison_plot.py outputs/full/pipeline_v5/evaluation_results.jsonl outputs/full/pipeline_v5/figures/PaperStyle_LRMSD.pdf','Renders the direct counterpart of published Fig. 2 from the run.'),
    'paper_followup':('python runProject.py --from-frozen-scores','Runs the matched-only comparisons, equal-sequence CDF sensitivity and within-MA rank perturbations. Writes paper_followup.json, rank_order_searches.json and figures/PaperStyle_Rarity.pdf. Also invoked by the no-argument entry point.'),
    'mle_validation':('python code/mle_validation.py','Runs the separate MLE mechanistic case study on seven packaged PDB entries. Writes the per-comparison CSV and product-transfer plot under outputs/biological-validation. Also invoked by runProject.py.'),
    'ldh_specificity':('python code/ldh_specificity.py','Compares sequence, C-alpha core and pocket predictors against curated paired kinetic efficiencies. Writes the leave-cluster-out predictions, statistics and figure under outputs/biological-validation. Also invoked by runProject.py.'),
    'prepare_assets':('python code/presentation/prepare_assets.py outputs/quick','Maintainer command. Requires PyMuPDF. Regenerates the local presentation assets from the publication and a completed project run.'),
    'build_report':('python code/research/course_report/build_report.py --report-dir report','Maintainer command. Requires PyMuPDF. Generates report/COURSE_REPORT.tex from the submitted manuscript and figures. Compile via XeLaTeX in report/.'),
    'COURSE_REPORT':('python code/research/course_report/build_report.py --report-dir report','Typeset source for the submitted English manuscript. The report build command stages current figures and writes a copy to report/.'),
    'finalPresentation':('xelatex -jobname=CSE407-Zheng-finalPresentation code/presentation/finalPresentation.tex','Compiles the final slides from the repository root with XeLaTeX, Beamer, Arial and the bundled assets.'),
}


def describe(path):
    name=path.stem
    rel=path.relative_to(ROOT).as_posix()
    if name in COMMANDS:
        command, role=COMMANDS[name]
    elif name in STAGES:
        command='python runProject.py'
        role='Automatically invoked in numbered pipeline order. '+STAGES[name]+'.'
    elif name in PORTABLE_LIBRARY:
        role=PORTABLE_LIBRARY[name]
        command=f'''python -c "import sys; sys.path.insert(0, 'code/research'); import {name}"'''
        role+=' The import is a library check. Run the main entry point for results. Historical main blocks need original inputs.'
    elif path.name.startswith('test_'):
        command=f'python -m pytest {rel}'
        role='Development regression suite for '+name[5:].replace('_',' ')+'. Requires pytest. Tests referencing frozen development fixtures require the original study layout.'
    else:
        command=f'python {path.name} (from the original study working directory)'
        role=LEGACY.get(name)
        if path.suffix=='.ps1':
            command=f'pwsh -File ./{path.name} (from the original Windows study directory)'
            role='Historical orchestration script for '+name.replace('_',' ')+'. It documents the old command order and requires the original Windows input and environment paths.'
        elif path.suffix=='.tex':
            command=f'xelatex {path.name} (from the original authoring directory)'
            role='LaTeX source for '+name.replace('_',' ')+'. Section-only sources are included by the main document. Build the required slides via code/presentation/finalPresentation.tex.'
        elif path.suffix=='.bib':
            command='bibtex main (from the original authoring directory after compiling main.tex)'
            role='Bibliography input for the proposal LaTeX source.'
        if role is None:
            raise ValueError(f'No documentation for {rel}')
        role+=' Retained as research history for traceability.'
    return f'{rel}\n  Command: {command}\n  Role and output: {role}\n'


def main():
    readme=ROOT/'readme.txt'
    text=readme.read_text(encoding='utf-8').split(START)[0].rstrip()
    files=sorted(p for p in (ROOT/'code').rglob('*') if p.suffix in {'.py','.ps1','.tex','.bib'})
    readme.write_text(text+'\n\n'+START+'\n'+ '\n'.join(map(describe,files)),encoding='utf-8')
    print(f'Documented {len(files)} source files')


if __name__=='__main__':
    main()
