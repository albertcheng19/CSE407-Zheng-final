$ErrorActionPreference = 'Stop'
Set-Location $PSScriptRoot
$taskPython = 'C:\Users\alber\.conda\envs\neuroai\python.exe'
# MAFFT and MMseqs2 are invoked in the existing ZebraheartBench WSL distro.
# Existing PDB archives, v3 parsed features and the recovered author definitions
# are inputs; neither the original data nor frozen v3 results are overwritten.
$steps = @('v4_features.py','v4_run.py','v4_truth.py','v4_coordination_truth.py',
    'v4_analyze.py','v4_case_plot.py','v4_heuristic_audit.py','v4_sensitivity.py','v4_centroid_sensitivity.py',
    'v4_quality.py','v4_extended_candidates.py','v4_benchmark.py')
foreach ($step in $steps) {
    Write-Host "Running $step (validated intermediate results reused)"
    & $taskPython $step
    if ($LASTEXITCODE -ne 0) { throw "$step failed; downstream interpretation stopped" }
}
& $taskPython -m pytest -q test_baseline.py test_allchains.py test_expansion_resources.py test_fast_ma.py test_statistics.py test_v3.py test_original_recovery.py test_v4.py --junitxml=pipeline_v4/tests.xml
if ($LASTEXITCODE -ne 0) { throw 'Validation failed' }
& $taskPython v4_run.py
if ($LASTEXITCODE -ne 0) { throw 'Cache replay verification failed' }
& $taskPython v4_report.py
if ($LASTEXITCODE -ne 0) { throw 'Report verification failed' }
