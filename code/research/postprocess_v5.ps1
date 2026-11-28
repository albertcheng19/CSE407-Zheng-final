$ErrorActionPreference = 'Stop'
Set-Location $PSScriptRoot
$taskPython = 'C:\Users\alber\.conda\envs\neuroai\python.exe'
if (!(Test-Path pipeline_v5\reference_run.json)) { throw 'The complete reference traversal is required.' }
$taskRun = Get-Content pipeline_v5\reference_run.json -Raw | ConvertFrom-Json
if ($taskRun.state -ne 'complete' -or $taskRun.chain_models_done -ne 64602) { throw 'The reference traversal is incomplete.' }
if (!(Test-Path pipeline_v5\reference_first_run.json)) {
    Copy-Item -LiteralPath pipeline_v5\reference_run.json -Destination pipeline_v5\reference_first_run.json
}
foreach ($step in @('v5_sources.py','v5_quality.py','v5_cognate_geometry.py','v5_matrix.py','v5_analysis.py','v5_kde.py','v5_calibration.py','v5_sampling.py','v5_benchmark.py')) {
    & $taskPython $step
    if ($LASTEXITCODE -ne 0) { throw "Failed: $step" }
}
& $taskPython v5_reference.py --workers 20
if ($LASTEXITCODE -ne 0) { throw 'Cache replay failed.' }
& $taskPython v5_verify.py
if ($LASTEXITCODE -ne 0) { throw 'Final verification failed.' }
& $taskPython -m pytest test_baseline.py test_allchains.py test_expansion_resources.py test_fast_ma.py test_statistics.py test_v3.py test_original_recovery.py test_v4.py test_v5.py test_v5_planar.py -q --junitxml=pipeline_v5/tests.xml
if ($LASTEXITCODE -ne 0) { throw 'Validation failed.' }
foreach ($step in @('v5_figures.py','v5_archive.py','v5_report.py')) {
    & $taskPython $step
    if ($LASTEXITCODE -ne 0) { throw "Failed: $step" }
}
