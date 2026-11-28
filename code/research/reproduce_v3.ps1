$ErrorActionPreference = 'Stop'
Set-Location $PSScriptRoot
$taskPython = 'C:\Users\alber\.conda\envs\neuroai\python.exe'
$steps = @('v3_training.py','v3_features.py','v3_prepare.py','v3_sifts_truth.py',
    'v3_training_audit_all.py','v3_run.py','v3_analyze.py','v3_sensitivity.py',
    'v3_sampling.py','v3_feature_qc.py')
foreach ($step in $steps) {
    Write-Host "Running $step (reusing validated caches where available)"
    & $taskPython $step
    if ($LASTEXITCODE -ne 0) { throw "$step failed; downstream interpretation stopped" }
}
& $taskPython -m pytest -q test_baseline.py test_allchains.py test_expansion_resources.py test_fast_ma.py test_statistics.py test_v3.py
if ($LASTEXITCODE -ne 0) { throw 'Validation failed' }
foreach ($step in @('v3_verify.py','v3_report.py')) {
    & $taskPython $step
    if ($LASTEXITCODE -ne 0) { throw "$step failed" }
}
