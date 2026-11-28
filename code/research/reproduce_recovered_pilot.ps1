$ErrorActionPreference = 'Stop'
Set-Location $PSScriptRoot
$taskPython = 'C:\Users\alber\.conda\envs\neuroai\python.exe'
foreach ($step in @('original_motif_recheck.py','plot_recovered_motifs.py')) {
    & $taskPython $step
    if ($LASTEXITCODE -ne 0) { throw "$step failed" }
}
& $taskPython -m pytest -q test_original_recovery.py
if ($LASTEXITCODE -ne 0) { throw 'Author-input validation failed' }
