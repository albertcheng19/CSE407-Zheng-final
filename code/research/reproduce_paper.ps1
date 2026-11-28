$ErrorActionPreference = 'Stop'
$pythonExe = 'C:\Users\alber\.conda\envs\neuroai\python.exe'
Push-Location $PSScriptRoot
try {
    & $pythonExe -u run_study.py --reference 4280 --workers 6
    if ($LASTEXITCODE -ne 0) { throw 'Search stage failed.' }
    foreach ($stage in @('analyze_study.py', 'diagnose_cognate.py', 'write_study_report.py', 'paper_figures.py', 'paper_summary.py')) {
        & $pythonExe -u $stage
        if ($LASTEXITCODE -ne 0) { throw "Stage failed: $stage" }
    }
    & $pythonExe -m pytest -q test_baseline.py test_statistics.py --disable-warnings
    if ($LASTEXITCODE -ne 0) { throw 'Verification failed.' }
} finally {
    Pop-Location
}
