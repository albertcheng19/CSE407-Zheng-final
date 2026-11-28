$ErrorActionPreference = 'Stop'
$pythonExe = 'C:\Users\alber\.conda\envs\neuroai\python.exe'
Push-Location $PSScriptRoot
try {
    foreach ($stage in @('allchain_inventory.py', 'run_allchains.py', 'analyze_allchains.py')) {
        & $pythonExe -u $stage
        if ($LASTEXITCODE -ne 0) { throw "Stage failed: $stage" }
    }
    & $pythonExe -m pytest -q test_baseline.py test_statistics.py test_fast_ma.py test_allchains.py --disable-warnings
    if ($LASTEXITCODE -ne 0) { throw 'Verification failed.' }
} finally {
    Pop-Location
}
