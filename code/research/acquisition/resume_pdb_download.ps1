$ErrorActionPreference = 'Stop'
$pythonExe = 'C:\Users\alber\AppData\Roaming\uv\python\cpython-3.11-windows-x86_64-none\python.exe'
$scriptPath = Join-Path $PSScriptRoot 'build_pdb_subset.py'
$outputPath = Join-Path $PSScriptRoot 'pdb_subset'
$summaryPath = Join-Path $outputPath 'run_summary.json'
if (Test-Path -LiteralPath $summaryPath) {
    $summary = Get-Content -LiteralPath $summaryPath -Raw | ConvertFrom-Json
    if ($summary.state -eq 'running' -and (Get-Process -Id $summary.pid -ErrorAction SilentlyContinue)) {
        throw "Downloader is already running (PID $($summary.pid))."
    }
}
& $pythonExe -u $scriptPath $outputPath --res 2.0 --rfree 0.25 --identity 30 --max-gb 10 --seed 0 --workers 8 --reuse-selection
exit $LASTEXITCODE
