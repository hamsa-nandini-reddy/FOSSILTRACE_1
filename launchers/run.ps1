# FOSSILTRACE Windows run launcher (PowerShell).
# Starts the Streamlit dashboard on 127.0.0.1 and opens the browser.
# Parameters:
#   -Port 8501      port to listen on
#   -NoBrowser      do not open the browser automatically
#   -CheckOnly      check the environment and entry point, then exit without starting the server
param(
    [int]$Port = 8501,
    [switch]$NoBrowser,
    [switch]$CheckOnly
)
$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent $PSScriptRoot
Set-Location $Root
$Py = Join-Path $Root ".venv\Scripts\python.exe"

function Fail([string]$msg, [string]$hint) {
    Write-Host ""
    Write-Host "FOSSILTRACE could not start: $msg" -ForegroundColor Red
    Write-Host "Next step: $hint"
    if (-not $CheckOnly) { Read-Host "Press Enter to close" | Out-Null }
    exit 1
}

if (-not (Test-Path $Py)) {
    Fail "the virtual environment (.venv) was not found." "Run setup_fossiltrace.bat first to install FOSSILTRACE."
}
if (-not (Test-Path (Join-Path $Root "app.py"))) {
    Fail "app.py was not found next to the launchers." "Run the launcher from the project folder."
}

Write-Host "[FOSSILTRACE] Checking the environment..." -ForegroundColor Cyan
& $Py -c "import sys, streamlit, numpy, pandas, scipy, matplotlib, reportlab, fossiltrace; print('  Python', sys.version.split()[0], '- Streamlit', streamlit.__version__, '- FOSSILTRACE', fossiltrace.__version__)" 2>$null
if ($LASTEXITCODE -ne 0) {
    Fail "a required Python package is missing or blocked on this computer." "Run setup_fossiltrace.bat again and read the diagnostic output."
}
if (-not (Test-Path (Join-Path $Root "data\builtin\dataset.json"))) {
    Write-Host "  !! Built-in dataset not found. Built-in pages need it; you can still use Analyze Your Own Dataset." -ForegroundColor Yellow
}
if (-not (Test-Path (Join-Path $Root "results\builtin\summary.json"))) {
    Write-Host "  !! Built-in results not found yet. The dashboard will show instructions; run: .venv\Scripts\python.exe scripts\run_builtin.py" -ForegroundColor Yellow
}

if ($CheckOnly) {
    Write-Host "[FOSSILTRACE] Environment check passed. Entry point: $Root\app.py" -ForegroundColor Green
    exit 0
}

$url = "http://127.0.0.1:$Port"
Write-Host "[FOSSILTRACE] Starting the dashboard at $url" -ForegroundColor Cyan
Write-Host "[FOSSILTRACE] Keep this window open. Press Ctrl+C to stop the application safely." -ForegroundColor Cyan
if (-not $NoBrowser) {
    Start-Job -ScriptBlock { param($u) Start-Sleep -Seconds 4; Start-Process $u } -ArgumentList $url | Out-Null
}
try {
    & $Py -m streamlit run (Join-Path $Root "app.py") --server.address 127.0.0.1 --server.port $Port --server.headless true --browser.gatherUsageStats false
} finally {
    Write-Host ""
    Write-Host "[FOSSILTRACE] Dashboard stopped. Your experiments are saved under the experiments folder." -ForegroundColor Cyan
}
