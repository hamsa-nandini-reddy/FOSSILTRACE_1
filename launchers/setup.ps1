# FOSSILTRACE Windows setup launcher (PowerShell).
# Creates .venv (if missing), installs pinned dependencies, checks the environment.
# Parameters:
#   -CheckOnly   only run environment diagnostics (no installation)
#   -NoPause     do not wait for a key press at the end (for automation)
param(
    [switch]$CheckOnly,
    [switch]$NoPause
)
$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent $PSScriptRoot
Set-Location $Root
$Venv = Join-Path $Root ".venv"
$Py = Join-Path $Venv "Scripts\python.exe"

function Write-Step([string]$msg) { Write-Host "[FOSSILTRACE setup] $msg" -ForegroundColor Cyan }
function Write-Ok([string]$msg)   { Write-Host "  OK  $msg" -ForegroundColor Green }
function Write-Warn2([string]$msg){ Write-Host "  !!  $msg" -ForegroundColor Yellow }

Write-Step "Project root: $Root"

# 1. Locate a system Python 3.11+ (py launcher, python, or python3)
$sysPy = $null
$candidates = @()
if (Get-Command py -ErrorAction SilentlyContinue) { $candidates += ,@("py", "-3") }
if (Get-Command python -ErrorAction SilentlyContinue) { $candidates += ,@("python") }
if (Get-Command python3 -ErrorAction SilentlyContinue) { $candidates += ,@("python3") }
foreach ($c in $candidates) {
    try {
        $exe = $c[0]; $pre = @(); if ($c.Count -gt 1) { $pre = $c[1..($c.Length-1)] }
        $ver = & $exe @pre --version 2>&1
        if ($LASTEXITCODE -eq 0 -and $ver -match "Python 3\.(\d+)") {
            if ([int]$Matches[1] -ge 11) { $sysPy = $exe; $sysPre = $pre; break }
        }
    } catch { }
}
if (-not $sysPy -and -not (Test-Path $Py)) {
    Write-Host "Python 3.11 or newer was not found." -ForegroundColor Red
    Write-Host "Install it from https://www.python.org/downloads/windows/ (tick 'Add python.exe to PATH') and run this launcher again."
    if (-not $NoPause) { Read-Host "Press Enter to close" | Out-Null }
    exit 1
}

# 2. Create the virtual environment if needed
if (Test-Path $Py) {
    Write-Ok "Virtual environment already exists: $Venv"
} elseif ($CheckOnly) {
    Write-Warn2 "Virtual environment missing: $Venv (run setup without -CheckOnly)"
} else {
    Write-Step "Creating virtual environment .venv"
    $venvArgs = @()
    if ($sysPy -eq "py") { $venvArgs += @("-3") }
    $venvArgs += @("-m", "venv", $Venv)
    & $sysPy @venvArgs
    if ($LASTEXITCODE -ne 0 -or -not (Test-Path $Py)) {
        Write-Host "Could not create the virtual environment. Check that Python 3.11+ with venv is installed." -ForegroundColor Red
        if (-not $NoPause) { Read-Host "Press Enter to close" | Out-Null }
        exit 1
    }
    Write-Ok "Created $Venv"
}

# 3. Install pinned dependencies
if (-not $CheckOnly) {
    if (-not (Test-Path (Join-Path $Root "requirements.txt"))) {
        Write-Host "requirements.txt is missing from the project root." -ForegroundColor Red
        if (-not $NoPause) { Read-Host "Press Enter to close" | Out-Null }
        exit 1
    }
    Write-Step "Installing pinned dependencies from requirements.txt (this can take a few minutes)"
    & $Py -m pip install --upgrade pip --quiet
    & $Py -m pip install -r (Join-Path $Root "requirements.txt")
    if ($LASTEXITCODE -ne 0) {
        Write-Host "Dependency installation failed. See the pip messages above. Common causes: no internet access, or a proxy that blocks PyPI." -ForegroundColor Red
        if (-not $NoPause) { Read-Host "Press Enter to close" | Out-Null }
        exit 1
    }
    Write-Ok "Dependencies installed"
}

# 4. Diagnostics: import core packages and check bundled data / results
if (Test-Path $Py) {
    Write-Step "Running environment diagnostics"
    $diag = @'
import importlib, sys
pkgs = ["numpy", "pandas", "scipy", "matplotlib", "streamlit", "reportlab", "PIL"]
missing = []
for p in pkgs:
    try:
        m = importlib.import_module(p)
        print(f"  OK  {p} {getattr(m, '__version__', '')}")
    except Exception as exc:
        missing.append(p)
        print(f"  !!  {p} unavailable: {type(exc).__name__}: {exc}")
import pathlib, json
root = pathlib.Path.cwd()
print(f"  OK  Python {sys.version.split()[0]}")
for label, rel in [("built-in dataset", "data/builtin/dataset.json"), ("built-in results", "results/builtin/summary.json"), ("benchmark results", "results/benchmark/benchmark_summary.json"), ("simulation results", "results/simulation/summary.json")]:
    p = root / rel
    print(("  OK  " if p.exists() else "  !!  ") + f"{label}: {'present' if p.exists() else 'not run yet'}")
for opt in ["Bio", "pyhmmer"]:
    try:
        m = importlib.import_module(opt)
        print(f"  OK  optional {opt} {getattr(m, '__version__', '')} available")
    except Exception as exc:
        print(f"  --  optional {opt} not usable on this host ({type(exc).__name__}); the built-in engines are used instead")
sys.exit(1 if missing else 0)
'@
    $diag | & $Py -
    $diagCode = $LASTEXITCODE
    if ($diagCode -eq 0) { Write-Ok "Core environment is ready" } else { Write-Warn2 "Some required packages are missing. Run setup again without -CheckOnly." }
} else {
    $diagCode = 0
}

Write-Step "Setup finished. Start the application with run_fossiltrace.bat"
if (-not $NoPause) { Read-Host "Press Enter to close" | Out-Null }
exit $diagCode
