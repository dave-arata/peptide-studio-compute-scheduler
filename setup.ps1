param([switch]$Minimal,[switch]$Cuda,[switch]$Docking,[switch]$Proof)
$ErrorActionPreference = 'Stop'
if ($Minimal -and $Cuda) { throw 'Choose either -Minimal or -Cuda.' }

function Initialize-StudioEnvironment([string]$Directory,[string[]]$Packages) {
    $path = Join-Path $PSScriptRoot $Directory
    $python = Join-Path $path 'Scripts\python.exe'
    if (!(Test-Path -LiteralPath $python)) {
        & py -3.11 -m venv $path
        if ($LASTEXITCODE) { throw "Could not create $Directory with Python 3.11." }
    }
    & $python -m pip install @Packages
    if ($LASTEXITCODE) { throw "Dependency installation failed for $Directory." }
}

$main = @('-r',(Join-Path $PSScriptRoot 'requirements.txt'))
if ($Minimal) { $main = @('psutil>=5.9','paramiko>=3.5','numpy>=2.0') }
if ($Cuda) { $main += 'openmm[cuda12]==8.6.1' }
Initialize-StudioEnvironment '.venv' $main
if ($Docking) {
    Initialize-StudioEnvironment '.dockenv' @('-r',(Join-Path $PSScriptRoot 'requirements-dock.txt'))
    if (!(Test-Path -LiteralPath (Join-Path $PSScriptRoot '.dockenv\Scripts\vina.exe'))) {
        Write-Warning 'For docking searches, install the official Vina executable as .dockenv\Scripts\vina.exe.'
    }
}
& (Join-Path $PSScriptRoot 'build.ps1') -Proof:$Proof
