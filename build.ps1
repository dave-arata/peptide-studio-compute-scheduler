param([switch]$Proof,[switch]$Staging,[switch]$CampaignProof)
$ErrorActionPreference = 'Stop'
$fx = Join-Path $env:WINDIR 'Microsoft.NET\Framework64\v4.0.30319'
$bin = Join-Path $PSScriptRoot 'bin'
if ($Staging) { $bin = Join-Path $PSScriptRoot 'preview' }
New-Item -ItemType Directory -Force -Path $bin | Out-Null
$exe = Join-Path $bin 'Peptide Studio Compute Scheduler.exe'
$flags = @('/nologo','/target:winexe','/platform:x64','/optimize+','/codepage:65001',"/out:$exe","/win32icon:$PSScriptRoot\peptide.ico","/resource:$PSScriptRoot\Scheduler.xaml,Scheduler.xaml")
foreach ($lib in 'System','System.Core','System.Xaml','System.Web.Extensions','System.Windows.Forms','WPF\WindowsBase','WPF\PresentationCore','WPF\PresentationFramework') {
    $flags += "/reference:$fx\$lib.dll"
}
& "$fx\csc.exe" @flags "$PSScriptRoot\Scheduler.cs" "$PSScriptRoot\Queue.cs" "$PSScriptRoot\Campaigns.cs" "$PSScriptRoot\TaskForm.cs" "$PSScriptRoot\Settings.cs"
if ($LASTEXITCODE) { throw "Build failed." }
if ($Proof) {
    $probe=Start-Process -FilePath $exe -ArgumentList '--proof' -WorkingDirectory $bin -WindowStyle Hidden -PassThru -Wait
    if ($probe.ExitCode) {
        Get-Content -LiteralPath (Join-Path $PSScriptRoot 'scheduler.log') -Tail 30
        throw "Render test failed."
    }
}
# This proof uses synthetic data. It can run without Python or a working queue.
if ($CampaignProof) {
    $probe=Start-Process -FilePath $exe -ArgumentList '--proof-campaigns' -WorkingDirectory $bin -WindowStyle Hidden -PassThru -Wait
    if ($probe.ExitCode) { throw "Campaign render and interaction test failed. See scheduler.log." }
}
Get-Item $exe | Select-Object FullName,Length,LastWriteTime
