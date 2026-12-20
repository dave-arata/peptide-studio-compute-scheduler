param([switch]$Open)
$ErrorActionPreference='Stop'
$name='Peptide Studio Compute Scheduler'
$exe=(Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "bin\$name.exe")).Path
$sourceRoot = $PSScriptRoot
foreach ($file in 'studio_bridge.py','studio_queue.py','.venv\Scripts\python.exe') {
    if (!(Test-Path -LiteralPath (Join-Path $sourceRoot $file))) { throw "Missing $file" }
}
$shell=New-Object -ComObject WScript.Shell
foreach ($specialFolder in 'Desktop','Programs') {
    $shortcutPath = Join-Path ([Environment]::GetFolderPath($specialFolder)) "$name.lnk"
    $shortcut = $shell.CreateShortcut($shortcutPath)
    if ((Test-Path -LiteralPath $shortcutPath) -and ($shortcut.TargetPath -ne $exe)) {
        throw "An existing shortcut already points to another program at $shortcutPath."
    }
    $shortcut.TargetPath=$exe
    $shortcut.WorkingDirectory=Split-Path -Parent $exe
    $shortcut.IconLocation="$exe,0"
    $shortcut.Description='Manage molecular simulation and analysis tasks.'
    $shortcut.WindowStyle=1
    $shortcut.Save()
    if (($shell.CreateShortcut($shortcutPath)).TargetPath -ne $exe) {throw "Shortcut verification failed"}
    Write-Output $shortcutPath
    if ($specialFolder -eq 'Desktop') { $desktopLink=$shortcutPath }
}
if ($Open) {Start-Process -FilePath $desktopLink -WindowStyle Normal}
