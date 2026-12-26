# Installs SangerScope for the current user without the setup program.
#
# Paste this line into Windows PowerShell and press Enter:
#   irm https://raw.githubusercontent.com/alrafaykhan/SangerScope/master/packaging/windows/install.ps1 | iex
#
# It downloads the portable package (kept in the "program-files" pre-release), unpacks it to
# %LOCALAPPDATA%\Programs\SangerScope and creates Start Menu and desktop shortcuts that start
# SangerScope without a window (it stops by itself after its last browser tab is closed).
# No administrator rights are needed. To remove SangerScope, delete that folder and the shortcuts.
param(
    [string]$ZipPath = "",            # use a package that is already on this computer
    [string]$InstallDir = "$env:LOCALAPPDATA\Programs\SangerScope",
    [switch]$NoShortcuts
)
$ErrorActionPreference = "Stop"
$ProgressPreference = "SilentlyContinue"

if ([Environment]::OSVersion.Version -lt [Version]"10.0.17134") {
    throw "SangerScope needs 64-bit Windows 10 (version 1803 or later) or Windows 11."
}

$temp = $null
if (-not $ZipPath) {
    Write-Host "Looking up the SangerScope package..."
    $release = Invoke-RestMethod "https://api.github.com/repos/alrafaykhan/SangerScope/releases/tags/program-files" -Headers @{ "User-Agent" = "sangerscope-install" }
    $asset = $release.assets | Where-Object { $_.name -like "*-Windows-portable.zip" } | Select-Object -First 1
    if (-not $asset) { $asset = $release.assets | Where-Object { $_.name -like "*-portable.zip" } | Select-Object -First 1 }
    if (-not $asset) { throw "The SangerScope package was not found." }
    $temp = Join-Path $env:TEMP $asset.name
    Write-Host "Downloading $($asset.name) ($([math]::Round($asset.size / 1MB)) MB). This can take a few minutes..."
    Invoke-WebRequest $asset.browser_download_url -OutFile $temp
    $ZipPath = $temp
}

Write-Host "Installing to $InstallDir"
if (Test-Path $InstallDir) {
    # replace the program files of an earlier version; downloaded references live elsewhere and are kept
    # program files of this layout ("files") and of earlier versions (everything at the top)
    foreach ($item in "files", "Start SangerScope.bat", "START HERE.txt", "python", "reference", "references.zip",
                      "SangerScope.bat", "SangerScope (with window).bat", "SangerScope.ico") {
        $path = Join-Path $InstallDir $item
        if (Test-Path $path) { Remove-Item $path -Recurse -Force }
    }
}
New-Item -ItemType Directory -Force $InstallDir | Out-Null
# Unpack into an empty folder first and then move the files into place. (The "overwrite" form of
# ExtractToDirectory exists only in PowerShell 7, not in the Windows PowerShell 5.1 built into Windows.)
Add-Type -AssemblyName System.IO.Compression.FileSystem
$staging = Join-Path $env:TEMP ("SangerScope-install-" + [guid]::NewGuid().ToString("N"))
[System.IO.Compression.ZipFile]::ExtractToDirectory($ZipPath, $staging)
foreach ($item in Get-ChildItem -LiteralPath $staging -Force) {
    $destination = Join-Path $InstallDir $item.Name
    if (Test-Path -LiteralPath $destination) { Remove-Item -LiteralPath $destination -Recurse -Force }
    Move-Item -LiteralPath $item.FullName -Destination $destination
}
Remove-Item -LiteralPath $staging -Recurse -Force
if ($temp) { Remove-Item $temp -Force }

$files = Join-Path $InstallDir "files"
$pythonw = Join-Path $files "python\pythonw.exe"
if (-not (Test-Path $pythonw)) { throw "The package is incomplete: files\python\pythonw.exe is missing." }

if (-not $NoShortcuts) {
    $shell = New-Object -ComObject WScript.Shell
    $targets = @(
        (Join-Path ([Environment]::GetFolderPath("Programs")) "SangerScope.lnk"),
        (Join-Path ([Environment]::GetFolderPath("Desktop")) "SangerScope.lnk")
    )
    foreach ($target in $targets) {
        $shortcut = $shell.CreateShortcut($target)
        # starts without a window; SangerScope stops by itself after its last browser tab is closed
        $shortcut.TargetPath = $pythonw
        $shortcut.Arguments = "-m sangerscope app --exit-when-closed"
        $shortcut.WorkingDirectory = $files
        $shortcut.IconLocation = (Join-Path $files "SangerScope.ico")
        $shortcut.Description = "Sanger sequencing variant analysis"
        $shortcut.Save()
    }
}
Write-Host ""
Write-Host "SangerScope is installed. Start it from the desktop shortcut or the Start Menu."
