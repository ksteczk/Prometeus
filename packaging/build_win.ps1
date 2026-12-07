$ErrorActionPreference = "Stop"

$RepoRoot = (Resolve-Path (Join-Path $PSScriptRoot "..")).Path
$PyInstaller = "C:\tmp\Prometeus\.venv-win\Scripts\pyinstaller.exe"
$WorkDir = "C:\tmp\Prometeus\build"
$StageDist = "C:\tmp\Prometeus\dist_stage"
$LocalDist = "C:\tmp\Prometeus\dist"
$RepoDist = Join-Path $RepoRoot "dist-win"

if (-not (Test-Path $PyInstaller)) {
    throw "Windows venv pyinstaller not found at $PyInstaller"
}

New-Item -ItemType Directory -Force -Path $WorkDir | Out-Null
New-Item -ItemType Directory -Force -Path $StageDist | Out-Null
New-Item -ItemType Directory -Force -Path $LocalDist | Out-Null
New-Item -ItemType Directory -Force -Path $RepoDist | Out-Null

& $PyInstaller `
    --noconfirm `
    --clean `
    --workpath $WorkDir `
    --distpath $StageDist `
    (Join-Path $PSScriptRoot "prometeus.spec")

if ($LASTEXITCODE -ne 0) {
    throw "PyInstaller build failed with exit code $LASTEXITCODE"
}

$StagedExe = Join-Path $StageDist "Prometeus.exe"
Write-Host "Built staged: $StagedExe"

foreach ($DestDir in @($LocalDist, $RepoDist)) {
    $DestExe = Join-Path $DestDir "Prometeus.exe"
    try {
        Copy-Item -Force $StagedExe $DestExe
        Write-Host "Copied: $DestExe"
    } catch {
        Write-Warning "Could not overwrite $DestExe (file may be in use). New build is ready at: $StagedExe"
    }
}
