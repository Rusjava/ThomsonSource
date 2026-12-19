# Creates a Windows MSI installer for TSourceNXE using the JDK's jpackage tool.
# The installer bundles a JRE (via jlink), so end users do not need a JDK.
#
# The installer supports:
#   - choosing the installation folder (--win-dir-chooser),
#   - Start-menu and desktop shortcuts (--win-menu / --win-shortcut),
#   - association of .jar files with the application (--file-associations),
#   - a second application, ShadowFileConverter (--add-launcher).
#
# Version upgrade handling:
#   - TSourceNXE uses a stable Windows upgrade code (--win-upgrade-uuid), so a
#     newer installer automatically detects an older installed TSourceNXE and
#     upgrades it in place.
#   - Before building, the script scans the Windows uninstall registry for any
#     installed TSourceNXE / ShadowFileConverter and reports their versions.
#     An old TSourceNXE installed by the legacy (pre-jpackage) build has no
#     upgrade code and must be uninstalled manually; the script prints a
#     warning in that case.
#
# Prerequisites (build machine only):
#   - A JDK (26 or newer) with jpackage.
#   - WiX Toolset 4.x:
#       dotnet tool install --global wix --version 4.0.5
#     plus the extension packages jpackage requires:
#       wix extension add -g WixToolset.Util.wixext/4.0.5 WixToolset.UI.wixext/4.0.5
#   - A successful `mvn package` first (produces target/ThomsonSource-5.1.jar + target/lib).
#   - ShadowFileConverter built (`mvn package`) in the repo referenced by -SfcRepo.
#
# Usage:
#   .\create-installer.ps1 [-JdkHome <path>] [-SfcRepo <path>]

param(
    [string]$JdkHome = "C:\Program Files\Java\jdk-27.0.1.0.3",
    [string]$SfcRepo = "C:\Java\Projects\ShadowFileConverter"
)

$ErrorActionPreference = "Stop"

$AppName     = "TSourceNXE"
$AppVersion  = "5.1"
$MainJar     = "ThomsonSource-5.1.jar"
$MainClass   = "thomsonsourcegui.Launcher"

$SfcJar      = "ShadowFileConverter-4.1.0.jar"
$SfcLauncher = "ShadowFileConverter"
$SfcProps    = "shadowconverter.properties"

# Stable Windows upgrade codes. Keep these unchanged across releases so that
# Windows Installer recognises a newer build and upgrades the older one.
$UpgradeUuid = "2f8a5c1e-9b4d-4f6e-8a2c-7d3e5f1b9c4a"

$jpackage = Join-Path $JdkHome "bin\jpackage.exe"
$inputDir = Join-Path $PSScriptRoot "target\jpackage-input"
$outDir   = Join-Path $PSScriptRoot "target\installer"
$jarAssoc = Join-Path $PSScriptRoot "jar-association.properties"

if (-not (Test-Path $jpackage)) {
    throw "jpackage not found at $jpackage"
}

# ----------------------------------------------------------------------
# Check for older installed versions (informational; the upgrade is done
# automatically by the MSI upgrade code for jpackage-built versions).
# ----------------------------------------------------------------------
function Get-InstalledVersions([string]$DisplayName) {
    $roots = @(
        "HKLM:\SOFTWARE\Microsoft\Windows\CurrentVersion\Uninstall\*",
        "HKLM:\SOFTWARE\WOW6432Node\Microsoft\Windows\CurrentVersion\Uninstall\*",
        "HKCU:\SOFTWARE\Microsoft\Windows\CurrentVersion\Uninstall\*"
    )
    $found = @()
    foreach ($root in $roots) {
        $found += Get-ItemProperty $root -ErrorAction SilentlyContinue |
            Where-Object { $_.DisplayName -and ($_.DisplayName -like "*$DisplayName*") } |
            ForEach-Object {
                [PSCustomObject]@{
                    Name    = $_.DisplayName
                    Version = $_.DisplayVersion
                }
            }
    }
    return ($found | Sort-Object Name, Version -Unique)
}

$oldTs  = Get-InstalledVersions "TSourceNXE"
$oldSfc = Get-InstalledVersions "ShadowFileConverter"

if ($oldTs.Count -gt 0) {
    Write-Host "Installed TSourceNXE found (will be upgraded if newer than existing):"
    $oldTs | ForEach-Object { Write-Host "  $($_.Name)  version $($_.Version)" }
    Write-Host "  (If it was installed by the legacy pre-jpackage build, uninstall it manually first.)"
} else {
    Write-Host "No existing TSourceNXE installation found."
}

if ($oldSfc.Count -gt 0) {
    Write-Host "Installed ShadowFileConverter found:"
    $oldSfc | ForEach-Object { Write-Host "  $($_.Name)  version $($_.Version)" }
} else {
    Write-Host "No existing ShadowFileConverter installation found."
}

# ----------------------------------------------------------------------
# Stage the application jar and all runtime dependencies into one directory.
# ----------------------------------------------------------------------
if (Test-Path $inputDir) { Remove-Item $inputDir -Recurse -Force }
New-Item -ItemType Directory -Path $inputDir | Out-Null
Copy-Item (Join-Path $PSScriptRoot "target\$MainJar") $inputDir
Copy-Item (Join-Path $PSScriptRoot "target\lib\*.jar") $inputDir

# Also stage the ShadowFileConverter application (as a second launcher).
$sfcJarPath = Join-Path $SfcRepo "target\$SfcJar"
if (-not (Test-Path $sfcJarPath)) {
    throw "ShadowFileConverter jar not found at $sfcJarPath (run `mvn package` there first)"
}
Copy-Item $sfcJarPath $inputDir
Copy-Item (Join-Path $SfcRepo "target\lib\*.jar") $inputDir

if (-not (Test-Path (Join-Path $PSScriptRoot $SfcProps))) {
    throw "Launcher properties file not found: $SfcProps"
}

if (-not (Test-Path $jarAssoc)) {
    throw "File association config not found: $jarAssoc"
}

if (Test-Path $outDir) { Remove-Item $outDir -Recurse -Force }
New-Item -ItemType Directory -Path $outDir | Out-Null

$jpackageArgs = @(
    "--type", "msi",
    "--name", $AppName,
    "--app-version", $AppVersion,
    "--vendor", "Ruslan Feshchenko",
    "--description", "Non-linear Thomson source simulations",
    "--input", $inputDir,
    "--main-jar", $MainJar,
    "--main-class", $MainClass,
    "--add-launcher", "$SfcLauncher=$(Join-Path $PSScriptRoot $SfcProps)",
    "--win-dir-chooser",
    "--win-menu", "--win-menu-group", $AppName,
    "--win-shortcut",
    "--file-associations", $jarAssoc,
    "--license-file", (Join-Path $PSScriptRoot "LICENSE"),
    "--win-upgrade-uuid", $UpgradeUuid,
    "--dest", $outDir
)

Write-Host "Running jpackage..."
& $jpackage @jpackageArgs
if ($LASTEXITCODE -ne 0) {
    throw "jpackage failed with exit code $LASTEXITCODE (see message above)."
}

Write-Host "Done. Output in $outDir"
Get-ChildItem $outDir | Select-Object Name, Length
