# Creates a Windows MSI installer for TSourceXG using the JDK's jpackage tool.
# The installer bundles a JRE (via jlink), so end users do not need a JDK.
#
# The installer supports:
#   - choosing the installation folder (--win-dir-chooser),
#   - Start-menu and desktop shortcuts (--win-menu / --win-shortcut),
#   - association of .jar files with the application (--file-associations),
#   - a second application, ShadowFileConverter (--add-launcher).
#
# Prerequisites (build machine only):
#   - A JDK (26 or newer) with jpackage.
#   - WiX Toolset 4.x:
#       dotnet tool install --global wix --version 4.0.5
#     plus the extension packages jpackage requires:
#       wix extension add -g WixToolset.Util.wixext/4.0.5 WixToolset.UI.wixext/4.0.5
#   - A successful `mvnw package` first (produces target/ThomsonSource-3.3.1.jar + target/lib).
#   - ShadowFileConverter built (`mvnw package`) in the repo referenced by -SfcRepo.
#
# Usage:
#   .\create-installer.ps1 [-JdkHome <path>] [-SfcRepo <path>]

param(
    [string]$JdkHome = "C:\Program Files\Java\jdk-27.0.1.0.3",
    [string]$SfcRepo = "C:\Java\Projects\ShadowFileConverter"
)

$ErrorActionPreference = "Stop"

$AppName     = "TSourceXG"
$AppVersion  = "3.3.1"
$MainJar     = "ThomsonSource-3.3.1.jar"
$MainClass   = "thomsonsourceGUI.Launcher"

$SfcJar      = "ShadowFileConverter-4.1.1.jar"
$SfcLauncher = "ShadowFileConverter"
$SfcProps    = "shadowconverter.properties"

# Stable Windows upgrade code. Keep this unchanged across releases so that
# Windows Installer recognises a newer build and upgrades the older one.
$UpgradeUuid = "a1b2c3d4-e5f6-7890-1234-567890abcdef"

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

$oldTs  = Get-InstalledVersions "TSourceXG"
$oldSfc = Get-InstalledVersions "ShadowFileConverter"

if ($oldTs.Count -gt 0) {
    Write-Host "Installed TSourceXG found (will be upgraded if newer than existing):"
    $oldTs | ForEach-Object { Write-Host "  $($_.Name)  version $($_.Version)" }
    Write-Host "  (If it was installed by the legacy pre-jpackage build, uninstall it manually first.)"
} else {
    Write-Host "No existing TSourceXG installation found."
}

if ($oldSfc.Count -gt 0) {
    Write-Host "Installed ShadowFileConverter found:"
    $oldSfc | ForEach-Object { Write-Host "  $($_.Name)  version $($_.Version)" }
} else {
    Write-Host "No existing ShadowFileConverter installation found."
}

# Stage the application jar and all runtime dependencies into one directory.
if (Test-Path $inputDir) { Remove-Item $inputDir -Recurse -Force }
New-Item -ItemType Directory -Path $inputDir | Out-Null
Copy-Item (Join-Path $PSScriptRoot "target\$MainJar") $inputDir
Copy-Item (Join-Path $PSScriptRoot "target\lib\*.jar") $inputDir

# Also stage the ShadowFileConverter application (as a second launcher).
$sfcJarPath = Join-Path $SfcRepo "target\$SfcJar"
if (-not (Test-Path $sfcJarPath)) {
    throw "ShadowFileConverter jar not found at $sfcJarPath (run `mvnw package` there first)"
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
    "--description", "Thomson source simulations",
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

Write-Host "Done. Output in $outDir"
Get-ChildItem $outDir | Select-Object Name, Length
