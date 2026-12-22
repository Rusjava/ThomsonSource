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
#   - A successful `mvn package` first (produces target/ThomsonSource-5.3.1.jar + target/lib).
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
$AppVersion  = "5.3.1"
$MainJar     = "ThomsonSource-5.3.1.jar"
$MainClass   = "thomsonsourcegui.Launcher"

$SfcJar      = "ShadowFileConverter-4.1.1.jar"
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
# Locate a usable WiX Toolset and expose it to jpackage (which needs WiX
# to build .msi packages). jpackage finds WiX 3.x automatically; for WiX 4
# (a .NET global tool) it must be on PATH or pointed to by the WIX variable.
# ----------------------------------------------------------------------
function Get-WixToolset {
    # WiX 3.x (standalone, no .NET required). Check both 64- and 32-bit
    # Program Files (the WiX 3.14 installer defaults to the latter).
    $wix3 = Get-ChildItem "$env:ProgramFiles\WiX Toolset v3.*\bin\candle.exe",
                          "${env:ProgramFiles(x86)}\WiX Toolset v3.*\bin\candle.exe" -ErrorAction SilentlyContinue |
        Select-Object -First 1 -ExpandProperty FullName
    if ($wix3) { return @{ Path = $wix3; Kind = "WiX 3.x" } }

    # WiX 4 via the WIX environment variable.
    if ($env:WIX) {
        $p = Join-Path $env:WIX "wix.exe"
        if (Test-Path $p) { return @{ Path = $p; Kind = "WiX 4 (WIX var)" } }
    }

    # WiX 4 on PATH.
    $onPath = Get-Command wix.exe -ErrorAction SilentlyContinue
    if ($onPath) { return @{ Path = $onPath.Source; Kind = "WiX 4 (PATH)" } }

    # WiX 4 installed as a .NET global tool.
    $dotnetWix = Join-Path $env:USERPROFILE ".dotnet\tools\wix.exe"
    if (Test-Path $dotnetWix) { return @{ Path = $dotnetWix; Kind = "WiX 4 (.NET tool)" } }

    return $null
}

$wix = Get-WixToolset
if (-not $wix) {
    throw @"
No usable WiX Toolset installation found (required by jpackage to build .msi).
Install WiX Toolset v3.14 (standalone) from:
  https://github.com/wixtoolset/wix3/releases
or WiX 4 via:
  dotnet tool install --global wix --version 4.0.5
  wix extension add -g WixToolset.Util.wixext/4.0.5 WixToolset.UI.wixext/4.0.5
"@
}

# Point jpackage at WiX. jpackage locates WiX 3.x via candle.exe/light.exe on
# PATH, and WiX 4 via the WIX variable / wix.exe on PATH.
if ($wix.Kind -eq "WiX 3.x") {
    $wixBin = Split-Path $wix.Path -Parent
    if (($env:PATH -split ';') -notcontains $wixBin) {
        $env:PATH = "$wixBin;$env:PATH"
    }
} elseif ($wix.Kind -eq "WiX 4 (.NET tool)") {
    $env:WIX = Split-Path $wix.Path -Parent
    # A .NET global tool needs the .NET runtime to run; fail early if missing.
    & $wix.Path --version *> $null
    if ($LASTEXITCODE -ne 0) {
        throw "WiX 4 was found at $($wix.Path) but it cannot run (the .NET runtime it needs is missing). Install the .NET 9 runtime, or install standalone WiX 3.14."
    }
}

Write-Host "Using $($wix.Kind) at $($wix.Path)"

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
