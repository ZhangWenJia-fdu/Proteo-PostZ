param(
    [switch]$InstallSdk,
    [switch]$RestoreNuGet
)

$ErrorActionPreference = 'Stop'
$repoRoot = Split-Path -Parent $PSScriptRoot
$projectFile = Join-Path $PSScriptRoot 'ProteoPostZ.Desktop\ProteoPostZ.Desktop.csproj'

if (-not [Environment]::Is64BitOperatingSystem -or -not [Environment]::Is64BitProcess) {
    throw 'Use 64-bit Windows and 64-bit PowerShell for the ProteoPostZ desktop toolchain.'
}

Push-Location $repoRoot
try {
    $resolvedSdk = $null
    if (Get-Command dotnet.exe -ErrorAction SilentlyContinue) {
        $resolvedSdk = (& dotnet --version 2>$null | Out-String).Trim()
    }
    if ($resolvedSdk -notmatch '^10\.') {
        if (-not $InstallSdk) {
            throw 'The repository requires the .NET 10 SDK. Re-run with -InstallSdk to install it using the official Microsoft.DotNet.SDK.10 winget package.'
        }
        if (-not (Get-Command winget.exe -ErrorAction SilentlyContinue)) {
            throw 'winget.exe is not available. Install the x64 .NET 10 SDK from the official Microsoft .NET download page, then rerun this script.'
        }
        & winget install --id Microsoft.DotNet.SDK.10 --exact --source winget --accept-source-agreements --accept-package-agreements
        if ($LASTEXITCODE -ne 0) { throw "winget failed with exit code $LASTEXITCODE." }
        $resolvedSdk = (& dotnet --version 2>$null | Out-String).Trim()
        if ($resolvedSdk -notmatch '^10\.') { throw "A .NET 10 SDK was not resolved after installation (reported: $resolvedSdk). Restart PowerShell if PATH has not refreshed." }
    }

    if ($RestoreNuGet) {
        & dotnet restore $projectFile
        if ($LASTEXITCODE -ne 0) { throw "NuGet restore failed with exit code $LASTEXITCODE." }
    }

    Write-Host "Resolved SDK: $resolvedSdk"
    if (-not $RestoreNuGet) { Write-Host 'NuGet restore was not requested. Add -RestoreNuGet to restore the pinned package graph.' }
} finally { Pop-Location }

& (Join-Path $PSScriptRoot 'Check-DevEnvironment.ps1') -RequireNuGetCache:$RestoreNuGet
