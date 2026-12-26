param(
    [switch]$RequireNuGetCache
)

$ErrorActionPreference = 'Stop'
$repoRoot = Split-Path -Parent $PSScriptRoot
$projectFile = Join-Path $PSScriptRoot 'ProteoPostZ.Desktop\ProteoPostZ.Desktop.csproj'
$globalJsonPath = Join-Path $repoRoot 'global.json'
$issues = [System.Collections.Generic.List[string]]::new()

if (-not [Environment]::Is64BitOperatingSystem) { $issues.Add('A 64-bit Windows operating system is required.') }
if (-not [Environment]::Is64BitProcess) { $issues.Add('Run this script from 64-bit PowerShell.') }
if (-not (Test-Path -LiteralPath $globalJsonPath)) { $issues.Add('global.json is missing from the repository root.') }
if (-not (Test-Path -LiteralPath $projectFile)) { $issues.Add('The desktop project file is missing.') }
if (-not (Test-Path -LiteralPath (Join-Path $repoRoot 'portable\R-4.5.1\bin\x64\Rscript.exe'))) {
    $issues.Add('The bundled Portable R 4.5.1 x64 executable is missing.')
}

$dotnetCommand = Get-Command dotnet.exe -ErrorAction SilentlyContinue
if (-not $dotnetCommand) {
    $issues.Add('The .NET SDK is not installed or dotnet.exe is not on PATH. Install the x64 .NET 10 SDK.')
} else {
    Push-Location $repoRoot
    try {
        $sdkOutput = (& dotnet --version 2>&1 | Out-String).Trim()
        if ($LASTEXITCODE -ne 0 -or $sdkOutput -notmatch '^10\.') {
            $issues.Add("global.json could not resolve a .NET 10 SDK (reported: $sdkOutput).")
        }
    } finally { Pop-Location }
}

$packageVersion = '1.0.4258.31'
$nugetRootOutput = if ($dotnetCommand) { (& dotnet nuget locals global-packages --list 2>$null | Out-String).Trim() } else { '' }
$nugetRoot = if ($nugetRootOutput -match 'global-packages: (.+)$') { $Matches[1].Trim() } else { Join-Path $env:USERPROFILE '.nuget\packages' }
$webViewPackage = Join-Path $nugetRoot "microsoft.web.webview2\$packageVersion"
if ($RequireNuGetCache -and -not (Test-Path -LiteralPath $webViewPackage)) {
    $issues.Add("Microsoft.Web.WebView2 $packageVersion is not restored in the NuGet global package cache. Run the restore script with -RestoreNuGet.")
}

$runtimeFound = $false
foreach ($registryRoot in @(
    'HKLM:\SOFTWARE\Microsoft\EdgeUpdate\Clients',
    'HKLM:\SOFTWARE\WOW6432Node\Microsoft\EdgeUpdate\Clients'
)) {
    if (Test-Path $registryRoot) {
        foreach ($client in Get-ChildItem $registryRoot -ErrorAction SilentlyContinue) {
            $value = Get-ItemProperty $client.PSPath -ErrorAction SilentlyContinue
            if ($value.DisplayName -eq 'Microsoft Edge WebView2 Runtime' -and $value.pv) { $runtimeFound = $true }
        }
    }
}
$runtimeExe = Join-Path ${env:ProgramFiles(x86)} 'Microsoft\EdgeWebView\Application'
if (-not $runtimeFound -and (Test-Path -LiteralPath $runtimeExe)) {
    $runtimeFound = [bool](Get-ChildItem -LiteralPath $runtimeExe -Filter 'msedgewebview2.exe' -File -Recurse -ErrorAction SilentlyContinue | Select-Object -First 1)
}
if (-not $runtimeFound) { $issues.Add('The Microsoft Edge WebView2 Runtime was not found in its standard registration or installation location.') }

if ($issues.Count -gt 0) {
    Write-Host 'ProteoPostZ desktop development environment: INCOMPLETE' -ForegroundColor Red
    $issues | ForEach-Object { Write-Host "- $_" }
    exit 1
}

Write-Host 'ProteoPostZ desktop development environment: READY' -ForegroundColor Green
Write-Host "Repository: $repoRoot"
Write-Host "Resolved .NET SDK: $sdkOutput"
Write-Host "NuGet package cache: $webViewPackage"
Write-Host 'WebView2 Runtime: registered'
