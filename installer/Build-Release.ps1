param(
    [Parameter(Mandatory)][string]$InnoCompiler,
    [Parameter(Mandatory)][string]$WorkDirectory,
    [Parameter(Mandatory)][string]$ArtifactDirectory,
    [Parameter(Mandatory)][string]$BaselineInventory,
    [Parameter(Mandatory)][string]$ProxyArchive,
    [string]$RuntimeDirectory,
    [string]$OraBundlesDirectory,
    [string]$SanitizeScriptsDirectory
)
$ErrorActionPreference = 'Stop'
$repoRoot = Split-Path $PSScriptRoot -Parent
if (-not $RuntimeDirectory) { $RuntimeDirectory = Join-Path $repoRoot 'portable' }
$RuntimeDirectory = (Resolve-Path -LiteralPath $RuntimeDirectory).Path
if (-not (Test-Path -LiteralPath (Join-Path $RuntimeDirectory 'R-4.5.1/bin/x64/Rscript.exe') -PathType Leaf) -or
    -not (Test-Path -LiteralPath (Join-Path $RuntimeDirectory 'Rlibs') -PathType Container)) {
    throw 'RuntimeDirectory must contain the frozen R-4.5.1 and Rlibs directories.'
}
$workRoot = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($WorkDirectory)
$artifactRoot = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($ArtifactDirectory)
if ($workRoot.StartsWith($repoRoot + '\', [StringComparison]::OrdinalIgnoreCase) -or
    $artifactRoot.StartsWith($repoRoot + '\', [StringComparison]::OrdinalIgnoreCase)) { throw 'Build products must be outside the repository.' }
if (Test-Path -LiteralPath (Join-Path $artifactRoot 'ProteoPostZ_v2.3.0_windows_x64_setup.exe')) { throw 'ArtifactDirectory already contains a V2.3.0 installer.' }
if (Test-Path -LiteralPath $workRoot) { throw 'WorkDirectory must be new; existing files will not be deleted or reused.' }
$compilerVersion = (& $InnoCompiler --version | Out-String).Trim()
if ($compilerVersion -notmatch '7\.1\.1') { throw 'This build recipe requires Inno Setup 7.1.1.' }
New-Item -ItemType Directory -Path $workRoot,$artifactRoot -Force | Out-Null
$publish = Join-Path $workRoot 'publish'
$stage = Join-Path $workRoot 'stage'
& dotnet publish (Join-Path $repoRoot 'desktop/ProteoPostZ.Desktop/ProteoPostZ.Desktop.csproj') -c Release -r win-x64 --self-contained true -p:PublishSingleFile=false -p:DebugType=None -p:DebugSymbols=false -p:NuGetAudit=false -o $publish
if ($LASTEXITCODE -ne 0) { throw 'Desktop publish failed.' }
$stageArgs = @((Join-Path $PSScriptRoot 'stage_release.py'), '--repo', $repoRoot, '--runtime', $RuntimeDirectory, '--publish', $publish, '--stage', $stage, '--baseline', $BaselineInventory, '--evidence', $workRoot, '--proxy-archive', (Resolve-Path -LiteralPath $ProxyArchive).Path)
if ($OraBundlesDirectory) { $stageArgs += @('--ora-bundles', (Resolve-Path -LiteralPath $OraBundlesDirectory).Path) }
& python @stageArgs
if ($LASTEXITCODE -ne 0) { throw 'Release staging or frozen runtime comparison failed.' }
if ($SanitizeScriptsDirectory) {
    $sanDir = (Resolve-Path -LiteralPath $SanitizeScriptsDirectory).Path
    $rscript = Join-Path $stage 'portable/R-4.5.1/bin/x64/Rscript.exe'
    $sanOrder = @('sanitize-r-help-paths.R', 'sanitize-r-help-db.R', 'sanitize-r-namespace-metadata.R')
    foreach ($s in $sanOrder) {
        $sp = Join-Path $sanDir $s
        if (-not (Test-Path -LiteralPath $sp -PathType Leaf)) { throw "Missing sanitize script: $sp" }
        Write-Host "Running $s on staged portable runtime..."
        & $rscript --vanilla $sp (Join-Path $stage 'portable/Rlibs')
        if ($LASTEXITCODE -ne 0) { throw "Sanitization failed at $s (exit $LASTEXITCODE)" }
    }
}
& $InnoCompiler '/Q' "/DStageDir=$stage" "/DArtifactDir=$artifactRoot" (Join-Path $PSScriptRoot 'ProteoPostZ.iss')
if ($LASTEXITCODE -ne 0) { throw 'Installer compilation failed.' }
$installer = Join-Path $artifactRoot 'ProteoPostZ_v2.3.0_windows_x64_setup.exe'
$stagingInventory = Get-Content -LiteralPath (Join-Path $workRoot 'staging-files.json') -Raw | ConvertFrom-Json
$runtimeFileCount = ($stagingInventory.PSObject.Properties.Name | Where-Object { $_ -like 'portable/*' } | Measure-Object).Count
$stagedFileCount = ($stagingInventory.PSObject.Properties | Measure-Object).Count
[pscustomobject]@{file=[IO.Path]::GetFileName($installer);bytes=(Get-Item $installer).Length;sha256=(Get-FileHash $installer -Algorithm SHA256).Hash;version='2.3.0';portable_runtime_files=$runtimeFileCount;staged_payload_files=$stagedFileCount;portable_excluded_files=@('portable/R-4.5.1/unins000.exe','portable/R-4.5.1/unins000.dat');ora_bundles_included=[bool]$OraBundlesDirectory;sanitized=[bool]$SanitizeScriptsDirectory;sdk=(& dotnet --version);inno=$compilerVersion;webview2_runtime_bundled=$false} | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $artifactRoot 'RELEASE_ARTIFACT_MANIFEST.json') -Encoding utf8
