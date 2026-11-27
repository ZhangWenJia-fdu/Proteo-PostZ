param(
    [Parameter(Mandatory)][string]$InnoCompiler,
    [Parameter(Mandatory)][string]$WorkDirectory,
    [Parameter(Mandatory)][string]$ArtifactDirectory,
    [Parameter(Mandatory)][string]$BaselineInventory,
    [string]$RuntimeDirectory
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
if (Test-Path -LiteralPath (Join-Path $artifactRoot 'ProteoPostZ_v2.2.1_windows_x64_setup.exe')) { throw 'ArtifactDirectory already contains a V2.2.1 installer.' }
if (Test-Path -LiteralPath $workRoot) { throw 'WorkDirectory must be new; existing files will not be deleted or reused.' }
$compilerVersion = (& $InnoCompiler --version | Out-String).Trim()
if ($compilerVersion -notmatch '7\.1\.1') { throw 'This build recipe requires Inno Setup 7.1.1.' }
New-Item -ItemType Directory -Path $workRoot,$artifactRoot -Force | Out-Null
$publish = Join-Path $workRoot 'publish'
$stage = Join-Path $workRoot 'stage'
& dotnet publish (Join-Path $repoRoot 'desktop/ProteoPostZ.Desktop/ProteoPostZ.Desktop.csproj') -c Release -r win-x64 --self-contained true -p:PublishSingleFile=false -p:DebugType=None -p:DebugSymbols=false -p:NuGetAudit=false -o $publish
if ($LASTEXITCODE -ne 0) { throw 'Desktop publish failed.' }
& python (Join-Path $PSScriptRoot 'stage_release.py') --repo $repoRoot --runtime $RuntimeDirectory --publish $publish --stage $stage --baseline $BaselineInventory --evidence $workRoot
if ($LASTEXITCODE -ne 0) { throw 'Release staging or frozen runtime comparison failed.' }
& $InnoCompiler "/DStageDir=$stage" "/DArtifactDir=$artifactRoot" (Join-Path $PSScriptRoot 'ProteoPostZ.iss')
if ($LASTEXITCODE -ne 0) { throw 'Installer compilation failed.' }
$installer = Join-Path $artifactRoot 'ProteoPostZ_v2.2.1_windows_x64_setup.exe'
$runtimeInventory = Get-Content -LiteralPath (Join-Path $workRoot 'runtime-files.json') -Raw | ConvertFrom-Json
$stagingInventory = Get-Content -LiteralPath (Join-Path $workRoot 'staging-files.json') -Raw | ConvertFrom-Json
$runtimeFileCount = ($runtimeInventory.PSObject.Properties | Measure-Object).Count
$stagedFileCount = ($stagingInventory.PSObject.Properties | Measure-Object).Count
[pscustomobject]@{file=[IO.Path]::GetFileName($installer);bytes=(Get-Item $installer).Length;sha256=(Get-FileHash $installer -Algorithm SHA256).Hash;version='2.2.1';portable_runtime_files=$runtimeFileCount;staged_payload_files=$stagedFileCount;portable_excluded_files=@('portable/R-4.5.1/unins000.exe','portable/R-4.5.1/unins000.dat');sdk=(& dotnet --version);inno=$compilerVersion;webview2_runtime_bundled=$false} | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $artifactRoot 'RELEASE_ARTIFACT_MANIFEST.json') -Encoding utf8
