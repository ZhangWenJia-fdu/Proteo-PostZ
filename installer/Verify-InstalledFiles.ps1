param(
    [Parameter(Mandatory)][string]$InstallDirectory,
    [Parameter(Mandatory)][string]$ManifestFile,
    [string]$OutputFile = (Join-Path (Get-Location) 'ProteoPostZ-installed-file-check.json')
)
$ErrorActionPreference = 'Stop'
$installRoot = [IO.Path]::GetFullPath($InstallDirectory).TrimEnd('\')
$manifest = Get-Content -LiteralPath $ManifestFile -Raw | ConvertFrom-Json
$differences = @()
$count = 0
foreach ($property in $manifest.PSObject.Properties) {
    $relative = $property.Name.Replace('/', '\')
    $file = [IO.Path]::GetFullPath((Join-Path $installRoot $relative))
    if (-not $file.StartsWith($installRoot + '\', [StringComparison]::OrdinalIgnoreCase)) { throw 'Manifest path escapes the installed directory.' }
    $count++
    if (-not (Test-Path -LiteralPath $file -PathType Leaf)) {
        $differences += [pscustomobject]@{path=$relative;reason='missing'}
    } elseif ((Get-FileHash -LiteralPath $file -Algorithm SHA256).Hash -ne $property.Value.sha256) {
        $differences += [pscustomobject]@{path=$relative;reason='SHA256 mismatch'}
    }
}
[pscustomobject]@{utc=[DateTime]::UtcNow.ToString('o');checkedFiles=$count;differences=$differences;scope='Only expected installed payload files; uninstaller metadata and unrelated user files are not removed or compared.'} |
    ConvertTo-Json -Depth 5 | Set-Content -LiteralPath $OutputFile -Encoding utf8
Write-Output (Get-Content -LiteralPath $OutputFile -Raw)
if ($differences.Count) { exit 1 }
