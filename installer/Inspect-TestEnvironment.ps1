param([string]$OutputFile = (Join-Path (Get-Location) 'ProteoPostZ-test-environment.json'))
$ErrorActionPreference = 'Stop'
# Read-only environment inspection; never installs/removes runtimes or changes network settings.
$os = Get-ItemProperty 'HKLM:\SOFTWARE\Microsoft\Windows NT\CurrentVersion'
$machineRuntime = Get-ItemProperty 'HKLM:\SOFTWARE\WOW6432Node\Microsoft\EdgeUpdate\Clients\{F3017226-FE2A-4295-8BDF-00C3A9A7E4C5}' -ErrorAction SilentlyContinue
$userRuntime = Get-ItemProperty 'HKCU:\SOFTWARE\Microsoft\EdgeUpdate\Clients\{F3017226-FE2A-4295-8BDF-00C3A9A7E4C5}' -ErrorAction SilentlyContinue
$runtimePath = if ($machineRuntime.pv) { Join-Path ${env:ProgramFiles(x86)} ('Microsoft\EdgeWebView\Application\' + $machineRuntime.pv + '\msedgewebview2.exe') } else { $null }
$state = [ordered]@{
    utc = [DateTime]::UtcNow.ToString('o')
    windowsProductName = $os.ProductName
    windowsDisplayVersion = $os.DisplayVersion
    windowsBuild = "$($os.CurrentBuild).$($os.UBR)"
    osArchitecture = [Runtime.InteropServices.RuntimeInformation]::OSArchitecture.ToString()
    windowsSystemAnsiCodePage = [int](Get-ItemPropertyValue 'HKLM:\SYSTEM\CurrentControlSet\Control\Nls\CodePage' -Name ACP)
    webview2Machine = $machineRuntime.pv
    webview2User = $userRuntime.pv
    webview2MachineBinaryPresent = [bool]($runtimePath -and (Test-Path -LiteralPath $runtimePath))
    ROnPath = [bool](Get-Command R.exe -ErrorAction SilentlyContinue)
    RscriptOnPath = [bool](Get-Command Rscript.exe -ErrorAction SilentlyContinue)
    RStudioOnPath = [bool](Get-Command rstudio.exe -ErrorAction SilentlyContinue)
    dotnetOnPath = [bool](Get-Command dotnet.exe -ErrorAction SilentlyContinue)
    dotnetSdkVersions = if (Get-Command dotnet.exe -ErrorAction SilentlyContinue) { @(& dotnet.exe --list-sdks 2>&1 | ForEach-Object { "$_" }) } else { @() }
    priorProteoPostZUserState = Test-Path (Join-Path $env:LOCALAPPDATA 'ProteoPostZ')
    priorProteoPostZDefaultInstall = Test-Path (Join-Path $env:ProgramFiles 'ProteoPostZ')
    networkDisconnected = 'MANUAL CONFIRMATION REQUIRED; this script does not change network settings'
    interpretation = 'PATH absence does not prove software is absent; inspect Installed apps as well. Do not remove existing shared components to manufacture a clean test.'
}
$state | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath $OutputFile -Encoding utf8
Write-Output (Get-Content -LiteralPath $OutputFile -Raw)
