# ProteoPostZ Windows desktop shell

This project hosts the existing R/Shiny app in a Windows Forms window with Microsoft WebView2. The R analysis engine, app UI, bundled Portable R 4.5.1, and `portable/Rlibs` remain the source of the application behavior.

## Build and run on Windows

Requirements for building are the x64 .NET 10 SDK and the pinned `Microsoft.Web.WebView2` NuGet package. `global.json` selects SDK 10.0.404 or a newer .NET 10 feature band (`latestFeature`) and excludes prerelease SDKs. The project targets `net10.0-windows`; `Microsoft.Web.WebView2` is pinned to 1.0.4258.31.

The release build uses .NET SDK 10.0.404 (x64) and .NET Desktop Runtime 10.0.15. The application requires Evergreen WebView2 Runtime 142.0.3595.80 or later. The SDK and desktop runtime are installed machine-wide for development. The application publish below is self-contained and includes its .NET runtime; end users do not need the .NET SDK or .NET Desktop Runtime.

Check an existing PC with:

```powershell
.\desktop\Check-DevEnvironment.ps1 -RequireNuGetCache
```

On a new Windows development PC, restore the toolchain with:

```powershell
.\desktop\Restore-DevEnvironment.ps1 -InstallSdk -RestoreNuGet
```

The restore script uses the official `Microsoft.DotNet.SDK.10` winget package and the project PackageReference. Neither the SDK nor the machine-wide NuGet cache belongs in this Git repository. It does not install or update R packages.

For development launch, place the frozen runtime described in
[the installer build instructions](../installer/README.md) in the checkout's
ignored `portable/` directory. From the source root:

```powershell
dotnet publish desktop/ProteoPostZ.Desktop/ProteoPostZ.Desktop.csproj `
  -c Release -r win-x64 --self-contained true `
  -p:PublishSingleFile=false `
  -o desktop/publish
```

Run `desktop/publish/ProteoPostZ.exe` while it remains under the repository tree. The assembly name produces matching EXE, DLL, deps.json and runtimeconfig.json; do not rename the EXE alone. Keep the complete publish directory together. The installed layout puts it under `<install>/desktop/`, with app/, portable/ and startup scripts in the install root. See [installer/README.md](../installer/README.md) for the audited release build.

The application does not fall back to system R. It uses `portable/R-4.5.1/bin/x64/Rscript.exe` and `portable/Rlibs`. On first run, after an application/runtime change, or when its per-user record is missing or invalid, it runs the complete dependency check without `--install-missing`. A fast follow-up check validates the saved manifest, app identity, runtime metadata and package metadata; any mismatch falls back to the complete check. This metadata check does not hash every Portable R/Rlibs binary. To force a complete diagnostic, run `ProteoPostZ.exe --diagnose-dependencies`. The app then starts Shiny on a dynamically reserved `127.0.0.1` port. WebView2 navigates only to that same loopback address and port after the app verifies ownership and HTTP readiness.

## Process ownership and diagnostics

- A per-user Windows mutex prevents a second desktop instance.
- Before accepting the local service as ready, the app verifies that the selected loopback port is held by the PID of the R process it launched, then makes an HTTP GET and validates the HTML response. Port-open by itself is not accepted.
- Closing the window waits for startup work to settle, then terminates only this desktop instance's R child process tree and verifies listener release. It does not enumerate or kill other R sessions.
- Startup timing JSONL, R stdout/stderr, and dependency-check output are written under `%LOCALAPPDATA%\ProteoPostZ\logs`.
- WebView2 user data is written under `%LOCALAPPDATA%\ProteoPostZ\WebView2`.
- Startup telemetry uses one in-process `Stopwatch` and records EXE entry, first window display, dependency-cache validation or complete dependency-check boundaries, both Portable R starts, Shiny HTTP readiness, WebView navigation, and Shiny's connected frontend state. OS file-cache state is recorded as uncontrolled; each run's log is self-contained.

## Offline deployment

Setup requires a machine-wide Microsoft WebView2 Evergreen Runtime x64 (version 142.0.3595.80 or later). If the Runtime is missing or too old, [download it from Microsoft](https://developer.microsoft.com/en-us/microsoft-edge/webview2/), install it with administrator permission, and rerun Setup. For offline deployment, download the Evergreen Standalone Installer x64 in advance. A computer with a compatible Runtime can install and run ProteoPostZ offline. See installer/README.md for the build instructions.

The self-contained `win-x64` publish fixes RuntimeFrameworkVersion to 10.0.15. Native Browse and Documents output defaults are implemented. User logs, WebView2 profile and dependency cache remain outside the install directory. Installation requires administrator permission; the EXE uses asInvoker and the setup completion launch uses runasoriginaluser.

For later offline developer recovery, archive the official .NET 10 SDK x64 installer and a SHA-256 manifest outside the public repository. Also mirror the complete NuGet dependency graph for the pinned WebView2 PackageReference into a versioned local package feed, including transitive packages and licenses; validate `dotnet restore --source <offline-feed> --ignore-failed-sources`.

The environment check and restore scripts derive the repository root from their own location. Run them from any checkout location. Generated `bin`, `obj`, publish files, the installed SDK and the NuGet global package cache are excluded from Git.
