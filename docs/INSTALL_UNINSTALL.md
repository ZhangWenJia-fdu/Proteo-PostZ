# Install and uninstall — ProteoPostZ V2.2.1

ProteoPostZ V2.2.1 supports Windows x64 and has been verified on Windows 11. Windows 10 and installation on a fresh Windows environment have not been tested. No separate installation of R, RStudio or the .NET SDK is required.

Before installing, check the WebView2 prerequisite. Setup requires a machine-wide Microsoft WebView2 Evergreen Runtime x64 (version 142.0.3595.80 or later). If the Runtime is missing or too old, [download it from Microsoft](https://developer.microsoft.com/en-us/microsoft-edge/webview2/), install it with administrator permission, and rerun Setup. For offline deployment, download the Evergreen Standalone Installer x64 in advance. A computer with a compatible Runtime can install and run ProteoPostZ offline.

1. Verify the installer against `SHA256SUMS.txt`. In PowerShell, run
   `Get-FileHash .\ProteoPostZ_v2.2.1_windows_x64_setup.exe -Algorithm SHA256`
   and compare the result with the installer entry.
2. Run `ProteoPostZ_v2.2.1_windows_x64_setup.exe`. Administrator permission is
   required for installation. Choose the default Program Files folder or another
   writable installation location.
3. Start ProteoPostZ from its Start menu shortcut as a normal user. The package includes Portable R 4.5.1, fixed R libraries, the Shiny app
   and offline annotation data.
4. The default output folder is `ProteoPostZ\outputs` under Windows Documents. Use Browse to select a new, empty folder for each analysis. An interrupted analysis
   can leave incomplete files; rerun into a new empty directory before interpreting
   or sharing results.
5. Close the application normally before upgrading or uninstalling. Uninstall
   through Windows Installed apps. Product files and shortcuts are removed;
   research outputs, per-user settings/logs, and shared WebView2/R/RStudio are kept.

The installer is unsigned. Verify its hash and source; do not disable Windows
security.
