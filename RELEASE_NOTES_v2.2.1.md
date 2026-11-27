# ProteoPostZ V2.2.1 Release Notes

## Windows desktop application

ProteoPostZ V2.2.1 is the native Windows desktop edition of V2.2.0, retaining all scientific analysis functions, data processing procedures, and statistical methods. V2.2.0 first introduced the V2.2 workflows through a local browser-based Shiny interface. V2.2.1 provides a native Windows Forms window with WebView2 and an offline installer for Windows x64. The package includes a
self-contained .NET runtime, Portable R 4.5.1, the fixed R libraries, Shiny
application, offline annotation data and dependency checks.

## Desktop and reliability updates

- Native file and folder Browse, including creation/selection of a new output folder.
- Documents-based default output directory.
- Faster repeated startup through dependency-check caching.
- Single-instance service management, normal shutdown and an exit confirmation
  (default No) during analysis.
- Cleanup of the R/Shiny process owned by this application instance.
- Bounded startup waits and clearer handling of critical dependency/resource errors.

## Scientific workflows

The V2.2 series introduced Protein Explorer, Differential Analysis 2.0 with limma and proDA, and Multi-contrast summaries alongside the existing V2.1 workflows. The scientific workflows, thresholds and R package set carry forward into V2.2.1.

## Installation and use

Setup requires a machine-wide Microsoft WebView2 Evergreen Runtime x64 (version 142.0.3595.80 or later). If the Runtime is missing or too old, [download it from Microsoft](https://developer.microsoft.com/en-us/microsoft-edge/webview2/), install it with administrator permission, and rerun Setup. For offline deployment, download the Evergreen Standalone Installer x64 in advance. A computer with a compatible Runtime can install and run ProteoPostZ offline.

ProteoPostZ V2.2.1 supports Windows x64 and has been verified on Windows 11. Windows 10 and installation on a fresh Windows environment have not been tested. No separate installation of R, RStudio or the .NET SDK is required.

Use a new, empty output directory for each analysis. An interrupted analysis can
leave incomplete files; reusing an old directory can mix results from different
runs. After an interruption, choose a new empty directory and rerun.

## Licenses and source code

ProteoPostZ is an independent personal software project developed and maintained
by Wenjia Zhang. The original R/Shiny code uses GPL-3.0-or-later and the
independent original C# host uses MIT. See the [license texts](docs/SOFTWARE_LICENSE.md),
[third-party notices](docs/THIRD_PARTY_NOTICES.md), and
[source availability](docs/SOURCE_AVAILABILITY.md).

The installer is unsigned. Windows may display an unknown publisher or SmartScreen
warning. Verify the file hash and source; do not disable Windows protection.
