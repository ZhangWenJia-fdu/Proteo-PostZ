# ProteoPostZ V2.3.0 dependencies

## Running the Windows application

The Windows x64 distribution includes the analysis environment. Start the installed application from the Start menu. Installing a separate copy of R, RStudio, Python or the .NET SDK is unnecessary for routine analysis.

| Component | Version or requirement | How it is supplied |
| --- | --- | --- |
| Windows | Native x64 | User environment |
| Microsoft WebView2 Evergreen Runtime | x64, machine-wide, 142.0.3595.80 or later | [Install separately if needed](https://developer.microsoft.com/en-us/microsoft-edge/webview2/) |
| .NET Windows Desktop runtime | 10.0.15, win-x64 | Self-contained desktop application |
| Microsoft.Web.WebView2 SDK and loader | 1.0.4258.31 | Desktop host |
| Portable R | 4.5.1 x64 | Windows package |
| R libraries | Fixed versions for this release | [Package inventory](docs/R_PACKAGE_LICENSE_INVENTORY.tsv) |

Use the bundled library as a unit. Changing packages can affect statistical results, graphics or startup checks. See [installation and recovery](docs/INSTALL_UNINSTALL.md).

## Analysis components

- **Time-course** uses limma for independent-sample inference and `e1071::cmeans()` for fuzzy C-means. The Windows environment uses e1071 1.7-17 and proxy 0.4-29. The analysis requires no separate clustering package installation.
- **Differential Analysis 2.0** offers limma and proDA. Review the input-scale and missing-value requirements in the [user guide](docs/README_ProteoPostZ_v2.3.0_English.txt) before switching engines.
- **Machine learning** uses randomForest and glmnet. Save the version, seed, sample ordering, class labels and settings with model results.
- **Offline annotations** include local UniProtKB-derived protein properties and Gene Ontology and Reactome bundles. An internet connection is needed for optional online downloads. A locally saved resource can be imported on an offline computer.

## Source and build reference

The project uses .NET SDK 10.0.404, the pinned WebView2 SDK, Inno Setup 7.1.1 x64, Python 3 and Git for the Windows build workflow. The repository lockfile records R dependencies. A package restored from source may differ from the precompiled Windows library. Check the matching release inventory, including proxy, when comparing environments.

[Source availability](docs/SOURCE_AVAILABILITY.md) · [Third-party notices](docs/THIRD_PARTY_NOTICES.md) · [Software licenses](docs/SOFTWARE_LICENSE.md)
