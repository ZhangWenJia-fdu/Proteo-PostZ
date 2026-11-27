# ProteoPostZ V2.2.1 dependencies and build inputs

## Frozen Windows x64 runtime

The release build uses R 4.5.1 x64 (UCRT, R SVN 88306) and the complete
installed R package library inherited from V2.2.0. The
[package inventory](docs/R_PACKAGE_LICENSE_INVENTORY.tsv) records each
installed package's version, declared source, Windows build metadata and license.
The [payload inventory](release-manifests/portable-r-4.5.1-v2.2.0-sha256.csv)
pins every runtime file. The Git checkout contains the inventories and the
application source. The fixed binary runtime is a separate build input.

To obtain that input, extract the `portable/` directory from a verified copy
of the published V2.2.0 Windows ZIP or from a verified V2.2.1 installation. The V2.2.0 asset is named
`ProteoPostZ_v2.2.0_windows_x86_release.zip` on GitHub. Its Portable R is
64-bit and the ZIP SHA256 is
`690b9568805eeed494876e42e16fa4f2e51d324ee019a000edf21c9581f74c7b`.
Use the extracted `portable/` directly, with `R-4.5.1/` and `Rlibs/` as
its immediate children. The V2.2.1 staging build checks 36,365 runtime files, omits the two V2.2.0 R
uninstaller files, and adds attribution comments to five bootstrap-datepicker
files. It accepts either the original files or their exact V2.2.1 equivalents. [V2.2.0 Windows asset](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/download/v2.2.0/ProteoPostZ_v2.2.0_windows_x86_release.zip).

For development, place the extracted directory at `./portable` or pass it
separately to the installer build. The [lockfile](renv.lock) records a development
dependency snapshot. A library restored from upstream CRAN and Bioconductor
packages can differ in its Windows build and native inputs. Check the fixed
package inventory and the binary hashes when reproducing the installer.

## Windows host and installer

| Input | Release build selection | Source |
| --- | --- | --- |
| .NET SDK x64 | 10.0.404, the SDK used for the release build | [Microsoft .NET 10](https://dotnet.microsoft.com/download/dotnet/10.0) |
| .NET self-contained runtime | 10.0.15, win-x64, including Windows Desktop | [Microsoft .NET archive](https://dotnet.microsoft.com/download/dotnet/10.0) |
| WebView2 SDK and loader | 1.0.4258.31 | [NuGet package](https://www.nuget.org/packages/Microsoft.Web.WebView2/1.0.4258.31) |
| WebView2 Evergreen Runtime x64 | Machine-wide, at least 142.0.3595.80, installed separately | [Microsoft Evergreen downloads](https://developer.microsoft.com/en-us/microsoft-edge/webview2/) |
| Inno Setup x64 | 7.1.1 | [Upstream release](https://github.com/jrsoftware/issrc/releases/tag/is-7_1_1) |
| Python | 3.13.2 was used for the standard-library staging script | [Python 3.13.2](https://www.python.org/downloads/release/python-3132/) |

Use `dotnet --version` from the checkout to confirm 10.0.404 when matching
the release build. The repository's `global.json` permits roll-forward for
development. See the [host instructions](desktop/README.md) for restoring
the pinned NuGet package and the [installer instructions](installer/README.md)
for the verified release staging and build command.

## Launch and test from source

From the checkout root with the frozen runtime placed at `./portable`:

```powershell
$rscript = './portable/R-4.5.1/bin/x64/Rscript.exe'
& $rscript --vanilla ./run_app_headless.R
```

Open `http://127.0.0.1:3840/` and stop the foreground R process when done.
See the [scientific tests](tests/README.md) for fixed-library invocation and
synthetic fixtures and the [desktop tests](tests/desktop/README.md) for the
isolated Windows fixture.

## Annotation tables

`tools/fetch_reviewed_uniprot_annotations.R` takes the taxonomy ID, output
CSV path and a logical reviewed-only flag. The following commands create
separate output files using the current UniProt REST response:

```powershell
$env:R_LIBS_USER = (Resolve-Path './portable/Rlibs').Path
& $rscript --vanilla ./tools/fetch_reviewed_uniprot_annotations.R 9606 ./outputs/uniprot_human.csv TRUE
& $rscript --vanilla ./tools/fetch_reviewed_uniprot_annotations.R 10090 ./outputs/uniprot_mouse.csv TRUE
& $rscript --vanilla ./tools/fetch_reviewed_uniprot_annotations.R 6239 ./outputs/uniprot_celegans.csv FALSE
```

The generator uses `data.table`, `httr` and `Peptides` from the package
inventory and needs network access to UniProt. The three distributed tables
are the fixed V2.2.1 data. A fresh query uses a newer upstream snapshot.
See the [attribution and transformation details](docs/THIRD_PARTY_NOTICES.md).
