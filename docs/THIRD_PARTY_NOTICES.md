# Software and third-party notices

ProteoPostZ is an independent personal software project developed and maintained
by Wenjia Zhang. It is freely available for proteomics data analysis. Copyright
© 2026 Wenjia Zhang applies only to original portions for which the developer
holds the rights.

See the [original component licenses](SOFTWARE_LICENSE.md),
[source availability](SOURCE_AVAILABILITY.md).

## Included license materials

- Portable R 4.5.1 includes its `COPYING`, `doc/COPYING`, `doc/COPYRIGHTS`, and
  base/recommended package license files under `portable/R-4.5.1/`.
- Fixed R libraries retain their package `DESCRIPTION` and bundled `LICENSE`,
  `LICENCE`, `COPYING`, `COPYRIGHTS`, and `NOTICE` files where supplied.
  [R_PACKAGE_LICENSE_INVENTORY.tsv](R_PACKAGE_LICENSE_INVENTORY.tsv) records
  installed versions, declared licenses, and source references.
- `dqrng` 0.4.1's [LICENSE.note](licenses/dqrng-0.4.1-LICENSE.note) credits
  Aaron Lun and identifies AGPL-3 for `inst/include/convert_seed.h`. It lists
  the separate terms for PCG and xoshiro headers. `uwot` 0.2.4 uses the seed
  conversion header in its source. The attachment includes both source archives
  and the [AGPLv3 text](licenses/R-standard/AGPL-3).
- `pdftools` 3.9.0 declares MIT for its R package source and the Windows DLL
  contains Poppler 26.01.0. The [Poppler](licenses/poppler-26.01.0/) and
  [poppler-data 0.4.12](licenses/poppler-data-0.4.12/) notices include Adobe
  CMap and Glyph & Cog data terms. The source attachment includes the encoding-data archive and build materials for Windows.
- Front-end and font license texts accompany the package notices in
  [licenses/](licenses/). The [release notice addendum](THIRD_PARTY_NOTICE_ADDENDUM.md)
  records version-specific terms, font attributions, datepicker adaptations,
  and the Rtsne acknowledgement.
- The self-contained .NET runtime carries Microsoft and bundled third-party
  license materials under `docs/licenses/`.
- Microsoft.Web.WebView2 SDK 1.0.4258.31 carries its original BSD license and
  notice under `docs/licenses/`. The SDK and Loader ship with ProteoPostZ.
  Obtain the separately installed [Evergreen Runtime from Microsoft](https://developer.microsoft.com/en-us/microsoft-edge/webview2/).
- Inno Setup 7.1.1 carries its original license under `docs/licenses/` and
  the accompanying LZMA SDK, RemObjects Pascal Script, zlib and bzip2 notices.
  [Inno Setup publisher terms](https://jrsoftware.org/ishelp/index.php?topic=license).
- Offline annotation data are derived from UniProtKB, provided by the UniProt
  Consortium under CC BY 4.0. ProteoPostZ filtered the records by organism and
  review status, standardized sequences to the 20 canonical amino acids, and
  derived length, GRAVY, molecular weight, predicted pI, transmembrane counts
  and a simplified subcellular class. The local
  table build dates were 2026-06-26 for reviewed human (9606) and mouse (10090)
  and 2026-06-28 for C. elegans (6239, including unreviewed entries). The upstream
  UniProtKB release identifiers could not be recovered. See the
  [annotation generator](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/blob/v2.2.1/tools/fetch_reviewed_uniprot_annotations.R) in the V2.2.1 source tree.
  [UniProt data terms](https://www.uniprot.org/help/license) ·
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

For the local Windows installation, the package inventory and third-party
notices are under `docs/` and the original runtime notices under `portable/`.
