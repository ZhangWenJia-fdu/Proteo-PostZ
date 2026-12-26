# ProteoPostZ V2.3.0 source availability

The [V2.3.0 release](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.3.0) provides access to the Windows package, source materials and checksums. For ordinary use, download the Windows release ZIP.

## Application source

The [versioned source tree](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/tree/v2.3.0) contains the R/Shiny application, Windows desktop host, dependency checks, installation scripts and tests. GitHub's source archives provide a snapshot of the tagged files. See the [software licenses](SOFTWARE_LICENSE.md) and [dependency guide](../DEPENDENCIES_v2.3.0.md).

## Third-party source and build materials

Use [ProteoPostZ_v2.3.0_third-party-source.zip](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/download/v2.3.0/ProteoPostZ_v2.3.0_third-party-source.zip) for corresponding third-party sources, notices, Windows build and relinking materials. Match component names and versions against the [R package inventory](R_PACKAGE_LICENSE_INVENTORY.tsv) and [third-party notices](THIRD_PARTY_NOTICES.md). The fuzzy C-means dependencies include e1071 1.7-17 and proxy 0.4-29.

## Build source supplement

[ProteoPostZ_v2.3.0_build-source-supplement.zip](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/download/v2.3.0/ProteoPostZ_v2.3.0_build-source-supplement.zip) supplies the scripts and execution instructions for using relative paths in generated R help references, installed help databases and namespace metadata. The scripts operate on a separate copy of the Windows distribution tree before installer compilation. Keep the original dependency files unchanged.

Verify each downloaded archive against its own entry in [SHA256SUMS.txt](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/download/v2.3.0/SHA256SUMS.txt). Neither source attachment is needed to run the installed application.

## Annotation data

See [data sources and attribution](THIRD_PARTY_NOTICES.md) for the supplied protein annotations and enrichment bundles. Resource manifests record the release and identifier namespace. Additional resources obtained by users remain subject to the terms of their providers.
