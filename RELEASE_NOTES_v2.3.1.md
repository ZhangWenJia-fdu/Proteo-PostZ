# ProteoPostZ V2.3.1

This maintenance release retains all analysis modules from [V2.3.0](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.3.0).

## Improvements in V2.3.1

- **Spectronaut** — Choose PG.Quantity (default) or PG.IBAQ for rank-abundance plots and their exported data.
- **MaxQuant** — Identification uses a positive MS/MS count for the matching sample. Quantification still uses LFQ intensity.
- **Physicochemical analysis** — Valid zero counts are distinguished from missing or unparseable transmembrane annotations. Built-in tables now separate Other and Unknown. Custom CSV and TSV tables are checked for duplicate identifiers and invalid values.
- **UniProt annotations** — A Windows launcher and an R script generate annotation tables for additional taxa, with reviewed-only or all-entry selection.

Time-course inference remains available for independent samples only. Repeated-measures designs still support design checks and export only.
