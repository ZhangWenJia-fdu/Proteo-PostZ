# 资源缓存以 manifest 内容寻址。ORA 统计仍由 enrichment_ora.R 执行。
ora_cache_root <- function() {
  base <- Sys.getenv("LOCALAPPDATA", unset = "")
  if (!nzchar(base)) return(tools::R_user_dir("ProteoPostZ", "data"))
  file.path(base, "ProteoPostZ", "enrichment-resources")
}

ora_cache_path <- function(root, key) {
  if (length(key) != 1L || is.na(key) || !grepl("^[a-f0-9]{64}$", key)) ora_stop("Invalid cache entry.")
  path <- file.path(root, key)
  if (dir.exists(path)) {
    parent <- as.character(fs::path_real(root))
    real <- as.character(fs::path_real(path))
    if (!identical(real, file.path(parent, key))) ora_stop("The cache entry resolves outside its expected directory.")
  }
  path
}

ora_cache_read <- function(root, key) {
  path <- ora_cache_path(root, key)
  if (!dir.exists(path)) ora_stop("Cached resource is missing. Import or download it again.")
  if (fs::is_link(path) || any(fs::is_link(list.files(path, full.names = TRUE, all.files = TRUE, no.. = TRUE))))
    ora_stop("Linked files are unsupported in the managed resource cache.")
  manifest <- file.path(path, "manifest.json")
  if (!file.exists(manifest) || !identical(ora_sha256(manifest), key)) ora_stop("Cached resource manifest is missing or damaged.")
  read_ora_bundle_dir(path)
}

ora_cache_inventory <- function(root) {
  keys <- basename(list.dirs(root, full.names = TRUE, recursive = FALSE))
  keys <- keys[grepl("^[a-f0-9]{64}$", keys)]
  fields <- c("ResourceID", "Database", "Release", "Species", "TaxonomyID", "Namespace")
  empty <- as.list(setNames(rep("", length(fields)), fields))
  rows <- lapply(keys, function(key) {
    path <- file.path(root, key, "manifest.json")
    info <- file.info(path)
    m <- tryCatch({
      if (isTRUE(info$size > 0 && info$size <= 1024^2) && identical(ora_sha256(path), key)) jsonlite::read_json(path)
    }, error = function(e) NULL)
    values <- empty
    for (field in fields) if (is.character(m[[field]]) && length(m[[field]]) == 1L) values[[field]] <- m[[field]]
    as.data.frame(c(list(SHA256 = key, Status = if (is.null(m)) "Damaged manifest" else "Select Verify to check files"), values))
  })
  if (length(rows)) do.call(rbind, rows) else as.data.frame(c(list(SHA256 = "", Status = ""), empty))[FALSE, ]
}

ora_cache_stage <- function(root) {
  if (!dir.exists(root)) dir.create(root, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(root)) ora_stop("Cannot create the per-user resource cache.")
  path <- tempfile(".partial-resource-", tmpdir = root)
  if (!dir.create(path)) ora_stop("Cannot reserve resource staging.")
  path
}

ora_cache_publish <- function(root, staging, key) {
  dest <- ora_cache_path(root, key)
  if (!dir.exists(dest) && suppressWarnings(file.rename(staging, dest))) return(key)
  if (!dir.exists(dest)) ora_stop("Cannot publish the validated resource to the local cache.")
  ora_cache_read(root, key)
  key
}

ora_stage_local <- function(staging, zip_path = NULL, manifest_path = NULL, paths = NULL, filenames = NULL) {
  if (!is.null(zip_path)) {
    resolved <- ora_extract_bundle_zip(zip_path, staging)
  } else {
    bases <- c(associations = "term2gene", names = "term2name", mapping = "mapping")
    ext <- tolower(tools::file_ext(filenames))
    if (any(!ext %in% c("tsv", "csv", "gmt")) || any(ext == "gmt" & names(paths) != "associations"))
      ora_stop("Use CSV/TSV, or GMT for TERM2GENE.")
    sizes <- file.info(c(manifest_path, paths))$size
    if (any(!is.finite(sizes) | sizes <= 0) || sizes[[1L]] > 1024^2 || any(sizes > 192 * 1024^2) || sum(sizes) > 256 * 1024^2)
      ora_stop("Local resource files are missing, empty or exceed the safety limit.")
    dest <- c(file.path(staging, "manifest.json"), file.path(staging, paste(bases[names(paths)], ext, sep = ".")))
    if (!all(file.copy(c(manifest_path, paths), dest))) ora_stop("Cannot stage all resource files.")
    resolved <- ora_resolve_bundle_roles(dest)
  }
  read_ora_resource(resolved$manifest_path, resolved$role_paths)$manifest$ManifestSHA256
}

ora_cache_remove <- function(root, key) {
  path <- ora_cache_path(root, key)
  if (!dir.exists(path)) ora_stop("The selected cached resource is missing.")
  entries <- list.files(path, full.names = TRUE, all.files = TRUE, no.. = TRUE)
  if (fs::is_link(path) || any(fs::is_link(entries)) || any(dir.exists(entries)))
    ora_stop("Unexpected directory or link in the cached resource. Review it in File Explorer.")
  retired <- tempfile(".removed-resource-", tmpdir = root)
  if (!file.rename(path, retired)) ora_stop("Cannot remove the selected cached resource.")
  if (unlink(retired, recursive = TRUE, force = FALSE, expand = FALSE) != 0)
    ora_stop("The resource left the catalog. Windows could not remove all its retired files.")
  invisible(TRUE)
}

ora_resource_templates <- function() {
  files <- list("term2gene.tsv" = "TermID\tEntityID", "term2name.tsv" = "TermID\tTermName",
    "mapping.tsv" = "Accession\tEntityID\tTaxonomyID\tNamespace", "term2gene.gmt" = "TERM_ID\tDescription\tENTITY_ID",
    "example-term2gene.csv" = c("TermID,EntityID", "synthetic:001,geneA", "synthetic:001,geneB", "synthetic:002,geneC"),
    "example-term2name.tsv" = c("TermID\tTermName", "synthetic:001\tExample pathway", "synthetic:002\tSecond example"),
    "example-mapping.tsv" = c("Accession\tEntityID\tTaxonomyID\tNamespace", "SYN_A\tgeneA\t9606\tExample gene ID",
      "SYN_B\tgeneB\t9606\tExample gene ID", "SYN_C\tgeneC\t9606\tExample gene ID"),
    "example-term2gene.gmt" = c("synthetic:001\tExample pathway\tgeneA\tgeneB", "synthetic:002\tSecond example\tgeneC"))
  text <- lapply(files, function(lines) paste0(paste(lines, collapse = "\n"), "\n"))
  example_manifest <- function(associations, names = NULL) {
    roles <- c(associations = associations, if (!is.null(names)) c(names = names), mapping = "example-mapping.tsv")
    hashes <- lapply(text[roles], digest::digest, algo = "sha256", serialize = FALSE)
    names(hashes) <- names(roles)
    paste0(jsonlite::toJSON(list(SchemaVersion = "1.0", ResourceID = paste0("synthetic-example-", tools::file_ext(associations)),
      Database = "Synthetic pathways", Release = "1", Species = "Synthetic example", TaxonomyID = "9606",
      Namespace = "Example gene ID", Source = "ProteoPostZ synthetic example", AcquiredOn = "2026-12-19",
      EvidencePolicy = "Positive synthetic associations", HierarchyPolicy = "No propagation", License = "CC0-1.0",
      Citation = "ProteoPostZ example", AssociationSemantics = "positive_as_supplied", SHA256 = hashes), auto_unbox = TRUE, pretty = TRUE), "\n")
  }
  c(text, list("example-csv-manifest.json" = example_manifest("example-term2gene.csv", "example-term2name.tsv"),
    "example-gmt-manifest.json" = example_manifest("example-term2gene.gmt")))
}
