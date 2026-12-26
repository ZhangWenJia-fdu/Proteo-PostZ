ora_download_catalog <- function() {
  list(
    go_rat = list(database = "Gene Ontology", species = "Rattus norvegicus", taxid = "10116", release = "2026-08-05",
      namespace = "UniProt accession", doi = "10.5281/zenodo.21844811", license = "CC BY 4.0 (Gene Ontology Consortium)",
      base = "https://release.geneontology.org/2026-08-05/", paths = c(obo = "ontology/go-basic.obo",
        gaf = "annotations/gaf/RAT-uniprot.gaf.gz", gpi = "annotations/gpi/RAT-uniprot.gpi.gz"),
      sha = c("b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc",
        "0a3c412ff9bf1d9431987d9e6e9c22305a3fc01d1022b589e5e9aaf8bafe8fc0",
        "99a5b353349034ffde8c3c19060495d6872bbd5488ae2e1482ad214e636b7df3")),
    reactome_human = list(database = "Reactome", species = "Homo sapiens", taxid = "9606", prefix = "R-HSA-", release = "97",
      namespace = "UniProt accession", license = "CC0 1.0 (Reactome annotation and mapping data)",
      base = "https://reactome.org/download/97/", paths = c(associations = "UniProt2Reactome.txt", names = "ReactomePathways.txt"),
      sha = c("e34fe56a5129d88d8cd67300c279d7e81fa1d3bf86fa0577cf91032c326eaecc",
        "f6d7a2bf89b5bcfe0250a0bc7f51bff94641447911712b8ff129f5b55e52df3a"))
  )
}

ora_fetch_annotation <- function(url, path, sha, max_bytes = 96 * 1024^2, timeout = 60L) {
  official <- unlist(lapply(ora_download_catalog(), function(x) paste0(x$base, x$paths)), use.names = FALSE)
  if (!url %in% official) ora_stop("Resource URL is outside the fixed official download catalog.")
  if (numeric_version(curl::curl_version()$version) < "8.4.0") ora_stop("Download requires a runtime that enforces the file size limit during transfer.")
  transferred <- function() {
    h <- curl::new_handle(followlocation = FALSE, protocols_str = "HTTPS", connecttimeout = 12L,
      timeout = timeout, maxfilesize_large = max_bytes, ssl_verifypeer = TRUE, ssl_verifyhost = 2L,
      httpauth = 0L, netrc = 0L, useragent = "ProteoPostZ resource downloader")
    result <- curl::curl_fetch_disk(url, path, handle = h)
    if (result$status_code %in% c(408L, 429L, 500L, 502L, 503L, 504L)) return(result$status_code)
    if (result$status_code != 200L)
      ora_stop("Official download returned HTTP ", result$status_code, ". Select the offline import option if the resource moved.")
    if (!isTRUE(file.info(path)$size > 0 & file.info(path)$size <= max_bytes))
      ora_stop("Download is empty or exceeds the resource size limit.")
    200L
  }
  for (attempt in seq_len(2L)) {
    status <- tryCatch(transferred(), curl_error = identity)
    if (identical(status, 200L)) break
    if (attempt == 2L) ora_stop("Official download failed: ", if (inherits(status, "error")) conditionMessage(status) else paste("HTTP", status))
  }
  if (!identical(ora_sha256(path), sha)) ora_stop("Official download SHA-256 differs from the validated release file.")
  invisible(path)
}

ora_unzip_annotation <- function(path, out, max_bytes = 384 * 1024^2) {
  input <- gzfile(path, "rb")
  on.exit(close(input), add = TRUE)
  output <- file(out, "wb")
  on.exit(close(output), add = TRUE)
  bytes <- 0
  repeat {
    block <- readBin(input, "raw", n = 1024^2)
    if (!length(block)) break
    bytes <- bytes + length(block)
    if (bytes > max_bytes) ora_stop("Decompressed annotation exceeds the size limit.")
    writeBin(block, output)
  }
  if (!bytes) ora_stop("Decompressed annotation is empty.")
}

ora_identity_mapping <- function(entities, cfg) {
  data.frame(Accession = entities, EntityID = entities, TaxonomyID = cfg$taxid, Namespace = cfg$namespace)
}

ora_build_reactome <- function(files, cfg) {
  read <- function(role, columns) data.table::fread(files[[role]], sep = "\t", header = FALSE,
    quote = "", col.names = columns, colClasses = "character", na.strings = NULL, showProgress = FALSE)
  assoc <- read("associations", c("EntityID", "TermID", "URL", "Title", "Evidence", "Species"))
  names <- read("names", c("TermID", "TermName", "Species"))
  assoc <- assoc[Species == cfg$species]
  names <- names[Species == cfg$species]
  if (!nrow(assoc) || !all(startsWith(assoc$TermID, cfg$prefix)) || !all(assoc$TermID %in% names$TermID) ||
      !all(grepl("^[A-Z0-9]+(-[0-9]+)?$", assoc$EntityID)) || !all(assoc$Evidence %in% c("IEA", "TAS")))
    ora_stop("Reactome pathway, evidence or species validation failed.")
  a <- unique(as.data.frame(assoc)[, c("TermID", "EntityID")])
  n <- unique(as.data.frame(names)[names$TermID %in% a$TermID, c("TermID", "TermName")])
  list(associations = a, names = n, mapping = ora_identity_mapping(sort(unique(a$EntityID)), cfg),
    AnnotationBasis = "Human direct-species pathway mapping", EvidencePolicy = paste("Evidence codes:", paste(sort(unique(assoc$Evidence)), collapse = ", ")),
    HierarchyPolicy = "Pathways as supplied in UniProt2Reactome; no added ancestor propagation",
    MappingPolicy = "Exact UniProt accession; no inferred isoform collapsing")
}

# 沿用 Stage 7B 的 OBO 有效节点、替代 ID 和同本体祖先闭包规则。
ora_go_ontology <- function(path) {
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  version <- sub("^data-version: ", "", grep("^data-version: ", lines, value = TRUE))
  starts <- grepl("^\\[[A-Za-z]+\\]$", lines)
  kinds <- lines[starts]
  stanza <- cumsum(starts)
  n <- length(kinds)
  extract <- function(prefix) {
    take <- startsWith(lines, prefix) & stanza %in% which(kinds == "[Term]")
    list(index = stanza[take], value = substring(lines[take], nchar(prefix) + 1L))
  }
  one_field <- function(prefix) {
    field <- extract(prefix)
    if (anyDuplicated(field$index)) ora_stop("Duplicate OBO term field: ", prefix)
    values <- character(n)
    values[field$index] <- field$value
    values
  }
  ids <- one_field("id: ")
  ns <- one_field("namespace: ")
  titles <- one_field("name: ")
  active <- kinds == "[Term]" & one_field("is_obsolete: ") != "true"
  if (length(version) != 1L || !any(active) || anyDuplicated(ids[kinds == "[Term]"]) || any(!grepl("^GO:[0-9]{7}$", ids[active])))
    ora_stop("Invalid GO ontology header or term IDs.")
  go_names <- setNames(titles[active], ids[active])
  go_ns <- setNames(ns[active], ids[active])
  alt <- extract("alt_id: ")
  keep <- active[alt$index]
  alternate <- setNames(ids[alt$index[keep]], sub(" .*", "", alt$value[keep]))
  if (anyDuplicated(names(alternate)) || any(names(alternate) %in% names(go_ns))) ora_stop("Conflicting GO alternate IDs.")
  isa <- extract("is_a: ")
  parts <- extract("relationship: part_of ")
  child <- ids[c(isa$index, parts$index)]
  parent <- sub(" .*", "", c(isa$value, parts$value))
  same <- child %in% names(go_ns) & parent %in% names(go_ns) & go_ns[child] == go_ns[parent]
  parents <- split(parent[same], child[same])
  path_cache <- new.env(hash = TRUE, parent = emptyenv())
  ancestors <- function(id, route = character()) {
    cached <- path_cache[[id]]
    if (!is.null(cached)) return(cached)
    if (id %in% route) ora_stop("Cycle in the GO is_a/part_of graph.")
    all <- unique(c(id, unlist(lapply(parents[[id]], ancestors, route = c(route, id)), use.names = FALSE)))
    path_cache[[id]] <- all
    all
  }
  list(version = version, names = go_names, namespace = go_ns, alternate = alternate, ancestors = ancestors)
}

ora_build_go <- function(files, cfg, aspect) {
  obo <- ora_go_ontology(files[["obo"]])
  local_table <- function(role, columns, format, select) {
    out <- paste0(files[[role]], ".txt")
    ora_unzip_annotation(files[[role]], out)
    header <- readLines(out, n = 8L, encoding = "UTF-8", warn = FALSE)
    body <- which(!startsWith(header, "!"))[1L]
    if (is.na(body) || !identical(header[[1L]], format) ||
        (role == "gaf" && !any(grepl(paste0("/", obo$version, "/"), grep("^!go-version: ", header, value = TRUE), fixed = TRUE))))
      ora_stop("GO annotation format or ontology version is incompatible.")
    x <- data.table::fread(out, skip = body - 1L, sep = "\t", quote = "", header = FALSE, select = select,
      colClasses = "character", col.names = columns, na.strings = NULL, showProgress = FALSE)
    if (!nrow(x)) ora_stop("GO annotation table is empty.")
    x
  }
  aspect_code <- c(BP = "P", MF = "F", CC = "C")[[aspect]]
  aspect_ns <- c(BP = "biological_process", MF = "molecular_function", CC = "cellular_component")[[aspect]]
  gaf <- local_table("gaf", c("DB", "EntityID", "Qualifier", "TermID", "Evidence", "Aspect", "Type", "Taxon"),
    "!gaf-version: 2.2", c(1L, 2L, 4L, 5L, 7L, 9L, 12L, 13L))
  gaf <- gaf[DB == "UniProtKB" & Type == "protein" & sub("\\|.*$", "", Taxon) == paste0("taxon:", cfg$taxid) &
    !grepl("(^|\\|)NOT(\\||$)", Qualifier) & nzchar(Evidence) & Evidence != "ND" & Aspect == aspect_code]
  gaf$TermID <- ifelse(gaf$TermID %in% names(obo$names), gaf$TermID, unname(obo$alternate[gaf$TermID]))
  gaf <- gaf[!is.na(TermID) & obo$namespace[TermID] == aspect_ns]
  if (!nrow(gaf) || !all(grepl("^[A-Z0-9]+$", gaf$EntityID))) ora_stop("GO has no valid annotations for the chosen organism and aspect, or accession format is invalid.")
  direct <- unique(as.data.frame(gaf)[, c("TermID", "EntityID")])
  ancestors <- setNames(lapply(unique(direct$TermID), obo$ancestors), unique(direct$TermID))[direct$TermID]
  a <- unique(data.table::data.table(TermID = unlist(ancestors, use.names = FALSE), EntityID = rep(direct$EntityID, lengths(ancestors))))
  data.table::setorderv(a, c("TermID", "EntityID"))
  terms <- unique(a$TermID)
  entities <- sort(unique(a$EntityID), method = "radix")
  gpi <- local_table("gpi", c("Product", "Taxon", "Parent"), "!gpi-version: 2.0", c(1L, 6L, 8L))
  if (!any(gpi$Taxon == paste0("NCBITaxon:", cfg$taxid))) ora_stop("GPI taxonomy differs from the selected species.")
  iso <- gpi[Taxon == paste0("NCBITaxon:", cfg$taxid) & grepl("^UniProtKB:[A-Z0-9]+-[0-9]+$", Product) &
    grepl("^UniProtKB:[A-Z0-9]+$", Parent)]
  iso$Accession <- sub("^UniProtKB:", "", iso$Product)
  iso$EntityID <- sub("^UniProtKB:", "", iso$Parent)
  iso <- unique(iso[EntityID %in% entities, c("Accession", "EntityID")])
  if (anyDuplicated(iso$Accession)) ora_stop("Conflicting GPI isoform parent mapping.")
  map <- ora_identity_mapping(c(entities, iso$Accession), cfg)
  map$EntityID <- c(entities, iso$EntityID)
  list(associations = a, names = data.frame(TermID = terms, TermName = unname(obo$names[terms])), mapping = map,
    Aspect = aspect, DOI = cfg$doi, OntologyVersion = obo$version,
    EvidencePolicy = paste("UniProtKB proteins; NOT and ND excluded; retained codes:", paste(sort(unique(gaf$Evidence)), collapse = ", ")),
    HierarchyPolicy = "Active GO terms, same-namespace is_a and part_of only; active alt_id resolved",
    MappingPolicy = "Canonical UniProt accessions plus explicit same-species GPI isoform-parent mappings")
}

ora_build_download <- function(staging, key, aspect, progress) {
  cfg <- ora_download_catalog()[[key]]
  if (is.null(cfg) || (key == "go_rat" && !aspect %in% c("BP", "MF", "CC"))) ora_stop("Select a supported species, release and aspect.")
  if (!isTRUE(ps::ps_disk_usage(staging)$available[[1L]] >= 2 * 1024^3)) ora_stop("Resource preparation requires 2 GiB of available workspace.")
  raw <- file.path(staging, ".downloads")
  if (!dir.create(raw)) ora_stop("Cannot reserve a download workspace.")
  urls <- paste0(cfg$base, cfg$paths)
  files <- setNames(file.path(raw, basename(cfg$paths)), names(cfg$paths))
  for (i in seq_along(files)) {
    progress(10 + 15 * (i - 1), "download", paste("Downloading", basename(files[[i]])))
    ora_fetch_annotation(urls[[i]], files[[i]], cfg$sha[[i]])
  }
  progress(58, "parse", "Preparing and validating the local annotation tables.")
  result <- if (key == "go_rat") ora_build_go(files, cfg, aspect) else ora_build_reactome(files, cfg)
  roles <- c(associations = "term2gene.tsv", names = "term2name.tsv", mapping = "mapping.tsv")
  paths <- setNames(file.path(staging, roles), names(roles))
  for (role in names(roles)) data.table::fwrite(result[[role]], paths[[role]], sep = "\t", quote = TRUE, eol = "\n")
  id <- if (key == "go_rat") paste("go", cfg$release, cfg$taxid, tolower(aspect), sep = "-") else "reactome-v97-9606-protein"
  m <- c(list(SchemaVersion = "1.0", ResourceID = id, Database = cfg$database, Release = cfg$release,
    Species = cfg$species, TaxonomyID = cfg$taxid, Namespace = cfg$namespace, Source = paste(urls, collapse = "; "),
    SourceFiles = unname(Map(function(url, sha) list(URL = url, SHA256 = sha), urls, cfg$sha)), AcquiredOn = format(Sys.Date()),
    License = cfg$license, Citation = paste(cfg$database, cfg$release, cfg$doi %||% ""),
    AssociationSemantics = "positive_as_supplied", SHA256 = as.list(vapply(paths, ora_sha256, ""))),
    result[setdiff(names(result), names(roles))])
  jsonlite::write_json(m, file.path(staging, "manifest.json"), auto_unbox = TRUE, pretty = TRUE)
  if (unlink(raw, recursive = TRUE, expand = FALSE) != 0) ora_stop("Cannot remove task-specific raw staging files.")
  progress(90, "validate", "Checking the local ORA resource before publishing.")
  read_ora_bundle_dir(staging)$manifest$ManifestSHA256
}
