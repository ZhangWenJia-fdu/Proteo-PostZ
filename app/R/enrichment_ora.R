ora_stop <- function(...) stop(..., call. = FALSE)

ora_sha256 <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)

ora_keys <- function(x, label, empty = FALSE, duplicates = FALSE) {
  if (!is.character(x) || (!empty && !length(x)) || anyNA(x) ||
      any(!nzchar(x) | trimws(x) != x) || (!duplicates && anyDuplicated(x))) {
    ora_stop(label, " must contain exact, nonblank", if (!duplicates) ", unique", " text IDs.")
  }
  invisible(x)
}

ora_columns <- function(x, fields, label, empty = FALSE) {
  if (!is.data.frame(x) || anyDuplicated(names(x)) || !all(fields %in% names(x)) ||
      (!empty && !nrow(x))) ora_stop(label, " requires columns ", paste(fields, collapse = ", "), ".")
  for (field in fields) ora_keys(x[[field]], paste(label, field), empty, duplicates = TRUE)
  invisible(x)
}

ora_read_table <- function(path, original_name = basename(path)) {
  ext <- tolower(tools::file_ext(original_name))
  if (!ext %in% c("tsv", "csv")) ora_stop("Use a UTF-8 CSV or TSV with a header.")
  input <- file(path, open = "rb")
  on.exit(close(input), add = TRUE)
  if (!identical(readBin(input, "raw", n = 3L), as.raw(c(239, 187, 191)))) seek(input, where = 0)
  lines <- readLines(input, encoding = "UTF-8")
  if (!length(lines) || anyNA(iconv(lines, from = "UTF-8", to = "UTF-8", sub = NA)))
    ora_stop("The file is empty or has invalid UTF-8 text.")
  contents <- textConnection(lines, encoding = "UTF-8")
  on.exit(close(contents), add = TRUE)
  utils::read.table(contents, header = TRUE, sep = if (ext == "csv") "," else "\t",
                    quote = "\"", comment.char = "", colClasses = "character", fill = FALSE,
                    na.strings = NULL, check.names = FALSE, encoding = "UTF-8", row.names = NULL)
}

ora_read_gmt <- function(path) {
  lines <- strsplit(readLines(path, encoding = "UTF-8"), "\t", fixed = TRUE)
  if (!length(lines) || any(lengths(lines) < 3L)) ora_stop("Each GMT row requires term, description, and at least one entity.")
  ids <- vapply(lines, "[[", "", 1L)
  ora_keys(ids, "GMT term IDs")
  names <- vapply(lines, "[[", "", 2L)
  names[!nzchar(names) | tolower(names) == "na" | grepl("^https?://", names)] <-
    ids[!nzchar(names) | tolower(names) == "na" | grepl("^https?://", names)]
  list(associations = data.frame(TermID = rep(ids, lengths(lines) - 2L),
                                EntityID = unlist(lapply(lines, tail, -2L), use.names = FALSE)),
       names = data.frame(TermID = ids, TermName = names))
}

read_ora_resource <- function(manifest_path, paths, filenames = basename(paths)) {
  fields <- c("ResourceID", "Database", "Release", "Species", "TaxonomyID", "Namespace",
              "Source", "AcquiredOn", "EvidencePolicy", "HierarchyPolicy", "License", "Citation")
  m <- jsonlite::read_json(manifest_path)
  scalar <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(trimws(x))
  roles <- names(paths)
  if (!identical(m$SchemaVersion, "1.0") || !all(vapply(m[fields], scalar, logical(1))) ||
      !grepl("^[1-9][0-9]*$", m$TaxonomyID) || !grepl("^[0-9]{4}-[0-9]{2}-[0-9]{2}$", m$AcquiredOn) ||
      is.na(as.Date(m$AcquiredOn, format = "%Y-%m-%d")) ||
      !identical(m$AssociationSemantics, "positive_as_supplied") ||
      !is.list(m$SHA256) || anyDuplicated(names(m$SHA256)) || anyDuplicated(roles) ||
      !all(c("associations", "mapping") %in% roles) ||
      !all(roles %in% c("associations", "names", "mapping")) ||
      !setequal(roles, names(m$SHA256)) || length(paths) != length(filenames)) {
    ora_stop("Invalid resource manifest v1.0. Specify versioned resource metadata, positive_as_supplied semantics, and a SHA256 for each file role.")
  }
  if (!all(file.exists(paths))) ora_stop("A declared resource file is missing.")
  hashes <- vapply(paths, ora_sha256, "")
  expected <- m$SHA256[roles]
  if (!all(vapply(expected, scalar, logical(1))) || !identical(unname(hashes), tolower(unlist(expected, use.names = FALSE)))) {
    ora_stop("Resource file SHA-256 mismatch. Verify the files against the declared release.")
  }
  names(filenames) <- roles
  if (tolower(tools::file_ext(filenames[["associations"]])) == "gmt") {
    gmt <- ora_read_gmt(paths[["associations"]])
    a <- gmt$associations
    terms <- gmt$names
  } else {
    a <- ora_read_table(paths[["associations"]], filenames[["associations"]])
    terms <- NULL
  }
  if ("names" %in% roles) terms <- ora_read_table(paths[["names"]], filenames[["names"]])
  if (any(tolower(names(a)) %in% c("qualifier", "relation", "negated", "not", "db_object_id", "evidence_code"))) {
    ora_stop("Prepare a positive-only TERM2GENE table first. Raw GO qualifiers, evidence and relations are outside this import contract.")
  }
  ora_columns(a, c("TermID", "EntityID"), "TERM2GENE")
  if (!is.null(terms)) {
    ora_columns(terms, c("TermID", "TermName"), "TERM2NAME")
    terms <- unique(terms[, c("TermID", "TermName")])
    ora_keys(terms$TermID, "TERM2NAME term IDs")
  }
  map <- ora_read_table(paths[["mapping"]], filenames[["mapping"]])
  ora_columns(map, c("Accession", "EntityID", "TaxonomyID", "Namespace"), "Accession mapping")
  if (any(map$TaxonomyID != m$TaxonomyID | map$Namespace != m$Namespace)) {
    ora_stop("Mapping taxonomy or namespace conflicts with the resource.")
  }
  associations <- unique(a[, c("TermID", "EntityID")])
  term_entities <- lapply(split(associations$EntityID, associations$TermID), sort, method = "radix")
  term_names <- if (is.null(terms)) character() else setNames(terms$TermName, terms$TermID)
  provenance <- c("Aspect", "DOI", "OntologyVersion", "SourceFiles", "MappingPolicy", "AnnotationBasis")
  structure(list(manifest = c(m[intersect(c("SchemaVersion", fields, "AssociationSemantics", "SHA256", provenance), names(m))],
    list(ManifestSHA256 = ora_sha256(manifest_path))),
    terms = term_entities, names = term_names,
    entities = unique(associations$EntityID), duplicate_associations = nrow(a) - nrow(associations),
    mapping = unique(map[, c("Accession", "EntityID", "TaxonomyID", "Namespace")])), class = "ORAResource")
}

ora_prepare <- function(query_sets, universe, id_map, resource, spec = list()) {
  if (!inherits(resource, "ORAResource")) ora_stop("Import a valid offline resource.")
  if (!is.list(query_sets) || !length(query_sets)) ora_stop("Provide named query sets.")
  ora_keys(names(query_sets), "Query names")
  ora_keys(universe, "Background", duplicates = TRUE)
  universe <- sort(unique(universe), method = "radix")
  query_sets <- lapply(query_sets, function(ids) {
    ora_keys(ids, "Query", empty = TRUE, duplicates = TRUE)
    sort(unique(ids), method = "radix")
  })
  outside <- setdiff(unlist(query_sets, use.names = FALSE), universe)
  if (length(outside)) ora_stop(length(outside), " query AnalysisIDs outside the background: ", paste(head(outside, 12L), collapse = ", "))
  defaults <- list(min_size = 5L, max_size = 500L, fdr = .05)
  if (!is.list(spec) || anyDuplicated(names(spec)) || (length(spec) &&
      (is.null(names(spec)) || !all(names(spec) %in% names(defaults))))) ora_stop("Unknown ORA options.")
  defaults[names(spec)] <- spec
  spec <- defaults
  size <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 1 && x == floor(x)
  if (!size(spec$min_size) || !size(spec$max_size) || spec$min_size > spec$max_size ||
      !is.numeric(spec$fdr) || length(spec$fdr) != 1L || !is.finite(spec$fdr) ||
      spec$fdr < 0 || spec$fdr > 1) ora_stop("Invalid term-size bounds or FDR threshold.")
  ora_columns(id_map, c("AnalysisID", "Accession"), "AnalysisID to accession", empty = TRUE)
  pairs <- unique(id_map[id_map$AnalysisID %in% universe, c("AnalysisID", "Accession")])
  pairs <- pairs[order(pairs$AnalysisID, pairs$Accession, method = "radix"), , drop = FALSE]
  links <- merge(pairs, resource$mapping[, c("Accession", "EntityID")], by = "Accession", all.x = TRUE, sort = FALSE)
  links <- links[order(links$AnalysisID, links$Accession, links$EntityID, method = "radix"), , drop = FALSE]
  groups <- factor(links$AnalysisID, levels = universe)
  candidates <- lapply(split(links$EntityID, groups), function(x) unique(x[!is.na(x)]))
  mapped_n <- lengths(candidates)
  partial <- universe %in% links$AnalysisID[is.na(links$EntityID)]
  resolved <- vapply(candidates, function(x) if (length(x) == 1L) x else NA_character_, "")
  resolved[partial] <- NA_character_
  covered <- resolved %in% resource$entities
  disposition <- ifelse(mapped_n > 1L, "Ambiguous", ifelse(mapped_n == 0L, "Unmapped",
    ifelse(partial, "PartiallyMapped", ifelse(covered, "Covered", "Unannotated"))))
  audit <- data.frame(AnalysisID = universe, EntityID = unname(resolved), MappingStatus = disposition,
                      CandidateN = unname(mapped_n))
  rownames(audit) <- NULL
  links$MappingStatus <- audit$MappingStatus[match(links$AnalysisID, audit$AnalysisID)]
  sets <- c(list(universe), unname(query_sets))
  names(sets) <- c("Background", names(query_sets))
  entities <- lapply(sets, function(ids) {
    take <- match(ids, audit$AnalysisID)
    unique(audit$EntityID[take][covered[take]])
  })
  denominator <- do.call(rbind, Map(function(ids, actual, label, role) {
    rows <- audit[match(ids, universe), , drop = FALSE]
    d <- rows$MappingStatus
    data.frame(Set = label, Role = role, InputProteinN = length(ids),
      MappedProteinN = sum(!is.na(rows$EntityID)), UniqueEntityN = length(unique(stats::na.omit(rows$EntityID))),
      AmbiguousN = sum(d == "Ambiguous"), UnmappedN = sum(d == "Unmapped"),
      PartiallyMappedN = sum(d == "PartiallyMapped"), UnannotatedProteinN = sum(d == "Unannotated"),
      CoveredProteinN = sum(d == "Covered"), ActualEntityN = length(actual))
  }, sets, entities, names(sets), c("Background", rep("Query", length(query_sets)))))
  rownames(denominator) <- NULL
  if (!all(vapply(entities[-1L], function(x) all(x %in% entities[[1L]]), logical(1)))) {
    ora_stop("Mapped query entities are outside the actual universe.")
  }
  list(query_sets = query_sets, universe = universe, id_audit = audit, mapping_links = links,
       entities = unname(entities), denominator = denominator, specification = spec)
}

run_ora <- function(query_sets, universe, id_map, resource, spec = list()) {
  p <- ora_prepare(query_sets, universe, id_map, resource, spec)
  actual <- p$entities[[1L]]
  N <- length(actual)
  terms <- lapply(resource$terms, intersect, y = actual)
  size <- lengths(terms)
  take <- size >= p$specification$min_size & size <= p$specification$max_size
  terms <- terms[take]
  size <- unname(size[take])
  term_id <- names(terms)
  label <- unname(resource$names[match(term_id, names(resource$names))])
  if (is.null(label)) label <- rep(NA_character_, length(term_id))
  label[is.na(label)] <- term_id[is.na(label)]
  valid <- p$id_audit[p$id_audit$MappingStatus == "Covered", , drop = FALSE]
  query_ids <- names(p$query_sets)
  stats <- vector("list", length(query_ids))
  hit_rows <- vector("list", length(query_ids))
  query_status <- character(length(query_ids))
  for (i in seq_along(query_ids)) {
    id <- query_ids[i]
    query <- p$entities[[i + 1L]]
    n <- length(query)
    status <- if (!length(p$query_sets[[i]])) "EmptyQuery" else if (!N) "NoCoveredBackground" else
      if (!n) "NoCoveredQuery" else if (!length(terms)) "NoEligibleTerms" else "Success"
    query_status[i] <- status
    if (status != "Success") next
    hits <- lapply(terms, intersect, y = query)
    k <- lengths(hits)
    pv <- stats::phyper(k - 1L, size, N - size, n, lower.tail = FALSE)
    qv <- stats::p.adjust(pv, method = "BH")
    stats[[i]] <- data.frame(Query = id, TermID = term_id, TermName = label, Database = resource$manifest$Database,
      N = N, K = size, n = n, k = unname(k), ObservedHits = unname(k), ExpectedHits = n * size / N,
      EntityRatio = unname(k) / n, BackgroundRatio = size / N, FoldEnrichment = (unname(k) / n) / (size / N),
      PValue = unname(pv), FDR = unname(qv), Significant = qv <= p$specification$fdr)
    entities <- data.frame(TermID = rep(term_id, k), EntityID = as.character(unlist(hits, use.names = FALSE)))
    proteins <- valid[valid$AnalysisID %in% p$query_sets[[i]], c("AnalysisID", "EntityID"), drop = FALSE]
    links <- p$mapping_links[p$mapping_links$AnalysisID %in% proteins$AnalysisID,
      c("AnalysisID", "Accession"), drop = FALSE]
    hit_rows[[i]] <- merge(entities, merge(proteins, links, by = "AnalysisID"), by = "EntityID")
    hit_rows[[i]]$Query <- rep(id, nrow(hit_rows[[i]]))
  }
  entity_rows <- data.frame(Query = rep(query_ids, lengths(p$entities[-1L])),
                            EntityID = as.character(unlist(p$entities[-1L], use.names = FALSE)))
  entity_rows$SharedAcrossQueries <- duplicated(entity_rows$EntityID) | duplicated(entity_rows$EntityID, fromLast = TRUE)
  p$term_statistics <- do.call(rbind, stats)
  p$term_hits <- do.call(rbind, hit_rows)
  p$query_entities <- entity_rows
  p$query_entity_membership <- merge(entity_rows, do.call(rbind, Map(function(ids, label) {
    rows <- valid[valid$AnalysisID %in% ids, c("AnalysisID", "EntityID"), drop = FALSE]
    rows$Query <- rep(label, nrow(rows))
    rows
  }, p$query_sets, query_ids)), by = c("Query", "EntityID"))
  p$families <- data.frame(Query = query_ids, Status = query_status, Method = "BH",
                            AdjustmentN = ifelse(query_status == "Success", length(terms), 0L))
  p$status <- if (any(query_status == "Success")) "Success" else "NotRun"
  p$resource_manifest <- resource$manifest
  p$background_definition <- "Unique unambiguously mapped entities annotated anywhere in the selected resource"
  p$limitations <- c("Detection and annotation probabilities may differ among proteins.",
    "Each query has its own database-wide BH family including zero hits; GO aspects have separate families only when imported as separate resources.",
    "Comparisons across queries are descriptive. Over-representation alone cannot establish pathway activity or causality.")
  p
}

ora_safe_bundle_entries <- function(listing, max_entries = 12L, max_total_bytes = 256 * 1024^2, max_single_bytes = 192 * 1024^2) {
  if (!is.data.frame(listing) || !nrow(listing)) ora_stop("The ORA resource archive is empty.")
  names_raw <- as.character(listing$Name)
  sizes <- suppressWarnings(as.numeric(listing$Length))
  if (length(names_raw) > max_entries) {
    ora_stop("ORA bundle archive exceeds the maximum allowed entry count (", max_entries, ").")
  }
  if (any(!is.finite(sizes) | sizes < 0)) ora_stop("ORA bundle archive contains invalid entry sizes.")
  if (any(grepl("\\\\", names_raw, perl = TRUE)) ||
      any(grepl("^[A-Za-z]:|^/", names_raw, perl = TRUE)) ||
      any(grepl("(^|/)\\.\\.(/|$)", names_raw, perl = TRUE))) {
    ora_stop("Unsafe archive entry path detected; archive extraction aborted.")
  }
  segments <- unlist(strsplit(names_raw, "/", fixed = TRUE), use.names = FALSE)
  if (any(!grepl("^[A-Za-z0-9_-][A-Za-z0-9_.-]*$", segments)) ||
      any(grepl("[.]$|^(CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9])([.]|$)", segments, ignore.case = TRUE)) ||
      any(grepl("//", names_raw, fixed = TRUE))) ora_stop("Unsafe archive entry name.")
  clean <- names_raw[!grepl("/$", names_raw)]
  clean_sizes <- sizes[!grepl("/$", names_raw)]
  if (!length(clean)) ora_stop("The ORA resource archive contains no files.")
  if (any(clean_sizes > max_single_bytes) || sum(clean_sizes) > max_total_bytes) {
    ora_stop("ORA bundle uncompressed size exceeds the offline safety limit.")
  }
  depths <- lengths(strsplit(clean, "/", fixed = TRUE))
  if (any(depths > 2L)) ora_stop("ORA bundle entries must reside at archive root or within one single bundle subfolder.")
  if (any(depths == 2L)) {
    roots <- unique(sub("/.*$", "", clean[depths == 2L]))
    if (length(roots) != 1L || any(depths != 2L)) {
      ora_stop("ORA bundle subfolder structure is ambiguous.")
    }
  }
  if (anyDuplicated(tolower(basename(clean)))) ora_stop("ORA bundle contains duplicate file names.")
  list(entries = clean, basenames = basename(clean), sizes = clean_sizes)
}

ora_resolve_bundle_roles <- function(file_paths) {
  bnames <- tolower(basename(file_paths))
  man_idx <- which(bnames == "manifest.json")
  if (length(man_idx) != 1L) ora_stop("ORA bundle must contain exactly one manifest.json file.")
  manifest_path <- file_paths[[man_idx]]
  m <- tryCatch(jsonlite::read_json(manifest_path), error = function(e) ora_stop("Failed to parse manifest.json: ", conditionMessage(e)))
  sha_roles <- names(m$SHA256)
  if (!length(sha_roles)) ora_stop("Manifest SHA256 map is missing.")

  # Map canonical filenames (term2gene.*, term2name.*, mapping.*, associations.*) unambiguously
  pick_role <- function(candidates) {
    hits <- which(bnames %in% candidates)
    if (length(hits) > 1L) ora_stop("Ambiguous files matching role: ", paste(candidates, collapse = ", "))
    if (length(hits) == 1L) hits else NA_integer_
  }
  assoc_idx <- pick_role(c("term2gene.tsv", "term2gene.csv", "term2gene.txt", "term2gene.gmt",
                           "associations.tsv", "associations.csv", "associations.txt", "associations.gmt"))
  names_idx <- pick_role(c("term2name.tsv", "term2name.csv", "term2name.txt", "names.tsv", "names.csv", "names.txt"))
  map_idx <- pick_role(c("mapping.tsv", "mapping.csv", "mapping.txt", "id_mapping.tsv", "id_mapping.csv"))
  if (is.na(assoc_idx) || is.na(map_idx)) {
    ora_stop("ORA bundle must provide associations (term2gene) and accession mapping tables.")
  }
  role_paths <- c(associations = file_paths[[assoc_idx]], mapping = file_paths[[map_idx]])
  if ("names" %in% sha_roles) {
    if (is.na(names_idx)) ora_stop("Manifest requires a TERM2NAME file (term2name.tsv/csv).")
    role_paths <- c(associations = file_paths[[assoc_idx]], names = file_paths[[names_idx]], mapping = file_paths[[map_idx]])
  }
  list(manifest_path = manifest_path, role_paths = role_paths)
}

ora_copy_zip_entry <- function(archive, entry, path, size) {
  source <- unz(archive, entry, open = "rb")
  on.exit(close(source), add = TRUE)
  destination <- file(path, open = "wb")
  on.exit(close(destination), add = TRUE)
  remaining <- size
  repeat {
    bytes <- readBin(source, "raw", n = min(remaining + 1, 1024^2))
    if (!length(bytes)) break
    remaining <- remaining - length(bytes)
    if (remaining < 0) ora_stop("ZIP entry exceeds its declared size.")
    writeBin(bytes, destination)
  }
  if (remaining != 0) ora_stop("ZIP entry is shorter than declared.")
}

ora_extract_bundle_zip <- function(zip_path, stage_dir, max_zip_bytes = 128 * 1024^2,
                                max_entries = 12L, max_total_bytes = 256 * 1024^2,
                                max_single_bytes = 192 * 1024^2) {
  if (!is.character(zip_path) || length(zip_path) != 1L || !nzchar(trimws(zip_path)) || !file.exists(zip_path)) {
    ora_stop("Selected ORA bundle archive does not exist.")
  }
  info <- file.info(zip_path)
  if (isTRUE(info$isdir) || !is.finite(info$size) || info$size <= 0 || info$size > max_zip_bytes) {
    ora_stop("Selected ORA bundle file is invalid or exceeds size limits.")
  }
  listing <- tryCatch(utils::unzip(zip_path, list = TRUE), error = function(e) {
    ora_stop("Failed to inspect ORA bundle ZIP: ", conditionMessage(e))
  })
  safe <- ora_safe_bundle_entries(listing, max_entries = max_entries,
                                  max_total_bytes = max_total_bytes, max_single_bytes = max_single_bytes)
  allowed <- "^(manifest[.]json|(term2gene|associations)[.](csv|tsv|gmt)|(term2name|names|mapping|id_mapping)[.](csv|tsv))$"
  if (any(!grepl(allowed, tolower(safe$basenames)))) ora_stop("Unexpected file type in ORA bundle.")
  if (any(safe$sizes[tolower(safe$basenames) == "manifest.json"] > 1024^2)) ora_stop("ORA bundle manifest is too large.")
  # Write bounded regular files to names selected by the importer.
  for (i in seq_along(safe$entries)) {
    ora_copy_zip_entry(zip_path, safe$entries[[i]], file.path(stage_dir, safe$basenames[[i]]), safe$sizes[[i]])
  }
  extracted <- file.path(stage_dir, safe$basenames)
  if (!all(file.exists(extracted))) ora_stop("One or more ORA bundle files could not be extracted safely.")
  ext_sizes <- file.info(extracted)$size
  if (any(!is.finite(ext_sizes) | ext_sizes != safe$sizes)) {
    ora_stop("Extracted ORA bundle file sizes do not match archive metadata.")
  }
  ora_resolve_bundle_roles(extracted)
}

read_ora_bundle_zip <- function(zip_path, ...) {
  stage_dir <- tempfile("ora_bundle_")
  if (!dir.create(stage_dir)) ora_stop("Cannot reserve ZIP staging.")
  on.exit(unlink(stage_dir, recursive = TRUE, force = TRUE), add = TRUE)
  resolved <- ora_extract_bundle_zip(zip_path, stage_dir, ...)
  res <- read_ora_resource(resolved$manifest_path, resolved$role_paths, filenames = basename(resolved$role_paths))
  res$manifest$BundleZipSHA256 <- ora_sha256(zip_path)
  res$manifest$ImportMode <- "versioned_bundle_zip"
  res
}

read_ora_bundle_dir <- function(bundle_dir) {
  if (!is.character(bundle_dir) || length(bundle_dir) != 1L || !dir.exists(bundle_dir)) {
    ora_stop("Selected ORA bundle directory does not exist.")
  }
  files <- list.files(bundle_dir, full.names = TRUE, recursive = FALSE)
  files <- files[!file.info(files)$isdir]
  if (!length(files)) ora_stop("Selected ORA bundle directory is empty.")
  resolved <- ora_resolve_bundle_roles(files)
  res <- read_ora_resource(resolved$manifest_path, resolved$role_paths, filenames = basename(resolved$role_paths))
  res$manifest$ImportMode <- "versioned_bundle_dir"
  res
}

ora_load_bundle_path <- function(path) {
  if (!is.character(path) || length(path) != 1L || !nzchar(trimws(path))) {
    ora_stop("Choose a valid ORA resource bundle (.zip archive or manifest folder).")
  }
  p <- trimws(path)
  if (dir.exists(p)) return(read_ora_bundle_dir(p))
  if (file.exists(p) && tolower(tools::file_ext(p)) == "zip") return(read_ora_bundle_zip(p))
  ora_stop("Unsupported ORA bundle path; supply a .zip bundle or a folder containing manifest.json.")
}

ora_default_bundle_dirs <- function() {
  cwd <- tryCatch(normalizePath(getwd(), winslash = "/", mustWork = FALSE), error = function(e) "")
  env_dir <- trimws(Sys.getenv("PROTEOPOSTZ_ORA_BUNDLES_DIR", unset = ""))
  candidates <- c(
    if (nzchar(env_dir)) strsplit(env_dir, .Platform$path.sep, fixed = TRUE)[[1L]],
    if (nzchar(cwd)) file.path(cwd, "resources", "ora"),
    if (nzchar(cwd)) file.path(dirname(cwd), "resources", "ora")
  )
  candidates <- unique(candidates[nzchar(candidates) & dir.exists(candidates)])
  if (!length(candidates)) return(character())
  normalizePath(candidates, winslash = "/", mustWork = TRUE)
}

ora_discover_local_bundles <- function(dirs = ora_default_bundle_dirs()) {
  empty <- data.frame(
    ResourceID = character(), Label = character(), Kind = character(), Path = character(),
    Database = character(), Release = character(), Species = character(), TaxonomyID = character(),
    License = character(), stringsAsFactors = FALSE
  )
  dirs <- unique(as.character(dirs[nzchar(dirs) & dir.exists(dirs)]))
  if (!length(dirs)) return(empty)
  rows <- list()
  seen_paths <- character()
  add_manifest <- function(m, kind, full_path) {
    norm_p <- normalizePath(full_path, winslash = "/", mustWork = FALSE)
    if (norm_p %in% seen_paths) return()
    if (!identical(m$SchemaVersion, "1.0") || !is.character(m$ResourceID) || !nzchar(m$ResourceID)) return()
    seen_paths <<- c(seen_paths, norm_p)
    is_ortho <- grepl("ortholog", paste(m$EvidencePolicy %||% "", m$ResourceID %||% ""), ignore.case = TRUE) ||
      (grepl("reactome", m$Database %||% "", ignore.case = TRUE) && as.character(m$TaxonomyID %||% "") %in% c("10090", "6239"))
    ortho_tag <- if (is_ortho) " [orthology-inferred]" else ""
    rows[[length(rows) + 1L]] <<- data.frame(
      ResourceID = as.character(m$ResourceID),
      Label = sprintf("%s | %s (%s)%s [%s]", m$Database %||% "ORA", m$Species %||% "", m$Release %||% "", ortho_tag, kind),
      Kind = kind,
      Path = norm_p,
      Database = as.character(m$Database %||% ""),
      Release = as.character(m$Release %||% ""),
      Species = as.character(m$Species %||% ""),
      TaxonomyID = as.character(m$TaxonomyID %||% ""),
      License = as.character(m$License %||% ""),
      stringsAsFactors = FALSE
    )
  }
  for (d in dirs) {
    # Check bundle-index.json if present alongside bundles/
    idx_file <- file.path(d, "bundle-index.json")
    if (file.exists(idx_file)) {
      idx <- tryCatch(jsonlite::read_json(idx_file, simplifyVector = FALSE), error = function(e) NULL)
      if (is.list(idx) && is.list(idx$Bundles)) {
        for (b in idx$Bundles) {
          z <- if (!is.null(b$ZipFile)) file.path(d, b$ZipFile) else ""
          dd <- if (!is.null(b$Directory)) file.path(d, b$Directory) else ""
          cand <- if (nzchar(z) && file.exists(z)) list(k = "zip", p = z) else if (nzchar(dd) && dir.exists(dd)) list(k = "dir", p = dd) else NULL
          if (!is.null(cand)) {
            is_ortho <- grepl("ortholog", paste(b$EvidencePolicy %||% "", b$ResourceID %||% ""), ignore.case = TRUE) ||
              (grepl("reactome", b$Database %||% "", ignore.case = TRUE) && as.character(b$TaxonomyID %||% "") %in% c("10090", "6239"))
            ortho_tag <- if (is_ortho) " [orthology-inferred]" else ""
            rows[[length(rows) + 1L]] <- data.frame(
              ResourceID = as.character(b$ResourceID),
              Label = sprintf("%s | %s (%s)%s [%s]", b$Database %||% "ORA", b$Species %||% "", b$Release %||% "", ortho_tag, cand$k),
              Kind = cand$k,
              Path = normalizePath(cand$p, winslash = "/", mustWork = FALSE),
              Database = as.character(b$Database %||% ""),
              Release = as.character(b$Release %||% ""),
              Species = as.character(b$Species %||% ""),
              TaxonomyID = as.character(b$TaxonomyID %||% ""),
              License = as.character(b$License %||% ""),
              stringsAsFactors = FALSE
            )
            seen_paths <- c(seen_paths, normalizePath(cand$p, winslash = "/", mustWork = FALSE))
          }
        }
      }
    }
    sub_dirs <- list.dirs(d, full.names = TRUE, recursive = FALSE)
    for (sd in sub_dirs) {
      mf <- file.path(sd, "manifest.json")
      if (file.exists(mf)) {
        m <- tryCatch(jsonlite::read_json(mf), error = function(e) NULL)
        if (is.list(m)) add_manifest(m, "dir", sd)
      }
    }
    zips <- list.files(d, pattern = "\\.zip$", full.names = TRUE, recursive = FALSE)
    for (zp in zips) {
      listing <- tryCatch(utils::unzip(zp, list = TRUE), error = function(e) NULL)
      if (!is.null(listing) && any(tolower(basename(listing$Name)) == "manifest.json")) {
        safe <- tryCatch(ora_safe_bundle_entries(listing), error = function(e) NULL)
        if (!is.null(safe)) {
          i <- which(tolower(safe$basenames) == "manifest.json")
          if (length(i) == 1L && safe$sizes[[i]] <= 1024^2) {
            mf <- tempfile("ora_peek_")
            m <- tryCatch({
              ora_copy_zip_entry(zp, safe$entries[[i]], mf, safe$sizes[[i]])
              jsonlite::read_json(mf)
            }, error = function(e) NULL, finally = unlink(mf, expand = FALSE))
            if (is.list(m)) add_manifest(m, "zip", zp)
          }
        }
      }
    }
  }
  if (!length(rows)) return(empty)
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}


