test_enrichment_resources <- function(ctx) {
  root <- tempfile("ora-cache-", tmpdir = ctx$outputs)
  uploads <- tempfile("ora-templates-", tmpdir = ctx$fixtures)
  dir.create(uploads)
  templates <- ora_resource_templates()
  for (name in names(templates)) writeBin(charToRaw(templates[[name]]), file.path(uploads, name))
  inputs <- c(associations = "example-term2gene.csv", names = "example-term2name.tsv", mapping = "example-mapping.tsv")
  paths <- setNames(file.path(uploads, inputs), names(inputs))
  manifest <- file.path(uploads, "example-csv-manifest.json")
  stage <- ora_cache_stage(root)
  key <- ora_stage_local(stage, manifest_path = manifest, paths = paths, filenames = inputs)
  stopifnot(identical(ora_cache_publish(root, stage, key), key), !dir.exists(stage))
  original <- ora_cache_read(root, key)
  stopifnot(length(original$terms) == 2L, length(original$entities) == 3L)

  second <- jsonlite::read_json(manifest)
  second$Release <- "2"
  jsonlite::write_json(second, file.path(uploads, "v2.json"), auto_unbox = TRUE)
  stage <- ora_cache_stage(root)
  newer <- ora_stage_local(stage, manifest_path = file.path(uploads, "v2.json"), paths = paths, filenames = inputs)
  ora_cache_publish(root, stage, newer)
  stopifnot(!identical(key, newer), setequal(ora_cache_inventory(root)$Release, c("1", "2")))

  gmt_names <- c(associations = "example-term2gene.gmt", mapping = "example-mapping.tsv")
  gmt_paths <- setNames(file.path(uploads, gmt_names), names(gmt_names))
  gmt_stage <- ora_cache_stage(root)
  ora_stage_local(gmt_stage, manifest_path = file.path(uploads, "example-gmt-manifest.json"), paths = gmt_paths, filenames = gmt_names)
  stopifnot(identical(read_ora_bundle_dir(gmt_stage)$terms, original$terms))

  m <- readLines(paths[["mapping"]])
  changed <- file.path(root, newer, "mapping.tsv")
  writeLines(sub("9606", "10116", m, fixed = TRUE), changed)
  damaged <- tryCatch(ora_cache_read(root, newer), error = identity)
  stopifnot(inherits(damaged, "error"), grepl("SHA-256", conditionMessage(damaged), fixed = TRUE))
  second$SHA256$mapping <- ora_sha256(changed)
  jsonlite::write_json(second, file.path(root, newer, "manifest.json"), auto_unbox = TRUE)
  wrong_taxon <- tryCatch(read_ora_bundle_dir(file.path(root, newer)), error = identity)
  stopifnot(inherits(wrong_taxon, "error"), grepl("taxonomy", conditionMessage(wrong_taxon), fixed = TRUE))
  ora_cache_remove(root, newer)
  stopifnot(identical(ora_cache_read(root, key)$manifest, original$manifest), nrow(ora_cache_inventory(root)) == 1L)

  stopifnot(inherits(tryCatch(ora_safe_bundle_entries(data.frame(Name = "folder/mapping.tsv", Length = 300 * 1024^2)), error = identity), "error"))
  stopifnot(inherits(tryCatch(ora_safe_bundle_entries(data.frame(Name = "folder/CON.tsv", Length = 1)), error = identity), "error"))
  stopifnot(inherits(tryCatch(ora_fetch_annotation("https://example.invalid/source", tempfile(), ""), error = identity), "error"))

  # 确认生产构建器保留 Stage 7B 的正向注释、物种和关系白名单。
  term <- function(id, namespace = "biological_process", extra = character()) {
    c("[Term]", paste0("id: GO:", id), paste0("name: term ", id), paste0("namespace: ", namespace), extra, "")
  }
  go <- setNames(file.path(uploads, c("example.obo", "example.gaf.gz", "example.gpi.gz")), c("obo", "gaf", "gpi"))
  writeLines(c("format-version: 1.2", "data-version: releases/2001-01-01", "",
    term("0000001"), term("0000002"), term("0000003", "molecular_function"), term("0000006"),
    term("0000004", extra = c("alt_id: GO:0000005", "is_a: GO:0000001", "is_a: GO:0000003",
      "relationship: part_of GO:0000002", "relationship: regulates GO:0000006")),
    term("0000007", extra = "is_obsolete: true")), go[["obo"]])
  gaf_row <- function(acc, term = "0000005", qualifier = "involved_in", evidence = "IEA", taxid = "10116") {
    paste(c("UniProtKB", acc, acc, qualifier, paste0("GO:", term), "GO_REF:0000001", evidence, "", "P",
      acc, "", "protein", paste0("taxon:", taxid), "20010101", "UniProt", "", ""), collapse = "\t")
  }
  write_gz <- function(lines, path) {
    con <- gzfile(path, "wt")
    on.exit(close(con))
    writeLines(lines, con)
  }
  write_gz(c("!gaf-version: 2.2", "!go-version: https://example.org/go/releases/2001-01-01/go.obo",
    gaf_row("P1"), gaf_row("P2", qualifier = "NOT|involved_in"), gaf_row("P3", evidence = "ND"),
    gaf_row("P4", term = "0000007"), gaf_row("P5", taxid = "9606")), go[["gaf"]])
  write_gz(c("!gpi-version: 2.0", paste(c("UniProtKB:P1-2", "P1", "P1", "", "PR:000000001",
    "NCBITaxon:10116", "", "UniProtKB:P1", "", "", ""), collapse = "\t")), go[["gpi"]])
  parsed <- ora_build_go(go, ora_download_catalog()$go_rat, "BP")
  stopifnot(setequal(parsed$associations$TermID, paste0("GO:000000", c(1L, 2L, 4L))),
    identical(unique(parsed$associations$EntityID), "P1"),
    identical(parsed$mapping$Accession, c("P1", "P1-2")), identical(parsed$mapping$EntityID, c("P1", "P1")))
  TRUE
}
