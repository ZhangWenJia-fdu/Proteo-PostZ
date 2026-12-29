# R >= 4.1, UTF-8. install.packages(c("data.table", "httr", "Peptides"))
usage <- paste(
  "Rscript fetch_uniprot_annotations_v2.3.1.R TAXID OUTPUT.csv [reviewed|all] [yes|no]",
  "Example: Rscript fetch_uniprot_annotations_v2.3.1.R 559292 yeast.csv reviewed",
  "TAXID: positive UniProt taxonomy ID (includes descendants). OUTPUT: new CSV path.",
  "Modes: reviewed (TRUE, default), all (FALSE). Internet and R >= 4.1 required.",
  "Last option: include raw Sequence, SubcellularLocation and Transmembrane (default yes).",
  "Use --interactive for prompts. Existing files receive a numeric suffix.",
  'Install in R: install.packages(c("data.table", "httr", "Peptides"))', sep = "\n")
if (sys.nframe() == 0L && identical(commandArgs(TRUE), "--help")) {
  cat(usage, "\n")
  quit(status = 0)
}
if (getRversion() < "4.1") stop("R 4.1 or later is required.")
packages <- c("data.table", "httr", "Peptides")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Cannot load: ", paste(missing_packages, collapse = ", "),
  ". Check your ProteoPostZ installation or, for standalone R, run:\n", usage, call. = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(httr)
  library(Peptides)
})

clean_seq <- function(seq) {
  seq <- toupper(as.character(seq))
  seq <- gsub("[^ACDEFGHIKLMNPQRSTVWY]", "", seq)
  ifelse(nchar(seq) > 0, seq, NA_character_)
}
safe_num <- function(expr) tryCatch(expr, error = function(e) NA_real_)
count_tm <- function(x) {
  if (is.na(x)) return(NA_integer_)
  x <- trimws(x)
  if (!nzchar(x)) return(0L)
  # 忽略引号内的说明和证据，允许异构体坐标。
  x <- gsub('"[^"]*"', '""', x)
  parts <- trimws(strsplit(x, ";", fixed = TRUE)[[1]])
  regions <- parts[!grepl('^/[[:alnum:]_]+=""$', parts) & nzchar(parts)]
  if (!length(regions) || !all(grepl("^(TRANSMEM +)?([A-Z0-9]+-[0-9]+:)?[<>]?[1-9][0-9]*\\.\\.[<>]?[1-9][0-9]*$", regions))) return(NA_integer_)
  bounds <- strsplit(gsub("[<>]", "", sub("^.*[ :]", "", regions)), "..", fixed = TRUE)
  if (!all(vapply(bounds, function(b) as.numeric(b[1]) <= as.numeric(b[2]), logical(1)))) return(NA_integer_)
  length(regions)
}
subcell_class <- function(txt, tm) {
  txt <- tolower(trimws(ifelse(is.na(txt), "", txt)))
  if (grepl("mitochond", txt)) return("Mitochondria")
  if (grepl("nucleus|nuclear|nucleolus", txt)) return("Nucleus")
  if (grepl("cytoplasm|cytosol", txt)) return("Cytoplasm")
  if (grepl("membrane", txt) || (!is.na(tm) && tm > 0)) return("Membrane")
  if (sub("^subcellular location: *", "", txt) %in% c("", "-", "na", "unknown", "unknown.")) "Unknown" else "Other"
}

fetch_page <- function(url) {
  res <- RETRY("GET", url, times = 4, pause_min = 1, pause_cap = 8, timeout(240))
  stop_for_status(res)
  list(headers = headers(res), text = content(res, as = "text", encoding = "UTF-8"))
}

download_annotations <- function(organism_id, reviewed, request = fetch_page) {
  if (!grepl("^[1-9][0-9]*$", organism_id) || !is.logical(reviewed) || is.na(reviewed)) stop(usage)
  query <- paste0("taxonomy_id:", organism_id, if (reviewed) " AND reviewed:true" else "")
  url <- modify_url("https://rest.uniprot.org/uniprotkb/search", query = list(
    query = query, format = "tsv", size = 500,
    fields = "accession,id,protein_name,sequence,cc_subcellular_location,ft_transmem"))
  chunks <- list()
  seen <- releases <- dates <- totals <- character()
  repeat {
    if (url %in% seen) stop("Repeated pagination URL")
    seen <- c(seen, url)
    res <- request(url)
    h <- res$headers
    names(h) <- tolower(names(h))
    header <- function(key) if (is.null(h[[key]])) "" else trimws(h[[key]])
    releases <- c(releases, header("x-uniprot-release"))
    dates <- c(dates, header("x-uniprot-release-date"))
    totals <- c(totals, header("x-total-results"))
    if (length(unique(releases)) > 1L || length(unique(dates[nzchar(dates)])) > 1L)
      stop("Inconsistent UniProt release headers across pages. Retry the entire query.")
    if (!nzchar(res$text) || !grepl("\n", res$text)) stop("Empty or invalid UniProt response")
    # 缺少末列与末列明确为空含义不同，禁止把截断行解释成零。
    rows <- strsplit(res$text, "\n", fixed = TRUE)[[1]]
    if (any(nchar(rows) - nchar(gsub("\t", "", rows, fixed = TRUE)) != 5L))
      stop("Incomplete UniProt TSV row on page ", length(seen))
    dat <- fread(text = res$text, sep = "\t", quote = "", header = TRUE, na.strings = NULL,
                 colClasses = "character", strip.white = FALSE, data.table = FALSE)
    if (!nrow(dat) || !identical(names(dat), c("Entry", "Entry Name", "Protein names", "Sequence",
                                              "Subcellular location [CC]", "Transmembrane")))
      stop("No results or unexpected UniProt TSV columns on page ", length(seen))
    chunks[[length(seen)]] <- dat
    message("Page ", length(seen), ": ", nrow(dat), " entries")
    link <- header("link")
    if (!nzchar(link)) break
    m <- regmatches(link, regexec('<(https://rest\\.uniprot\\.org/[^>]+)>;\\s*rel="next"', link))[[1]]
    if (!length(m)) stop("Invalid UniProt pagination link")
    url <- m[2]
  }
  raw <- as.data.frame(rbindlist(chunks))
  if (any(nzchar(totals) & totals != as.character(nrow(raw)))) stop("Incomplete UniProt result count")
  if (anyNA(raw$Entry) || any(!nzchar(trimws(raw$Entry))) || anyDuplicated(raw$Entry)) stop("Missing or duplicate Entry")
  release <- if (nzchar(releases[1])) releases[1] else "Unknown"
  release_date <- if (release != "Unknown" && all(nzchar(dates))) dates[1] else "Unknown"
  seqs <- clean_seq(raw$Sequence)
  tm <- vapply(raw$Transmembrane, count_tm, integer(1), USE.NAMES = FALSE)
  out <- data.frame(
    Accession = raw$Entry, EntryName = raw[["Entry Name"]], ProteinNames = raw[["Protein names"]],
    Sequence = raw$Sequence, SubcellularLocation = raw[[5]], Transmembrane = raw$Transmembrane,
    TMStatus = ifelse(is.na(raw$Transmembrane), "missing", ifelse(is.na(tm), "parse_failed", "valid")),
    TM_helices = tm, Subcellular_class = mapply(subcell_class, raw[[5]], tm, USE.NAMES = FALSE),
    GRAVY = vapply(seqs, function(s) if (is.na(s)) NA_real_ else safe_num(Peptides::hydrophobicity(s, scale = "KyteDoolittle")), numeric(1)),
    MW = vapply(seqs, function(s) if (is.na(s)) NA_real_ else safe_num(Peptides::mw(s, monoisotopic = FALSE)), numeric(1)),
    pI = vapply(seqs, function(s) if (is.na(s)) NA_real_ else safe_num(Peptides::pI(s, pKscale = "EMBOSS")), numeric(1)),
    Length = nchar(seqs), OrganismID = organism_id, ReviewedOnly = reviewed, BuildDate = as.character(Sys.Date()),
    UniProtRelease = release, UniProtReleaseDate = release_date, Query = query, row.names = NULL
  )
  message(query, " | Release ", release, " | Release date ", release_date, " | Build ", out$BuildDate[1],
          " | Unresolved TM: ", sum(is.na(tm)))
  out
}

# Rscript 在非交互会话中使用标准输入，避免 readline() 自动返回空串。
prompt_options <- function(input, directory) {
  ask <- function(prompt, pattern, default = "") {
    repeat {
      cat(prompt)
      flush.console()
      answer <- readLines(input, n = 1L, warn = FALSE)
      if (!length(answer)) stop("Input cancelled.", call. = FALSE)
      answer <- tolower(trimws(answer))
      if (!nzchar(answer)) answer <- default
      if (grepl(pattern, answer)) return(answer)
      cat("Invalid input. Please try again.\n")
    }
  }
  id <- ask("UniProt Taxonomy ID: ", "^[1-9][0-9]*$")
  mode <- ask("Entries: [1] Reviewed only (default)  [2] All entries: ",
              "^(1|2|reviewed|all)$", "1")
  mode <- if (mode %in% c("1", "reviewed")) "reviewed" else "all"
  raw <- ask("Include Sequence, SubcellularLocation and Transmembrane? [Y/n]: ",
             "^(y|yes|n|no)$", "y")
  path <- file.path(directory, sprintf("uniprot_%s_taxid%s_annotations.csv", mode, id))
  c(id, path, mode, if (startsWith(raw, "y")) "yes" else "no")
}

generate_table <- function(args, request = fetch_page) {
  mode <- if (length(args) >= 3L) tolower(args[3]) else "reviewed"
  raw <- if (length(args) >= 4L) tolower(args[4]) else "yes"
  if (!length(args) %in% 2:4 || !mode %in% c("reviewed", "all", "true", "false") ||
      !raw %in% c("yes", "no") || !grepl("[.]csv$", args[2], ignore.case = TRUE))
    stop(usage, call. = FALSE)
  dir.create(dirname(args[2]), recursive = TRUE, showWarnings = FALSE)
  if (file.access(dirname(args[2]), 2) != 0)
    stop("Output directory is not writable. Move both scripts to a writable folder.")
  reviewed <- mode %in% c("reviewed", "true")
  message("Taxonomy ID: ", args[1], " | Reviewed only: ", reviewed, " | Raw fields: ", raw,
          "\nOutput directory: ", dirname(args[2]))
  out <- download_annotations(args[1], reviewed, request)
  if (raw == "no") out[c("Sequence", "SubcellularLocation", "Transmembrane")] <- NULL
  # 先写同目录临时文件，下载或写入失败时不留下不完整的 CSV。
  tmp <- tempfile(tmpdir = dirname(args[2]))
  on.exit(unlink(tmp))
  fwrite(out, tmp)
  path <- args[2]
  i <- 0L
  while (file.exists(path)) {
    i <- i + 1L
    path <- paste0(tools::file_path_sans_ext(args[2]), "_", i, ".csv")
  }
  if (!file.rename(tmp, path)) stop("Cannot save ", path)
  message("Wrote ", nrow(out), " rows to ", normalizePath(path, winslash = "/"))
  invisible(path)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  if (identical(args, "--interactive")) {
    script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
    input <- file("stdin", "r")
    args <- tryCatch(prompt_options(input, dirname(normalizePath(script, mustWork = TRUE))),
                     finally = close(input))
  }
  generate_table(args)
}
