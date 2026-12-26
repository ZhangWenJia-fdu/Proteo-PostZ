args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep('^--file=', args, value = TRUE)
root <- if (length(file_arg) > 0) {
  dirname(normalizePath(sub('^--file=', '', file_arg[1]), winslash = '/', mustWork = TRUE))
} else {
  getwd()
}

portable_lib <- file.path(root, 'portable', 'Rlibs')
Sys.setenv(R_LIBS_USER = portable_lib)
.libPaths(unique(c(portable_lib, file.path(R.home('home'), 'library'))))
cache_path <- Sys.getenv('PROTEOPOSTZ_DEPENDENCY_CACHE', unset = '')
app_id <- Sys.getenv('PROTEOPOSTZ_APP_ID', unset = '')

cache_miss <- function(reason) {
  cat('DEPENDENCY_CACHE_MISS:', reason, '\n', sep = '')
  quit(status = 42, save = 'no')
}

if (!nzchar(cache_path) || !nzchar(app_id) || !file.exists(cache_path)) cache_miss('record missing')
if (file.exists(paste0(cache_path, '.invalid'))) cache_miss('a previous full dependency check failed; a complete recheck is required')
manifest_file <- file.path(root, 'app', 'R', 'dependencies.R')
if (!file.exists(manifest_file)) cache_miss('dependency manifest missing')
source(manifest_file, local = TRUE, encoding = 'UTF-8')
if (!exists('dependency_manifest', inherits = FALSE)) cache_miss('dependency manifest invalid')

cache <- tryCatch(readRDS(cache_path), error = function(e) NULL)
if (!is.list(cache) || !identical(cache$schema, 1L)) cache_miss('record invalid or unsupported')
if (!identical(cache$app_id, app_id)) cache_miss('application identity changed')
if (!identical(cache$app_root, normalizePath(root, winslash = '/', mustWork = TRUE))) cache_miss('application path changed')
if (!identical(cache$r_version, R.version.string) || !identical(cache$r_platform, R.version$platform)) cache_miss('Portable R identity changed')
if (!identical(cache$r_home, normalizePath(R.home(), winslash = '/', mustWork = TRUE))) cache_miss('Portable R home changed')

runtime_file_paths <- unique(c(
  Sys.getenv('PROTEOPOSTZ_RSCRIPT', unset = ''),
  file.path(R.home('bin'), 'R.dll'),
  file.path(R.home('etc'), c('Rprofile.site', 'Renviron.site'))
))
if (!identical(names(cache$runtime_files), basename(runtime_file_paths))) cache_miss('Portable R runtime file list changed')
for (path in runtime_file_paths) {
  record <- cache$runtime_files[[basename(path)]]
  info <- file.info(path)
  exists_now <- !is.na(info$size)
  if (!identical(record$path, normalizePath(path, winslash = '/', mustWork = FALSE)) ||
      !identical(record$exists, exists_now) ||
      !identical(record$size, if (exists_now) unname(info$size) else NA_real_) ||
      !identical(record$mtime, if (exists_now) as.numeric(info$mtime) else NA_real_)) {
    cache_miss(paste('Portable R runtime file changed:', basename(path)))
  }
}

library_paths <- tryCatch(normalizePath(.libPaths(), winslash = '/', mustWork = TRUE), error = function(e) character())
if (!identical(cache$library_paths, library_paths)) cache_miss('R library paths changed')

packages <- unique(c(
  dependency_manifest$cran_runtime,
  dependency_manifest$bioconductor_runtime,
  dependency_manifest$r_base_runtime
))
if (!identical(names(cache$packages), packages)) cache_miss('dependency manifest changed')

for (pkg in packages) {
  record <- cache$packages[[pkg]]
  package_dir <- tryCatch(find.package(pkg, quiet = TRUE), error = function(e) '')
  if (length(package_dir) != 1L || !nzchar(package_dir)) cache_miss(paste('package unavailable:', pkg))
  package_dir <- tryCatch(normalizePath(package_dir, winslash = '/', mustWork = TRUE), error = function(e) '')
  if (!identical(package_dir, record$path)) cache_miss(paste('package location changed:', pkg))
  description <- file.path(package_dir, 'DESCRIPTION')
  info <- file.info(description)
  if (is.na(info$size) || is.na(info$mtime) ||
      !identical(unname(info$size), record$description_size) ||
      !identical(as.numeric(info$mtime), record$description_mtime)) {
    cache_miss(paste('package metadata changed:', pkg))
  }
  version <- tryCatch(as.character(read.dcf(description, fields = 'Version')[1L, 1L]), error = function(e) '')
  if (!identical(version, record$version)) cache_miss(paste('package version changed:', pkg))
}

cat('DEPENDENCY_CACHE_VALID\n')
quit(status = 0, save = 'no')
