args <- commandArgs(trailingOnly = FALSE)
trailing <- commandArgs(trailingOnly = TRUE)
install_missing <- '--install-missing' %in% trailing
file_arg <- grep('^--file=', args, value = TRUE)
root <- if (length(file_arg) > 0) {
  dirname(normalizePath(sub('^--file=', '', file_arg[1]), winslash = '/', mustWork = TRUE))
} else {
  getwd()
}

portable_lib <- file.path(root, 'portable', 'Rlibs')
dir.create(portable_lib, recursive = TRUE, showWarnings = FALSE)
Sys.setenv(R_LIBS_USER = portable_lib)
.libPaths(unique(c(portable_lib, file.path(R.home('home'), 'library'))))

configured_log_dir <- Sys.getenv('PROTEOPOSTZ_LOG_DIR', unset = '')
log_dir <- if (nzchar(configured_log_dir)) configured_log_dir else file.path(root, 'logs')
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(log_dir, 'dependency_check.log')
install_log_file <- file.path(log_dir, 'dependency_install.log')
write_log <- function(...) {
  cat(format(Sys.time(), '%Y-%m-%d %H:%M:%S'), ' ', paste(..., collapse = ''), '\n', file = log_file, append = TRUE, sep = '')
}
write_install_log <- function(...) {
  cat(format(Sys.time(), '%Y-%m-%d %H:%M:%S'), ' ', paste(..., collapse = ''), '\n', file = install_log_file, append = TRUE, sep = '')
}

manifest_file <- file.path(root, 'app', 'R', 'dependencies.R')
if (!file.exists(manifest_file)) {
  msg <- paste0('Cannot find dependency manifest: ', manifest_file)
  write_log(msg)
  cat(msg, '\n', sep = '')
  quit(status = 10, save = 'no')
}

source(manifest_file, encoding = 'UTF-8')
if (!exists('dependency_manifest')) {
  msg <- 'Dependency manifest is not defined in app/R/dependencies.R.'
  write_log(msg)
  cat(msg, '\n', sep = '')
  quit(status = 11, save = 'no')
}

cran_packages <- unique(dependency_manifest$cran_runtime)
bioc_packages <- unique(dependency_manifest$bioconductor_runtime)
r_base_packages <- unique(dependency_manifest$r_base_runtime)
runtime_packages <- unique(c(cran_packages, bioc_packages, r_base_packages))
cache_path <- Sys.getenv('PROTEOPOSTZ_DEPENDENCY_CACHE', unset = '')
app_id <- Sys.getenv('PROTEOPOSTZ_APP_ID', unset = '')
cache_invalidation_marker <- if (nzchar(cache_path)) paste0(cache_path, '.invalid') else ''
missing <- runtime_packages[!vapply(runtime_packages, requireNamespace, logical(1), quietly = TRUE)]
missing_cran <- intersect(missing, cran_packages)
missing_bioc <- intersect(missing, bioc_packages)
missing_base <- intersect(missing, r_base_packages)

invalidate_current_app_cache <- function() {
  if (!nzchar(cache_path) || !nzchar(app_id) || !file.exists(cache_path)) return(invisible(FALSE))
  marker_written <- tryCatch({
    dir.create(dirname(cache_invalidation_marker), recursive = TRUE, showWarnings = FALSE)
    writeLines(app_id, cache_invalidation_marker, useBytes = TRUE)
    TRUE
  }, error = function(e) {
    write_log('Could not write dependency cache invalidation marker: ', conditionMessage(e))
    FALSE
  })
  existing <- tryCatch(readRDS(cache_path), error = function(e) NULL)
  if (is.list(existing) && identical(existing$app_id, app_id)) {
    removed <- isTRUE(unlink(cache_path) == 0L)
    if (removed) write_log('Removed previous dependency cache after a complete dependency check found missing packages: ', cache_path)
    else write_log('Could not remove the previous dependency cache after a complete dependency check found missing packages: ', cache_path)
    return(invisible(removed || marker_written))
  }
  invisible(marker_written)
}

if (length(missing) == 0) {
  write_log('Dependency check passed. Library paths: ', paste(.libPaths(), collapse = '; '))
  if (nzchar(cache_path) && nzchar(app_id)) {
    cache_tmp <- NULL
    cache_written <- tryCatch({
      packages <- setNames(lapply(runtime_packages, function(pkg) {
        package_dir <- find.package(pkg, quiet = TRUE)
        description <- file.path(package_dir, 'DESCRIPTION')
        info <- file.info(description)
        if (is.na(info$size) || is.na(info$mtime)) stop('package DESCRIPTION metadata could not be read: ', pkg)
        list(
          path = normalizePath(package_dir, winslash = '/', mustWork = TRUE),
          version = as.character(read.dcf(description, fields = 'Version')[1L, 1L]),
          description_size = unname(info$size),
          description_mtime = as.numeric(info$mtime)
        )
      }), runtime_packages)
      runtime_file_paths <- unique(c(
        Sys.getenv('PROTEOPOSTZ_RSCRIPT', unset = ''),
        file.path(R.home('bin'), 'R.dll'),
        file.path(R.home('etc'), c('Rprofile.site', 'Renviron.site'))
      ))
      runtime_files <- lapply(runtime_file_paths, function(path) {
        info <- file.info(path)
        list(
          path = normalizePath(path, winslash = '/', mustWork = FALSE),
          exists = !is.na(info$size),
          size = if (is.na(info$size)) NA_real_ else unname(info$size),
          mtime = if (is.na(info$mtime)) NA_real_ else as.numeric(info$mtime)
        )
      })
      names(runtime_files) <- basename(runtime_file_paths)
      cache <- list(
        schema = 1L,
        completed_utc = format(Sys.time(), tz = 'UTC', usetz = TRUE),
        app_id = app_id,
        app_root = normalizePath(root, winslash = '/', mustWork = TRUE),
        r_version = R.version.string,
        r_platform = R.version$platform,
        r_home = normalizePath(R.home(), winslash = '/', mustWork = TRUE),
        runtime_files = runtime_files,
        library_paths = normalizePath(.libPaths(), winslash = '/', mustWork = TRUE),
        packages = packages
      )
      cache_dir <- dirname(cache_path)
      dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
      cache_tmp <- tempfile('dependency-cache-', tmpdir = cache_dir, fileext = '.rds')
      saveRDS(cache, cache_tmp, version = 2)
      if (!file.rename(cache_tmp, cache_path)) stop('atomic cache rename failed')
      TRUE
    }, error = function(e) {
      if (!is.null(cache_tmp) && file.exists(cache_tmp)) unlink(cache_tmp)
      write_log('Dependency check passed, but cache write failed: ', conditionMessage(e))
      FALSE
    })
    if (cache_written) {
      if (nzchar(cache_invalidation_marker) && file.exists(cache_invalidation_marker)) unlink(cache_invalidation_marker)
      write_log('Successful dependency cache written: ', cache_path)
    }
  }
  cat('DEPENDENCY_CHECK_OK\n')
  quit(status = 0, save = 'no')
}

invalidate_current_app_cache()
write_log('Missing R packages: ', paste(missing, collapse = ', '))
if (length(missing_base) > 0) {
  write_log('Base R packages missing and not suitable for automatic installation: ', paste(missing_base, collapse = ', '))
}

if (!install_missing) {
  cat('MISSING_PACKAGES:', paste(missing, collapse = ','), '\n', sep = '')
  if (length(missing_cran) > 0) cat('MISSING_CRAN:', paste(missing_cran, collapse = ','), '\n', sep = '')
  if (length(missing_bioc) > 0) cat('MISSING_BIOC:', paste(missing_bioc, collapse = ','), '\n', sep = '')
  if (length(missing_base) > 0) cat('MISSING_SYSTEM:', paste(missing_base, collapse = ','), '\n', sep = '')
  quit(status = 20, save = 'no')
}

write_install_log('User confirmed installation for missing packages: ', paste(missing, collapse = ', '))
write_install_log('Target library: ', portable_lib)
if (length(missing_base) > 0) {
  write_install_log('Cannot auto-install base/system packages: ', paste(missing_base, collapse = ', '))
  cat('INSTALL_FAILED: base/system packages cannot be installed automatically: ', paste(missing_base, collapse = ', '), '\n', sep = '')
  quit(status = 30, save = 'no')
}

if (length(missing_cran) > 0) {
  write_install_log('Installing CRAN packages: ', paste(missing_cran, collapse = ', '))
  tryCatch(
    install.packages(missing_cran, lib = portable_lib, repos = 'https://cloud.r-project.org', dependencies = TRUE),
    error = function(e) {
      write_install_log('CRAN installation failed: ', conditionMessage(e))
      cat('INSTALL_FAILED:', conditionMessage(e), '\n', sep = '')
      quit(status = 31, save = 'no')
    }
  )
}

if (length(missing_bioc) > 0) {
  if (!requireNamespace('BiocManager', quietly = TRUE)) {
    write_install_log('Installing CRAN package BiocManager for Bioconductor installation')
    tryCatch(
      install.packages('BiocManager', lib = portable_lib, repos = 'https://cloud.r-project.org', dependencies = TRUE),
      error = function(e) {
        write_install_log('BiocManager installation failed: ', conditionMessage(e))
        cat('INSTALL_FAILED:', conditionMessage(e), '\n', sep = '')
        quit(status = 32, save = 'no')
      }
    )
  }
  write_install_log('Installing Bioconductor packages: ', paste(missing_bioc, collapse = ', '))
  tryCatch(
    BiocManager::install(missing_bioc, lib = portable_lib, ask = FALSE, update = FALSE),
    error = function(e) {
      write_install_log('Bioconductor installation failed: ', conditionMessage(e))
      cat('INSTALL_FAILED:', conditionMessage(e), '\n', sep = '')
      quit(status = 33, save = 'no')
    }
  )
}

missing_after <- runtime_packages[!vapply(runtime_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_after) > 0) {
  write_install_log('Packages still missing after installation: ', paste(missing_after, collapse = ', '))
  cat('INSTALL_FAILED: packages still missing after installation: ', paste(missing_after, collapse = ', '), '\n', sep = '')
  quit(status = 34, save = 'no')
}

write_install_log('Dependency installation completed successfully.')
write_log('Dependency check passed after installation. Library paths: ', paste(.libPaths(), collapse = '; '))
cat('INSTALL_OK\n')
quit(status = 0, save = 'no')
