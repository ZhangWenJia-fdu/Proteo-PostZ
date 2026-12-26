# Isolated background worker management for long-running ProteoPostZ time-course tasks.
# Uses pinned R/Rlibs via processx with OS process-tree termination on cancel, timeout, session end, and exit.

.tc_worker_registry <- new.env(hash = TRUE, parent = emptyenv())

tc_worker_resolve_rscript <- function() {
  env_bin <- trimws(Sys.getenv("PROTEOPOSTZ_RSCRIPT", unset = ""))
  if (nzchar(env_bin) && file.exists(env_bin)) {
    return(normalizePath(env_bin, winslash = "/", mustWork = TRUE))
  }
  exe <- if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
  candidates <- c(
    file.path(R.home("bin"), exe),
    file.path(R.home("bin"), "x64", exe),
    Sys.which(exe)
  )
  candidates <- candidates[nzchar(candidates) & file.exists(candidates)]
  if (!length(candidates)) stop("Unable to locate pinned Rscript executable for worker execution.", call. = FALSE)
  normalizePath(candidates[[1L]], winslash = "/", mustWork = TRUE)
}

tc_worker_resolve_app_paths <- function() {
  cwd <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
  if (file.exists(file.path(cwd, "R", "analysis_core.R"))) {
    return(list(app_dir = cwd, core_path = normalizePath(file.path(cwd, "R", "analysis_core.R"), winslash = "/", mustWork = TRUE)))
  }
  if (file.exists(file.path(cwd, "app", "R", "analysis_core.R"))) {
    return(list(
      app_dir = normalizePath(file.path(cwd, "app"), winslash = "/", mustWork = TRUE),
      core_path = normalizePath(file.path(cwd, "app", "R", "analysis_core.R"), winslash = "/", mustWork = TRUE)
    ))
  }
  stop("Unable to locate ProteoPostZ app/R/analysis_core.R for background worker.", call. = FALSE)
}

tc_worker_write_json_atomic <- function(obj, path) {
  tmp <- paste0(path, ".tmp.", Sys.getpid())
  writeLines(jsonlite::toJSON(obj, auto_unbox = TRUE, null = "null"), tmp, useBytes = TRUE)
  suppressWarnings(file.rename(tmp, path))
  if (file.exists(tmp)) unlink(tmp, force = TRUE)
  invisible(TRUE)
}

tc_worker_write_progress <- function(job_dir, pct, stage, message) {
  tc_worker_write_json_atomic(list(
    pct = as.numeric(pct),
    stage = as.character(stage),
    message = as.character(message),
    pid = Sys.getpid(),
    updated_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
  ), file.path(job_dir, "progress.json"))
}

tc_worker_assert_production_safe <- function(payload) {
  d_spec <- if (is.list(payload$design) && is.list(payload$design$spec)) payload$design$spec$design else if (is.list(payload$design)) payload$design$design else payload$design
  r_des <- if (is.list(payload$result)) payload$result$design else NULL
  r_spec <- if (is.list(r_des) && is.list(r_des$spec)) r_des$spec$design else if (is.list(r_des)) r_des$design else r_des
  if (isTRUE(payload$is_longitudinal) ||
      identical(d_spec, "repeated") ||
      identical(r_spec, "repeated") ||
      (is.list(payload$result) && isTRUE(payload$result$experimental)) ||
      (!is.null(payload$result) && isTRUE(tryCatch(timecourse_uses_within_subject_change(payload$result), error = function(e) FALSE)))) {
    stop("Longitudinal inference is disabled in this production build; worker execution blocked.", call. = FALSE)
  }
}

tc_worker_execute_job <- function(job_dir) {
  progress <- function(pct, stage, msg) tc_worker_write_progress(job_dir, pct, stage, msg)
  err_path <- file.path(job_dir, "error.json")
  res_path <- file.path(job_dir, "result.rds")
  done_path <- file.path(job_dir, "done.flag")

  tryCatch({
    progress(5, "init", "Worker started; reading serialized job payload...")
    payload <- readRDS(file.path(job_dir, "payload.rds"))
    tc_worker_assert_production_safe(payload)

    task <- as.character(payload$task %||% "")
    out <- if (identical(task, "statistics")) {
      progress(20, "prepare", "Preparing time-course expression scale and observation structure...")
      prepared <- prepare_timecourse_input(payload$data, payload$design, payload$scale_spec)
      progress(55, "fit", "Fitting empirical Bayes linear model and target contrasts...")
      fit <- fit_timecourse_limma(
        prepared,
        payload$run_id,
        alpha = payload$alpha %||% 0.05,
        confidence_level = payload$confidence_level %||% 0.95
      )
      progress(95, "finalize", "Writing statistical diagnostics and estimated profiles...")
      list(run = fit, observed = prepared$quantity)
    } else if (identical(task, "patterns")) {
      progress(20, "prepare", "Indexing dynamic profiles and condition curves...")
      pat <- classify_temporal_profiles(payload$result, payload$spec)
      progress(95, "finalize", "Finalizing pattern assignments and margins...")
      pat
    } else if (identical(task, "clustering")) {
      progress(20, "fit", "Selecting trajectories and fitting fuzzy clusters...")
      cluster_temporal_profiles(payload$result, payload$spec, payload$pattern)
    } else if (identical(task, "resource_download")) {
      ora_build_download(payload$staging, payload$key, payload$aspect, progress)
    } else if (identical(task, "resource_import")) {
      progress(25, "import", "Checking local resource files and manifest.")
      do.call(ora_stage_local, c(list(staging = payload$staging), payload$files))
    } else if (identical(task, "export")) {
      progress(15, "tables", sprintf("Assembling export tables (%s scope)...", payload$scope %||% "full"))
      tc_write_export(
        staging = payload$staging,
        ids = payload$ids,
        tables = payload$tables,
        figures = payload$figures,
        details = payload$details,
        scope = payload$scope %||% "full",
        width = payload$width %||% 9,
        height = payload$height %||% 6,
        progress_cb = function(pct, stage, msg) progress(pct, stage, msg)
      )
      progress(98, "finalize", "Export package staged for verification.")
      TRUE
    } else {
      stop("Unknown background worker task: ", task, call. = FALSE)
    }

    tmp_rds <- paste0(res_path, ".tmp")
    saveRDS(out, tmp_rds)
    if (!file.rename(tmp_rds, res_path)) stop("Unable to complete the worker result file.")
    writeLines("OK", done_path, useBytes = TRUE)
    progress(100, "done", "Task complete.")
  }, error = function(e) {
    tc_worker_write_json_atomic(list(
      error = conditionMessage(e),
      pid = Sys.getpid(),
      failed_at_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    ), err_path)
    quit(status = 1L, save = "no")
  })
}

tc_worker_submit <- function(task, payload, session_token = "default", dataset_token = 0L,
                             timeout_sec = 600, job_id = NULL) {
  if (!requireNamespace("processx", quietly = TRUE)) {
    stop("The processx package is required for isolated background tasks.", call. = FALSE)
  }
  payload$task <- task
  tc_worker_assert_production_safe(payload)
  if (is.null(job_id) || !nzchar(job_id)) {
    job_id <- paste0("job_", format(Sys.time(), "%Y%m%dT%H%M%S"), "_", sprintf("%05d", sample.int(99999L, 1L)))
  }
  if (!grepl("^[A-Za-z0-9_-]+$", job_id)) stop("Invalid worker identity.", call. = FALSE)
  job_dir <- file.path(tempdir(), paste0("proteopostz_tc_", job_id))
  if (!dir.create(job_dir, showWarnings = FALSE)) stop("Unable to reserve a worker directory.", call. = FALSE)
  norm_job <- normalizePath(job_dir, winslash = "/", mustWork = TRUE)
  handle <- list(job_id = job_id, job_dir = norm_job)
  submitted <- FALSE
  on.exit(if (!submitted) tc_worker_cleanup(handle), add = TRUE)
  if (task %in% c("resource_download", "resource_import")) {
    handle$resource_root <- payload$root
    handle$resource_staging <- payload$staging <- ora_cache_stage(payload$root)
  }
  if (identical(task, "export")) {
    handle$export_parent <- tc_export_parent(payload$root, payload$ids)
    # Keep staging on the destination volume so the parent can publish with one rename.
    staging <- tempfile(".partial-", tmpdir = normalizePath(payload$root, winslash = "/", mustWork = TRUE))
    if (!dir.create(staging)) stop("Unable to reserve an export staging directory.", call. = FALSE)
    handle$export_staging <- payload$staging <- staging
    handle$export_files <- c(paste0(names(Filter(Negate(is.null), payload$tables)), ".csv", recycle0 = TRUE),
      if (length(payload$figures)) "figures.pdf")
    handle$export_scope <- payload$scope %||% "full"
    handle$export_ids <- payload$ids
  }

  paths <- tc_worker_resolve_app_paths()
  rscript <- tc_worker_resolve_rscript()

  # 避免在 Shiny 事件线程压缩大规模模型轨迹。
  saveRDS(payload, file.path(norm_job, "payload.rds"), compress = !identical(task, "clustering"))
  cfg_path <- file.path(norm_job, "runner_cfg.rds")
  saveRDS(list(lib_paths = .libPaths(), core_path = paths$core_path, job_dir = norm_job), cfg_path)
  tc_worker_write_progress(norm_job, 1, "queued", sprintf("Spawning isolated R worker for %s...", task))

  runner_path <- file.path(norm_job, "run_worker.R")
  runner_lines <- c(
    "cfg <- readRDS(commandArgs(trailingOnly = TRUE)[[1L]])",
    ".libPaths(unique(c(cfg$lib_paths, .libPaths())))",
    "source(cfg$core_path, encoding = 'UTF-8')",
    "tc_worker_execute_job(cfg$job_dir)"
  )
  lib_str <- paste(.libPaths(), collapse = .Platform$path.sep)
  writeLines(runner_lines, runner_path, useBytes = TRUE)

  cur_env <- Sys.getenv()
  env_vec <- stats::setNames(as.character(cur_env), names(cur_env))
  env_vec[["R_LIBS_USER"]] <- lib_str
  env_vec[["PROTEOPOSTZ_WORKER"]] <- "1"

  stdout_log <- file.path(norm_job, "worker_stdout.log")
  stderr_log <- file.path(norm_job, "worker_stderr.log")

  proc <- processx::process$new(
    command = rscript,
    args = c("--vanilla", runner_path, cfg_path),
    wd = paths$app_dir,
    env = env_vec,
    stdout = stdout_log,
    stderr = stderr_log,
    cleanup = TRUE,
    cleanup_tree = TRUE
  )

  handle <- c(handle, list(
    task = task,
    session_token = as.character(session_token),
    dataset_token = dataset_token,
    stdout_log = stdout_log,
    stderr_log = stderr_log,
    started_at = proc.time()[["elapsed"]],
    timeout_sec = as.numeric(timeout_sec),
    process = proc,
    pid = proc$get_pid()
  ))
  assign(job_id, handle, envir = .tc_worker_registry)
  submitted <- TRUE
  handle
}

tc_worker_kill_tree <- function(handle) {
  proc <- handle$process
  if (is.null(proc)) return(invisible(TRUE))
  try({
    if (proc$is_alive()) {
      pid <- tryCatch(proc$get_pid(), error = function(e) NA_integer_)
      if (requireNamespace("ps", quietly = TRUE) && is.finite(pid)) {
        try({
          ph <- ps::ps_handle(pid)
          kids <- ps::ps_children(ph, recursive = TRUE)
          for (ch in rev(kids)) try(ps::ps_kill(ch), silent = TRUE)
        }, silent = TRUE)
      }
      try(proc$kill_tree(), silent = TRUE)
      if (proc$is_alive()) try(proc$kill(), silent = TRUE)
      try(proc$wait(timeout = 2000), silent = TRUE)
    }
  }, silent = TRUE)
  invisible(TRUE)
}

tc_worker_cleanup <- function(handle) {
  if (is.null(handle)) return(invisible(TRUE))
  tc_worker_kill_tree(handle)
  owned <- c(handle$export_staging, handle$resource_staging, handle$job_dir)
  # Windows can report process exit before the last staged file handle is released.
  for (attempt in seq_len(10L)) {
    owned <- owned[dir.exists(owned)]
    if (!length(owned)) break
    if (attempt > 1L) Sys.sleep(.05)
    unlink(owned, recursive = TRUE, force = TRUE, expand = FALSE)
  }
  if (any(dir.exists(owned))) warning("Unable to remove all temporary files for worker ", handle$job_id, call. = FALSE)
  if (!is.null(handle$job_id) && exists(handle$job_id, envir = .tc_worker_registry, inherits = FALSE)) {
    rm(list = handle$job_id, envir = .tc_worker_registry)
  }
  invisible(TRUE)
}

tc_worker_cancel <- function(handle) {
  if (!is.null(handle) && exists(handle$job_id, envir = .tc_worker_registry, inherits = FALSE)) {
    tc_worker_cleanup(handle)
  }
  invisible(TRUE)
}

tc_worker_verify_export <- function(handle) {
  staging <- handle$export_staging
  manifest <- jsonlite::read_json(file.path(staging, "manifest.json"))
  files <- vapply(manifest$Files, `[[`, "", "Name")
  if (anyDuplicated(files) || !setequal(files, handle$export_files) ||
      !identical(manifest$Scope, handle$export_scope) ||
      !identical(manifest$Identities, handle$export_ids) ||
      !setequal(list.files(staging, all.files = TRUE, no.. = TRUE), c("manifest.json", files))) {
    stop("Export verification failed: unexpected manifest or file list.", call. = FALSE)
  }
  for (entry in manifest$Files) {
    path <- file.path(staging, entry$Name)
    info <- file.info(path)
    if (!isFALSE(info$isdir) || !isTRUE(info$size == entry$Bytes) ||
        !identical(ora_sha256(path), entry$SHA256)) {
      stop("Export verification failed for ", entry$Name, ".", call. = FALSE)
    }
  }
}

tc_worker_poll <- function(handle, is_current = function() TRUE) {
  if (is.null(handle)) return(list(status = "idle"))
  if (!exists(handle$job_id, envir = .tc_worker_registry, inherits = FALSE)) {
    return(list(status = "inactive", message = "Task already handled."))
  }
  registered <- get(handle$job_id, envir = .tc_worker_registry, inherits = FALSE)
  if (!identical(handle$session_token, registered$session_token) ||
      !identical(handle$dataset_token, registered$dataset_token) ||
      !identical(handle$process, registered$process)) {
    return(list(status = "inactive", message = "Task does not belong to this session or input."))
  }
  elapsed <- proc.time()[["elapsed"]] - handle$started_at
  export <- identical(handle$task, "export")
  resource <- handle$task %in% c("resource_download", "resource_import")
  guarded <- export || resource || identical(handle$task, "clustering")
  if (guarded && !isTRUE(tryCatch(is_current(), error = function(e) FALSE))) {
    tc_worker_cleanup(handle)
    return(list(status = "stale_discarded", message = paste("Stale", handle$task, "discarded because inputs changed."), elapsed = elapsed))
  }
  prog_path <- file.path(handle$job_dir, "progress.json")
  prog <- if (file.exists(prog_path)) {
    # Windows may briefly deny access while the child replaces this advisory file.
    suppressWarnings(tryCatch(jsonlite::read_json(prog_path, simplifyVector = TRUE), error = function(e) NULL))
  } else NULL

  alive <- tryCatch(handle$process$is_alive(), error = function(e) FALSE)
  is_overdue <- function() is.finite(handle$timeout_sec) &&
    proc.time()[["elapsed"]] - handle$started_at > handle$timeout_sec
  timeout <- function() list(status = "timeout", message = sprintf(
    "Background %s task exceeded its timeout (%.2fs).", handle$task, handle$timeout_sec), elapsed = elapsed)
  if ((alive || guarded) && is_overdue()) {
    tc_worker_cleanup(handle)
    return(timeout())
  }
  if (alive) {
    return(list(
      status = "running",
      pct = prog$pct %||% 5,
      stage = prog$stage %||% "running",
      message = prog$message %||% sprintf("Running %s (%.1fs)...", handle$task, elapsed),
      elapsed = elapsed,
      pid = handle$pid
    ))
  }

  # Process finished; inspect result / error cleanly before cleanup
  done_path <- file.path(handle$job_dir, "done.flag")
  res_path <- file.path(handle$job_dir, "result.rds")
  err_path <- file.path(handle$job_dir, "error.json")
  exit_status <- tryCatch(handle$process$get_exit_status(), error = function(e) 1L)

  if (identical(exit_status, 0L) && file.exists(done_path) && file.exists(res_path)) {
    on.exit(tc_worker_cleanup(handle), add = TRUE)
    val <- tryCatch(readRDS(res_path), error = function(e) e)
    if (inherits(val, "error")) {
      return(list(status = "error", message = paste("Failed reading worker output:", conditionMessage(val))))
    }
    if (guarded && is_overdue()) return(timeout())
    if (export) {
      if (!isTRUE(val)) return(list(status = "error", message = "Missing worker export acknowledgement."))
      verified <- tryCatch(tc_worker_verify_export(handle), error = identity)
      if (inherits(verified, "error")) return(list(status = "error", message = conditionMessage(verified)))
      if (is_overdue()) return(timeout())
      # Shiny handles cancel, input changes and this commit on its event thread.
      # Once rename succeeds, later cancellation cannot remove the finished export.
      val <- tryCatch(tc_publish_export(handle$export_staging, handle$export_parent), error = identity)
      if (inherits(val, "error")) return(list(status = "error", message = conditionMessage(val)))
    }
    if (resource) {
      val <- tryCatch({
        m <- file.path(handle$resource_staging, "manifest.json")
        files <- ora_resolve_bundle_roles(list.files(handle$resource_staging, full.names = TRUE, all.files = TRUE, no.. = TRUE))
        manifest <- jsonlite::read_json(m)
        if (!identical(val, ora_sha256(m)) ||
            !identical(as.list(vapply(files$role_paths, ora_sha256, "")), manifest$SHA256[names(files$role_paths)]))
          ora_stop("The staged resource failed final integrity verification.")
        if (is_overdue()) return(timeout())
        ora_cache_publish(handle$resource_root, handle$resource_staging, val)
      }, error = identity)
      if (inherits(val, "error")) return(list(status = "error", message = conditionMessage(val)))
    }
    return(list(status = "done", value = val, elapsed = elapsed, pid = handle$pid))
  }

  err_info <- if (file.exists(err_path)) tryCatch(jsonlite::read_json(err_path, simplifyVector = TRUE), error = function(e) NULL) else NULL
  stderr_tail <- if (file.exists(handle$stderr_log)) {
    lines <- tryCatch(readLines(handle$stderr_log, warn = FALSE), error = function(e) character())
    paste(utils::tail(lines[nzchar(trimws(lines))], 6L), collapse = "\n")
  } else ""
  msg <- err_info$error %||% if (nzchar(stderr_tail)) stderr_tail else sprintf("Background worker exited with code %s.", as.character(exit_status))
  tc_worker_cleanup(handle)
  list(status = "error", message = msg, elapsed = elapsed)
}

tc_worker_cleanup_session <- function(session_token) {
  ids <- ls(envir = .tc_worker_registry, all.names = TRUE)
  for (id in ids) {
    h <- get(id, envir = .tc_worker_registry, inherits = FALSE)
    if (identical(h$session_token, as.character(session_token))) {
      tc_worker_cancel(h)
    }
  }
  invisible(TRUE)
}

tc_worker_cleanup_all <- function() {
  ids <- ls(envir = .tc_worker_registry, all.names = TRUE)
  for (id in ids) {
    h <- get(id, envir = .tc_worker_registry, inherits = FALSE)
    tc_worker_cancel(h)
  }
  invisible(TRUE)
}
