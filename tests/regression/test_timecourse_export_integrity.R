test_timecourse_export_integrity <- function(ctx) {
  # Explicit JSON expectations also cover the column length that enables batching.
  values <- list(c(1, NA_real_), c(TRUE, FALSE), c(1L, 2L), NULL, list(),
    character(), NA_character_, c("", "a,b", "\"", "\u4e2d\u6587", "a\nb"),
    matrix(1:4, 2), list(c("P1;P2", "P3"), NULL))
  expected <- c("[1,null]", "[true,false]", "[1,2]", "null", "[]", "[]", "[null]",
    '["","a,b","\\\"","\u4e2d\u6587","a\\nb"]', "[[1,3],[2,4]]", '[["P1;P2","P3"],null]')
  expect_equal(tc_serialize_list_col(rep(values, 13L)), rep(expected, 13L),
    "Long mixed list columns must preserve JSON structure, scalar type and missingness")
  expect_equal(tc_serialize_list_col(rep(values[1:2], 65L)), rep(expected[1:2], 65L),
    "Batching must not cast logical vectors to numeric")
  for (size in c(128L, 129L)) {
    expect_equal(tc_serialize_list_col(rep(c(values[1:2], list(as.Date("2026-12-19"))), length.out = size)),
      rep(c(expected[1:2], '["2026-12-19"]'), length.out = size),
      paste("Mixed and classed JSON entries at length", size))
  }
  expect_equal(tc_serialize_list_col(rep(list(matrix(1:4, 2)), 129L)),
    rep("[[1,3],[2,4]]", 129L), "Matrix entries must retain their rows")
  expect_equal(tc_serialize_list_col(list()), character(), "An empty column must stay empty")
}

test_timecourse_export_worker <- function(ctx) {
  root <- tempfile("export-worker-", tmpdir = ctx$outputs)
  stopifnot(dir.create(root))
  session <- basename(root)
  on.exit(tc_worker_cleanup_session(session), add = TRUE)
  payload <- list(root = root, ids = list(AnalysisRunID = "analysis-integrity"),
    tables = list(overall = data.frame(AnalysisID = "P1", Value = pi, IDs = I(list(c("P1;P2", NA_character_))))),
    figures = list(), details = list())
  start <- function(p = payload, timeout = 60) tc_worker_submit("export", p, session_token = session, timeout_sec = timeout)
  wait_for <- function(check) {
    deadline <- Sys.time() + 30
    while (!isTRUE(check()) && Sys.time() < deadline) Sys.sleep(.05)
    stopifnot(isTRUE(check()))
  }
  completed <- function(h) !h$process$is_alive()
  clean <- function(h) !h$process$is_alive() && !dir.exists(h$job_dir) && !dir.exists(h$export_staging)
  published <- function() list.files(root, "^manifest[.]json$", recursive = TRUE)

  for (scope in c("full", "summary", "selection", "custom")) {
    p <- payload
    p$scope <- scope
    if (scope == "selection") names(p$tables) <- "selection"
    before <- published()
    h <- start(p)
    wait_for(function() completed(h))
    stopifnot(identical(published(), before))
    done <- tc_worker_poll(h)
    expect_equal(done$status, "done", done$message %||% "Export worker failed to publish")
    man <- jsonlite::read_json(file.path(done$value, "manifest.json"))
    path <- file.path(done$value, paste0(names(p$tables), ".csv"))
    csv <- read.csv(path)
    expect_true(clean(h) && identical(man$Scope, scope) && length(man$Files) == 1L &&
      identical(man$Files[[1L]]$SHA256, ora_sha256(path)) &&
      identical(csv$AnalysisID, "P1") && abs(csv$Value - pi) < 1e-14 && identical(csv$IDs, '["P1;P2",null]'),
      paste("Verify published files and values for", scope))
    tc_worker_cancel(h)
    expect_true(file.exists(path) && tc_worker_poll(h)$status == "inactive", "A late cancellation cannot undo publication")
  }
  before <- published()

  # Pause inside rendering after the CSV has been written. The child process is real.
  signal <- file.path(root, "rendering")
  resume <- file.path(root, "resume")
  p <- payload
  figure <- function() {
    writeLines("rendering", signal)
    while (!file.exists(resume)) Sys.sleep(.05)
    graphics::plot.new()
  }
  environment(figure) <- list2env(list(signal = signal, resume = resume), parent = baseenv())
  p$figures <- list(figure)
  start_paused <- function() {
    unlink(c(signal, resume))
    h <- start(p)
    wait_for(function() file.exists(signal))
    stopifnot(file.exists(file.path(h$export_staging, "overall.csv")), identical(published(), before))
    h
  }

  h <- start_paused()
  tc_worker_cancel(h)
  expect_true(clean(h), sprintf("Cancel during PDF write must clean up (alive=%s, job=%s, staging=%s)",
    h$process$is_alive(), dir.exists(h$job_dir), dir.exists(h$export_staging)))
  h <- start_paused()
  h$timeout_sec <- 0
  expect_true(tc_worker_poll(h)$status == "timeout" && clean(h), "Timeout during write must remove staging")
  h <- start_paused()
  expect_true(tc_worker_poll(h, function() FALSE)$status == "stale_discarded" && clean(h),
    "Changing parent inputs while writing must discard staging")
  h <- start_paused()
  h$process$kill()
  wait_for(function() completed(h))
  expect_true(tc_worker_poll(h)$status == "error" && clean(h), "Abnormal exit must clean staging")
  h <- start_paused()
  stopifnot(dir.create(file.path(h$export_staging, "manifest.json")), file.create(resume))
  wait_for(function() completed(h))
  expect_true(tc_worker_poll(h)$status == "error" && clean(h), "A manifest write failure must clean staging")
  h <- start_paused()
  tc_worker_cleanup_session(session)
  expect_true(clean(h), "Ending the owning session must clean staging")
  h <- start_paused()
  tc_worker_cleanup_all()
  expect_true(clean(h), "Application shutdown must clean staging")

  h <- start()
  wait_for(function() completed(h))
  wrong_session <- h
  wrong_session$session_token <- "other-session"
  expect_true(tc_worker_poll(wrong_session)$status == "inactive" && dir.exists(h$export_staging),
    "An unrelated session cannot claim or discard a staged export")
  expect_true(tc_worker_poll(h, function() FALSE)$status == "stale_discarded" && clean(h),
    "A completed but stale worker must never publish")
  h <- start()
  wait_for(function() completed(h))
  tc_worker_cancel(h)
  expect_true(clean(h), "Cancellation after child completion but before parent publication must win")
  h <- start()
  wait_for(function() completed(h))
  csv <- file.path(h$export_staging, "overall.csv")
  bytes <- readBin(csv, "raw", n = file.size(csv))
  bytes[1L] <- as.raw(90L)
  writeBin(bytes, csv)
  expect_true(tc_worker_poll(h)$status == "error" && clean(h), "Same-size file corruption must fail before publication")
  expect_equal(published(), before, "Failed and abandoned exports must leave all earlier exports intact")
}
