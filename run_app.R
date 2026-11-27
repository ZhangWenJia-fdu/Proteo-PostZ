args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep('^--file=', args, value = TRUE)
root <- if (length(file_arg) > 0) dirname(normalizePath(sub('^--file=', '', file_arg[1]), winslash = '/', mustWork = TRUE)) else getwd()
portable_lib <- file.path(root, 'portable', 'Rlibs')
Sys.setenv(R_LIBS_USER = portable_lib)
.libPaths(unique(c(portable_lib, file.path(R.home('home'), 'library'))))
trailing_args <- commandArgs(trailingOnly = TRUE)
port_flag <- match('--port', trailing_args)
app_port <- 3840L
if (!is.na(port_flag)) {
  if (port_flag >= length(trailing_args)) stop('The --port argument requires a port number.', call. = FALSE)
  parsed_port <- suppressWarnings(as.integer(trailing_args[[port_flag + 1L]]))
  if (is.na(parsed_port) || parsed_port < 1L || parsed_port > 65535L) {
    stop('The --port argument must be an integer from 1 through 65535.', call. = FALSE)
  }
  app_port <- parsed_port
}
setwd(file.path(root, 'app'))
shiny::runApp('.', launch.browser = FALSE, host = '127.0.0.1', port = app_port)
