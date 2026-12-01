#' Launch the SMRF pilot app
#'
#' Opens a Shiny app that walks through a pilot SMRF run on the bundled maize
#' example (or your own data): load markers, simulate or load a phenotype,
#' fit Stage 1, grow trees with a live timer, inspect feature importance and
#' run the permutation test. Needs the `shiny` and `bslib` packages.
#' @param ... Passed to [shiny::runApp()], e.g. `port` or `launch.browser`.
#' @export
#' @examples
#' if (interactive()) run_smrf_app()
run_smrf_app <- function(...) {
  for (p in c("shiny", "bslib"))
    if (!requireNamespace(p, quietly = TRUE)) stop("Please install.packages('", p, "') to run the app")
  dir <- system.file("app", package = "smrfR")
  if (!nzchar(dir)) stop("App folder not found; reinstall smrfR")
  shiny::runApp(dir, ...)
}
