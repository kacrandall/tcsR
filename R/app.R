#' Run the tcsR Shiny app
#'
#' Opens the point-and-click interface: load aligned sequences (FASTA or
#' NEXUS) or haplotype-caller output with a metadata file, build the
#' statistical parsimony network, colour it by metadata, view temporal
#' networks, compute summary statistics, and run the genotype-phenotype
#' association and recombination tests.
#'
#' @param ... Passed to [shiny::runApp()] (for example `port` or
#'   `launch.browser`).
#' @return Called for its side effect.
#' @export
run_app <- function(...) {
  for (p in c("shiny", "bslib", "DT")) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop("the app needs the '", p, "' package: install.packages(\"", p, "\")",
           call. = FALSE)
    }
  }
  shiny::runApp(system.file("shiny", "tcsR", package = "tcsR"), ...)
}
