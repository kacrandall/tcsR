test_that("Shiny app loads data, builds a network and runs tests", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("bslib")
  skip_if_not_installed("DT")
  dir <- system.file("shiny", "tcsR", package = "tcsR")
  skip_if(!nzchar(dir), "app not installed")
  app <- shiny::shinyAppDir(dir)
  shiny::testServer(app, {
    session$setInputs(source = "example", example = "A. alacalufi 16S (localities)",
                      meta_file = NULL, meta_from_labels = TRUE)
    session$setInputs(load = 1)
    expect_s3_class(rv$input, "tcs_input")
    session$setInputs(prob = 0.95, limit = NA, connect_all = FALSE,
                      gaps = "missing", ambiguity = "missing")
    session$setInputs(build = 1)
    expect_s3_class(rv$net, "tcs_network")
    expect_equal(nrow(rv$net$haplotypes), 12)
    session$setInputs(test = "nested", phenotype = "group", ploidy = "haploid",
                      assoc_B = 49)
    session$setInputs(run_assoc = 1)
    expect_s3_class(assoc(), "nested_anova")
    session$setInputs(time_col = "group", time_bins = NA, oldest = "top",
                      absent = 0.6, planes = TRUE)
    expect_s3_class(time_plot(), "ggplot")
  })
})
