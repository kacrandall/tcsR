# tcsR Shiny app: input -> network -> time -> statistics -> association
library(shiny)
library(tcsR)

ex_file <- function(f) system.file("extdata", f, package = "tcsR")
examples <- list(
  "A. alacalufi 16S (localities)" = list(file = ex_file("A_alacalufi_16S.nex")),
  "HIV-1 env, LA transmission case" = list(file = ex_file("HIV_LA_env.fasta")),
  "Toy alignment" = list(file = ex_file("toy.fasta"))
)

label_metadata <- function(labels) {
  grp <- ifelse(grepl("_", labels), sub("^.*_", "", labels), NA)
  data.frame(sample = labels, group = grp, stringsAsFactors = FALSE)
}

meta_cols <- function(net) {
  if (is.null(net) || is.null(net$metadata)) return(character(0))
  setdiff(names(net$metadata), "sample")
}

ui <- bslib::page_navbar(
  title = "tcsR",
  fillable = FALSE,
  theme = bslib::bs_theme(version = 5, bootswatch = "flatly"),
  bslib::nav_panel(
    "1. Data",
    bslib::layout_sidebar(
      sidebar = bslib::sidebar(
        width = 340,
        radioButtons("source", "Input",
                     c("Example data" = "example",
                       "Aligned sequences (FASTA or NEXUS)" = "alignment",
                       "Haplotype caller output (NGS)" = "calls")),
        conditionalPanel(
          "input.source == 'example'",
          selectInput("example", NULL, names(examples))),
        conditionalPanel(
          "input.source == 'alignment'",
          fileInput("aln_file", "Alignment", accept = c(".fasta", ".fas", ".fa", ".nex", ".nexus")),
          checkboxInput("align", "Align first with MAFFT (unaligned input)", FALSE),
          textInput("sample_from", "Sample id from label (regular expression with one group, or 'label')",
                    "label")),
        conditionalPanel(
          "input.source == 'calls'",
          fileInput("call_files", "Caller output, one file per sample", multiple = TRUE),
          selectInput("caller", "Format", c("cliquesnv", "predicthaplo", "shorah", "viloca", "fasta")),
          radioButtons("weight", "Weights", c("Frequency (each sample sums to 1)" = "frequency",
                                              "Reads" = "reads"))),
        tags$hr(),
        fileInput("meta_file", "Metadata (CSV or TSV, first column = sample id)",
                  accept = c(".csv", ".tsv", ".txt")),
        checkboxInput("meta_from_labels", "No metadata file: use the text after the last '_' in labels as 'group'", TRUE),
        actionButton("load", "Load data", class = "btn-primary")
      ),
      bslib::card(bslib::card_header("Input"), verbatimTextOutput("input_summary")),
      bslib::card(bslib::card_header("Metadata"), DT::DTOutput("meta_table"))
    )
  ),
  bslib::nav_panel(
    "2. Network",
    bslib::layout_sidebar(
      sidebar = bslib::sidebar(
        width = 300,
        sliderInput("prob", "Parsimony probability", 0.80, 0.99, 0.95, 0.01),
        numericInput("limit", "Fixed connection limit (steps, blank = from probability)", NA, 1),
        selectInput("b", "States per site (b)",
                    c("2 (pegas, haplotypes; tcsR default)" = "2",
                      "3 (TCS 1.21)" = "3"), selected = "2"),
        checkboxInput("connect_all", "Connect all networks (long branches beyond the limit)", FALSE),
        selectInput("gaps", "Gaps", c("missing", "fifth")),
        selectInput("ambiguity", "Ambiguity codes", c("missing", "compatible")),
        actionButton("build", "Build network", class = "btn-primary"),
        tags$hr(),
        selectInput("color_by", "Colour by", c("(none)")),
        checkboxInput("interactive", "Interactive view", FALSE),
        checkboxInput("labels", "Haplotype labels", TRUE),
        checkboxInput("scale_bar", "Scale bar (mutational steps)", TRUE),
        numericInput("collapse", "Draw runs longer than this many steps as one labelled edge", 10, 2),
        tags$hr(),
        tags$b("Character changes"),
        tags$small(tags$p("Hover over a link in the interactive view to see its change.")),
        checkboxInput("mutations", "Label links with their changes", FALSE),
        selectInput("edge_colour", "Colour links by",
                    c("nothing" = "none", "transition / transversion" = "type",
                      "synonymous / nonsynonymous" = "effect")),
        conditionalPanel("input.edge_colour == 'effect'",
                         selectInput("frame", "Reading frame starts at column", 1:3)),
        textInput("highlight", "Highlight sites (alignment columns, e.g. 156, 570)", ""),
        numericInput("offset", "Add to column numbers (reference coordinates)", 0),
        downloadButton("dl_png", "PNG"), downloadButton("dl_pdf", "PDF"),
        downloadButton("dl_graphml", "GraphML")
      ),
      bslib::card(full_screen = TRUE, bslib::card_header("Network"),
                  conditionalPanel("!input.interactive", plotOutput("net_plot", height = "650px")),
                  conditionalPanel("input.interactive", visNetwork::visNetworkOutput("net_vis", height = "650px"))),
      bslib::card(bslib::card_header("Summary"), verbatimTextOutput("net_summary")),
      bslib::card(min_height = "320px", full_screen = TRUE,
                  bslib::card_header("Character changes on each link"),
                  DT::DTOutput("mut_table")),
      bslib::card(min_height = "260px", full_screen = TRUE,
                  bslib::card_header("Homoplasies: sites that change on more than one link"),
                  DT::DTOutput("homoplasy_table"))
    )
  ),
  bslib::nav_panel(
    "3. Time",
    bslib::layout_sidebar(
      sidebar = bslib::sidebar(
        width = 300,
        selectInput("time_col", "Time column", character(0)),
        numericInput("time_bins", "Bin a numeric time into this many intervals (blank = none)", NA, 2),
        radioButtons("oldest", "Earliest layer", c("top", "bottom")),
        sliderInput("absent", "Size of absent haplotypes", 0, 1, 0.6, 0.1),
        checkboxInput("planes", "Layer planes", TRUE),
        downloadButton("dl_time", "PNG")
      ),
      bslib::card(full_screen = TRUE, bslib::card_header("Temporal network"),
                  plotOutput("time_plot", height = "700px")),
      bslib::card(bslib::card_header("Haplotypes through time"), DT::DTOutput("time_table"))
    )
  ),
  bslib::nav_panel(
    "4. Statistics",
    bslib::layout_sidebar(
      sidebar = bslib::sidebar(
        width = 300,
        selectInput("stat_by", "Group by", c("(all sequences)")),
        actionButton("run_stats", "Diversity and neutrality", class = "btn-primary"),
        tags$hr(),
        selectInput("struct_by", "Population structure by", character(0)),
        numericInput("struct_B", "Permutations", 999, 99),
        actionButton("run_struct", "AMOVA, F_ST, Snn"),
        tags$hr(),
        selectInput("hwe_ind", "Individual column (diploid, phased)", c("sample")),
        actionButton("run_hwe", "Hardy-Weinberg")
      ),
      bslib::card(min_height = "320px", full_screen = TRUE,
                  bslib::card_header("Diversity and neutrality"), DT::DTOutput("stats_table")),
      bslib::card(min_height = "360px", full_screen = TRUE,
                  bslib::card_header("Population structure"), verbatimTextOutput("struct_out")),
      bslib::card(min_height = "520px", full_screen = TRUE,
                  bslib::card_header("Mismatch distribution"), plotOutput("mismatch_plot", height = "480px")),
      bslib::card(min_height = "240px", bslib::card_header("Hardy-Weinberg"), verbatimTextOutput("hwe_out"))
    )
  ),
  bslib::nav_panel(
    "5. Association",
    bslib::layout_sidebar(
      sidebar = bslib::sidebar(
        width = 320,
        selectInput("test", "Test",
                    c("Nested ANOVA on the cladogram" = "nested",
                      "Tree scanning" = "treescan",
                      "omeClust communities" = "omeclust",
                      "deepBreaks (machine learning)" = "deepbreaks")),
        selectInput("phenotype", "Phenotype (metadata column)", character(0)),
        conditionalPanel("input.test == 'nested'",
                         radioButtons("ploidy", "Data", c("haploid", "diploid"))),
        conditionalPanel("input.test == 'treescan'",
                         selectInput("ts_ind", "Individual column (diploid; blank = haploid)", c(""))),
        conditionalPanel("input.test == 'omeclust'",
                         selectInput("resolution", "Resolution", c("low", "medium", "high"))),
        conditionalPanel("input.test == 'deepbreaks'",
                         numericInput("cv", "Cross-validation folds", 10, 2)),
        numericInput("assoc_B", "Permutations", 999, 99),
        actionButton("run_assoc", "Run test", class = "btn-primary"),
        tags$small(textOutput("tool_note"))
      ),
      bslib::card(full_screen = TRUE, bslib::card_header("Result"), verbatimTextOutput("assoc_out")),
      bslib::card(bslib::card_header("Network coloured by the phenotype"),
                  plotOutput("assoc_plot", height = "450px"))
    )
  ),
  bslib::nav_panel(
    "6. Recombination",
    bslib::layout_sidebar(
      sidebar = bslib::sidebar(
        width = 280,
        numericInput("rec_nb", "Nearest networks to consider as parents", 3, 2),
        numericInput("rec_min", "Minimum informative sites", 4, 2),
        actionButton("run_rec", "Run test", class = "btn-primary"),
        tags$small("Uses the network built at the parsimony limit (Crandall & Templeton 1999).")
      ),
      bslib::card(full_screen = TRUE, bslib::card_header("Recombination test"),
                  verbatimTextOutput("rec_out"))
    )
  ),
  bslib::nav_panel(
    "About",
    bslib::card(
      tags$h4("tcsR"),
      tags$p("Statistical parsimony haplotype networks (Templeton, Crandall & Sing 1992; Clement, Posada & Crandall 2000) ",
             "with NGS haplotype calling, summary statistics, temporal networks (Prost & Anderson 2011), ",
             "genotype-phenotype association tests (Templeton et al. 1987, 1988; Templeton & Sing 1993; ",
             "tree scanning, Templeton et al. 2005; omeClust; deepBreaks) and a test for recombination ",
             "(Crandall & Templeton 1999)."),
      tags$p("Everything in this app is also available from R; see the package vignettes.")
    )
  )
)

server <- function(input, output, session) {
  rv <- reactiveValues(input = NULL, net = NULL, limit_net = NULL)

  observeEvent(input$load, {
    res <- tryCatch({
      md <- if (!is.null(input$meta_file)) read_metadata(input$meta_file$datapath) else NULL
      if (input$source == "example") {
        a <- read_alignment(examples[[input$example]]$file)
        if (is.null(md)) md <- label_metadata(rownames(a))
        input_alignment(examples[[input$example]]$file, metadata = md)
      } else if (input$source == "alignment") {
        req(input$aln_file)
        f <- input$aln_file
        path <- file.path(dirname(f$datapath), f$name)
        file.copy(f$datapath, path, overwrite = TRUE)
        a <- read_alignment(path, align = input$align)
        if (is.null(md) && input$meta_from_labels) md <- label_metadata(rownames(a))
        input_alignment(a, metadata = md, sample_from = input$sample_from)
      } else {
        req(input$call_files)
        fl <- input$call_files
        calls <- lapply(seq_len(nrow(fl)), function(i) {
          # keep the uploaded name: window callers take the region from it
          named <- file.path(tempfile("upload"), fl$name[i])
          dir.create(dirname(named), showWarnings = FALSE, recursive = TRUE)
          file.copy(fl$datapath[i], named)
          read_calls(named, caller = input$caller,
                     sample = sub("\\.[^.]*$", "", fl$name[i]))
        })
        input_calls(calls, metadata = md, weight = input$weight)
      }
    }, error = function(e) e)
    if (inherits(res, "error")) {
      showNotification(conditionMessage(res), type = "error", duration = 10)
      return()
    }
    rv$input <- res
    rv$net <- NULL
    showNotification("Data loaded. Build the network on the Network tab.", type = "message")
  })

  output$input_summary <- renderPrint({
    req(rv$input)
    print(rv$input)
  })
  output$meta_table <- DT::renderDT({
    req(rv$input)
    md <- rv$input$metadata
    if (is.null(md)) return(NULL)
    DT::datatable(md, options = list(pageLength = 10, scrollX = TRUE))
  })

  observeEvent(input$build, {
    req(rv$input)
    lim <- if (is.na(input$limit)) NULL else input$limit
    withProgress(message = "Building network", {
      res <- tryCatch(tcs(rv$input, prob = input$prob, limit = lim,
                          b = as.numeric(input$b %||% 2),
                          connect_all = input$connect_all, gaps = input$gaps,
                          ambiguity = input$ambiguity), error = function(e) e)
    })
    if (inherits(res, "error")) {
      showNotification(conditionMessage(res), type = "error", duration = 10)
      return()
    }
    rv$net <- res
    rv$limit_net <- if (input$connect_all) NULL else res
  })

  observe({
    cols <- meta_cols(rv$net %||% rv$input)
    updateSelectInput(session, "color_by", choices = c("(none)", cols))
    updateSelectInput(session, "time_col", choices = cols)
    updateSelectInput(session, "stat_by", choices = c("(all sequences)", cols))
    updateSelectInput(session, "struct_by", choices = cols)
    updateSelectInput(session, "hwe_ind", choices = c("sample", cols))
    updateSelectInput(session, "phenotype", choices = cols)
    updateSelectInput(session, "ts_ind", choices = c("", "sample", cols))
  })

  hl_sites <- reactive({
    v <- suppressWarnings(as.integer(strsplit(input$highlight %||% "", "[,; ]+")[[1]]))
    v <- v[!is.na(v)]
    if (length(v)) v else NULL
  })
  net_plot <- reactive({
    req(rv$net)
    cb <- if (identical(input$color_by, "(none)")) NULL else input$color_by
    plot(rv$net, labels = input$labels, scale_bar = input$scale_bar,
         collapse = input$collapse, color_by = cb,
         mutations = isTRUE(input$mutations), offset = input$offset %||% 0,
         highlight_sites = hl_sites(), edge_colour = input$edge_colour %||% "none",
         frame = as.integer(input$frame %||% 1))
  })
  output$mut_table <- DT::renderDT({
    req(rv$net)
    fr <- if (identical(input$edge_colour, "effect")) as.integer(input$frame) else NULL
    m <- edge_mutations(rv$net, offset = input$offset %||% 0, frame = fr)
    DT::datatable(m, rownames = FALSE, filter = "top",
                  options = list(pageLength = 10, scrollX = TRUE))
  })
  output$homoplasy_table <- DT::renderDT({
    req(rv$net)
    DT::datatable(homoplasy_sites(rv$net, offset = input$offset %||% 0),
                  rownames = FALSE, options = list(pageLength = 10, scrollX = TRUE))
  })
  output$net_plot <- renderPlot(net_plot(), res = 96)
  output$net_vis <- visNetwork::renderVisNetwork({
    req(rv$net)
    cb <- if (identical(input$color_by, "(none)")) NULL else input$color_by
    plot(rv$net, interactive = TRUE, color_by = cb,
         mutations = isTRUE(input$mutations), offset = input$offset %||% 0,
         highlight_sites = hl_sites())
  })
  output$net_summary <- renderPrint({
    req(rv$net)
    summary(rv$net)
  })
  output$dl_png <- downloadHandler("tcs_network.png", function(file)
    ggplot2::ggsave(file, net_plot(), width = 9, height = 8, dpi = 300, bg = "white"))
  output$dl_pdf <- downloadHandler("tcs_network.pdf", function(file)
    ggplot2::ggsave(file, net_plot(), width = 9, height = 8))
  output$dl_graphml <- downloadHandler("tcs_network.graphml", function(file)
    export_network(rv$net, file, "graphml"))

  time_plot <- reactive({
    req(rv$net, input$time_col)
    br <- if (is.na(input$time_bins)) NULL else input$time_bins
    plot_temporal(rv$net, input$time_col, breaks = br, oldest = input$oldest,
                  absent = input$absent, planes = input$planes)
  })
  output$time_plot <- renderPlot(time_plot(), res = 96)
  output$time_table <- DT::renderDT({
    req(rv$net, input$time_col)
    br <- if (is.na(input$time_bins)) NULL else input$time_bins
    tl <- time_layers(rv$net, input$time_col, breaks = br)
    DT::formatRound(DT::datatable(tl$summary, rownames = FALSE,
                                  options = list(dom = "t")), "Hd", 3)
  })
  output$dl_time <- downloadHandler("temporal_network.png", function(file)
    ggplot2::ggsave(file, time_plot(), width = 8, height = 9, dpi = 300, bg = "white"))

  stats_res <- eventReactive(input$run_stats, {
    req(rv$net)
    by <- if (identical(input$stat_by, "(all sequences)")) NULL else input$stat_by
    diversity_stats(rv$net, by = by)
  })
  output$stats_table <- DT::renderDT({
    s <- stats_res()
    num <- vapply(s, is.numeric, TRUE)
    s[num] <- lapply(s[num], signif, 4)
    DT::datatable(s, rownames = FALSE, options = list(scrollX = TRUE, dom = "t"))
  })
  output$mismatch_plot <- renderPlot({
    req(rv$net, input$run_stats > 0)
    by <- if (identical(input$stat_by, "(all sequences)")) NULL else input$stat_by
    plot(mismatch_distribution(rv$net, by = by))
  }, res = 96)
  output$struct_out <- renderPrint({
    input$run_struct
    isolate({
      req(rv$net, input$struct_by, input$run_struct > 0)
      tryCatch({
        print(amova_test(rv$net, input$struct_by, B = input$struct_B))
        cat("\n"); print(pairwise_fst(rv$net, input$struct_by, B = input$struct_B))
        cat("\n"); print(snn_test(rv$net, input$struct_by, B = input$struct_B))
      }, error = function(e) cat("Error:", conditionMessage(e)))
    })
  })
  output$hwe_out <- renderPrint({
    input$run_hwe
    isolate({
      req(rv$net, input$run_hwe > 0)
      tryCatch(print(hwe_test(rv$net, individual = input$hwe_ind)),
               error = function(e) cat("Error:", conditionMessage(e)))
    })
  })

  output$tool_note <- renderText({
    switch(input$test,
           omeclust = if (nzchar(getOption("tcsR.omeclust", Sys.which("omeClust")))) "" else
             "omeClust was not found: pip install omeClust",
           deepbreaks = if (nzchar(getOption("tcsR.deepbreaks", Sys.which("deepBreaks")))) "" else
             "deepBreaks was not found: pip install deepBreaks \"pandas<2.3\" \"scikit-learn<1.6\"",
           "")
  })
  assoc <- eventReactive(input$run_assoc, {
    req(rv$net, input$phenotype)
    withProgress(message = "Running test", {
      tryCatch(switch(input$test,
        nested = nested_anova(rv$net, input$phenotype, ploidy = input$ploidy,
                              B = input$assoc_B),
        treescan = tree_scan(rv$net, input$phenotype,
                             individual = if (nzchar(input$ts_ind)) input$ts_ind else NULL,
                             B = input$assoc_B),
        omeclust = omeclust_test(rv$net, by = input$phenotype,
                                 resolution = input$resolution, B = input$assoc_B),
        deepbreaks = deepbreaks_test(rv$net, input$phenotype, cv = input$cv)),
        error = function(e) e)
    })
  })
  output$assoc_out <- renderPrint({
    r <- assoc()
    if (inherits(r, "error")) cat("Error:", conditionMessage(r)) else print(r)
  })
  output$assoc_plot <- renderPlot({
    r <- assoc()
    req(rv$net, input$phenotype)
    if (input$test == "omeclust" && !inherits(r, "error")) {
      plot(r$net, color_by = "omeclust", labels = FALSE)
    } else {
      plot(rv$net, color_by = input$phenotype, labels = FALSE)
    }
  }, res = 96)

  output$rec_out <- renderPrint({
    input$run_rec
    isolate({
      req(rv$input, input$run_rec > 0)
      net <- rv$limit_net %||% tcs(rv$input, prob = input$prob,
                                   b = as.numeric(input$b %||% 2))
      tryCatch(print(recombination_test(net, neighbours = input$rec_nb,
                                        min_sites = input$rec_min)),
               error = function(e) cat("Error:", conditionMessage(e)))
    })
  })
}

`%||%` <- function(a, b) if (is.null(a)) b else a

shinyApp(ui, server)
