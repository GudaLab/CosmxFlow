# VST-style staged trajectory controls with independent learned and ordered results.
xs_trajectory_label_ui <- function(prefix, groups = TRUE, roots = FALSE) {
  tagList(checkboxInput(paste0(prefix, "_groups"), "Label identity groups", groups),
    checkboxInput(paste0(prefix, "_branches"), "Label branch points", TRUE),
    checkboxInput(paste0(prefix, "_roots"), "Label roots", roots),
    checkboxInput(paste0(prefix, "_leaves"), "Label leaves", FALSE))
}
xs_trajectory_workflow_ui <- function() {
  tabItem("trajectory", tags$h2("Trajectory and pseudotime analysis"), xs_stage_ui("trajectory"),
    fluidRow(box(width = 12, status = "primary", title = "1. Learn trajectory",
      selectInput("trajectory_root_source", "Cell identity method", choices = character()),
      numericInput("trajectory_k", "Monocle UMAP neighbors", 20, 2, 100),
      checkboxInput("trajectory_partition", "Use Monocle partitions", TRUE),
      checkboxInput("trajectory_close_loop", "Allow closed graph loops", TRUE),
      xs_trajectory_label_ui("trajectory_graph", FALSE, TRUE),
      actionButton("learn_trajectory", "Learn trajectory", class = "btn-accent btn-block"))),
    fluidRow(box(width = 12, status = "primary", title = "2. Order cells in pseudotime",
      selectInput("trajectory_root", "Root identity", choices = character()),
      xs_trajectory_label_ui("trajectory_time"),
      actionButton("order_trajectory", "Order cells / build pseudotime", class = "btn-primary btn-block"))),
    fluidRow(box(width = 12, status = "primary", title = "3. Find trajectory-associated genes",
      selectInput("trajectory_neighbor_graph", "Neighbor graph",
        c("Principal graph" = "principal_graph", "KNN" = "knn")),
      actionButton("run_trajectory_genes", "Find genes", class = "btn-primary btn-block"),
      xs_help("Monocle graph_test measures expression autocorrelation on the chosen graph. It does not establish a gene's biological function."))),
    fluidRow(box(width = 12, status = "primary", title = "4. Plot top or selected genes",
      selectInput("trajectory_gene_n", "Number of genes", c(stats::setNames(1:10, 1:10), "Gene list" = "gene_name_list"), selected = 5),
      textAreaInput("trajectory_gene_list", "Gene names, separated by commas or new lines", rows = 4),
      actionButton("run_trajectory_plots", "Plot genes", class = "btn-primary btn-block"),
      tags$hr(), selectizeInput("trajectory_gene", "One gene along pseudotime", choices = character()),
      checkboxInput("trajectory_gene_points", "Show cells on gene trend", TRUE))),
    fluidRow(box(width = 12, status = "primary", title = "Trajectory status",
      tags$p("The learned graph stays colored by the selected identity. Ordering cells adds pseudotime in the panels below without relearning the graph."),
      xs_help("Cells in unrooted partitions retain missing pseudotime. Ordering is exploratory and requires biological evidence for direction or lineage."),
      uiOutput("trajectory_summary"))),
    fluidRow(xs_plot_box_ui("trajectory_graph", "Learned Monocle trajectory graph")),
    fluidRow(xs_plot_box_ui("trajectory_umap", "Cells plotted in pseudotime")),
    fluidRow(xs_plot_box_ui("trajectory_ordered_groups", "Cells ordered by identity and pseudotime")),
    fluidRow(xs_plot_box_ui("trajectory_spatial", "Pseudotime with spatial images")),
    fluidRow(xs_table_box_ui("trajectory_genes", "Trajectory-associated genes — Monocle graph test")),
    fluidRow(xs_plot_box_ui("trajectory_features", "Selected genes on UMAP", 600)),
    fluidRow(xs_plot_box_ui("trajectory_gene_spatial", "Selected genes with spatial images", 600)),
    fluidRow(xs_plot_box_ui("trajectory_gene_trends", "Selected genes along pseudotime", 600)),
    fluidRow(xs_plot_box_ui("trajectory_gene_plot", "One gene along pseudotime")),
    fluidRow(xs_table_box_ui("trajectory_table", "Per-cell pseudotime")))
}
xs_trajectory_test_genes <- function(model, neighbor_graph = "principal_graph", progress = NULL) {
  xs_trajectory_validate_model(model, ordered = TRUE)
  neighbor_graph <- match.arg(neighbor_graph, c("principal_graph", "knn"))
  if (is.function(progress)) progress(.1, "Test gene autocorrelation on the trajectory graph")
  z <- as.data.frame(monocle3::graph_test(model$cds, neighbor_graph = neighbor_graph,
    cores = 1L, verbose = FALSE))
  z$gene <- rownames(z); rownames(z) <- NULL
  z <- z[order(z$q_value, -z$morans_I, na.last = TRUE), , drop = FALSE]
  if (is.function(progress)) progress(1, "Trajectory gene tests complete")
  z
}
xs_trajectory_selected_genes <- function(obj, results, n = "5", text = "") {
  if (identical(as.character(n), "gene_name_list")) genes <- xs_parse_gene_list(text) else {
    n <- suppressWarnings(as.integer(n))
    if (length(n) != 1L || is.na(n) || n < 1L || n > 10L) stop("Select 1–10 genes or a gene list.")
    if (is.null(results)) stop("Run Find genes first, or choose Gene list.")
    z <- results[is.finite(results$q_value) & is.finite(results$morans_I) & results$morans_I > 0, , drop = FALSE]
    genes <- head(z$gene[order(z$q_value, -z$morans_I)], n)
    if (!length(genes)) stop("No genes with positive trajectory autocorrelation. Use a measured gene list to explore expression.")
  }
  xs_validate_genes(obj, genes, max_genes = 10L)
}
xs_trajectory_panels <- function(ds, model, genes, progress = NULL) {
  xs_trajectory_validate_model(model, ordered = TRUE)
  genes <- xs_validate_genes(ds$object, genes, max_genes = 10L)
  if (is.function(progress)) progress(.1, "Plot selected genes on UMAP")
  feature <- Seurat::FeaturePlot(xs_ensure_normalized(ds$object), features = genes,
    reduction = "umap", ncol = min(3L, length(genes)), keep.scale = "all")
  if (is.function(progress)) progress(.4, "Plot selected genes with spatial images")
  spatial <- patchwork::wrap_plots(lapply(genes, function(g)
    xs_spatial_plot(ds, feature = g, show_image = TRUE, show_boundaries = FALSE,
      title = g)), ncol = min(2L, length(genes)))
  if (is.function(progress)) progress(.7, "Plot expression trends along pseudotime")
  trend <- patchwork::wrap_plots(lapply(genes, function(g)
    xs_trajectory_gene_plot(ds$object, model, g, show_points = FALSE)), ncol = min(2L, length(genes)))
  list(feature = feature, spatial = spatial, trend = trend, genes = genes)
}
xs_trajectory_groups_plot <- function(model, group_by = "seurat_clusters") {
  xs_trajectory_validate_model(model, ordered = TRUE)
  z <- xs_trajectory_metadata(model)
  md <- as.data.frame(SummarizedExperiment::colData(model$cds))
  if (!group_by %in% names(md)) stop("Selected trajectory identity is unavailable.")
  z$identity <- as.character(md[z$cell, group_by])
  z <- z[is.finite(z$xs_pseudotime), , drop = FALSE]
  ggplot2::ggplot(z, ggplot2::aes(xs_pseudotime,
    reorder(identity, xs_pseudotime, stats::median), fill = identity)) +
    ggplot2::geom_boxplot(show.legend = FALSE) + ggplot2::theme_classic() +
    ggplot2::labs(x = "Scaled pseudotime", y = "Identity",
      title = "Identities ordered by median pseudotime", caption = "Unreachable cells are excluded.")
}
xs_trajectory_workflow_server <- function(input, output, session, rv, registry, run_job) {
  observeEvent(input$trajectory_neighbor_graph, {
    rv$trajectory_genes <- NULL; rv$trajectory_panels <- NULL
  }, ignoreInit = TRUE)
  observeEvent(input$run_trajectory_genes, {
    req(rv$trajectory_model, isTRUE(rv$trajectory_ordered))
    tryCatch(run_job("trajectory", "Find trajectory-associated genes", function(tick)
      xs_trajectory_test_genes(rv$trajectory_model, input$trajectory_neighbor_graph %||% "principal_graph",
        function(frac, label) tick(label, frac)), function(z) {
          rv$trajectory_genes <- z; rv$trajectory_panels <- NULL
        }, fields = "trajectory_neighbor_graph"),
      error = function(e) showNotification(xs_error_message(e), type = "error"))
  })
  observeEvent(input$run_trajectory_plots, {
    req(rv$dataset, rv$trajectory_model, isTRUE(rv$trajectory_ordered))
    tryCatch(run_job("trajectory", "Plot trajectory genes", function(tick) {
      genes <- xs_trajectory_selected_genes(rv$dataset$object, rv$trajectory_genes,
        input$trajectory_gene_n %||% "5", input$trajectory_gene_list %||% "")
      xs_trajectory_panels(rv$dataset, rv$trajectory_model, genes, function(frac, label) tick(label, frac))
    }, function(z) rv$trajectory_panels <- z, fields = c("trajectory_gene_n", "trajectory_gene_list")),
      error = function(e) showNotification(xs_error_message(e), type = "error"))
  })
  xs_plot_box_server("trajectory_ordered_groups", function() if (isTRUE(rv$trajectory_ordered))
    xs_trajectory_groups_plot(rv$trajectory_model, input$trajectory_root_source %||% "seurat_clusters"),
    registry, "Trajectory_ordered_identities", "Trajectory")
  xs_table_box_server("trajectory_genes", function() rv$trajectory_genes, registry,
    "Trajectory_gene_tests", "Trajectory")
  for (name in c(trajectory_features = "feature", trajectory_gene_spatial = "spatial", trajectory_gene_trends = "trend")) local({
    field <- name
    panel_id <- c(feature = "trajectory_features", spatial = "trajectory_gene_spatial", trend = "trajectory_gene_trends")[[field]]
    xs_plot_box_server(panel_id, function() rv$trajectory_panels[[field]], registry,
      paste0("Trajectory_genes_", field), "Trajectory", 12, 10)
  })
}

xs_communication_workflow_ui <- function() {
  paired <- function(left, right) fluidRow(class = "csmi-communication-pair", column(6, left), column(6, right))
  tabItem("communication", tags$h2("Cell-cell communication"), xs_stage_ui("communication"),
    fluidRow(class = "csmi-communication-step",
      column(4, class = "csmi-settings-column",
        box(width = 12, title = "Cell-cell communication parameters (CellChat)", status = "primary", solidHeader = TRUE,
          selectInput("cc_input_data", "Input data", c("Current single or multiple sample analysis" = "current")),
          selectInput("lr_group", "Select the cell type method", choices = character()),
          selectInput("cc_species", "Organism", c("Human" = "human", "Mouse" = "mouse")),
          numericInput("cc_pct", "Threshold of the fraction of cells expressed", 0, 0, 1, .01),
          numericInput("cc_fc", "Threshold of log fold change", 0, 0, 5, .1),
          numericInput("cc_p", "Threshold of P values", .05, .001, 1, .01),
          selectInput("cc_mean", "Method for average gene expression per cell group",
            c("triMean", "truncatedMean", "thresholdedMean", "median"), selected = "truncatedMean"),
          numericInput("cc_trim", "Trim fraction for truncatedMean", .1, 0, .45, .01),
          selectInput("cc_distance", "distance.use", c("Yes" = "TRUE", "No" = "FALSE"), selected = "FALSE"),
          selectInput("cc_scale", "scale.distance", c("1" = 1, "0.1" = .1, "0.01" = .01, "0.001" = .001, "0.11" = .11, "0.011" = .011), selected = .1),
          numericInput("cc_range", "Maximum interaction / diffusion length of ligands (microns)", 250, 1, 1000),
          selectInput("cc_contact", "contact.dependent", c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE"),
          numericInput("cc_contact_range", "Contact center-to-center distance (microns)", 100, 1, 1000),
          numericInput("cc_min_cells", "Minimum cells required in each cell group", 10, 3, 1000),
          numericInput("cc_k", "Communication pattern k-value", 2, 2, 10),
          selectInput("cc_labels", "Show label", c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE"),
          actionButton("run_cellchat", "Cell-Cell communication analysis", icon = icon("play"), class = "btn-primary btn-block"),
          xs_help("CellChat runs separately for each sample. Registered coordinates are in microns. Targeted panels cover part of the database; check measured-pair coverage."),
          textOutput("cc_analysis_status")),
        box(width = 12, title = "Sample", status = "primary", solidHeader = TRUE,
          selectInput("cc_sample", "Sample for network results", choices = character()))),
      column(8, class = "csmi-results-column",
        paired(xs_plot_box_ui("cc_count", "Interactions plot with counts"),
          xs_plot_box_ui("cc_weight", "Interactions plot with weights / strength")),
        xs_plot_box_ui("cc_heatmap", "Interaction heatmap", 600),
        paired(xs_plot_box_ui("cc_incoming", "Incoming signaling patterns", 550),
          xs_plot_box_ui("cc_outgoing", "Outgoing signaling patterns", 550)),
        paired(xs_plot_box_ui("cc_patterns_in", "Incoming communication pattern of target cells", 550),
          xs_plot_box_ui("cc_patterns_out", "Outgoing communication pattern of secreting cells", 550)),
        xs_table_box_ui("cc_interactions", "Interaction table"),
        xs_table_box_ui("cc_diagnostics", "Sample status and measured-panel coverage"))),
    fluidRow(class = "csmi-communication-step",
      column(4, class = "csmi-settings-column",
        box(width = 12, title = "Visualize selected signaling pathway", status = "primary", solidHeader = TRUE,
          selectInput("cc_pathway", "Signaling pathway", choices = character()),
          selectInput("cc_path_labels", "Show label", c("Yes" = "TRUE", "No" = "FALSE"), selected = "TRUE"),
          selectizeInput("cc_receivers", "Receiver identities for hierarchy plot", choices = character(), multiple = TRUE),
          actionButton("run_cellchat_pathway", "Visualize selected pathway", icon = icon("play"), class = "btn-primary btn-block"),
          textOutput("cc_path_status"))),
      column(8, class = "csmi-results-column",
        xs_plot_box_ui("cc_spatial", "Interactions plot (Spatial)", 600),
        paired(xs_plot_box_ui("cc_circle", "Interactions plot (Circle)"),
          xs_plot_box_ui("cc_chord", "Interactions plot (Chord)")),
        xs_plot_box_ui("cc_path_heatmap", "Selected pathway interaction heatmap", 600),
        xs_plot_box_ui("cc_hierarchy", "Hierarchy plot", 600),
        xs_plot_box_ui("cc_bubble", "Bubble plot", 600),
        xs_plot_box_ui("cc_contribution", "Network analysis contribution bar plot", 550),
        xs_plot_box_ui("cc_expression", "Gene expression plot", 650),
        xs_table_box_ui("cc_path_interactions", "Selected pathway interaction table"))))
}
