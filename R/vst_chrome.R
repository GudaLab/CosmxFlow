# Menu names are also the portable, user-facing ZIP folder names.
xs_menu_title <- function(id) {
  modules <- xs_module_catalog()
  labels <- c(stats::setNames(modules$title, modules$id), home = "Home", manual = "Manual", about = "About")
  aliases <- c(load = "data", geneplot = "geneplots", download = "downloads", review = "mixture",
    Data_and_QC = "qc", Data_QC = "qc", Clustering = "cluster", Doublet_Review = "mixture",
    Cell_Annotation = "annotation", Spatial_Images = "spatial", Interactive_ROI = "roi",
    Markers_DE = "markers", Gene_Plots = "geneplots", Condition_Comparison = "condition",
    Spatial_Statistics = "spstats", Neighborhoods_Niches = "niches", Ligand_Receptor = "communication",
    Cell_Communication = "communication", Gene_Network = "network", GO_Enrichment = "enrichment",
    KEGG_Pathways = "pathway", Bulk_Downloads = "downloads", Run_Log = "console", Session_Info = "session",
    Embedding_Variants = "cluster", Spatial_Variants = "spatial", Gene_Plot_Variants = "geneplots",
    Enrichment_Diagnostics = "enrichment", GO_Variants = "enrichment", GSEA_Variants = "gsea",
    KEGG_Variants = "pathway", GO_Enrichment_Variants = "enrichment", KEGG_Pathways_Variants = "pathway")
  if (id %in% names(aliases)) id <- unname(aliases[[id]])
  if (id %in% names(labels)) unname(labels[[id]]) else id
}
xs_export_folder <- function(page) {
  name <- xs_menu_title(page)
  # Spaces and '&' are valid on Windows and Linux; retain the visible menu text.
  name <- gsub('[<>:"/\\\\|?*[:cntrl:]]', "_", name)
  name <- sub("[. ]+$", "", name)
  if (!nzchar(name) || name %in% c(".", "..")) stop("Invalid export page name.")
  name
}
xs_console_type <- function(level) {
  types <- c(CMD = "cmd", COMMAND = "cmd", OUTPUT = "out", MESSAGE = "message",
    WARNING = "warning", ERROR = "error", DONE = "success", CLICK = "click", NAV = "nav", INFO = "event")
  value <- unname(types[toupper(level)])
  if (!length(value) || is.na(value)) "info" else value
}
xs_console_ui <- function() {
  tabItem("console", tags$h2("Run Log"),
    fluidRow(
      box(width = 4, title = "Current Run", status = "primary", solidHeader = TRUE,
        tags$b("Section"), verbatimTextOutput("run_log_current_section"),
        tags$b("Action"), verbatimTextOutput("run_log_current_action"),
        tags$b("Status"), verbatimTextOutput("run_log_current_status"),
        tags$b("Started"), verbatimTextOutput("run_log_current_started"),
        tags$b("Finished"), verbatimTextOutput("run_log_current_finished")),
      box(width = 8, title = "Progress", status = "primary", solidHeader = TRUE,
        uiOutput("run_log_progress_ui"),
        div(class = "vst-cancel-row",
          shinyjs::disabled(actionButton("cancel_job", "Cancel running analysis", icon = icon("stop"), class = "btn-danger btn-sm")),
          tags$span(class = "help-block", "Stops the current analysis or export preparation. Results from earlier runs stay available.")),
        tags$b("Running status"), verbatimTextOutput("run_log_current_detail"),
        tags$b("Latest selected parameters"), verbatimTextOutput("run_log_latest_params"))),
    fluidRow(box(width = 12, title = "Live Console", status = "primary", solidHeader = TRUE,
      tags$p(class = "vstdavis-console-note", "Menu changes, button clicks, selected parameters, analysis commands, output, messages, warnings and errors appear here as they happen. The full log is included in Bulk Downloads."),
      div(class = "vstdavis-console-toolbar",
        tags$label(tags$input(id = "console_autoscroll", type = "checkbox", checked = NA), "Auto-scroll"),
        tags$label(tags$input(id = "console_wrap", type = "checkbox", checked = NA), "Wrap long lines"),
        tags$select(id = "console_filter", class = "form-control input-sm", `aria-label` = "Show lines",
          tags$option(value = "all", "Show everything"),
          tags$option(value = "actions", "Clicks, navigation and status"),
          tags$option(value = "commands", "Commands only"),
          tags$option(value = "issues", "Warnings and errors")),
        actionButton("console_clear", "Clear screen", icon = icon("eraser"), class = "btn-default btn-sm",
          title = "Clears the screen only; the downloaded log keeps every line."),
        downloadButton("download_log", "Download log (.txt)", class = "btn-sm"),
        tags$span(class = "vstdavis-console-count", "0 lines")),
      div(class = "vstdavis-console-legend",
        tags$span(class = "cl-cmd", "Command"), tags$span(class = "cl-out", "Output"),
        tags$span(class = "cl-message", "Message"), tags$span(class = "cl-warning", "Warning"),
        tags$span(class = "cl-error", style = "background:none", "Error"),
        tags$span(class = "cl-click", "Button click"), tags$span(class = "cl-nav", "Navigation"),
        tags$span(class = "cl-event", "Run status")),
      div(id = "xs-live-console", class = "vstdavis-console", role = "log", tabindex = "0", `aria-live` = "polite"))),
    fluidRow(xs_table_box_ui("run_history", "Run History")),
    fluidRow(box(width = 6, title = "Selected Run Parameters", status = "primary", verbatimTextOutput("run_log_selected_params")),
      box(width = 6, title = "Selected Run Messages", status = "primary", verbatimTextOutput("run_log_selected_message"))))
}
xs_format_parameters <- function(inputs, fields) {
  fields <- setdiff(fields, grep("key|secret|token|password|credential", fields, ignore.case = TRUE, value = TRUE))
  values <- vapply(fields, function(name) {
    value <- inputs[[name]]
    if (is.data.frame(value) && "datapath" %in% names(value)) value <- value$name
    text <- if (is.null(value)) "NULL" else paste(utils::head(as.character(unlist(value)), 30L), collapse = ", ")
    paste0(name, " = ", substr(text, 1, 1500))
  }, character(1))
  if (length(values)) paste(values, collapse = "\n") else "No parameters for this action."
}
xs_progress_ui <- function(value = 0, label = "Ready", state = "idle", id = NULL) {
  value <- max(0, min(1, value)); percent <- round(100 * value)
  kind <- if (state == "running") "progress-bar progress-bar-striped active" else
    if (state == "complete") "progress-bar progress-bar-success" else
      if (state == "failed") "progress-bar progress-bar-danger" else
        if (grepl("cancel", label, ignore.case = TRUE)) "progress-bar progress-bar-warning" else "progress-bar progress-bar-info"
  div(id = if (!is.null(id)) paste0(id, "_progress"), class = paste("xs-stage", paste0("xs-stage-", state)),
    div(class = "progress xs-stage-track", role = "progressbar", `aria-label` = "Analysis progress",
      `aria-valuenow` = percent, `aria-valuemin` = 0, `aria-valuemax` = 100, `aria-valuetext` = label,
      div(class = paste(kind, "xs-stage-fill"), role = "progressbar", `aria-valuenow` = percent,
        `aria-valuemin` = 0, `aria-valuemax` = 100,
        style = paste0("width:", percent, "%; min-width:3em;"), span(class = "xs-stage-percent", paste0(percent, "%")))),
    div(class = "xs-stage-label", label))
}
xs_runlog_server <- function(input, output, session, shared) {
  fields <- c(section = "Module", action = "Action", status = "Status", started = "Started", finished = "Finished", detail = "Message")
  for (name in names(fields)) local({
    field <- fields[[name]]; id <- paste0("run_log_current_", name)
    output[[id]] <- renderText({
      value <- shared$current_run[[field]] %||% if (field == "Status") "idle" else ""
      if (field == "Module" && nzchar(value)) value <- xs_menu_title(value)
      if (field == "Status") value <- c(running = "Running", complete = "Completed", failed = "Failed", cancelled = "Cancelled", idle = "Idle")[[value]] %||% value
      value
    })
  })
  output$run_log_latest_params <- renderText(shared$current_parameters %||% "No parameters captured yet.")
  output$run_log_progress_ui <- renderUI({
    p <- shared$current_progress %||% list(value = 0, label = "No analysis is currently running.", state = "idle")
    xs_progress_ui(p$value, p$label, p$state)
  })
  outputOptions(output, "run_log_progress_ui", suspendWhenHidden = FALSE)
  selected <- reactive({
    h <- xs_run_history(shared); at <- input[["run_history-table_rows_selected"]]
    if (!nrow(h)) return(NULL)
    if (!length(at)) at <- nrow(h)
    h[min(nrow(h), max(1L, tail(at, 1L))), , drop = FALSE]
  })
  output$run_log_selected_params <- renderText({ z <- selected(); if (is.null(z)) "Select a run in Run History." else z$Parameters %||% "No parameters captured." })
  output$run_log_selected_message <- renderText({ z <- selected(); if (is.null(z)) "Select a run in Run History." else z$Message })
  observeEvent(input$tabs, xs_log(shared, session, paste("Menu ->", xs_menu_title(input$tabs)), "NAV"), ignoreInit = TRUE)
  observeEvent(input$xs_console_click, {
    item <- input$xs_console_click
    if (is.list(item) && length(item$id) == 1L && grepl("^[A-Za-z][A-Za-z0-9_-]*$", item$id))
      xs_log(shared, session, paste("Button:", substr(as.character(item$label %||% item$id), 1, 200)), "CLICK")
  }, priority = 100)
}

# Use the same native Shiny notification as VisiumFlow's background analysis.
xs_progress_notification <- function(shared, session, id, value, label, state) {
  if (is.null(session)) return(invisible(NULL))
  progress_state <- session$userData$csmi_native_progress
  if (is.null(progress_state)) {
    progress_state <- new.env(parent = emptyenv())
    progress_state$handle <- NULL; progress_state$id <- NULL
    session$userData$csmi_native_progress <- progress_state
    session$onSessionEnded(function() {
      if (!is.null(progress_state$handle)) try(progress_state$handle$close(), silent = TRUE)
      progress_state$handle <- NULL
    })
  }
  if (!identical(state, "running")) {
    if (identical(progress_state$id, id) && !is.null(progress_state$handle)) {
      progress_state$handle$close(); progress_state$handle <- NULL; progress_state$id <- NULL
    }
    return(invisible(NULL))
  }
  if (is.null(progress_state$handle) || !identical(progress_state$id, id)) {
    if (!is.null(progress_state$handle)) progress_state$handle$close()
    action <- shiny::isolate(shared$current_run)$Action %||% label
    message <- if (identical(id, "download")) {
      if (grepl("object", action, ignore.case = TRUE)) "Processed Seurat object" else "Bulk Download"
    } else paste(xs_menu_title(id), action, sep = " - ")
    progress_state$handle <- shiny::Progress$new(session, min = 0, max = 1)
    progress_state$id <- id
    bulk <- identical(message, "Bulk Download")
    progress_state$handle$set(message = message,
      detail = if (bulk) "Preparing bulk download workspace..." else "Preparing the inputs...",
      value = if (bulk) 0 else 0.05)
  } else progress_state$handle$set(value = max(0, min(1, value)), detail = label)
  invisible(NULL)
}
