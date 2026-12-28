.protvis_dep_engines_ui_with_tabs <- DEP_analysis_ui

DEP_analysis_ui <- function(id) {
  shiny::tagList(
    shiny::tags$style(shiny::HTML("
      .pv-dep-results-wrap { min-width: 0; container-type: inline-size; }
      .pv-dep-results {
        display: grid;
        grid-template-columns: repeat(2, minmax(0, 1fr));
        align-items: stretch;
        gap: 1rem;
      }
      @container (max-width: 62rem) { .pv-dep-results { grid-template-columns: minmax(0, 1fr); } }
      .pv-dep-results > .card {
        min-width: 0;
        margin: 0;
        align-self: stretch;
      }
      .pv-dep-results > .card > .card-body {
        min-width: 0;
        overflow: auto !important;
      }
      .pv-dep-results .datatables {
        max-width: 100%;
        overflow-x: auto !important;
      }
      .pv-dep-results .bslib-sidebar-layout { min-height: 0; margin: 0; }
      .pv-dep-results .pv-dep-heatmap { grid-column: 1 / -1; }
      .pv-dep-results .pv-dep-settings {
        display: grid;
        grid-template-columns: repeat(auto-fit, minmax(min(100%, 9rem), 1fr));
        gap: .75rem;
        margin-top: .75rem;
      }
      .pv-dep-results .shiny-plot-output { flex: 1 0 410px; }
      .pv-dep-results summary { cursor: pointer; }
    ")),
    .protvis_dep_engines_ui_with_tabs(id)
  )
}
