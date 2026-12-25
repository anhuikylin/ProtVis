# Workflow dependency graph, invalidation, and state inspection.

#' Return dependencies for the canonical ProtVis workflow.
#' @export
protvis_stage_dependencies <- function() {
  list(noise_correction = character(), transformation = "noise_correction",
       imputation = "transformation", normalization = "imputation",
       dimensionality_reduction = "normalization", differential_analysis = "normalization",
       enrichment = "differential_analysis", network = "normalization")
}

#' Invalidate a workflow node and its downstream dependants.
#' @export
protvis_invalidate_downstream <- function(dataset, stage, reason = NULL,
                                          include_stage = TRUE,
                                          clear_results = TRUE) {
  dataset <- as_protvis_dataset(dataset)
  validate_protvis_dataset(dataset)
  stage <- normalise_protvis_stage(stage)
  affected <- .pv_affected(stage, include_stage)
  if (length(dataset$checkpoint_info$lineage))
    dataset$checkpoint_info$lineage[affected] <- NULL
  invalidated <- dataset$metadata$workflow_invalidated %||% list()
  timestamp <- as.character(Sys.time())
  reason <- as.character(reason %||% paste0(stage, " changed"))
  for (name in affected) {
    invalidated[[name]] <- list(
      stage = name,
      invalidated_at = timestamp,
      triggered_by = stage,
      reason = reason
    )
    if (isTRUE(clear_results)) dataset$analysis_results[[name]] <- NULL
  }
  dataset$metadata$workflow_invalidated <- invalidated
  dataset
}

.protvis_mark_stage_complete <- function(dataset, stage) {
  stage <- normalise_protvis_stage(stage)
  invalidated <- dataset$metadata$workflow_invalidated %||% list()
  invalidated[[stage]] <- NULL
  dataset$metadata$workflow_invalidated <- invalidated
  completed <- dataset$metadata$workflow_completed %||% list()
  completed[[stage]] <- list(
    completed_at = as.character(Sys.time()),
    object_name = dataset$metadata$object_name %||% "ProtVis_dataset"
  )
  dataset$metadata$workflow_completed <- completed
  dataset
}

#' Summarize the status of every workflow node.
#' @export
protvis_workflow_status <- function(dataset) {
  dataset <- as_protvis_dataset(dataset)
  validate_protvis_dataset(dataset)
  stages <- protvis_stage_order()
  labels <- protvis_stage_labels()
  deps <- protvis_stage_dependencies()
  history <- dataset$process_info$history %||% list()
  invalidated <- dataset$metadata$workflow_invalidated %||% list()

  rows <- lapply(stages, function(stage) {
    events <- history[vapply(history, function(x) {
      identical(as.character(x$stage %||% ""), stage)
    }, logical(1))]
    last <- if (length(events)) events[[length(events)]] else NULL
    status <- "pending"
    reason <- ""
    if (!is.null(invalidated[[stage]])) {
      status <- "invalidated"
      reason <- as.character(invalidated[[stage]]$reason %||% "")
    } else if (!is.null(last)) {
      status <- if (identical(last$status, "success")) "complete" else "failed"
      reason <- if (identical(status, "failed")) {
        as.character(last$error %||% "")
      } else ""
    }
    data.frame(
      stage = stage,
      label = unname(labels[[stage]] %||% stage),
      depends_on = paste(deps[[stage]], collapse = ", "),
      status = status,
      last_run = if (is.null(last)) "" else as.character(last$finished_at %||% last$time %||% ""),
      reason = reason,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  # Older projects may have recorded success after an invalidated input.
  for (i in seq_along(stages)) {
    parents <- match(deps[[stages[i]]], stages)
    if (out$status[i] == "complete" &&
        any(out$status[parents] %in% c("failed", "invalidated"))) {
      out$status[i] <- "invalidated"
      out$reason[i] <- paste("Rerun", out$depends_on[i], "first.")
    }
  }
  out
}
