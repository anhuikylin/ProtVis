# The canonical pipeline has a shared preprocessing trunk and three branches.
.pv_affected <- function(stage, include = TRUE) {
  deps <- protvis_stage_dependencies()
  seen <- stage
  for (name in names(deps)) if (any(deps[[name]] %in% seen)) seen <- c(seen, name)
  if (include) seen else setdiff(seen, stage)
}

.pv_saved_params <- function(object) {
  params <- stats::setNames(rep(list(list()), length(protvis_stage_order())), protvis_stage_order())
  for (event in object$process_info$history) {
    if (length(event$stage) && event$stage %in% names(params))
      params[[event$stage]] <- event$parameters %||% list()
  }
  params
}

.pv_snapshot <- function(object, directory, stage) {
  # Advanced preprocessing modules save their successful runs here.
  if (stage %in% protvis_stage_order()[1:4]) {
    object <- protvis_invalidate_downstream(object, stage, include_stage = FALSE)
    object <- .protvis_mark_stage_complete(object, stage)
    object$checkpoint_info$lineage[[stage]] <- NULL
  } else if (stage %in% protvis_stage_order() && length(object$checkpoint_info$lineage)) {
    object$checkpoint_info$lineage[.pv_affected(stage)] <- NULL
  }
  if (!length(object$metadata$project_key))
    object$metadata$project_key <- basename(tempfile("pv-"))
  path <- save_protvis_checkpoint(object, directory, stage)
  object$checkpoint_info$stage <- stage
  object$checkpoint_info$directory <- dirname(path)
  object$checkpoint_info$latest_path <- path
  object$checkpoint_info$lineage[[stage]] <- path
  object
}

.pv_parent <- function(object, stage, directory) {
  parent <- protvis_stage_dependencies()[[stage]]
  if (!length(parent)) parent <- "import"
  path <- object$checkpoint_info$lineage[[parent]]
  if (is.null(path) && !is.null(object$metadata$project_key))
    stop("No saved parent in this branch: ", parent)
  if (is.null(path) && is.null(directory)) stop("Missing checkpoint directory.")
  if (is.null(path) && is.null(object$metadata$project_key))
    stop("This legacy project has no verified parent. Inspect and resume a saved stage instead.")
  prior <- restore_protvis_checkpoint(path, stage = parent)
  if (!identical(prior$checkpoint_info$stage, parent) ||
      !identical(prior$metadata$project_key, object$metadata$project_key) ||
      !identical(prior$sample_info$sample_id, object$sample_info$sample_id) ||
      !identical(prior$metadata$filename, object$metadata$filename))
    stop("Missing or incompatible parent checkpoint: ", parent)
  prior
}

.pv_revise <- function(object, stage, params, directory, stages = NULL, ...) {
  stage <- normalise_protvis_stage(stage)
  affected <- .pv_affected(stage)
  if (is.null(stages)) {
    status <- protvis_workflow_status(object)
    stages <- intersect(affected, c(stage, status$stage[status$status %in% c("complete", "failed")]))
  }
  if (!length(stages) || !identical(stages[[1]], stage) || !all(stages %in% affected))
    stop("Invalid revision plan.")
  # Analysis-only nodes never transform the live matrix. Retain unrelated runs.
  base <- if (stage %in% protvis_stage_order()[1:4]) .pv_parent(object, stage, directory) else object
  settings <- .pv_saved_params(object)
  if (length(params) && !any(names(params) %in% names(settings)))
    params <- stats::setNames(list(params), stage)
  for (key in intersect(names(params), names(settings)))
    settings[[key]] <- utils::modifyList(settings[[key]], params[[key]])
  directory <- protvis_output_directory(directory)
  branch <- tempfile("revision-", tmpdir = directory)
  if (!dir.create(branch)) stop("Cannot create revision directory.")
  save_protvis_checkpoint(object, branch, "before_revision")
  base$metadata$output_directory <- branch
  base$metadata$checkpoint_dir <- branch
  base$metadata$revision <- list(parent = object$checkpoint_info$latest_path,
                                   start = stage, stages = stages)
  base$checkpoint_info$lineage[affected] <- NULL
  run_protvis_pipeline(base, stages = stages, params = settings, checkpoint_dir = branch, ...)
}

.pv_try <- function(expr) {
  tryCatch(expr, shiny.silent.error = function(e) stop(e), error = function(e) {
    shiny::showNotification(conditionMessage(e), type = "error", duration = 10)
    invisible(NULL)
  })
}

.pv_compare <- function(a, b) {
  x <- as.matrix(a$expression_data)
  y <- as.matrix(b$expression_data)
  ids <- intersect(rownames(x), rownames(y))
  samples <- intersect(colnames(x), colnames(y))
  if (!length(ids) || !length(samples)) stop("No matching protein/sample pairs.")
  left <- x[ids, samples, drop = FALSE]
  right <- y[ids, samples, drop = FALSE]
  data.frame(protein_id = ids, shared_samples = length(samples),
             changed = rowSums(left != right, na.rm = TRUE),
             gained = rowSums(is.na(left) & !is.na(right)),
             lost = rowSums(!is.na(left) & is.na(right)),
             row.names = NULL)
}

# A portable RDS stores only the active lineage. Reconstruct local paths
# instead of following filesystem paths recorded on a different machine.
.pv_portable <- function(object) {
  paths <- object$checkpoint_info$lineage
  stages <- intersect(c("import", protvis_stage_order()), names(paths))
  saved <- lapply(paths[stages], restore_protvis_checkpoint)
  object$checkpoint_info$portable_stages <- saved
  object
}

.pv_relocate <- function(object, directory) {
  directory <- protvis_output_directory(directory)
  saved <- object$checkpoint_info$portable_stages
  lineage <- list()
  key <- basename(tempfile("pv-"))
  reset <- function(x) {
    x$checkpoint_info <- list(directory = directory, lineage = lineage)
    x$metadata$project_key <- key
    x$metadata$output_directory <- directory
    x$metadata$checkpoint_dir <- directory
    x
  }
  for (stage in intersect(c("import", protvis_stage_order()), names(saved))) {
    x <- saved[[stage]]
    validate_protvis_dataset(x)
    if (!identical(x$checkpoint_info$stage, stage) ||
        !identical(x$metadata$project_key, object$metadata$project_key))
      stop("Portable checkpoint does not belong to the selected project.")
    lineage[[stage]] <- save_protvis_checkpoint(reset(x), directory, stage)
  }
  .pv_snapshot(reset(object), directory, "restored")
}

.pv_stage_object <- function(object, stage) {
  path <- object$checkpoint_info$lineage[[stage]]
  if (is.null(path)) return(NULL)
  saved <- restore_protvis_checkpoint(path)
  if (!identical(saved$checkpoint_info$stage, stage) ||
      !identical(saved$metadata$project_key, object$metadata$project_key))
    stop("Wrong checkpoint for ", stage)
  saved
}
