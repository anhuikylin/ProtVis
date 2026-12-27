#' Cross-platform roots for the working-directory chooser
#'
#' @param exclude A character vector of root labels to exclude.
#'
#' @return A named character vector containing accessible directories.
#' @description
#' Returns stable roots for `shinyFiles`. On Windows, drive roots are detected
#' directly instead of parsing the localized output of WMIC or PowerShell.
#' @export
getVolumes_win <- function(exclude = NULL) {
  os_system <- unname(base::Sys.info()[["sysname"]])

  volumes <- switch(
    os_system,
    Darwin = {
      mounted <- tryCatch(
        fs::dir_ls("/Volumes", type = "directory", fail = FALSE),
        error = function(e) character()
      )
      stats::setNames(as.character(mounted), base::basename(mounted))
    },
    Linux = {
      mounted <- character()
      if (isTRUE(fs::dir_exists("/media"))) {
        mounted <- tryCatch(
          fs::dir_ls("/media", type = "directory", recurse = 1L,
                     fail = FALSE),
          error = function(e) character()
        )
      }
      c(Computer = "/",
        stats::setNames(as.character(mounted), base::basename(mounted)))
    },
    Windows = {
      candidates <- paste0(LETTERS, ":/")
      accessible <- vapply(
        candidates,
        function(x) tryCatch(isTRUE(base::dir.exists(x)), error = function(e) FALSE),
        logical(1L)
      )
      drives <- candidates[accessible]
      stats::setNames(drives, paste0(sub("/$", "", drives), " drive"))
    },
    stop("Unsupported operating system: ", os_system, call. = FALSE)
  )

  volumes <- .protvis_sanitize_directory_roots(volumes)
  if (!is.null(exclude)) {
    volumes <- volumes[!names(volumes) %in% as.character(exclude)]
  }
  volumes
}

# Keep only roots that shinyFiles can browse. This also protects the chooser
# from duplicate paths and malformed platform-specific values.
.protvis_sanitize_directory_roots <- function(roots) {
  if (is.null(roots) || !length(roots)) {
    return(stats::setNames(character(), character()))
  }

  root_names <- names(roots)
  roots <- as.character(roots)
  if (is.null(root_names)) root_names <- rep.int("", length(roots))

  keep <- !is.na(roots) & nzchar(roots)
  roots <- path.expand(roots[keep])
  root_names <- root_names[keep]
  accessible <- vapply(
    roots,
    function(x) tryCatch(isTRUE(base::dir.exists(x)), error = function(e) FALSE),
    logical(1L)
  )
  roots <- roots[accessible]
  root_names <- root_names[accessible]
  if (!length(roots)) {
    return(stats::setNames(character(), character()))
  }

  roots <- vapply(
    roots,
    function(x) {
      tryCatch(
        base::normalizePath(x, winslash = "/", mustWork = TRUE),
        error = function(e) NA_character_
      )
    },
    character(1L),
    USE.NAMES = FALSE
  )
  valid <- !is.na(roots) & nzchar(roots)
  roots <- roots[valid]
  root_names <- root_names[valid]
  if (!length(roots)) {
    return(stats::setNames(character(), character()))
  }

  dedupe_key <- if (identical(.Platform$OS.type, "windows")) {
    tolower(roots)
  } else {
    roots
  }
  unique_root <- !duplicated(dedupe_key)
  roots <- roots[unique_root]
  root_names <- root_names[unique_root]

  unnamed <- is.na(root_names) | !nzchar(root_names)
  root_names[unnamed] <- base::basename(roots[unnamed])
  root_names[!nzchar(root_names)] <- roots[!nzchar(root_names)]
  stats::setNames(roots, make.unique(root_names, sep = " "))
}

.protvis_directory_roots <- function(
    home = tryCatch(fs::path_home(), error = function(e) character()),
    r_home = tryCatch(R.home(), error = function(e) character()),
    system_roots = tryCatch(getVolumes_win(), error = function(e) character())) {
  home <- tryCatch(as.character(home), error = function(e) character())
  r_home <- tryCatch(as.character(r_home), error = function(e) character())
  system_roots <- tryCatch(system_roots, error = function(e) character())
  current_dir <- tryCatch(as.character(getwd()), error = function(e) character())

  home_has_value <- length(home) > 0L && !is.na(home[[1L]]) && nzchar(home[[1L]])
  home_is_ascii <- home_has_value && !grepl("[^ -~]", home[[1L]])

  candidates <- if (home_has_value && home_is_ascii) {
    c(
      Home = home,
      "Current directory" = current_dir,
      "R installation" = r_home,
      system_roots
    )
  } else {
    c(
      "Current directory" = current_dir,
      Home = home,
      "R installation" = r_home,
      system_roots
    )
  }

  roots <- .protvis_sanitize_directory_roots(candidates)
  if (!length(roots)) {
    fallback <- tryCatch(
      base::normalizePath(getwd(), winslash = "/", mustWork = FALSE),
      error = function(e) "."
    )
    roots <- stats::setNames(fallback, "Current directory")
  }
  roots
}

# Safely resolve a shinyFiles directory selection.
#
# shinyDirButton emits a normal button-click value before shinyDirChoose has
# replaced it with the directory-selection payload. Passing that transient
# integer to parseDirPath() can raise "subscript out of bounds" on Windows.
# Return NULL for incomplete/non-selection events and only parse the structured
# payload produced after the user confirms a directory.
.protvis_parse_directory_selection <- function(
    roots, selection, parser = shinyFiles::parseDirPath) {
  if (is.null(selection) || !is.list(selection)) return(NULL)
  if (is.null(selection$root) || is.null(selection$path)) return(NULL)
  if (!length(selection$root)) return(NULL)

  parsed <- parser(roots, selection)
  parsed <- as.character(parsed)
  parsed <- parsed[!is.na(parsed) & nzchar(trimws(parsed))]
  if (!length(parsed)) return(NULL)

  selected <- parsed[[1L]]
  if (!base::dir.exists(selected)) {
    stop("The selected directory is not accessible.", call. = FALSE)
  }
  base::normalizePath(selected, winslash = "/", mustWork = TRUE)
}
