# Vendor raw mass-spectrometry format conversion (.raw / .d / .wiff -> .mzML)

.protvis_raw_extensions <- c("raw", "d", "wiff")

#' Detect installed raw-to-mzML conversion tools
#'
#' Checks user-supplied paths and system \code{PATH} for
#' \code{ThermoRawFileParser} and ProteoWizard \code{msconvert}.
#'
#' @param executable Optional explicit path to a converter executable.
#' @return A list with \code{available}, \code{converter}, \code{executable},
#'   and \code{detected} (named character vector of discovered binaries).
#' @export
protvis_detect_raw_converter <- function(executable = "") {
  exe <- trimws(as.character(executable %||% ""))
  detected <- c(
    ThermoRawFileParser = unname(Sys.which("ThermoRawFileParser")),
    msconvert = unname(Sys.which("msconvert"))
  )
  detected <- detected[nzchar(detected)]

  if (nzchar(exe) && file.exists(exe)) {
    nm <- tolower(basename(exe))
    kind <- if (grepl("thermorawfileparser", nm, fixed = TRUE)) {
      "ThermoRawFileParser"
    } else if (grepl("msconvert", nm, fixed = TRUE)) {
      "msconvert"
    } else {
      "custom"
    }
    return(list(
      available = TRUE,
      converter = kind,
      executable = normalizePath(exe, winslash = "/", mustWork = TRUE),
      detected = detected
    ))
  }

  if (length(detected) > 0L) {
    return(list(
      available = TRUE,
      converter = names(detected)[[1L]],
      executable = unname(detected[[1L]]),
      detected = detected
    ))
  }

  list(
    available = FALSE,
    converter = NA_character_,
    executable = "",
    detected = character()
  )
}

#' Convert vendor LC-MS raw files to mzML format
#'
#' Converts vendor raw files (\code{.raw}, \code{.d}, \code{.wiff}) into
#' \code{.mzML} spectra using \code{ThermoRawFileParser} or ProteoWizard
#' \code{msconvert}. Set \code{dry_run = TRUE} to validate inputs and inspect
#' the reproducible conversion commands without executing external binaries.
#'
#' @param input_files Character vector of raw file or \code{.d} directory paths.
#' @param output_dir Directory where converted \code{.mzML} files are written.
#' @param converter One of \code{"auto"}, \code{"ThermoRawFileParser"}, or
#'   \code{"msconvert"}.
#' @param executable Optional explicit path to the converter executable.
#' @param dry_run Logical; if \code{TRUE}, return planned commands without
#'   invoking the converter.
#' @return A list describing conversion status, converter, commands, inputs,
#'   and expected/generated \code{.mzML} outputs.
#' @export
protvis_convert_raw_to_mzml <- function(input_files,
                                        output_dir,
                                        converter = c("auto", "ThermoRawFileParser", "msconvert"),
                                        executable = "",
                                        dry_run = FALSE) {
  converter <- match.arg(converter)
  input_files <- as.character(input_files %||% character())
  input_files <- input_files[nzchar(trimws(input_files))]
  if (!length(input_files)) {
    stop("Provide at least one vendor raw file (.raw, .d, or .wiff).", call. = FALSE)
  }

  exts <- tolower(tools::file_ext(sub("[/\\\\]+$", "", input_files)))
  invalid <- input_files[!exts %in% .protvis_raw_extensions]
  if (length(invalid) > 0L) {
    stop(
      "Unsupported raw input extension(s): ",
      paste(basename(invalid), collapse = ", "),
      ". Expected .raw, .d, or .wiff.",
      call. = FALSE
    )
  }

  if (!isTRUE(dry_run)) {
    missing_files <- input_files[!file.exists(input_files) & !dir.exists(input_files)]
    if (length(missing_files) > 0L) {
      stop("Raw input not found: ", paste(missing_files, collapse = ", "), call. = FALSE)
    }
  }

  output_dir <- path.expand(as.character(output_dir %||% ""))
  if (!nzchar(output_dir)) {
    stop("Provide a valid output directory for converted mzML files.", call. = FALSE)
  }
  if (!isTRUE(dry_run) && !dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  }

  info <- protvis_detect_raw_converter(executable = executable)
  chosen <- if (identical(converter, "auto")) {
    if (isTRUE(info$available)) info$converter else "msconvert"
  } else {
    converter
  }

  if (identical(chosen, "ThermoRawFileParser") && any(exts != "raw")) {
    if (identical(converter, "ThermoRawFileParser")) {
      stop("ThermoRawFileParser only supports Thermo .raw files; use msconvert for .d or .wiff.", call. = FALSE)
    }
    chosen <- "msconvert"
  }

  exe_path <- if (nzchar(trimws(as.character(executable %||% "")))) {
    trimws(as.character(executable))
  } else if (chosen %in% names(info$detected)) {
    unname(info$detected[[chosen]])
  } else {
    chosen
  }

  stems <- tools::file_path_sans_ext(basename(sub("[/\\\\]+$", "", input_files)))
  expected_outputs <- file.path(output_dir, paste0(stems, ".mzML"))

  build_args <- function(src) {
    if (identical(chosen, "ThermoRawFileParser")) {
      c(
        paste0("-i=", src),
        paste0("-o=", output_dir),
        "-f=2"
      )
    } else {
      c(
        src,
        "-o", output_dir,
        "--mzML",
        "--64",
        "--zlib",
        "--filter", "peakPicking vendor msLevel=1-"
      )
    }
  }

  commands <- vapply(input_files, function(src) {
    paste(c(shQuote(exe_path), vapply(build_args(src), shQuote, character(1))), collapse = " ")
  }, character(1))

  if (isTRUE(dry_run)) {
    return(list(
      status = "planned",
      converter = chosen,
      executable = exe_path,
      available = isTRUE(info$available),
      input_files = input_files,
      output_files = expected_outputs,
      commands = unname(commands),
      message = paste0("Planned ", length(input_files), " conversion command(s) using ", chosen, ".")
    ))
  }

  if (!isTRUE(info$available) && !file.exists(exe_path)) {
    stop(
      "No raw-to-mzML converter was found on PATH. Install ThermoRawFileParser (for .raw) ",
      "or ProteoWizard msconvert (for .raw/.d/.wiff), or specify the executable path.",
      call. = FALSE
    )
  }

  logs <- character(length(input_files))
  exit_codes <- integer(length(input_files))
  for (i in seq_along(input_files)) {
    args <- build_args(input_files[[i]])
    out <- tryCatch(
      system2(exe_path, args = args, stdout = TRUE, stderr = TRUE),
      error = function(e) structure(conditionMessage(e), status = 1L)
    )
    code <- attr(out, "status")
    exit_codes[[i]] <- if (is.null(code)) 0L else as.integer(code)
    logs[[i]] <- paste(out, collapse = "\n")
  }

  created <- expected_outputs[file.exists(expected_outputs)]
  ok <- all(exit_codes == 0L) && length(created) == length(expected_outputs)
  list(
    status = if (ok) "success" else "error",
    converter = chosen,
    executable = exe_path,
    available = TRUE,
    input_files = input_files,
    output_files = created,
    expected_outputs = expected_outputs,
    commands = unname(commands),
    exit_codes = exit_codes,
    logs = logs,
    message = if (ok) {
      paste0("Converted ", length(created), " file(s) to mzML using ", chosen, ".")
    } else {
      paste0("Raw conversion completed with errors for ", sum(exit_codes != 0L), " file(s).")
    }
  )
}
