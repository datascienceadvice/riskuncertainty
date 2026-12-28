# Internal path helper, sourced by the analysis scripts.
# Requires `.script_dir()` to be defined by the calling script.

.project_root <- function() {
  sd <- .script_dir()
  if (tolower(basename(sd)) == "scripts") {
    return(dirname(normalizePath(sd, mustWork = FALSE)))
  }
  cand <- normalizePath(sd, mustWork = FALSE)
  if (dir.exists(file.path(cand, "scripts")) && dir.exists(file.path(cand, "data"))) {
    return(cand)
  }
  wd <- normalizePath(getwd(), mustWork = FALSE)
  if (dir.exists(file.path(wd, "scripts")) && dir.exists(file.path(wd, "data"))) {
    return(wd)
  }
  stop("Cannot locate the project root (expected scripts/, data/, figures/, tables/).",
       call. = FALSE)
}

.data_path <- function(...) file.path(.project_root(), "data", ...)
.table_path <- function(...) file.path(.project_root(), "tables", ...)
.figure_path <- function(...) file.path(.project_root(), "figures", ...)
