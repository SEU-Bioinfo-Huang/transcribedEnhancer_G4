g4.root <- Sys.getenv("G4_ROOT")
if (!nzchar(g4.root)) stop("Set G4_ROOT to the project directory containing analysis and dataprocess.")
g4.root <- normalizePath(g4.root, mustWork = TRUE)
release.root <- dirname(code.dir)
g4.output <- Sys.getenv("G4_OUTPUT", file.path(release.root, "results"))
dir.create(g4.output, recursive = TRUE, showWarnings = FALSE)
g4.output <- normalizePath(g4.output, mustWork = TRUE)
analysis.dir <- file.path(g4.root, "analysis/9v9")
g4.input <- function(relative, required = "") {
  result <- file.path(g4.output, relative)
  candidate <- if (nzchar(required)) file.path(result, required) else result
  if (file.exists(candidate)) result else file.path(analysis.dir, relative)
}
g4.out <- function(relative) {
  result <- file.path(g4.output, relative)
  dir.create(result, recursive = TRUE, showWarnings = FALSE)
  result
}
