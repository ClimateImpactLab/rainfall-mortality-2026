# Run a script with --out=overleaf to write to the slides' Overleaf clone

repo_out <- "../../../output/figures/cil_seminar"
overleaf_out <- "/project/cil/home_dirs/mdefranciosi/repo/slides-take-stock-overleaf/figures"

out_dir <- function(part) {
  root <- if ("--out=overleaf" %in% commandArgs(trailingOnly = TRUE)) overleaf_out else repo_out
  dir.create(file.path(root, part), recursive = TRUE, showWarnings = FALSE)
  normalizePath(file.path(root, part))
}
