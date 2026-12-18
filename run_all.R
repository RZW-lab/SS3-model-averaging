# 01 Locate the project from Rscript or source()
local({
  args <- commandArgs(trailingOnly = FALSE)
  scripts <- grep("^--file=", args, value = TRUE)
  sources <- unlist(lapply(sys.frames(), function(x) x$ofile))
  entry <- if (length(sources)) tail(sources, 1) else sub("^--file=", "", scripts)
  root <- if (length(entry)) dirname(normalizePath(entry, mustWork = TRUE)) else getwd()
  previous <- setwd(root)
  on.exit(setwd(previous), add = TRUE)

  # 02 Use an isolated R session with a fixed random number generator
  exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  status <- system2(exe, c("--vanilla", "R/pipeline.R"))
  if (status != 0L) stop("Pipeline failed. Check the preceding messages.", call. = FALSE)
})
