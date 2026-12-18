# 01 Confirm original run trees and extraction dependencies
stopifnot(file.exists("data/base_counts.csv"))
if (!requireNamespace("r4ss", quietly = TRUE) || !requireNamespace("data.table", quietly = TRUE))
  stop("Raw extraction requires r4ss and data.table.")
runs <- Sys.getenv("SS3_ROOT", "SS3_runs")
replacement <- Sys.getenv("SS3_REPLACEMENT", "S2sens_114/Scenario2")
paths <- c(file.path(runs, paste0("Scenario", 1:3)), replacement)
if (!all(file.exists(file.path(paths, "CodeBase", "SS.exe"))))
  stop("Set SS3_ROOT and SS3_REPLACEMENT to the original study directories.")

# 02 Rebuild in separate R sessions without overwriting the bundled data
exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
scripts <- c("01_extract_SS3_batch.R", "02_extract_Hindcast_batch.R", "prepare_inputs_batch.R")
for (script in scripts) {
  message("Running ", script)
  status <- system2(exe, c("--vanilla", file.path("preparation", script)))
  if (status != 0L) stop("Extraction failed: ", script)
}
stopifnot(file.copy("data/base_counts.csv", "rebuilt/data/base_counts.csv", overwrite = TRUE))

# 03 Compare rebuilt values with the original analytical inputs
read_input <- function(file) {
  if (endsWith(file, ".csv")) return(read.csv(file, check.names = FALSE))
  e <- new.env()
  key <- load(file, envir = e)
  stopifnot(length(key) == 1L)
  e[[key]]
}
files <- read.csv("data/manifest.csv")$file
match_input <- function(file) {
  original <- read_input(file.path("data", file))
  rebuilt <- read_input(file.path("rebuilt", "data", file))
  isTRUE(all.equal(original, rebuilt, tolerance = 1e-12))
}
ok <- vapply(files, match_input, logical(1))
write.csv(data.frame(file = files, matched = ok), "rebuilt/input_checks.csv", row.names = FALSE)
if (!all(ok)) stop("Input differences found. See rebuilt/input_checks.csv.")
message("All rebuilt analytical inputs agree with the archive.")
