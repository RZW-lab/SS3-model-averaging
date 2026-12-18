# 01 Set portable paths and parallelism
data_dir <- normalizePath("data", winslash = "/", mustWork = TRUE)
dir.create("results", showWarnings = FALSE)
out_dir <- normalizePath("results", winslash = "/", mustWork = TRUE)
cores <- parallel::detectCores()
default <- if (is.na(cores)) 1L else min(4L, max(1L, cores - 1L))
workers <- as.integer(Sys.getenv("MA_WORKERS", as.character(default)))
if (is.na(workers) || workers < 1L) stop("MA_WORKERS must be a positive integer.")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
options(warn = 1)
message(R.version.string, " | Workers: ", workers)

# 02 Run each stage in a separate environment
stages <- c("01_check_inputs", "03_weights", "04_model_average", "05_performance", "06_verify")
for (name in stages) {
  message("[", match(name, stages), "/", length(stages), "] ", name)
  time <- system.time(sys.source(file.path("R", paste0(name, ".R")), envir = new.env()))
  message("  Elapsed: ", round(time["elapsed"], 1), " s")
}
message("Complete. Results: ", out_dir)
