# 01 Compare numeric results after aligning the row keys
compare_file <- function(path) {
  read_table <- function(folder) read.csv(file.path(folder, path), check.names = FALSE, stringsAsFactors = FALSE)
  ref <- read_table("reference")
  new <- read_table(out_dir)
  stopifnot(identical(names(new), names(ref)), nrow(new) == nrow(ref))
  keys <- intersect(c("sim", "model", "method", "variable", "year"), names(ref))
  make_key <- function(x) do.call(paste, c(x[keys], sep = "|"))
  a <- make_key(ref)
  b <- make_key(new)
  if (anyDuplicated(a) || anyDuplicated(b) || !setequal(a, b)) stop("Key mismatch: ", path)
  cols <- setdiff(names(ref), keys)
  old <- as.matrix(ref[cols])
  now <- as.matrix(new[match(a, b), cols])
  stopifnot(all(is.finite(now)), all(is.finite(old)))
  delta <- abs(now - old)
  scaled <- delta / pmax(1, abs(old))
  data.frame(file = path, rows = nrow(ref), values = length(old), max_abs = max(delta),
             max_scaled = max(scaled), mismatches = sum(scaled > 1e-10))
}

# 02 Validate all tables against the frozen analysis
paths <- list.files("reference", pattern = "[.]csv$", recursive = TRUE)
stopifnot(length(paths) == 609L)
checks <- do.call(rbind, lapply(paths, compare_file))
write.csv(checks, file.path(out_dir, "verification.csv"), row.names = FALSE)
message("  Tables: ", nrow(checks), " | Max scaled difference: ", signif(max(checks$max_scaled), 4))
if (any(checks$mismatches > 0)) stop("Differences detected. See results/verification.csv.")
message("  All tables passed.")
