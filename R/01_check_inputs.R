# 01 Check the archived inputs before computing weights
scenarios <- paste0("Scenario", 1:3)
manifest <- read.csv(file.path(data_dir, "manifest.csv"), colClasses = "character")
stopifnot(nrow(manifest) == 607L, !anyDuplicated(manifest$file))
files <- file.path(data_dir, manifest$file)
bad <- !file.exists(files) | unname(tools::md5sum(files)) != manifest$md5
if (any(bad)) stop("Missing or changed input: ", paste(head(manifest$file[bad]), collapse = ", "))

# 02 Match all SS3 and hindcast replicates with the paired draw counts
base <- read.csv(file.path(data_dir, "base_counts.csv"), check.names = FALSE)
stopifnot(nrow(base) == 2700L, !anyDuplicated(base[c("scenario", "sim", "model")]))
for (sc in scenarios) {
  for (i in 1:100) {
    id <- sprintf("sim%03d.RData", i)
    stopifnot(identical(load(file.path(data_dir, sc, "SS3", id)), "SS3"),
              identical(load(file.path(data_dir, sc, "Hindcast", id)), "Hindcast"))
    info <- SS3$model_info
    paired <- base$model[base$scenario == sc & base$sim == i]
    stopifnot(nrow(info) == 9L, all(info$scenario == sc), all(info$sim == i),
              setequal(paired, info$model), setequal(paired, Hindcast$retro$model),
              nrow(Hindcast$hind_cpue) == 360, nrow(Hindcast$hind_age) == 180)
  }
  message("  ", sc, ": 100 paired inputs")
}
