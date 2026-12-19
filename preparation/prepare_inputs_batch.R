# 01 Set paths and years for the original simulations
root <- Sys.getenv("SS3_ROOT", "SS3_runs")
replacement <- Sys.getenv("SS3_REPLACEMENT", "S2sens_114/Scenario2")
folder <- file.path("rebuilt", "data")
workers <- as.integer(Sys.getenv("SS3_WORKERS", "4"))
years <- 1950:2022
ssb_years <- 1950:2023
target <- data.frame(variable = rep(c("SSB", "F", "SSB/SSBMSY", "F/FMSY"), c(74, 73, 1, 1)),
                     year = c(ssb_years, years, 2023, 2022))

# 02 Extract the operating model truth for each scenario
read_truth <- function(home) {
  load(file.path(home, "Data", "Stock.Rdata"))
  ref <- Stock[["RF.point"]]
  ssb <- Stock[[1]]$SSB[seq_along(ssb_years)]
  truth <- c(ssb, ref$Fyr, tail(ssb, 1) / ref$SSBMSY, ref$FMSY.y.ter)
  stopifnot(length(truth) == nrow(target), all(is.finite(truth)), all(truth > 0))
  data.frame(target, truth)
}

# 03 Match simulation directories and verify the inputs
jobs <- expand.grid(sim = 1:100, scenario = paste0("Scenario", 1:3), stringsAsFactors = FALSE)
jobs$source <- file.path(root, jobs$scenario)
jobs$source[jobs$scenario == "Scenario2" & jobs$sim == 48] <- replacement
file48 <- file.path(replacement, "TruespecFolder", "sim48", "data.dat")
stopifnot(tools::md5sum(file48) == "19264a64c205f6a0cd1b9af7118c647b",
          identical(read_truth(replacement), read_truth(file.path(root, "Scenario2"))))

# 04 Read benchmark point estimates and original uncertainty summaries
read_benchmark <- function(i) {
  home <- jobs$source[i]
  sim <- jobs$sim[i]
  run <- paste0("sim", sim)
  path <- file.path(home, "TruespecFolder", run)
  fit <- r4ss::SS_output(dir = path, covar = FALSE, forecast = FALSE, readwt = FALSE, verbose = FALSE, printstats = FALSE)
  ssb <- fit$timeseries$SpawnBio[match(ssb_years, fit$timeseries$Yr)]
  f <- fit$exploitation$F_std[match(years, fit$exploitation$Yr)] * fit$derived_quants["annF_MSY", "Value"]
  point <- c(ssb, f, fit$Kobe$B.Bmsy[match(2023, fit$Kobe$Yr)], fit$Kobe$F.Fmsy[match(2022, fit$Kobe$Yr)])

  path <- file.path(home, "Data_truespec", run)
  load(file.path(path, "Sk2sm_TS_TRUE.RData"))
  load(file.path(path, "Sk2sm_RF_TRUE.RData"))
  x <- Sk2sm_TS_TRUE
  r <- Sk2sm_RF_TRUE
  stopifnot(all(x$year == ssb_years), r$stock_year == 2023, r$harvest_year == 2022)
  data.frame(sim, target, point,
    median = c(x$ssb, x$fyr[1:73], r$stock, r$harvest),
    LCI = c(x$ssbLCI, x$fyrLCI[1:73], r$stockLCI, r$harvestLCI),
    UCI = c(x$ssbUCI, x$fyrUCI[1:73], r$stockUCI, r$harvestUCI))
}

# 05 Extract all benchmark replicates
extract_all <- function(ids) {
  if (workers == 1L) return(lapply(ids, read_benchmark))
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("jobs", "target", "years", "ssb_years", "read_benchmark"))
  parallel::parLapplyLB(cl, ids, read_benchmark, chunk.size = 1L)
}

# 06 Export one pair of input tables per scenario
benchmark <- extract_all(seq_len(nrow(jobs)))
for (scenario in unique(jobs$scenario)) {
  om <- read_truth(file.path(root, scenario))
  bm <- do.call(rbind, benchmark[jobs$scenario == scenario])
  stopifnot(nrow(bm) == 14900, !anyNA(bm), all(bm$LCI <= bm$median & bm$median <= bm$UCI))
  dir.create(file.path(folder, scenario), recursive = TRUE, showWarnings = FALSE)
  write.csv(om, file.path(folder, scenario, "OM.csv"), row.names = FALSE)
  write.csv(bm, file.path(folder, scenario, "BM.csv"), row.names = FALSE)
}
