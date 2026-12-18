# 01 Set paths and nominal coverage
nominal <- 0.80
scenarios <- paste0("Scenario", 1:3)

for (scenario in scenarios) {
  # 02 Read the operating model truth and benchmark including the replacement for Scenario2 sim48
  om <- read.csv(file.path(data_dir, scenario, "OM.csv"))
  bm <- read.csv(file.path(data_dir, scenario, "BM.csv"))
  bm$method <- "BM"
  stopifnot(nrow(om) == 149, !anyDuplicated(om[c("variable", "year")]), all(om$truth > 0))

  # 03 Combine the nine weighting methods and the benchmark
  estimates <- vector("list", 100)
  for (sim in 1:100) {
    file <- sprintf("%s_sim%03d_estimates.csv", scenario, sim)
    x <- read.csv(file.path(out_dir, scenario, "estimates", file))
    stopifnot(nrow(x) == 1341, length(unique(x$method)) == 9)
    x$sim <- sim
    estimates[[sim]] <- x[names(bm)]
  }
  data <- rbind(bm, do.call(rbind, estimates))
  data <- merge(data, om, by = c("variable", "year"), all.x = TRUE, sort = FALSE)
  stopifnot(nrow(data) == 149000, setequal(data$sim, 1:100), !anyNA(data), !anyDuplicated(data[c("sim", "method", "variable", "year")]),
            all(table(data$method, data$sim) == nrow(om)), all(data$LCI <= data$UCI))

  # 04 Calculate relative errors, coverage and relative interval width
  data$point_RE <- (data$point - data$truth) / data$truth
  data$RE <- (data$median - data$truth) / data$truth
  data$covered <- data$LCI <= data$truth & data$truth <= data$UCI
  data$RIW <- (data$UCI - data$LCI) / data$truth

  # 05 Pool replicate-year errors by method and quantity
  groups <- split(data, list(data$variable, data$method))
  metrics <- do.call(rbind, lapply(groups, function(x) {
    data.frame(method = x$method[1], variable = x$variable[1], n = nrow(x),
      point_MARE = mean(abs(x$point_RE)), point_MRE = mean(x$point_RE), point_median_RE = median(x$point_RE),
      MARE = mean(abs(x$RE)), MRE = mean(x$RE), median_RE = median(x$RE),
      CP = mean(x$covered), MRIW = mean(x$RIW))
  }))
  metrics$CP_distance <- abs(metrics$CP - nominal)

  # 06 Rank accuracy, absolute bias and coverage distance within each quantity
  metrics$Rank_MARE <- with(metrics, ave(MARE, variable, FUN = rank))
  metrics$Rank_MRE <- with(metrics, ave(abs(MRE), variable, FUN = rank))
  metrics$Rank_CP <- with(metrics, ave(CP_distance, variable, FUN = rank))
  metrics$QPR <- with(metrics, (Rank_MARE + Rank_MRE + Rank_CP) / 3)
  metrics$quantity_rank <- with(metrics, ave(QPR, variable, FUN = function(x) rank(x, ties.method = "min")))

  # 07 Combine the twelve component ranks into an overall score
  scores <- aggregate(QPR ~ method, metrics, mean)
  names(scores)[2] <- "IPR"
  scores$IPS <- 100 * (1 - (scores$IPR - 1) / (nrow(scores) - 1))
  scores <- scores[order(scores$IPR), ]
  stopifnot(nrow(metrics) == 40, nrow(scores) == 10, abs(mean(scores$IPS) - 50) < 1e-10)

  # 08 Save relative errors, performance metrics and integrated scores
  output <- file.path(out_dir, scenario)
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  errors <- data[c("sim", "method", "variable", "year", "point_RE", "RE")]
  errors <- errors[order(errors$sim, errors$method, errors$variable, errors$year), ]
  metrics <- metrics[order(metrics$variable, metrics$QPR), ]
  write.csv(errors, file.path(output, paste0(scenario, "_RE.csv")), row.names = FALSE)
  write.csv(metrics, file.path(output, paste0(scenario, "_metrics.csv")), row.names = FALSE)
  write.csv(scores, file.path(output, paste0(scenario, "_IPS.csv")), row.names = FALSE)
  message("  ", scenario, " performance complete")
}
