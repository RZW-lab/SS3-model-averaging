# 01 Set paths, simulations and sampling parameters
scenarios <- paste0("Scenario", 1:3)
jobs <- expand.grid(sim = 1:100, scenario = scenarios, stringsAsFactors = FALSE)
base_counts <- read.csv(file.path(data_dir, "base_counts.csv"), check.names = FALSE)
n_draw <- 20000L
for (sc in scenarios) dir.create(file.path(out_dir, sc, "estimates"), recursive = TRUE, showWarnings = FALSE)

# 02 Preserve the random stream when paired sample sizes differ
draw_normal <- function(n, n0, mu, sigma, seed) {
  p <- length(mu)
  z <- rnorm(n0 * p)
  if (n > n0) {
    state <- .Random.seed
    set.seed(seed)
    z <- c(z, rnorm((n - n0) * p))
    assign(".Random.seed", state, envir = .GlobalEnv)
  }
  z <- matrix(z[seq_len(n * p)], ncol = p, byrow = TRUE)
  if (p == 1L) return(mu + sqrt(sigma) * z[, 1])
  e <- eigen(sigma, symmetric = TRUE)
  if (p == 3 && min(e$values) < -sqrt(.Machine$double.eps) * max(abs(e$values))) warning("Indefinite annual covariance matrix")
  A <- t(e$vectors %*% (t(e$vectors) * sqrt(pmax(e$values, 0))))
  sweep(z %*% A, 2, mu, "+")
}

# 03 Load the estimates and weights for one simulation
model_average <- function(k) {
  scenario <- jobs$scenario[k]
  sim <- jobs$sim[k]
  id <- sprintf("%s_sim%03d", scenario, sim)
  load(file.path(data_dir, scenario, "SS3", sprintf("sim%03d.RData", sim)))
  weights <- read.csv(file.path(out_dir, scenario, "weights", paste0(id, "_weights.csv")), check.names = FALSE)
  base <- base_counts[base_counts$scenario == scenario & base_counts$sim == sim, -(1:2)]

  # 04 Align model and year keys
  models <- SS3$model_info$model
  years <- 1950:2022
  ny <- length(years)
  nm <- length(models)
  W <- as.matrix(weights[match(models, weights$model), -1])
  rp <- SS3$reference_points[match(models, SS3$reference_points$model), ]
  ts <- SS3$timeseries
  cr <- SS3$correlation
  ts <- ts[order(match(ts$model, models), ts$year), ]
  cr <- cr[order(match(cr$model, models), cr$year), ]
  stopifnot(all(SS3$model_info$scenario == scenario), all(SS3$model_info$sim == sim),
            nm == 9, !anyDuplicated(models), ncol(W) == 9, all(W >= 0), max(abs(colSums(W) - 1)) < 1e-10,
            identical(models, rp$model), setequal(models, base$model), !anyDuplicated(base$model),
            all(ts$model == rep(models, each = ny + 1)), all(ts$year == rep(1950:2023, nm)),
            all(cr$model == rep(models, each = ny)), all(cr$year == rep(years, nm)))

  # 05 Compute weighted point estimates
  target <- data.frame(variable = c(rep("SSB", ny + 1), rep("F", ny), "SSB/SSBMSY", "F/FMSY"),
                       year = c(1950:2023, years, 2023, 2022))
  values <- rbind(matrix(ts$SSB, ncol = nm), matrix(ts$F[ts$year <= 2022], ncol = nm),
                  ts$SSB_SSBMSY[ts$year == 2023], ts$F_FMSY[ts$year == 2022])
  point <- values %*% W

  # 06 Allocate draws by method and model
  counts <- round(W * n_draw)
  counts[W > 0 & counts == 0] <- 1L
  initial <- counts
  initial[, names(base)[-1]] <- as.matrix(base[match(models, base$model), -1])
  family_id <- setNames(integer(ncol(W)), colnames(W))
  family_id[c("POW-CPUE", "PNW-CPUE", "POW-AGE", "PNW-AGE")] <- 1:4
  scenario_id <- as.integer(sub("Scenario", "", scenario))

  results <- list()
  boundary <- numeric(nm)
  for (method in colnames(W)) {
    set.seed(sim)
    draws <- matrix(NA_real_, sum(counts[, method]), nrow(target))
    offset <- 0L
    for (i in seq_along(models)) {
      n <- counts[i, method]
      n0 <- initial[i, method]
      if (n == 0 && n0 == 0) next
      rows <- offset + seq_len(n)
      offset <- offset + n
      x <- ts[ts$model == models[i], ]
      r <- cr[cr$model == models[i], ]
      seed <- 20261127 + scenario_id * 1e8 + sim * 1e5 + family_id[method] * 1e4 + i * 100

      # 07 Draw FMSY, F/FMSY and SSB jointly for each year
      a <- rp$FMSY_std[i]
      for (j in seq_along(years)) {
        b <- x$F_FMSY_std[j]
        c0 <- x$SSB_std[j]
        ab <- r$cor_FMSY_Fratio[j] * a * b
        ac <- r$cor_FMSY_SSB[j] * a * c0
        bc <- r$cor_Fratio_SSB[j] * b * c0
        sigma <- matrix(c(a^2, ab, ac, ab, b^2, bc, ac, bc, c0^2), 3)
        mu <- c(rp$FMSY[i], x$F_FMSY[j], x$SSB[j])
        z <- draw_normal(n, n0, mu, sigma, seed + j)
        draws[rows, j] <- z[, 3]
        draws[rows, ny + 1 + j] <- z[, 1] * z[, 2]
      }

      # 08 Draw the two terminal ratios on the log scale, then SSB for 2023
      mu <- c(x$F_FMSY[ny], x$SSB_SSBMSY[ny + 1])
      cv <- c(x$F_FMSY_std[ny], x$SSB_SSBMSY_std[ny + 1]) / mu
      v <- log(1 + cv^2)
      cross <- r$cor_Bratio_Fratio[ny] * cv[1] * cv[2]
      cov_log <- if (1 + cross > 0) log(1 + cross) else 0
      sigma <- matrix(c(v[1], cov_log, cov_log, v[2]), 2)
      if (method == "EQW") boundary[i] <- min(eigen(sigma, symmetric = TRUE, only.values = TRUE)$values)
      ratio <- exp(draw_normal(n, n0, log(mu) - v / 2, sigma, seed + 75L))
      draws[rows, 2 * ny + c(2, 3)] <- ratio[, c(2, 1)]
      draws[rows, ny + 1] <- draw_normal(n, n0, x$SSB[ny + 1], x$SSB_std[ny + 1]^2, seed + 74L)
    }

    # 09 Summarize the pooled draws by median and central 80% interval
    q <- t(apply(draws, 2, quantile, probs = c(0.5, 0.1, 0.9), names = FALSE))
    results[[method]] <- data.frame(method, target, point = point[, method], median = q[, 1],
                                    LCI = q[, 2], UCI = q[, 3], n_draw = nrow(draws))
  }

  # 10 Check and export all estimates
  result <- do.call(rbind, results)
  rownames(result) <- NULL
  stopifnot(nrow(result) == nrow(target) * ncol(W), all(is.finite(as.matrix(result[4:8]))),
            all(result$LCI <= result$median & result$median <= result$UCI))
  write.csv(result, file.path(out_dir, scenario, "estimates", paste0(id, "_estimates.csv")), row.names = FALSE)
  if (any(boundary < 0)) {
    info <- data.frame(scenario, sim, model = models, min_eigenvalue = boundary)
    return(info[boundary < 0, ])
  }
  NULL
}

# 11 Run the simulations sequentially or in parallel
run_batch <- function(ids) {
  if (workers == 1L) return(lapply(ids, model_average))
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("data_dir", "out_dir", "jobs", "n_draw", "base_counts", "draw_normal", "model_average"),
                          envir = environment())
  parallel::parLapplyLB(cl, ids, model_average, chunk.size = 1L)
}

issues <- list()
for (sc in scenarios) {
  message("  ", sc, ": 100 simulations")
  issues[[sc]] <- do.call(rbind, run_batch(which(jobs$scenario == sc)))
}
issues <- do.call(rbind, issues)
if (is.null(issues)) issues <- data.frame(scenario = character(), sim = integer(), model = character(), min_eigenvalue = numeric())
write.csv(issues, file.path(out_dir, "terminal_covariance.csv"), row.names = FALSE)
message("  Terminal matrices with negative eigenvalues clipped to zero: ", nrow(issues))
