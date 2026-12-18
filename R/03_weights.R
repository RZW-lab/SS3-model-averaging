# 01 Set the input folders and weighting parameters
scenarios <- paste0("Scenario", 1:3)
lambda <- 0.1
normalize <- function(x) x / sum(x)

model_weights <- function(scenario, sim) {
  file <- sprintf("sim%03d.RData", sim)
  load(file.path(data_dir, scenario, "SS3", file))
  load(file.path(data_dir, scenario, "Hindcast", file))
  models <- SS3$model_info$model
  n <- length(models)
  stopifnot(n == 9L, !anyDuplicated(models), setequal(models, Hindcast$retro$model))
  stopifnot(all(SS3$model_info$scenario == scenario), all(SS3$model_info$sim == sim))

  # 02 Equal and AIC weights
  nll <- SS3$likelihood$NLL[match(models, SS3$likelihood$model)]
  aic <- 2 * (nll + SS3$model_info$npar)
  delta <- aic - min(aic)
  eqw <- rep(1 / n, n)
  aic_delta <- normalize(exp(-delta / 2))
  aic_l <- if (max(delta) == 0) eqw else normalize(0.25 + 0.75 * (1 - delta / max(delta)))

  # 03 Use the signed retrospective scores saved for the original analysis
  r <- unique(Hindcast$retro[c("model", "rho_B_used", "rho_F_used")])
  stopifnot(nrow(r) == n)
  r <- r[match(models, r$model), ]
  pnw_b <- normalize(1 / abs(r$rho_B_used))
  pnw_f <- normalize(1 / abs(r$rho_F_used))

  # 04 CPUE weights from fleet-specific training scales
  tr <- Hindcast$training
  cp <- subset(Hindcast$hind_cpue, horizon == 1)
  cp <- cp[order(match(cp$model, models), cp$fleet, cp$year), ]
  key <- cp[cp$model == models[1], ]
  stopifnot(nrow(key) == 20L, all(cp$model == rep(models, each = 20L)), all(cp$year == rep(2013:2022, 2 * n)),
            all(cp$fleet == rep(1:2, each = 10L, times = n)), all(cp$obs == rep(key$obs, n)))
  scale_cp <- tr$scale[match(key$fleet, tr$fleet)]
  pred <- matrix(cp$pred, ncol = n)
  mase <- colMeans(abs(pred - key$obs) / scale_cp)
  pnw_cpue <- normalize(1 / mase)

  # 05 Scale the original ten-year one-step mean age errors
  age <- tr[match(models, tr$model), ]
  pnw_age <- normalize(age$scale / age$age_mae_10y_h1)

  # 06 Optimize regularized weights using a softmax transformation
  fit_pow <- function(loss, method, maxit = 100L) {
    softmax <- function(theta) {
      z <- c(0, theta)
      normalize(exp(z - max(z)))
    }
    objective <- function(theta) {
      w <- softmax(theta)
      loss(w) + lambda / (1 - 1 / n) * sum((w - eqw)^2)
    }
    fit <- optim(rep(0, n - 1L), objective, method = "BFGS", control = list(maxit = maxit))
    stopifnot(fit$convergence %in% 0:1, is.finite(fit$value))
    if (fit$convergence == 1L) {
      cat(scenario, sim, method, maxit, sep = ",", file = log_file, append = TRUE)
      cat("\n", file = log_file, append = TRUE)
    }
    softmax(fit$par)
  }

  # 07 Minimize scaled absolute error of the combined CPUE prediction
  B <- pred / scale_cp
  b <- key$obs / scale_cp
  q <- 1 / nrow(B)
  s <- max(sum(q * abs(drop(B %*% eqw) - b)), 1e-8)
  B <- B / s
  b <- b / s
  pow_cpue <- fit_pow(function(w) sum(q * abs(drop(B %*% w) - b)), "POW-CPUE")

  # 08 Minimize conditional age composition loss
  ca <- subset(Hindcast$hind_CAAL, horizon == 1)
  ca <- ca[order(match(ca$model, models), ca$age, ca$year, ca$length), ]
  ref <- ca[ca$model == models[1], ]
  stopifnot(all(ca$model == rep(models, each = nrow(ref))), all(ca$pred > 0))
  for (v in c("year", "length", "age", "obs")) stopifnot(all(ca[[v]] == rep(ref[[v]], n)))
  P <- matrix(ca$pred, ncol = n)
  counts <- ref$obs
  cells <- nrow(P) / length(unique(ca$age))
  age_loss <- function(w) -sum(counts * log(drop(P %*% w))) / cells
  s_age <- max(age_loss(eqw), 1e-8)
  pow_age <- fit_pow(function(w) age_loss(w) / s_age, "POW-AGE", maxit = 1000L)

  # 09 Check all nine weighting schemes
  weights <- data.frame(model = models, EQW = eqw, "AIC-Delta" = aic_delta, "AIC-L" = aic_l,
    "PNW-B" = pnw_b, "PNW-F" = pnw_f, "PNW-CPUE" = pnw_cpue, "PNW-AGE" = pnw_age,
    "POW-CPUE" = pow_cpue, "POW-AGE" = pow_age, check.names = FALSE, row.names = NULL)
  stopifnot(all(is.finite(as.matrix(weights[-1]))), all(weights[-1] >= 0), max(abs(colSums(weights[-1]) - 1)) < 1e-10)
  weights
}

# 10 Export one weight table per simulation using the replacement already stored as Scenario2 sim048
log_file <- file.path(out_dir, "iteration_limits.csv")
writeLines("scenario,sim,method,maxit", log_file)
for (scenario in scenarios) {
  folder <- file.path(out_dir, scenario, "weights")
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  for (sim in 1:100) {
    weights <- model_weights(scenario, sim)
    file <- file.path(folder, sprintf("%s_sim%03d_weights.csv", scenario, sim))
    write.csv(weights, file, row.names = FALSE)
  }
  message("  ", scenario, " weights complete")
}
message("  BFGS iteration limits reached: ", length(readLines(log_file)) - 1L, " (see iteration_limits.csv)")
