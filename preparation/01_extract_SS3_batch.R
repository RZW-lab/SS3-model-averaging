# 01 Paths and scenarios
root <- Sys.getenv("SS3_ROOT", "SS3_runs")
replacement <- Sys.getenv("SS3_REPLACEMENT", "S2sens_114/Scenario2")
output <- file.path("rebuilt", "data")
workers <- as.integer(Sys.getenv("SS3_WORKERS", "4"))
jobs <- expand.grid(sim = 1:100, scenario = paste0("Scenario", 1:3), stringsAsFactors = FALSE)
jobs$source <- file.path(root, jobs$scenario)
jobs$source[jobs$scenario == "Scenario2" & jobs$sim == 48] <- replacement
jobs$file <- file.path(output, jobs$scenario, "SS3", sprintf("sim%03d.RData", jobs$sim))
for (folder in unique(dirname(jobs$file))) dir.create(folder, recursive = TRUE, showWarnings = FALSE)
stopifnot(requireNamespace("r4ss", quietly = TRUE), dir.exists(replacement), !anyDuplicated(jobs$file))
inputs48 <- list.files(file.path(replacement, "ensemble", "sim48"), pattern = "^data[.]dat$",
                       recursive = TRUE, full.names = TRUE)
stopifnot(length(inputs48) == 9L, all(tools::md5sum(inputs48) == "19264a64c205f6a0cd1b9af7118c647b"))

# 02 Selected correlations from covar.sso
read_cor <- function(path, years) {
  file <- file.path(path, "covar.sso")
  text <- rawToChar(readBin(file, "raw", n = file.size(file)))
  pattern <- paste0("Der +Der +(?:annF_MSY +(?:SSB|F)_[0-9]{4}|F_([0-9]{4}) +SSB_\\1|",
                    "SSB_MSY +SSB_1950|Bratio_2023 +F_2022) +[-+.0-9eE]+")
  lines <- regmatches(text, gregexpr(pattern, text, perl = TRUE, useBytes = TRUE))[[1]]
  cv <- read.table(text = lines, col.names = c("type1", "type2", "a", "b", "rho"))
  key <- paste(cv$a, cv$b)
  stopifnot(!anyDuplicated(key), all(is.finite(cv$rho)), all(abs(cv$rho) <= 1))
  rho <- setNames(cv$rho, key)
  f <- paste0("F_", years)
  b <- paste0("SSB_", years)
  pairs <- c(paste("annF_MSY", f), paste("annF_MSY", b), paste(f, b),
             "SSB_MSY SSB_1950", "Bratio_2023 F_2022")
  stopifnot(all(pairs %in% key))
  unname(rho[pairs])
}

# 03 Nine candidate models per replicate
extract_sim <- function(j) {
  scenario <- jobs$scenario[j]
  sim <- jobs$sim[j]
  sim_dir <- file.path(jobs$source[j], "ensemble", paste0("sim", sim))
  members <- sort(list.dirs(sim_dir, recursive = FALSE, full.names = FALSE))
  grid <- expand.grid(h = c(0.7, 0.8, 0.9), M = c(0.2, 0.3, 0.4))
  stopifnot(identical(members, sprintf("sim%d_M%.1fH%.1f", sim, grid$M, grid$h)))
  years <- 1950:2022
  b_years <- 1950:2023
  model_info <- likelihood <- timeseries <- reference_points <- correlation <- list()
  for (i in seq_along(members)) {
    model <- members[i]
    path <- file.path(sim_dir, model)
    fit <- suppressMessages(r4ss::SS_output(dir = path, covar = FALSE, forecast = FALSE,
                                             readwt = FALSE, verbose = FALSE, printstats = FALSE))
    stopifnot(fit$startyr == 1950, fit$endyr == 2022)
    p <- fit$parameters
    dq <- fit$derived_quants
    M <- p["NatM_uniform_Fem_GP_1", "Value"]
    h <- p["SR_BH_steep", "Value"]
    npar <- sum(p$Active_Cnt > 0, na.rm = TRUE)
    stopifnot(model == sprintf("sim%d_M%.1fH%.1f", sim, M, h), npar == fit$N_estimated_parameters)
    model_info[[i]] <- data.frame(scenario, sim, model, M, h, npar)

    # 04 Likelihood components
    ll <- fit$likelihoods_used
    likelihood[[i]] <- data.frame(model, NLL = ll["TOTAL", "values"],
      NLL_catch = ll["Catch", "values"], NLL_CPUE = ll["Survey", "values"],
      NLL_length = ll["Length_comp", "values"], NLL_age = ll["Age_comp", "values"],
      NLL_rec = ll["Recruitment", "values"], NLL_prior = ll["Parm_priors", "values"],
      NLL_penalty = sum(ll[c("Parm_softbounds", "Crash_Pen"), "values"]))

    # 05 MSY reference points
    u <- dq["annF_MSY", ]
    b <- dq["SSB_MSY", ]
    y <- dq["Dead_Catch_MSY", ]
    reference_points[[i]] <- data.frame(model, FMSY = u$Value, FMSY_std = u$StdDev,
      MSY = y$Value, MSY_std = y$StdDev, SSBMSY = b$Value, SSBMSY_std = b$StdDev)

    # 06 Annual and terminal correlations
    rho <- read_cor(path, years)
    annual <- matrix(rho[1:219], ncol = 3)
    rho_f <- annual[, 1]
    rho_b <- rho[220]
    rho_end <- rho[221]
    correlation[[i]] <- data.frame(model, year = years, cor_FMSY_Fratio = rho_f,
      cor_FMSY_SSB = annual[, 2], cor_Fratio_SSB = annual[, 3],
      cor_SSB1950_SSBMSY = ifelse(years == 1950, rho_b, NA_real_),
      cor_Bratio_Fratio = ifelse(years == 2022, rho_end, NA_real_))

    # 07 Time series and delta-method standard errors
    ssb <- dq[paste0("SSB_", b_years), ]
    fr <- dq[paste0("F_", years), ]
    br <- dq[paste0("Bratio_", 1951:2023), ]
    kobe <- fit$Kobe[match(b_years, fit$Kobe$Yr), ]
    stopifnot(all(kobe$Yr == b_years), all(fr$Value == kobe$F.Fmsy[1:73]),
              all(br$Value == kobe$B.Bmsy[-1]), all(ssb$Value == fit$timeseries$SpawnBio[match(b_years, fit$timeseries$Yr)]),
              all(fr$Value == fit$exploitation$F_std[match(years, fit$exploitation$Yr)]))

    F <- u$Value * fr$Value
    F_std <- sqrt((fr$Value * u$StdDev)^2 + (u$Value * fr$StdDev)^2 +
                  2 * F * rho_f * u$StdDev * fr$StdDev)
    cv0 <- ssb$StdDev[1] / ssb$Value[1]
    cv_msy <- b$StdDev / b$Value
    br0_std <- ssb$Value[1] / b$Value * sqrt(cv0^2 + cv_msy^2 - 2 * rho_b * cv0 * cv_msy)
    timeseries[[i]] <- data.frame(model, year = b_years, SSB = ssb$Value, SSB_std = ssb$StdDev,
      F = c(F, NA_real_), F_std = c(F_std, NA_real_), SSB_SSBMSY = kobe$B.Bmsy,
      SSB_SSBMSY_std = c(br0_std, br$StdDev), F_FMSY = c(fr$Value, NA_real_),
      F_FMSY_std = c(fr$StdDev, NA_real_))
  }

  # 08 Save the five tables
  SS3 <- list(model_info = do.call(rbind, model_info), likelihood = do.call(rbind, likelihood),
              timeseries = do.call(rbind, timeseries), reference_points = do.call(rbind, reference_points),
              correlation = do.call(rbind, correlation))
  stopifnot(!anyNA(SS3$model_info), !anyNA(SS3$likelihood), !anyNA(SS3$reference_points),
            all(is.finite(as.matrix(SS3$timeseries[SS3$timeseries$year <= 2022, -1]))),
            all(is.finite(SS3$timeseries$SSB)), all(is.finite(SS3$timeseries$SSB_SSBMSY_std)))
  save(SS3, file = jobs$file[j])
  invisible(j)
}

# 09 Batch extraction
run_batch <- function(index) {
  if (workers == 1L) return(lapply(index, extract_sim))
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterExport(cl, c("jobs", "read_cor", "extract_sim"), envir = environment())
  parallel::parLapplyLB(cl, index, extract_sim, chunk.size = 1L)
}
index <- seq_len(nrow(jobs))
invisible(run_batch(index))

# 10 Check saved tables
for (j in index) {
  e <- new.env()
  stopifnot(identical(load(jobs$file[j], envir = e), "SS3"))
  x <- e$SS3
  stopifnot(identical(names(x$model_info), c("scenario", "sim", "model", "M", "h", "npar")),
            all(x$model_info$scenario == jobs$scenario[j]), all(x$model_info$sim == jobs$sim[j]),
            all(sapply(x, nrow) == c(9, 9, 666, 9, 657)), sum(!is.na(x$correlation[, 3:7])) == 1989)
}
message(length(index), " simulations saved to ", output)
