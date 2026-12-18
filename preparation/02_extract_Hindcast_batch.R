# 01 Paths and scenarios
library(r4ss)
root <- Sys.getenv("SS3_ROOT", "SS3_runs")
replacement <- Sys.getenv("SS3_REPLACEMENT", "S2sens_114/Scenario2")
output <- Sys.getenv("SS3_OUTPUT", "Data")
scale_file <- Sys.getenv("SS3_SCALES", "MASE_scales.csv")
scales <- data.table::fread(scale_file, data.table = FALSE)
scales <- subset(scales, rule %in% c("Hyndman_Koehler_training", "Manuscript"))
workers <- as.integer(Sys.getenv("SS3_WORKERS", "4"))
jobs <- expand.grid(sim = 1:100, scenario = paste0("Scenario", 1:3), stringsAsFactors = FALSE)
jobs$source <- file.path(root, jobs$scenario)
jobs$source[jobs$scenario == "Scenario2" & jobs$sim == 48] <- replacement
jobs$file <- file.path(output, jobs$scenario, "Hindcast", sprintf("sim%03d.RData", jobs$sim))
inputs48 <- list.files(file.path(replacement, "ensemble", "sim48"), pattern = "^data[.]dat$",
                       recursive = TRUE, full.names = TRUE)
stopifnot(length(inputs48) == 9L, all(tools::md5sum(inputs48) == "19264a64c205f6a0cd1b9af7118c647b"))
for (folder in unique(dirname(jobs$file))) dir.create(folder, recursive = TRUE, showWarnings = FALSE)

# 02 SS3 report tables
read_report <- function(path) {
  file <- file.path(path, "Report.sso")
  text <- rawToChar(readBin(file, "raw", n = file.size(file)))
  strsplit(text, if (grepl("\r\n", text, fixed = TRUE)) "\r\n" else "\n", fixed = TRUE)[[1]]
}

block <- function(lines, pattern, fields) {
  start <- if (is.numeric(pattern)) pattern else grep(pattern, lines)
  stopifnot(length(start) == 1L)
  header <- strsplit(trimws(lines[start]), " +")[[1]]
  idx <- match(fields, header)
  stopifnot(!anyNA(idx))
  rows <- lines[(start + 1L):length(lines)]
  n <- which(!grepl("^[0-9]+ ", rows))[1] - 1L
  tab <- strsplit(rows[seq_len(n)], " +")
  x <- as.data.frame(do.call(rbind, lapply(tab, "[", idx)), stringsAsFactors = FALSE)
  names(x) <- fields
  x[] <- lapply(x, type.convert, as.is = TRUE)
  x
}

mean_age <- function(lines, years) {
  a <- block(lines, grep("^CATCH_AT_AGE report:", lines) + 2L, c("Fleet", "Yr", as.character(1:10)))
  a <- a[a$Fleet == 3 & a$Yr %in% years, ]
  stopifnot(!anyDuplicated(a$Yr), setequal(years, a$Yr))
  n <- as.matrix(a[match(years, a$Yr), as.character(1:10)])
  stopifnot(all(rowSums(n) > 0))
  drop(n %*% (1:10)) / rowSums(n)
}

kobe <- function(lines) {
  block(lines, "^Yr +B/Bmsy +F/Fmsy", c("Yr", "B/Bmsy", "F/Fmsy"))
}

# 03 Conditional age probabilities at fixed parameters
predict_caal <- function(path, ghost, work, exe) {
  files <- c("data.ctl", "forecast.ss", "ss3.par")
  stopifnot(all(file.copy(file.path(path, files), work, overwrite = TRUE)))
  dat <- readLines(file.path(path, "data.dat"), warn = FALSE)
  header <- grep("ageerr[[:space:]]+Lbin_lo", dat)
  stopifnot(length(header) == 1L)
  end <- min(which(seq_along(dat) > header & grepl("^ *-9999", dat)))
  stopifnot(is.finite(end))
  ghost$fleet <- -abs(ghost$fleet)
  rows <- apply(ghost, 1, paste, collapse = " ")
  writeLines(append(dat, rows, after = end - 1L), file.path(work, "data.dat"))
  starter <- readLines(file.path(path, "starter.ss"), warn = FALSE)
  init <- grep("use init values in control file", starter)
  stopifnot(length(init) == 1L)
  starter[init] <- "1"
  writeLines(starter, file.path(work, "starter.ss"))

  old <- setwd(work)
  on.exit(setwd(old))
  if (file.exists("CompReport.sso")) stopifnot(file.remove("CompReport.sso"))
  status <- system2(exe, c("-maxfn", "0", "-nohess"), stdout = "run.log", stderr = "run.log")
  stopifnot(status == 0L)
  original <- file.path(path, "ss3.par")
  before <- scan(original, numeric(), comment.char = "#", quiet = TRUE)
  after <- scan("ss3.par", numeric(), comment.char = "#", quiet = TRUE)
  obj <- function(f) as.numeric(sub(".*Objective function value = ([^ ]+).*", "\\1", readLines(f, n = 1)))
  stopifnot(length(before) == length(after), max(abs(after - before) / pmax(1, abs(before))) < 1e-11,
            abs(obj(original) - obj("ss3.par")) < 1e-5)

  lines <- readLines("CompReport.sso", warn = FALSE)
  header <- grep("^Yr Month Seas Subseas Time Fleet ", lines, value = TRUE)
  rows <- grep("^20[0-9]{2} +.* +AGE +.* +skip *$", lines, value = TRUE)
  stopifnot(length(header) == 1L, length(rows) > 0)
  tab <- read.table(text = c(header, rows), header = TRUE)
  subset(tab, Fleet == 3 & SuprPer %in% c("_", "No") & Lbin_lo == Lbin_hi,
         select = c(Yr, Lbin_lo, Bin, Exp))
}

multi_age <- function(home, run, model, raw, work, exe) {
  multi <- vector("list", 6)
  for (k in 2:7) {
    years <- intersect(2022L - k + 2:3, 2018:2022)
    ghost <- raw[raw$year %in% years, ]
    path <- file.path(home, "hindcast_Age", run, model, paste0("retro", k))
    prob <- predict_caal(path, ghost, work, exe)
    stopifnot(nrow(prob) == nrow(ghost) * 11L)
    multi[[k - 1L]] <- data.frame(peel = k, prob)
  }
  do.call(rbind, multi)
}

# 04 Alternative MASE baseline years
baseline <- function(model, fleet, year, value) {
  stopifnot(identical(as.integer(year), seq.int(min(year), 2012L)), all(is.finite(value)))
  data.frame(model, fleet, first_year = min(year), value_2011 = unname(value[year == 2011]),
             value_2012 = unname(value[year == 2012]))
}

# 05 Inputs used for weighting
weight_inputs <- function(Hindcast, i) {
  scenario_id <- jobs$scenario[i]
  sim_id <- jobs$sim[i]
  folder <- file.path(jobs$source[i], "Data", paste0("sim", sim_id))
  b <- read.csv(file.path(folder, "hindSS_rhoB.csv"))
  f <- read.csv(file.path(folder, "hindSS_rhoF.csv"))
  ids <- Hindcast$retro$model
  stopifnot(!anyDuplicated(b$Member), !anyDuplicated(f$Member), setequal(ids, b$Member), setequal(ids, f$Member))
  Hindcast$retro$rho_B_used <- b$PNW_B_RHO[match(ids, b$Member)]
  Hindcast$retro$rho_F_used <- f$PNW_F_RHO[match(ids, f$Member)]

  tr <- Hindcast$training
  if (scenario_id == "Scenario2" && sim_id == 48L) {
    cpue <- readRDS(file.path(folder, "CV_cpue_optimization.rds"))$mase_index_scales
    age <- data.table::fread(file.path(jobs$source[i], "..", "MASE_scores.csv"))
    age_scale <- setNames(age$PNW_AGE_training_scale, age$Member)
    mae <- setNames(age$PNW_AGE_training * age$PNW_AGE_training_scale, age$Member)
  } else {
    x <- subset(scales, scenario == scenario_id & sim == sim_id)
    ref <- subset(x, rule == "Manuscript")
    x <- subset(x, rule == "Hyndman_Koehler_training")
    cpue <- x$denominator[match(c("CPUE fleet 1", "CPUE fleet 2"), x$stream)]
    age_scale <- setNames(x$denominator, x$model)
    age <- read.csv(file.path(folder, "hindage_origin.csv"))
    mae <- setNames(age$PNW_AGE_MASE * ref$denominator[match(age$Member, ref$model)], age$Member)
  }
  tr$scale <- ifelse(tr$fleet == 3, age_scale[tr$model], cpue[tr$fleet])
  tr$age_mae_10y_h1 <- unname(mae[tr$model])
  stopifnot(all(is.finite(tr$scale)), all(tr$scale > 0), all(is.finite(tr$age_mae_10y_h1[tr$fleet == 3])),
            all(is.na(tr$age_mae_10y_h1[tr$fleet != 3])), all(is.finite(as.matrix(Hindcast$retro[-1]))))
  Hindcast$training <- tr
  Hindcast
}

# 06 Extract one simulation
extract_sim <- function(i) {
  home <- normalizePath(jobs$source[i], winslash = "/", mustWork = TRUE)
  run <- paste0("sim", jobs$sim[i])
  full_dir <- file.path(home, "ensemble", run)
  models <- sort(list.dirs(full_dir, recursive = FALSE, full.names = FALSE))
  exe <- file.path(home, "CodeBase", "SS.exe")
  work <- tempfile("caal_")
  dir.create(work)
  one <- readRDS(file.path(home, "Data", run, "CAAL_pred_obs.rds"))
  cells <- one$caa_key_all
  stopifnot(length(models) == 9L, file.exists(exe), setequal(one$model_list, models),
            all(one$age_bins == 0:10), all(cells$fleet == 3), !anyDuplicated(cells[c("year", "Length")]))
  truth <- SS_readdat(file.path(home, "TruespecFolder", run, "data.dat"), version = "3.30", verbose = FALSE)$CPUE
  retro <- hind_cpue <- hind_age <- hind_CAAL <- training <- list()
  for (model in models) {
    m <- match(model, one$model_list)

    lines <- read_report(file.path(full_dir, model))
    full <- kobe(lines)
    index <- block(lines, "^Fleet .*Vuln_bio Obs Exp Calc_Q", c("Fleet", "Yr", "Obs"))
    age <- mean_age(lines, 2002:2022)
    raw <- SS_readdat(file.path(full_dir, model, "data.dat"), version = "3.30", verbose = FALSE)$agecomp
    raw <- subset(raw, fleet == 3 & Nsamp > 0 & year %in% 2013:2022)
    if (model == models[1]) {
      reference <- index
      samples <- raw
      for (j in 1:2) {
        base <- truth[truth$index == j & truth$year <= 2012, ]
        last <- index$Obs[index$Fleet == j & index$Yr == 2012]
        stopifnot(length(last) == 1L, abs(base$obs[base$year == 2012] / last - 1) < 1e-5)
        base$obs[base$year == 2012] <- last
        training[[paste0("cpue", j)]] <- baseline(NA_character_, j, base$year, base$obs)
      }
    }
    stopifnot(identical(index, reference), identical(raw, samples))
    training[[model]] <- baseline(model, 3L, 2002:2012, age[1:11])

    native <- multi_age(home, run, model, raw, work, exe)
    for (k in 1:10) {
      id <- paste(model, k)
      origin <- 2022L - k
      years <- c(origin + 1L, intersect(origin + 2:3, 2018:2022))
      key <- data.frame(model, peel = k, horizon = years - origin, year = years)

      # 07 Retrospective endpoints for Mohn's rho
      path <- file.path(home, "hindcast_SS", run, model, paste0("retro-", k))
      short <- kobe(read_report(path))
      b <- origin + 2L
      f <- origin + 1L
      retro[[id]] <- data.frame(model, peel = k, year_B = b, year_F = f,
        Bratio_full = full[["B/Bmsy"]][match(b, full$Yr)], Bratio_retro = short[["B/Bmsy"]][match(b, short$Yr)],
        Fratio_full = full[["F/Fmsy"]][match(f, full$Yr)], Fratio_retro = short[["F/Fmsy"]][match(f, short$Yr)])

      # 08 CPUE and mean age
      path <- file.path(home, "hindcast_kell", run, model, paste0("retro", k))
      lines <- read_report(path)
      catch <- block(lines, "^Fleet .*vuln_bio", c("Fleet", "Yr", "vuln_bio"))
      q <- block(lines, "^Fleet .*Qbase", c("Fleet", "Qbase"))
      for (j in 1:2) {
        obs <- index[index$Fleet == j, ]
        biomass <- catch[catch$Fleet == j, ]
        hind_cpue[[paste(id, j)]] <- data.frame(key, fleet = j, obs = obs$Obs[match(years, obs$Yr)],
          pred = q$Qbase[match(j, q$Fleet)] * biomass$vuln_bio[match(years, biomass$Yr)])
      }
      path <- file.path(home, "hindcast_Age", run, model, paste0("retro", k))
      lines <- read_report(path)
      hind_age[[id]] <- data.frame(key, mean_age_full = unname(age[match(years, 2002:2022)]),
                                    mean_age_pred = unname(mean_age(lines, years)))

      # 09 Conditional age counts and predicted probabilities
      ghost <- raw[raw$year %in% years, ]
      bins <- seq(20, 204, 4)[ghost$Lbin_lo]
      counts <- as.matrix(ghost[, paste0("a", 0:10)])
      counts <- counts / rowSums(counts) * ghost$Nsamp
      for (j in seq_len(nrow(ghost))) {
        yr <- ghost$year[j]
        cell <- which(cells$year == yr & cells$Length == bins[j])
        stopifnot(length(cell) == 1L, max(abs(counts[j, ] - one$caa_obs[cell, ])) < 1e-8)
        if (yr == origin + 1L) {
          prob <- one$caa_ens[m, cell, ]
        } else {
          z <- native[native$peel == k & native$Yr == yr & native$Lbin_lo == bins[j], ]
          stopifnot(nrow(z) == 11L, setequal(z$Bin, 0:10))
          prob <- z$Exp[match(0:10, z$Bin)]
          prob <- prob / sum(prob)
        }
        stopifnot(all(prob >= 0), abs(sum(prob) - 1) < 1e-8)
        hind_CAAL[[paste(id, j)]] <- data.frame(model, peel = k, horizon = yr - origin, year = yr,
          length = bins[j], age = 0:10, obs = unname(counts[j, ]), pred = unname(prob))
      }
    }
  }

  # 10 Check and save
  Hindcast <- list(retro = retro, hind_cpue = hind_cpue, hind_age = hind_age, hind_CAAL = hind_CAAL, training = training)
  Hindcast <- lapply(Hindcast, function(x) {
    tab <- do.call(rbind, unname(x))
    tab <- tab[do.call(order, tab[intersect(c("model", "horizon", "year", "fleet", "length", "age", "peel"), names(tab))]), ]
    rownames(tab) <- NULL
    stopifnot(all(is.finite(as.matrix(tab[-1]))))
    tab
  })
  stopifnot(nrow(Hindcast$retro) == 90L, nrow(Hindcast$hind_cpue) == 360L, nrow(Hindcast$hind_age) == 180L,
            nrow(Hindcast$hind_CAAL) == 99L * (nrow(samples) + 2L * sum(samples$year >= 2018)),
            nrow(Hindcast$training) == 11L)
  Hindcast <- weight_inputs(Hindcast, i)
  save(Hindcast, file = jobs$file[i], compress = "xz")
  invisible(i)
}

# 11 Batch extraction
run_batch <- function(ids) {
  if (workers == 1L) return(lapply(ids, extract_sim))
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterEvalQ(cl, suppressPackageStartupMessages(library(r4ss)))
  parallel::clusterExport(cl, c("jobs", "scales", "weight_inputs", "read_report", "block", "mean_age", "kobe", "baseline",
                                "predict_caal", "multi_age", "extract_sim"))
  parallel::parLapplyLB(cl, ids, extract_sim, chunk.size = 1L)
}

invisible(run_batch(seq_len(nrow(jobs))))
stopifnot(all(file.exists(jobs$file)))
