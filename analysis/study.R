library(accmeta)
library(mirai)
library(tidyverse)

#### Configuration ####

R_ESTIMATION <- 1000
R_COVERAGE <- 1000
BATCH <- 50
NCORES <- 8
RUN_ESTIMATION <- TRUE
RUN_COVERAGE <- TRUE
path <- here::here("results")
stopifnot(R_ESTIMATION %% BATCH == 0, R_COVERAGE %% BATCH == 0)

#### Scenarios ####

baseline <- list(
  mu = c(qlogis(0.95), qlogis(1 - 0.9), qlogis(0.25)),
  sd = sqrt(c(1.2, 0.5, 0.25)),
  cor = c(eta_xi = 0.6, eta_gamma = 0.7, xi_gamma = 0.7),
  ss = 40:200
)
scenarios <- list(
  baseline = baseline,
  small_sd = modifyList(baseline, list(sd = baseline$sd / 2)),
  small_studies = modifyList(baseline, list(ss = 20:100)),
  high_accuracy = modifyList(
    baseline,
    list(mu = c(qlogis(0.99), qlogis(1 - 0.95), qlogis(0.25)))
  ),
  low_prevalence = modifyList(
    baseline,
    list(mu = c(qlogis(0.95), qlogis(1 - 0.9), qlogis(0.10)))
  ),
  t4 = modifyList(baseline, list(df = 4))
)
n_estimation <- c(10, 15, 25, 50)
n_coverage <- c(10, 15, 25, 50)

methods <- tribble(
  ~method    ,
  ~prior     ,
  ~tag       ,
  ~nu        ,
  ~A         ,
  "TGLMM"    ,
  "ML"       ,
  "ML"       ,
           4 ,
  Inf        ,
  "TLMM"     ,
  "ML"       ,
  "ML"       ,
           4 ,
  Inf        ,
  "TGLMM"    ,
  "W(5,100)" ,
  "W5_100"   ,
           5 ,
         100 ,
  "TLMM"     ,
  "W(5,100)" ,
  "W5_100"   ,
           5 ,
         100 ,
  "IB"       ,
  "W(5,100)" ,
  "W5_100"   ,
           5 ,
         100 ,
  "TGLMM"    ,
  "W(8,10)"  ,
  "W8_10"    ,
           8 ,
          10 ,
  "TLMM"     ,
  "W(8,10)"  ,
  "W8_10"    ,
           8 ,
          10 ,
  "IB"       ,
  "W(8,10)"  ,
  "W8_10"    ,
           8 ,
          10
)
coverage_methods <- filter(methods, method == "IB", prior == "W(5,100)")
ctrl <- accmeta::set_ib_control(H = 100, TOL = 1, VCOV_H = 1000)

cells <- expand_grid(
  scenario = names(scenarios),
  n = sort(union(n_estimation, n_coverage))
) |>
  mutate(
    spec = scenarios[scenario],
    theta = map(spec, function(s) {
      r <- diag(3)
      r[lower.tri(r)] <- s$cor
      sigma <- diag(s$sd) %*% (r + t(r) - diag(3)) %*% diag(s$sd)
      accmeta::list2theta(list(MU = s$mu, SIGMA = sigma))
    }),
    df = map_dbl(spec, function(s) s$df %||% Inf),
    study_ss = map2(spec, n, function(s, n) {
      set.seed(123)
      sample(s$ss, n, TRUE)
    })
  )

jobs <- bind_rows(
  expand_grid(
    filter(cells, n %in% n_estimation),
    methods,
    from = seq(1, R_ESTIMATION, BATCH),
    vcov = FALSE
  ),
  expand_grid(
    filter(cells, n %in% n_coverage),
    coverage_methods,
    from = seq(1, R_COVERAGE, BATCH),
    vcov = TRUE
  )
) |>
  mutate(
    to = from + BATCH - 1,
    file = file.path(
      path,
      if_else(method == "IB", "fits", "estimation"),
      paste0(scenario, "_n", n),
      paste0(method, "_", tag),
      sprintf("reps_%04d_%04d.rds", from, to)
    )
  )

#### Fits ####

fit_one <- function(TASK, JOB, CTRL) {
  prior <- accmeta::set_prior(DEGREES = JOB$nu, SCALE = JOB$A)
  start <- Sys.time()
  if (JOB$method != "IB") {
    fit <- switch(
      JOB$method,
      TGLMM = accmeta::fit_tglmm(
        accmeta::set_meta_data(TASK$tab, CC = 0, VERBOSE = FALSE),
        PRIOR = prior
      ),
      TLMM = accmeta::fit_tlmm(
        accmeta::set_meta_data(TASK$tab, CC = 0.5),
        PRIOR = prior
      )
    )
    return(list(
      theta = fit$THETA,
      time = as.numeric(Sys.time() - start, units = "secs")
    ))
  }
  set.seed(TASK$rep)
  if (is.null(TASK$fit)) {
    fit <- accmeta::fit_ib(
      accmeta::set_meta_data(TASK$tab, CC = 0.5),
      CONTROL = CTRL,
      PRIOR = prior,
      SEEDS = 1e6 + (TASK$rep - 1) * CTRL$H + seq_len(CTRL$H),
      VCOV = JOB$vcov
    )
    fit$TIME <- as.numeric(Sys.time() - start, units = "secs")
  } else {
    fit <- update(TASK$fit, VCOV = TRUE)
  }
  fit$JACOBIAN$SCORE <- NULL
  fit
}

todo <- filter(jobs, if_else(vcov, RUN_COVERAGE, RUN_ESTIMATION))
with(daemons(NCORES), {
  for (i in seq_len(nrow(todo))) {
    job <- todo[i, ]
    reps <- seq(job$from, job$to)
    stored <- if (file.exists(job$file)) {
      readRDS(job$file)$fit
    } else {
      vector("list", length(reps))
    }
    need <- which(map_lgl(stored, function(f) {
      is.null(f) || (job$vcov && (is_error_value(f) || is.null(f$JACOBIAN)))
    }))
    if (length(need) == 0) {
      next
    }
    message(
      job$scenario,
      " n = ",
      job$n,
      " ",
      job$method,
      " ",
      job$prior,
      ", reps ",
      job$from,
      "-",
      job$to,
      ": ",
      length(need),
      " fits"
    )
    tasks <- map(need, function(k) {
      set.seed(reps[k])
      list(
        rep = reps[k],
        tab = accmeta::sim_data(
          job$n,
          job$theta[[1]],
          job$study_ss[[1]],
          DF = job$df
        ),
        fit = if (is_error_value(stored[[k]])) NULL else stored[[k]]
      )
    })
    stored[need] <- mirai_map(
      tasks,
      fit_one,
      .args = list(JOB = job, CTRL = ctrl)
    )[.progress]
    dir.create(dirname(job$file), recursive = TRUE, showWarnings = FALSE)
    saveRDS(tibble(rep = reps, fit = stored), paste0(job$file, ".tmp"))
    file.rename(paste0(job$file, ".tmp"), job$file)
  }
})

#### Coverage ####

coverage <- jobs |>
  filter(vcov, file.exists(file)) |>
  mutate(res = map(file, readRDS)) |>
  select(scenario, n, theta, res) |>
  unnest(res) |>
  filter(map_lgl(fit, function(f) {
    !is_error_value(f) && !is.null(f$JACOBIAN)
  })) |>
  mutate(
    ci = map2(fit, theta, function(f, theta) {
      pars <- accmeta::theta2list(theta)
      r <- cov2cor(pars$SIGMA)
      truths <- list(
        working = accmeta::theta2joe(theta),
        natural = c(pars$MU, sqrt(diag(pars$SIGMA)), r[lower.tri(r)])
      )
      expand_grid(scale = names(truths), method = c("wald", "basic")) |>
        mutate(
          ci = map2(scale, method, function(scale, method) {
            ci <- confint(f, METHOD = method, SCALE = scale)
            tibble(
              param = rownames(ci),
              truth = truths[[scale]],
              lo = ci[, 1],
              hi = ci[, 2]
            )
          })
        ) |>
        unnest(ci)
    })
  ) |>
  select(scenario, n, ci) |>
  unnest(ci) |>
  group_by(scenario, n, scale, method, param) |>
  summarise(
    n_rep = n(),
    coverage = mean(lo <= truth & truth <= hi),
    mc_se = sqrt(coverage * (1 - coverage) / n_rep),
    .groups = "drop"
  )
saveRDS(coverage, file.path(path, "coverage.rds"))

#### Light fits ####

fits_light <- jobs |>
  distinct(scenario, n, method, tag, file) |>
  filter(file.exists(file)) |>
  mutate(estimator = paste0(method, "_", tag), res = map(file, readRDS)) |>
  select(scenario, n, estimator, res) |>
  unnest(res) |>
  filter(!map_lgl(fit, is_error_value)) |>
  transmute(
    scenario,
    n,
    estimator,
    rep,
    theta = map(fit, function(x) x$THETA %||% x$theta),
    time = map_dbl(fit, function(x) x$TIME %||% x$time),
    stop = map_chr(fit, function(x) x$STOP %||% NA),
    n_iter = map_int(fit, function(x) as.integer(x$N_ITER %||% NA)),
    cause = map_chr(fit, function(x) {
      if (!identical(x$STOP, "boundary")) {
        return(NA)
      }
      w <- accmeta::theta2joe(x$THETA) +
        x$CONTROL$STEP * x$GAP[nrow(x$GAP), ]
      lsd <- log(x$CONTROL$BOX_SD)
      if (any(w[4:6] < lsd[1] | w[4:6] > lsd[2])) "sigma" else "rho"
    })
  )
saveRDS(fits_light, file.path(path, "fits_light.rds"))
