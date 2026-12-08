library(accmeta)
library(tidyverse)

#### Configuration ####

NCORES <- 2
path <- here::here("results")
ctrl_ib <- set_control(
  "ib",
  WORKPAR = "Joe",
  H = 2000,
  VCOV_H = 2000,
  VCOV_N_NODES = 15,
  NCORES = NCORES
)

#### Data ####

karageorgopoulos <- tibble(
  TP = c(18, 59, 12, 15, 6, 18, 12, 37, 37, 71, 72, 7, 14, 15),
  P = c(22, 98, 23, 30, 11, 20, 18, 41, 58, 97, 76, 8, 16, 19),
  TN = c(89, 635, 44, 101, 122, 248, 139, 135, 18, 86, 147, 26, 11, 25),
  N = c(108, 759, 58, 113, 125, 263, 183, 161, 20, 122, 175, 29, 24, 26)
) |>
  transmute(n11 = TP, n10 = N - TN, n01 = P - TP, n00 = TN)

ye <- tibble(
  n11 = c(23, 0, 8, 9, 14, 5, 3, 11, 7, 25, 30, 105, 85, 24, 9),
  n10 = c(4, 10, 20, 21, 3, 17, 3, 8, 3, 22, 17, 102, 25, 17, 5),
  n01 = c(0, 1, 2, 7, 5, 5, 2, 8, 2, 10, 8, 171, 31, 56, 3),
  n00 = c(67, 18, 170, 51, 47, 174, 41, 35, 18, 85, 204, 5022, 968, 115, 64)
)

launois <- tibble(
  TP = c(39, 11, 53, 77, 54, 14, 24, 12, 27, 6),
  P = c(150, 15, 65, 89, 62, 16, 27, 13, 28, 6),
  TN = c(44213, 2121, 21318, 26358, 1599, 6726, 3979, 682, 2398, 1051),
  N = c(45842, 2220, 22607, 27771, 1759, 7395, 4233, 757, 2768, 1198)
) |>
  transmute(n11 = TP, n10 = N - TN, n01 = P - TP, n00 = TN)

tsang <- tibble(
  n11 = c(28, 47, 34, 33, 85, 75, 287, 25, 38, 19, 53, 49, 33),
  n10 = c(2, 1, 3, 2, 2, 6, 18, 1, 1, 9, 0, 8, 12),
  n01 = c(5, 2, 7, 1, 18, 5, 57, 4, 0, 7, 5, 13, 74),
  n00 = c(89, 105, 79, 55, 358, 268, 529, 421, 177, 366, 16, 203, 2375)
)

yang <- tibble(
  n11 = c(123, 25, 35, 35, 50, 65, 104, 81, 154, 267, 83),
  n10 = c(89, 196, 26, 16, 10, 39, 58, 2882, 0, 166, 13),
  n01 = c(14, 9, 15, 16, 18, 49, 33, 27, 43, 109, 89),
  n00 = c(25, 765, 24, 34, 29, 50, 56, 1982, 106, 334, 17)
)
yang_design <- c(
  "cohort",
  "cohort",
  "case-control",
  "case-control",
  "cohort",
  "case-control",
  "cohort",
  "cohort",
  "case-control",
  "case-control",
  "case-control"
)

telomerase <- tibble(
  n11 = c(25, 17, 88, 16, 40, 38, 23, 27, 14, 37),
  n10 = c(1, 3, 16, 3, 1, 6, 0, 2, 3, 22),
  n01 = c(8, 4, 16, 10, 17, 9, 19, 6, 3, 7),
  n00 = c(25, 11, 31, 80, 137, 24, 12, 18, 29, 7)
)

datasets <- tribble(
  ~dataset                                  ,
  ~model                                    ,
  ~seed                                     ,
  ~tab                                      ,
  ~design                                   ,
  "Karageorgopoulos et al. (2011)"          ,
  "trivariate"                              ,
                                        124 ,
  karageorgopoulos                          ,
  rep(c("cohort", "case-control"), c(8, 6)) ,
  "Ye et al. (2012)"                        ,
  "trivariate"                              ,
                                        127 ,
  ye                                        ,
  rep("cohort", 15)                         ,
  "Launois et al. (2014)"                   ,
  "trivariate"                              ,
                                        125 ,
  launois                                   ,
  rep("cohort", 10)                         ,
  "Tsang et al. (2021), saliva"             ,
  "trivariate"                              ,
                                        128 ,
  tsang                                     ,
  rep("cohort", 13)                         ,
  "Yang et al. (2021)"                      ,
  "trivariate"                              ,
                                        126 ,
  yang                                      ,
  yang_design                               ,
  "Telomerase"                              ,
  "bivariate"                               ,
                                       2025 ,
  telomerase                                ,
  rep("case-control", 10)
)

#### Fits ####

fits <- expand_grid(datasets, method = c("TLMM", "TGLMM", "IB")) |>
  filter(!(model == "bivariate" & method == "TLMM")) |>
  mutate(
    fit = pmap(
      list(method, tab, design, model, seed),
      function(method, tab, design, model, seed) {
        ml_prior <- set_prior(
          DEGREES = if (model == "trivariate") 4 else 3,
          SCALE = Inf
        )
        switch(
          method,
          TLMM = fit_meta_model(
            set_meta_data(
              tab,
              CC = if (any(tab == 0)) 0.5 else 0,
              DESIGN = design,
              VERBOSE = FALSE
            ),
            MODEL = model,
            ESTIMATOR = "lmm",
            PRIOR = ml_prior
          ),
          TGLMM = fit_meta_model(
            set_meta_data(tab, CC = 0, DESIGN = design, VERBOSE = FALSE),
            MODEL = model,
            ESTIMATOR = "glmm",
            PRIOR = ml_prior
          ),
          IB = {
            set.seed(seed)
            fit_meta_model(
              set_meta_data(tab, CC = 0.5, DESIGN = design, VERBOSE = FALSE),
              MODEL = model,
              ESTIMATOR = "ib",
              PRIOR = set_prior(SCALE = 100),
              CONTROL = ctrl_ib,
              VCOV = TRUE
            )
          }
        )
      },
      .progress = TRUE
    )
  ) |>
  select(dataset, model, method, tab, fit)

dir.create(path, showWarnings = FALSE)
saveRDS(fits, file.path(path, "real_data.rds"))
