test_that("effective ranges agree with covariance functions", {
  types <- c("exponential", "gaussian", "spherical", "triangular", "circular",
    "cubic", "pentaspherical", "gravity", "rquad", "magnetic", "cosine",
    "wave", "jbessel", "matern", "cauchy", "pexponential")
  compact <- c("spherical", "triangular", "circular", "cubic", "pentaspherical")
  for (type in types) {
    shapes <- if (type == "matern") c(0.2, 0.5, 1, 2, 5) else if (type %in% c("cauchy", "pexponential")) c(0.5, 1, 1.6) else NA_real_
    for (shape in shapes) {
      extra <- if (is.na(shape)) NULL else shape
      range <- range_from_effective_range(type, 2, extra)
      params <- do.call(spcov_params, c(list(spcov_type = type, de = 1, ie = 0, range = range), if (!is.null(extra)) list(extra = extra)))
      expected <- if (type %in% compact) 0 else exp(-3)
      expect_equal(as.numeric(spcov_vector(params, 2)), expected, tolerance = 1e-9, info = paste(type, shape))
    }
  }
  expect_equal(range_from_effective_range("jbessel", 2) / range_from_effective_range("jbessel", 4), 2)
})

test_that("constrained range transforms use the effective range", {
  for (type in c("exponential", "gaussian", "spherical", "triangular", "circular",
                 "cubic", "pentaspherical", "gravity", "rquad", "magnetic", "cosine",
                 "wave", "matern", "cauchy", "pexponential")) {
    extra <- if (type %in% c("matern", "cauchy", "pexponential")) 1 else NULL
    cap <- 12
    raw_cap <- if (type == "matern") cap / 3 else range_from_effective_range(type, cap, extra)
    er <- 3
    raw <- if (type == "matern") er / 3 else range_from_effective_range(type, er, extra)
    initial <- structure(list(initial = c(range = raw, extra = extra), is_known = c(range = FALSE)), class = type)
    data <- list(range_constrain = TRUE, range_constrain_value = cap)
    transformed <- orig2optim_range(initial, data)
    expect_equal(unname(transformed$value), qlogis(raw / raw_cap) + log(raw_cap))
    expect_equal(optim2orig_range(transformed$value, data, type, extra), raw, tolerance = 1e-10)
    for (factor in c(0.5, 1, 2)) {
      cap_er <- er * factor
      range1 <- if (type == "matern") cap_er / 3 else range_from_effective_range(type, cap_er, extra)
      range2 <- if (type == "matern") 1000 * cap_er / 3 else range_from_effective_range(type, 1000 * cap_er, extra)
      params1 <- do.call(spcov_params, c(list(spcov_type = type, de = 1, ie = 0, range = range1), if (!is.null(extra)) list(extra = extra)))
      params2 <- do.call(spcov_params, c(list(spcov_type = type, de = 1, ie = 0, range = range2), if (!is.null(extra)) list(extra = extra)))
      expect_equal(as.numeric(spcov_vector(params1, 0.7)), as.numeric(spcov_vector(params2, 700)), tolerance = 1e-10)
    }
  }
  initial <- structure(list(initial = c(range = 3.98), is_known = c(range = FALSE)), class = "exponential")
  data <- list(range_constrain = TRUE, range_constrain_value = 12)
  transformed <- orig2optim_range(initial, data)
  expect_equal(optim2orig_range(transformed$value, data, "exponential"), 3.96)
  initial$initial[["range"]] <- 1
  shifted <- orig2optim_range(initial, data)$value[["range_logodds"]]
  expect_equal(shifted - logit(1 / 4), log(4))
  for (shape in c(0.5, 1.6)) {
    raw_cap <- range_from_effective_range("pexponential", 12, shape)
    initial <- structure(list(initial = c(range = raw_cap * 0.4, extra = shape), is_known = c(range = FALSE)), class = "pexponential")
    transformed <- orig2optim_range(initial, data)
    expect_equal(unname(transformed$value), qlogis(0.4) + log(raw_cap))
    expect_equal(optim2orig_range(transformed$value, data, "pexponential", shape), raw_cap * 0.4)
    initial$initial[["range"]] <- raw_cap * 0.995
    transformed <- orig2optim_range(initial, data)
    expect_equal(optim2orig_range(transformed$value, data, "pexponential", shape), raw_cap * 0.99)
  }
  range1 <- range_from_effective_range("jbessel", 2)
  range2 <- range_from_effective_range("jbessel", 2000)
  expect_equal(as.numeric(spcov_vector(spcov_params("jbessel", de = 1, ie = 0, range = range1), 0.7)),
               as.numeric(spcov_vector(spcov_params("jbessel", de = 1, ie = 0, range = range2), 700)), tolerance = 1e-10)
})

test_that("jbessel fits are unaffected by range_constrain", {
  d <- data.frame(x = seq(0, 1, length.out = 30), y = sin(seq_len(30)))
  a <- splm(y ~ 1, d, xcoord = x, spcov_type = "jbessel", range_constrain = FALSE)
  b <- splm(y ~ 1, d, xcoord = x, spcov_type = "jbessel", range_constrain = TRUE)
  expect_identical(coef(a), coef(b))
  expect_identical(coef(a, "spcov"), coef(b, "spcov"))
  expect_identical(as.numeric(logLik(a)), as.numeric(logLik(b)))
  d$z <- rep(c(0, 1), 15)
  a <- spglm(z ~ 1, "binomial", d, xcoord = x, spcov_type = "jbessel", range_constrain = FALSE)
  b <- spglm(z ~ 1, "binomial", d, xcoord = x, spcov_type = "jbessel", range_constrain = TRUE)
  expect_identical(coef(a, "spcov"), coef(b, "spcov"))
  expect_identical(as.numeric(logLik(a)), as.numeric(logLik(b)))
})

test_that("range cap setup respects supplied shapes and degenerate extent", {
  data <- data.frame(x = c(0, 1), y = c(0, 0))
  init <- spcov_initial("cauchy", range = 3, extra = 2)
  setup <- get_range_constrain_setup(data, "x", "y", init, TRUE)
  expect_true(setup$range_constrain)
  init <- spcov_initial("exponential", range = 1, known = "range")
  expect_false(get_range_constrain_setup(data, "x", "y", init, TRUE)$range_constrain)
  data$x <- 0
  init <- spcov_initial("jbessel")
  expect_false(get_range_constrain_setup(data, "x", "y", init, TRUE)$range_constrain)
  d <- data.frame(x = rep(0, 20), z = sin(1:20))
  expect_no_error(splm(z ~ 1, d, xcoord = x, spcov_type = "jbessel"))
})

test_that("random-dominant decorrelation grids use the low effective range", {
  d <- data.frame(x = seq(0, 1, length.out = 30), z = sin(1:30), group = factor(rep(1:3, 10)))
  for (type in c("jbessel", "pexponential")) {
    grid <- decorrelate_grid(z ~ 1, d, spcov_type = type, xcoord = x, random = ~group, dense_grid = FALSE)
    rows <- grid[grid$spcov_type == type & grid[["1 | group"]] > grid$de * 10, ]
    expect_equal(nrow(rows), if (type == "jbessel") 1 else 2)
    er <- mapply(function(range, extra) effective_range_from_range(type, range, extra), rows$range,
      if (type == "pexponential") rows$extra else rep(NA_real_, nrow(rows)))
    expect_equal(unname(er), rep(0.25, nrow(rows)), tolerance = 1e-10)
  }
})

test_that("random-dominant fitting grids select the low effective range", {
  d <- data.frame(x = seq(0, 1, length.out = 30), z = sin(1:30), y = rep(c(0, 1), 15), group = factor(rep(1:3, 10)))
  original <- add_randcov_grids
  selected <- NULL
  local_mocked_bindings(add_randcov_grids = function(...) {
    args <- list(...)
    selected <<- args[[2]][args$randcov_filter, , drop = FALSE]
    do.call(original, args)
  })
  for (type in c("jbessel", "pexponential")) {
    for (model in c("splm", "spglm")) {
      if (model == "splm") {
        suppressWarnings(splm(z ~ 1, d, xcoord = x, spcov_type = type, random = ~group, range_constrain = FALSE))
      } else {
        suppressWarnings(spglm(y ~ 1, "binomial", d, xcoord = x, spcov_type = type, random = ~group, range_constrain = FALSE))
      }
      expect_gt(nrow(selected), 0)
      extra <- if (type == "pexponential") selected$extra else rep(NA_real_, nrow(selected))
      er <- mapply(function(range, shape) effective_range_from_range(type, range, shape), selected$range, extra)
      expect_equal(unname(er), rep(0.25, nrow(selected)), tolerance = 1e-10)
      if (type == "pexponential") expect_equal(unique(selected$extra), 0.4)
    }
  }
})
