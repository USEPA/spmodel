skip_if_not(identical(Sys.getenv("SPMODEL_RUN_EXTRAS"), "true"))

test_that("block defaults and size validation are explicit", {
  a <- get_local_list_prediction_block(TRUE)
  b <- get_local_list_prediction_block(list(size_new = 10))
  expect_identical(a$method, "subset")
  expect_identical(a$method_new, "subset")
  expect_identical(a$ordering, "grts")
  expect_identical(b$method, "subset")
  expect_identical(b$method_new, "subset")
  expect_identical(get_local_list_prediction_block(list(size = 1.9))$size, 1L)
  expect_identical(get_local_list_prediction_block(list(size = Inf))$size, Inf)
  for (v in list(0, -1, NA_real_, c(1, 2), "2")) {
    expect_error(get_local_list_prediction_block(list(size = v)), "local\\$size")
  }
})

test_that("all-row spread selection consumes no random numbers", {
  set.seed(101)
  old <- .Random.seed
  expect_identical(get_block_spread_index("grts", 1:10, rep(0, 10), 10), 1:10)
  expect_identical(.Random.seed, old)
})

test_that("kept-row block cross covariance agrees with the full calculation", {
  set.seed(20)
  d <- data.frame(x = runif(30), y = runif(30), z = rnorm(30))
  fit <- splm(z ~ 1, d, xcoord = x, ycoord = y,
    spcov_initial = spcov_initial("exponential", de = .8, ie = .2, range = .3, known = "given"))
  grid <- data.frame(x = runif(12), y = runif(12))
  keep <- c(3L, 7L, 12L, 26L)
  smaller <- fit
  smaller$obdata <- fit$obdata[keep, , drop = FALSE]
  full <- get_block_quantities(fit, grid, seq_len(nrow(grid)))
  selected <- get_block_quantities(smaller, grid, seq_len(nrow(grid)))
  expect_equal(selected$c0, full$c0[keep], tolerance = 1e-10)
  expect_equal(selected$s0, full$s0, tolerance = 1e-10)
})

test_that("GRTS observed subset matches its explicitly selected rows", {
  skip_if_not_installed("spsurvey")
  set.seed(21)
  d <- data.frame(x = runif(50), y = runif(50), z = rnorm(50))
  fit <- splm(z ~ 1, d, xcoord = x, ycoord = y,
    spcov_initial = spcov_initial("exponential", de = .8, ie = .2, range = .3, known = "given"))
  grid <- data.frame(x = runif(12), y = runif(12))
  set.seed(22)
  keep <- get_block_spread_index("grts", d$x, d$y, 20)
  set.seed(22)
  a <- predict(fit, grid, block = TRUE, se.fit = TRUE,
    local = list(method = "subset", size = 20, size_new = Inf))
  b <- predict(fit, grid, block = TRUE, se.fit = TRUE,
    local = list(method = "all", index = keep, size_new = Inf))
  expect_equal(a, b, tolerance = 1e-10)
})

test_that("coordinate-free spread reaches a later random-effect group", {
  set.seed(23)
  d <- data.frame(z = rnorm(100), group = rep(c("a", "b"), each = 50))
  fit <- splm(z ~ 1, d, random = ~group,
    randcov_initial = randcov_initial(group = .3, known = "given"),
    spcov_initial = spcov_initial("ie", ie = .2, known = "given"))
  grid <- data.frame(group = rep("b", 30))
  exact <- predict(fit, grid, block = TRUE, se.fit = TRUE, local = FALSE)
  set.seed(24)
  subset <- predict(fit, grid, block = TRUE, se.fit = TRUE,
    local = list(size = 30, size_new = Inf))
  expect_lt(abs(subset$se.fit - exact$se.fit), .1)
})

test_that("automatic block selection starts above 10000 on each side", {
  set.seed(25)
  d <- data.frame(x = runif(30), y = runif(30), z = rnorm(30))
  fit <- splm(z ~ 1, d, xcoord = x, ycoord = y,
    spcov_initial = spcov_initial("exponential", de = .8, ie = .2, range = .3, known = "given"))
  grid <- d[rep(1:30, length.out = 10001), c("x", "y")]
  calls <- character()
  testthat::local_mocked_bindings(
    get_block_quantities = function(object, grid, nodes, ...) list(c0 = rep(0, nrow(object$obdata)), s0 = 1),
    get_block_spread_index = function(ordering, x, y, k, index_name = "index") {
      calls <<- c(calls, index_name)
      seq_len(min(k, length(x)))
    }, .package = "spmodel")
  fit$n <- 10000L
  expect_no_message(predict(fit, grid[1:10000, ], block = TRUE))
  expect_length(calls, 0)
  expect_message(predict(fit, grid, block = TRUE), "prediction locations")
  expect_identical(calls, "index_new")
  calls <- character()
  fit$n <- 10001L
  expect_message(predict(fit, grid[1:4, ], block = TRUE), "sample size")
  expect_identical(calls, "index")
})

test_that("block covariance batch size changes above 50000 observations", {
  set.seed(26)
  d <- data.frame(x = runif(10), y = runif(10), z = rnorm(10))
  fit <- splm(z ~ 1, d, xcoord = x, ycoord = y,
    spcov_initial = spcov_initial("exponential", de = .8, ie = .2, range = .3, known = "given"))
  grid <- data.frame(x = rep(.5, 205), y = rep(.5, 205))
  batches <- integer()
  testthat::local_mocked_bindings(covmatrix = function(object, newdata, ...) {
    if (nrow(object$obdata) >= 50000L) batches <<- c(batches, nrow(newdata))
    Matrix::Matrix(0, nrow = nrow(newdata), ncol = nrow(object$obdata), sparse = TRUE)
  }, .package = "spmodel")
  fit$obdata <- d[rep(1L, 50000L), ]
  get_block_quantities(fit, grid, nodes = 1:2)
  expect_identical(batches, 205L)
  batches <- integer()
  fit$obdata <- d[rep(1L, 50001L), ]
  get_block_quantities(fit, grid, nodes = 1:2)
  expect_identical(batches, c(100L, 100L, 5L))
})
