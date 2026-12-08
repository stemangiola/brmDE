test_that("estimate_gene requires a single offset column name", {
  dat <- airway_one_gene_tbl()
  expect_error(estimate_gene(dat, ~ dex), "offset")
  expect_error(estimate_gene(dat, ~ dex, offset_column = NULL), "offset")
  expect_error(estimate_gene(dat, ~ dex, offset_column = ""), "offset")
  expect_error(estimate_gene(dat, ~ dex, offset_column = c("offset", "lib")), "offset")
  expect_error(
    estimate_gene(dat, ~ dex, offset_column = "missing_offset"),
    "not found"
  )
  expect_error(
    estimate_gene(dat, ~ dex, offset_column = "offset", dispersion_prior_log_mean = "dispersion"),
    "not found"
  )
})

test_that("handle_NA defaults to an error that names the NA count", {
  dat <- airway_one_gene_tbl()
  dat$counts[c(2, 4)] <- NA_integer_
  expect_error(
    brmDE:::prepare_gene_data(dat, abundance = "counts", offset_column = "offset"),
    "has 2 NA"
  )
})

test_that("handle_NA drops or zeroes missing counts for one gene", {
  dat <- airway_one_gene_tbl()
  dat$counts[c(2, 4)] <- NA_integer_
  kept <- dat$counts[-c(2, 4)]

  expect_message(
    dropped <- brmDE:::prepare_gene_data(
      dat,
      abundance = "counts",
      offset_column = "offset",
      handle_NA = "drop"
    ),
    "Dropping 2 sample\\(s\\)"
  )
  expect_equal(nrow(dropped$data), nrow(dat) - 2L)
  expect_false(anyNA(dropped$data$counts))
  expect_equal(dropped$data$counts, kept)

  expect_message(
    zeroed <- brmDE:::prepare_gene_data(
      dat,
      abundance = "counts",
      offset_column = "offset",
      handle_NA = "zero"
    ),
    "Replacing 2 NA"
  )
  expect_equal(nrow(zeroed$data), nrow(dat))
  expect_equal(zeroed$data$counts[c(2, 4)], c(0L, 0L))
  expect_equal(zeroed$data$counts[-c(2, 4)], kept)

  expect_error(
    brmDE:::prepare_gene_data(
      dat,
      abundance = "counts",
      offset_column = "offset",
      handle_NA = "keep"
    ),
    "drop"
  )
})

test_that("handle_NA = drop refuses a gene whose counts are all missing", {
  dat <- airway_one_gene_tbl()
  dat$counts[] <- NA_integer_
  expect_error(
    brmDE:::prepare_gene_data(
      dat,
      abundance = "counts",
      offset_column = "offset",
      handle_NA = "drop"
    ),
    "every sample"
  )
})

test_that("handle_NA drops missing counts from one gene of a SummarizedExperiment", {
  se <- airway_one_gene()
  SummarizedExperiment::assay(se, "counts")[1, 1] <- NA_integer_
  expect_message(
    prepared <- brmDE:::prepare_gene_data(
      se,
      abundance = "counts",
      offset_column = "offset",
      handle_NA = "drop"
    ),
    rownames(se)
  )
  expect_equal(nrow(prepared$data), ncol(se) - 1L)
  expect_false(anyNA(prepared$data$counts))
})

test_that("prepare_gene_data keeps offset and coerces counts", {
  dat <- airway_one_gene_tbl()
  prepared <- brmDE:::prepare_gene_data(dat, abundance = "counts", offset_column = "offset")
  expect_equal(nrow(prepared$data), nrow(dat))
  expect_equal(prepared$offset_column, "offset")
  expect_type(prepared$data$counts, "integer")
})

test_that("prepare_formula adds response and offset", {
  se <- airway_one_gene()
  expect_true(all(c("dex", "cell") %in% colnames(SummarizedExperiment::colData(se))))
  f <- brmDE:::prepare_formula(~ dex + (1 | cell), abundance = "counts", offset_column = "offset")
  txt <- paste(deparse(f$formula), collapse = " ")
  expect_match(txt, "counts")
  expect_match(txt, "offset\\s*\\(\\s*offset\\s*\\)")
  expect_match(paste(deparse(f$pforms$shape), collapse = " "), "offset\\(0\\)")
})

test_that("prepare_formula does not duplicate an existing offset", {
  se <- airway_one_gene()
  expect_true("offset" %in% colnames(SummarizedExperiment::colData(se)))
  f <- brmDE:::prepare_formula(
    counts ~ dex + offset(offset),
    abundance = "counts",
    offset_column = "offset"
  )
  main <- if (inherits(f, "brmsformula")) f$formula else f
  txt <- paste(deparse(main), collapse = " ")
  expect_equal(length(gregexpr("offset\\s*\\(", txt)[[1]]), 1)
})

test_that("prepare_formula drops the caller frame from the formula", {
  # A formula written inside a function otherwise carries that whole frame into
  # every serialised fit, which for a gene-wise pipeline means one copy of the
  # SummarizedExperiment per gene on disk.
  build <- function() {
    hidden <- matrix(0, nrow = 5e4, ncol = 10)
    brmDE:::prepare_formula(
      ~ dex + (1 | cell),
      abundance = "counts",
      offset_column = "offset",
      dispersion = "dispersion"
    )
  }
  f <- suppressMessages(build())

  expect_identical(environment(f$formula), globalenv())
  expect_identical(environment(f$pforms$shape), globalenv())
  expect_false(exists("hidden", environment(f$formula), inherits = TRUE))
  expect_lt(length(serialize(f, NULL)), 10000)
})

test_that("sanitize_names collapses repeated underscores", {
  dat <- airway_one_gene_tbl()
  dat$assay_groups___altered <- as.character(dat$dex)
  prepared <- brmDE:::prepare_gene_data(
    dat,
    abundance = "counts",
    offset_column = "offset",
    sanitize_names = TRUE
  )
  expect_true("assay_groups_altered" %in% names(prepared$data))
  expect_false("assay_groups___altered" %in% names(prepared$data))
})

test_that("nullify_newdata zeroes offset and NAs selected covariates", {
  dat <- airway_one_gene_tbl()
  out <- brmDE:::nullify_newdata(
    dat,
    nullify = "dex",
    offset_column = "offset",
    offset_value = 0
  )
  expect_equal(out$offset, rep(0, nrow(dat)))
  expect_true(all(is.na(out$dex)))
  expect_equal(out$cell, dat$cell)
})

test_that("nullify_newdata rejects a column that is not in the model data", {
  dat <- airway_one_gene_tbl()
  expect_error(
    brmDE:::nullify_newdata(dat, nullify = c("dex", "missing_col")),
    "missing_col"
  )
})

test_that("as_gene_tibble accepts a one-gene SummarizedExperiment", {
  se <- airway_one_gene()
  tbl <- brmDE:::as_gene_tibble(se, abundance = "counts")
  expect_equal(nrow(tbl), ncol(se))
  expect_equal(unique(tbl$.feature), rownames(se))
  expect_equal(
    tbl$counts,
    as.integer(SummarizedExperiment::assay(se, "counts")[1, ])
  )
})

test_that("as_gene_tibble rejects multi-gene SummarizedExperiment", {
  se <- airway_se()[seq_len(2), ]
  expect_error(brmDE:::as_gene_tibble(se), "one gene")
})

# log(mu) = Intercept + offset, so shifting the offset by c moves the Intercept
# by exactly -c. The prior location has to follow, or choosing
# log(effective_library_size) over a reference-relative TMM multiplier
# silently misplaces it.
test_that("intercept_location shifts exactly with the offset", {
  dat <- airway_one_gene_tbl()
  base <- brmDE:::intercept_location(dat, "counts", "offset")
  for (shift in c(-3, 5, 12)) {
    shifted <- dat
    shifted$offset <- dat$offset + shift
    expect_equal(
      brmDE:::intercept_location(shifted, "counts", "offset"),
      base - shift
    )
  }
})

test_that("intercept_location tracks the GLM intercept under either offset convention", {
  dat <- airway_one_gene_tbl()
  lib <- exp(dat$offset)
  conventions <- list(
    effective_library_size = log(lib),
    tmm_multiplier = log(lib) - mean(log(lib))
  )
  for (nm in names(conventions)) {
    d <- dat
    d$offset <- conventions[[nm]]
    mle <- stats::coef(stats::glm(
      counts ~ dex + offset(offset),
      family = stats::poisson, data = d
    ))[["(Intercept)"]]
    expect_lt(
      abs(brmDE:::intercept_location(d, "counts", "offset") - mle),
      1.5,
      label = nm
    )
  }
})

test_that("intercept_location rejects a gene with no reads", {
  dat <- airway_one_gene_tbl()
  dat$counts <- 0L
  expect_error(
    brmDE:::intercept_location(dat, "counts", "offset"),
    "Every count is zero"
  )
})
