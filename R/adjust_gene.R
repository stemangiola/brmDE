#' Adjust one gene by removing unwanted effects
#'
#' Posterior residuals are added to fitted values from a newdata grid where
#' selected covariates are set to `NA` and the offset is set to
#' `offset_reference`. Random effects are included or dropped via
#' `re_formula`. This is the gene-wise form of the immuneBodyMap
#' `remove_unwanted_effect()` step.
#'
#' Arguments are taken as given rather than checked. `offset_column` must name
#' a column of `fit$data`, or the offset arithmetic yields `NA`; a `newdata`
#' you supply must have the same number of rows as `fit$data`, or the residual
#' and fitted draws will be recycled against each other; and `sample_id`, when
#' given, must have one entry per row of the result.
#'
#' @param fit A `brmsfit` from [estimate_gene()].
#' @param nullify Character vector of covariate names to set to `NA` in
#'   `newdata` (nuisance terms). Ignored if `newdata` is supplied.
#' @param newdata Optional data frame passed to `brms::fitted()`. If `NULL`,
#'   `fit$data` is used after applying `nullify` and `offset_reference`. Supply
#'   the offset column yourself when you pass this: the offset term is part of
#'   the model, so it is read from `newdata` rather than dropped.
#' @param re_formula Random-effect formula for the fitted component.
#'   Use `NA` to drop all random effects; `~(1 | tissue_groups)` keeps
#'   tissue intercepts.
#' @param offset_column Name of the offset column in `fit$data`, the same one
#'   passed to [estimate_gene()].
#' @param offset_reference Log library size the adjusted counts are reported
#'   at, written into the offset column of `newdata`. Defaults to
#'   `median(offset)`, the log of the median effective library size, so the
#'   numbers come back in the range of the observed counts. `0` reports
#'   `counts / exp(offset)` instead, which for the documented TMM offset
#'   `log(effective_library_size)` is a rate per unit of
#'   `lib.size * norm.factors` rather than a count. Every sample is moved by
#'   the same constant either way, so this sets the reported scale and nothing
#'   else: fitted values and residuals stay on one scale, and no contrast
#'   changes.
#' @param robust If `TRUE`, summarise the posterior with medians.
#' @param correct_by_offset If `TRUE`, move the residuals from each sample's
#'   own library size to `offset_reference`, as the fitted values already are.
#' @param sample_id Optional character vector of sample ids to bind onto the
#'   result, one per row.
#'
#' @return A tibble with `adjusted___`, `residuals___`, and `fitted___`
#'   posterior summaries, one row per observation.
#'
#' @examples
#' \dontrun{
#' data("airway", package = "airway")
#' se <- airway["ENSG00000120129", ]
#' se$offset <- log(colSums(SummarizedExperiment::assay(airway, "counts")))
#' se$dex <- relevel(factor(se$dex), ref = "untrt")
#' fit <- estimate_gene(se, ~ dex + (1 | cell), offset_column = "offset")
#'
#' adjust_gene(
#'   fit,
#'   nullify = "dex",
#'   re_formula = ~(1 | cell)
#' )
#' }
#'
#' @export
adjust_gene <- function(fit,
                        nullify = NULL,
                        newdata = NULL,
                        re_formula = ~0,
                        offset_column = "offset",
                        offset_reference = stats::median(fit$data[[offset_column]]),
                        robust = TRUE,
                        correct_by_offset = TRUE,
                        sample_id = NULL) {
  if (is.null(newdata)) {
    newdata <- nullify_newdata(
      fit$data,
      nullify = nullify,
      offset_column = offset_column,
      offset_value = offset_reference
    )
  }

  fitted_residuals <- stats::residuals(fit, robust = robust, summary = FALSE)

  if (isTRUE(correct_by_offset)) {
    # The offset is a log effective library size, not a multiplier, so each
    # sample's counts are moved from its own library size to the reference and
    # residuals and fitted values are on one scale before they are added.
    fitted_residuals <- sweep(
      fitted_residuals, 2,
      exp(fit$data[[offset_column]] - offset_reference),
      FUN = "/"
    )
  }

  # The offset term is left in the model rather than excluded, so the reference
  # written into `newdata` is what the fitted values are predicted at.
  fitted_values <- stats::fitted(
    fit,
    newdata = newdata,
    re_formula = re_formula,
    summary = FALSE
  )

  adjusted_counts <- fitted_values + fitted_residuals

  summarise_draws <- function(x, prefix) {
    tbl <- tibble::as_tibble(brms::posterior_summary(x, robust = robust))
    names(tbl) <- paste0(prefix, names(tbl))
    tbl
  }

  out <- dplyr::bind_cols(
    summarise_draws(adjusted_counts, "adjusted___"),
    summarise_draws(fitted_residuals, "residuals___"),
    summarise_draws(fitted_values, "fitted___")
  )

  if (!is.null(sample_id)) {
    out$sample_id <- sample_id
  }

  out
}
