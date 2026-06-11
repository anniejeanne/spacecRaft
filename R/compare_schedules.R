#' Compare Measurement Schedules (Regression Case)
#'
#' @author
#' Anne-Charlotte Belloeil (\email{acbelloeil@@gmail.com})
#'
#' @description
#' Compare one or two user-specified temporal designs to an equally spaced
#' reference design via Monte Carlo simulation, following the comparison
#' calculator described in Belloeil, Preacher, & Tomarken (manuscript in
#' preparation). The function estimates how much a given design is expected to
#' outperform or underperform an equally spaced design on a user-selected metric.
#'
#' @details
#' Given a primary \code{schedule} (a vector of time points), the function
#' constructs an equally spaced reference design with the same minimum, maximum,
#' and number of time points. Optionally, a third user-supplied
#' \code{comparison} design can be included. For each design, repeated datasets
#' are simulated from \code{modform} with parameters \code{params}, fit with
#' \code{minpack.lm::nlsLM()}, and evaluated on a criterion: A-, c-, D-, or
#' E-optimality, mean squared error (MSE), or power.
#'
#' The function summarizes each design using the median criterion value across
#' converged replications, except for \code{optimality = "power"}, where the
#' criterion is the mean proportion of converged replications in which the target
#' parameter is statistically significant at level \code{alpha}. The function
#' also reports the percentage of attempted replications that converged and
#' whether each design met the user-specified convergence threshold
#' \code{min_pct_conv}.
#'
#' @param schedule Numeric vector of measurement times (e.g.,
#'   \code{c(0, 1.4, 2.6, 3)}). Required; no default. The equally spaced
#'   reference design uses the same range and length as \code{schedule}.
#' @param comparison Optional numeric vector of measurement times for a third
#'   design. Defaults to \code{NA}. If supplied, it must have the same length as
#'   \code{schedule} and is evaluated alongside \code{schedule} and the equally
#'   spaced reference design.
#' @param modform A formula specifying the functional form of the model. It
#'   should be written as \code{y ~ <expression in terms of x>}, with parameters
#'   denoted by single letters \code{a} through \code{w} (following Sit &
#'   Poulin-Costello's, 1994, tradition). Do not use \code{x}, \code{y}, or
#'   \code{z} as parameter names, and avoid \code{b0}, \code{b1}, etc.
#'   Defaults to \code{y ~ a + b * x}.
#' @param params A named vector or named list of anticipated parameter values.
#'   Each parameter in \code{modform} should appear as a named element (e.g.,
#'   \code{c(a = 1, b = 3, c = 0.5)}). Defaults to \code{c(a = 0, b = 1)}.
#' @param optimality Character scalar specifying the evaluation metric. Must be
#'   one of:
#'   \itemize{
#'   \item \code{"c"}: target-parameter variance;
#'   \item \code{"d"}: determinant of the information matrix;
#'   \item \code{"a"}: average parameter variance;
#'   \item \code{"e"}: minimum eigenvalue of the information matrix;
#'   \item \code{"mse"}: mean squared error of a single target parameter;
#'   \item \code{"power"}: power to detect a nonzero target parameter at level
#'   \code{alpha}.
#'   }
#'   Defaults to \code{"c"}.
#' @param target Character scalar naming the target parameter for
#'   \code{"c"}, \code{"mse"}, or \code{"power"} (ignored otherwise). Must be
#'   one of the parameters in \code{modform}. Defaults to \code{"a"}.
#' @param sigma Numeric scalar specifying the residual standard deviation.
#'   Defaults to \code{0.1}.
#' @param reps Numeric scalar specifying the number of Monte Carlo replications.
#'   Defaults to \code{10000}.
#' @param alpha Numeric scalar specifying the two-tailed significance level for
#'   \code{"power"} (ignored otherwise). Defaults to \code{0.05}.
#' @param min_pct_conv Numeric scalar between 0 and 1 specifying the minimum
#'   proportion of replications that must converge for a design to be treated as
#'   meeting the convergence criterion. The function stops evaluating a design
#'   early if this threshold is no longer mathematically reachable. Defaults to
#'   \code{0.90}.
#' @param progress Logical. If \code{TRUE}, prints progress bars while evaluating
#'   each design. Defaults to \code{TRUE}.
#'
#' @return
#' A \code{data.frame} with 2 or 3 rows (one per design: \code{"schedule"},
#' \code{"evenly-spaced"}, and, if supplied, \code{"comparison"}) and the
#' following columns:
#' \describe{
#' \item{type}{Character: which design the row refers to.}
#' \item{schedules}{Character: comma-separated measurement times for that design.}
#' \item{<criterion>}{Numeric: estimated performance for the chosen metric,
#' rounded to 4 decimals. The column name depends on \code{optimality}.}
#' \item{comparison_to_even_spacing}{Character: percent change relative to the
#' equally spaced design, labeled as better, worse, or equal.}
#' \item{pct_convergence}{Numeric: percentage of attempted replications that
#' converged, on the 0--100 scale, rounded to 1 decimal.}
#' \item{meets_min_pct_conv}{Logical: whether the design met the convergence
#' threshold specified by \code{min_pct_conv}.}
#' }
#'
#' The returned data frame also includes two attributes:
#' \describe{
#' \item{\code{settings}}{A list storing the model, parameter, optimality, and
#' simulation settings used in the comparison.}
#' \item{\code{raw_storage}}{A list containing the raw criterion values from the
#' Monte Carlo replications for each design.}
#' }
#'
#' @references
#' \itemize{
#' \item Belloeil, A.-C. J., Preacher, K. J., & Tomarken, A. J. (in preparation).
#'   OTD: Optimal temporal design tools.
#' \item Sit, V., & Poulin-Costello, M. (1994). \emph{Catalog of curves for curve
#'   fitting}. Victoria, BC: Ministry of Forests, Research Program.
#' }
#'
#' @seealso
#' \code{\link{OTD}},
#' \code{\link{OTD_multilevel}},
#' \code{\link{compare_schedules_multilevel}}
#'
#' @examples
#' set.seed(1)
#' compare_schedules(
#'   schedule = c(0, 1, 9),
#'   comparison = c(0, 4, 9),
#'   modform = y ~ a + b * x,
#'   params = c(a = 0, b = 1),
#'   optimality = "c",
#'   target = "b",
#'   sigma = 0.1,
#'   reps = 10,
#'   min_pct_conv = 0,
#'   progress = FALSE
#' )
#'
#' @export
compare_schedules <- function(schedule,
                              comparison = NA,
                              modform = y ~ a + b * x,
                              params = c(a = 0, b = 1),
                              optimality = "c",        # one of "c", "d", "a", "e", "mse", "power"
                              target = "a",            # used for "c", "mse", and "power"
                              sigma = 0.1,
                              reps = 10000,
                              alpha = 0.05,
                              min_pct_conv = 0.90,
                              progress = TRUE) {

  # ============================================================
  # OTD_nls_compare: compare fixed schedules for nonlinear models
  # ============================================================
  # Uses minpack.lm::nlsLM(), median criterion values, ETA progress bars,
  # and schedule-level convergence screening with early termination.

  # ============================================================
  # 1. standardize inputs
  # ============================================================


  if (!is.list(params) && is.numeric(params) && !is.null(names(params))) params <- as.list(params)
  optimality <- tolower(as.character(optimality))
  target <- tolower(as.character(target))
  schedule <- as.numeric(schedule)

  has_comp <- (!is.null(comparison) && length(comparison) > 0 && !any(is.na(comparison)))
  if (has_comp) comparison <- as.numeric(comparison)

  Tnum <- length(schedule)
  Tmin <- min(schedule)
  Tmax <- max(schedule)
  even_schedule <- round(seq(Tmin, Tmax, length.out = Tnum), 2)
  modfunc <- deparse(stats::formula(modform)[[3]])
  param_names <- setdiff(all.vars(modform[[3]]), "x")

  # ============================================================
  # 2. check arguments
  # ============================================================

  check_args <- function(schedule, comparison, has_comp, modform, params, optimality,
                         target, sigma, reps, alpha, min_pct_conv, progress) {

    # Check schedules.
    if (!is.numeric(schedule) || length(schedule) < 3 || any(!is.finite(schedule))) {
      stop("schedule must be a numeric vector with at least 3 finite timepoints; e.g., schedule = c(0, 1, 2)")
    }
    if (has_comp && (!is.numeric(comparison) || length(comparison) != length(schedule) || any(!is.finite(comparison)))) {
      stop("comparison must be a numeric vector with the same length as schedule; e.g., comparison = c(0, 1, 2)")
    }

    # Check model formula.
    if (!inherits(modform, "formula")) stop("modform must be a formula; e.g., y ~ a + b*x")
    if (deparse(modform[[2]]) != "y") stop("The left-hand side of modform must be \"y\"; e.g., y ~ a + b*x")
    rhs_vars <- all.vars(modform[[3]])
    if (!"x" %in% rhs_vars) stop("The right-hand side of modform must include \"x\" as the independent variable; e.g., y ~ a + b*x")

    # Check parameter values.
    if (!is.list(params) || is.null(names(params))) stop("params must be a named list or named numeric vector; e.g., params = c(a = 1, b = 0.5)")
    pnames <- names(params)
    if (any(!grepl("^[a-w]$", pnames))) stop("parameter names must be single letters a through w; e.g., params = c(a = 1, b = 0.5)")
    bad_vals <- !vapply(params, function(z) is.numeric(z) && length(z) == 1 && !is.na(z), logical(1))
    if (any(bad_vals)) stop(sprintf("each params[[\"%s\"]] must be a numeric scalar; e.g., params = c(a = 1, b = 0.5)", names(params)[which(bad_vals)[1]]))
    needed <- setdiff(rhs_vars, "x")
    missing <- setdiff(needed, pnames)
    if (length(missing)) stop(sprintf("params must include all parameters in modform; missing: %s", paste(missing, collapse = ", ")))

    # Check optimality and target.
    if (!is.character(optimality) || length(optimality) != 1 || !optimality %in% c("c", "d", "a", "e", "mse", "power")) {
      stop("optimality must be one of \"c\", \"d\", \"a\", \"e\", \"mse\", or \"power\"; e.g., optimality = \"a\"")
    }
    if (optimality %in% c("c", "mse", "power")) {
      if (!is.character(target) || length(target) != 1) stop("target must be a single parameter name in quotation marks; e.g., target = \"a\"")
      if (!target %in% needed) stop(sprintf("target must be one of the parameters in modform; options are: %s", paste(needed, collapse = ", ")))
    }

    # Check simulation arguments.
    if (!is.numeric(sigma) || length(sigma) != 1 || is.na(sigma)) stop("sigma must be a numeric scalar; e.g., sigma = 0.1")
    if (sigma < 0) stop("sigma must be non-negative; e.g., sigma = 0.1")
    if (!is.numeric(reps) || length(reps) != 1 || is.na(reps)) stop("reps must be a numeric scalar; e.g., reps = 1000")
    if (reps < 1 || reps != floor(reps)) stop("reps must be a positive integer; e.g., reps = 1000")
    if (!is.numeric(alpha) || length(alpha) != 1 || is.na(alpha) || alpha <= 0 || alpha >= 1) stop("alpha must be between 0 and 1; e.g., alpha = 0.05")
    if (!is.numeric(min_pct_conv) || length(min_pct_conv) != 1 || is.na(min_pct_conv)) stop("min_pct_conv must be a numeric scalar between 0 and 1; e.g., min_pct_conv = 0.9")
    if (min_pct_conv < 0 || min_pct_conv > 1) stop("min_pct_conv must be between 0 and 1; e.g., min_pct_conv = 0.9")
    if (!is.logical(progress) || length(progress) != 1 || is.na(progress)) stop("progress must be either TRUE or FALSE; e.g., progress = TRUE")
  }

  check_args(schedule, comparison, has_comp, modform, params, optimality,
             target, sigma, reps, alpha, min_pct_conv, progress)

  # ============================================================
  # 3. define helper functions
  # ============================================================

  # Label the output column by the criterion being summarized.
  criterion_label <- function(optimality) {
    if (optimality == "c") return("target_variance")
    if (optimality == "a") return("average_variance")
    if (optimality == "d") return("determinant")
    if (optimality == "e") return("eigenvalue")
    if (optimality == "mse") return("MSE")
    if (optimality == "power") return("power")
    "criterion"
  }

  # Fit one simulated dataset with nlsLM().
  fit_model <- function(x, modform, modfunc, params, sigma) {
    y <- stats::rnorm(length(x), eval(parse(text = modfunc), envir = c(params, list(x = x))), sigma)
    data <- data.frame(x = x, y = y)
    minpack.lm::nlsLM(formula = modform,
                      data = data,
                      start = params,
                      control = minpack.lm::nls.lm.control(maxiter = 300))
  }

  # Compute one raw criterion value from a converged model.
  get_crit <- function(modeli, optimality, target, params, alpha) {

    if (optimality %in% c("a", "d", "e", "c")) {
      grad_matrix <- modeli$m$gradient()
      info_matrix <- t(grad_matrix) %*% grad_matrix
    }

    if (optimality == "a") return(sum(diag(solve(info_matrix))))
    if (optimality == "d") return(det(info_matrix))
    if (optimality == "e") return(min(base::eigen(info_matrix, symmetric = TRUE, only.values = TRUE)$values))

    # c-optimality uses the target diagonal of solve(I), not summary() SE.
    if (optimality == "c") {
      j <- which(names(stats::coef(modeli)) == target)
      if (length(j) == 0) return(NA_real_)
      return(solve(info_matrix)[j, j])
    }

    # MSE is squared error of the estimated target parameter, not residual MSE.
    if (optimality == "mse") {
      if (!target %in% names(stats::coef(modeli))) return(NA_real_)
      return((stats::coef(modeli)[target] - params[[target]])^2)
    }

    # Power is the proportion of converged models with p < alpha for the target.
    if (optimality == "power") {
      sm <- try(stats::coef(base::summary(modeli)), silent = TRUE)
      if (inherits(sm, "try-error") || !target %in% rownames(sm) || !"Pr(>|t|)" %in% colnames(sm)) return(NA_real_)
      return(as.numeric(sm[target, "Pr(>|t|)"] < alpha))
    }

    NA_real_
  }

  # Evaluate one fixed schedule across simulation reps.
  eval_schedule <- function(x, label, modform, modfunc, params, optimality, target,
                            sigma, reps, alpha, min_pct_conv, progress) {

    storage <- rep(NA_real_, reps)
    n_converged <- 0L

    if (progress) {
      pb <- progress::progress_bar$new(
        format = paste0("  evaluating ", label, " [:bar] :percent eta: :eta"),
        total = reps, clear = FALSE, width = 75)
    }

    for (i in seq_len(reps)) {
      try({
        modeli <- fit_model(x, modform, modfunc, params, sigma)
        val <- get_crit(modeli, optimality, target, params, alpha)
        storage[i] <- val
        n_converged <- n_converged + as.integer(is.finite(val))
      }, silent = TRUE)

      if (progress) pb$tick()

      # Stop if the minimum convergence proportion is no longer reachable.
      remaining <- reps - i
      max_possible_pct_conv <- (n_converged + remaining) / reps
      if (max_possible_pct_conv < min_pct_conv) {
        if (progress && remaining > 0) pb$tick(remaining)
        break
      }
    }

    pct_conv <- n_converged / reps
    criterion_value <- if (all(is.na(storage))) NA_real_ else {
      if (optimality == "power") mean(storage, na.rm = TRUE) else stats::median(storage, na.rm = TRUE)
    }

    list(
      schedule = x,
      criterion = criterion_value,
      pct_conv = pct_conv,
      storage = storage,
      eligible = pct_conv >= min_pct_conv
    )
  }

  # Compute signed and verbal change relative to evenly spaced.
  summarize_change <- function(v, baseline, minimize) {
    denom <- abs(baseline)
    if (!is.finite(denom) || denom <= .Machine$double.eps || !is.finite(v)) return(NA_character_)
    pct_signed <- (v - baseline) / denom * 100
    if (abs(pct_signed) < .Machine$double.eps) return("0.00% equal")
    if (minimize) {
      if (pct_signed < 0) sprintf("%.2f%% better", -pct_signed) else sprintf("%.2f%% worse", pct_signed)
    } else {
      if (pct_signed > 0) sprintf("%.2f%% better", pct_signed) else sprintf("%.2f%% worse", -pct_signed)
    }
  }

  # ============================================================
  # 4. evaluate schedules
  # ============================================================

  result_schedule <- eval_schedule(schedule, "schedule", modform, modfunc, params,
                                   optimality, target, sigma, reps, alpha,
                                   min_pct_conv, progress)

  result_even <- eval_schedule(even_schedule, "evenly-spaced", modform, modfunc, params,
                               optimality, target, sigma, reps, alpha,
                               min_pct_conv, progress)

  if (has_comp) {
    result_comparison <- eval_schedule(comparison, "comparison", modform, modfunc, params,
                                       optimality, target, sigma, reps, alpha,
                                       min_pct_conv, progress)
  }

  # ============================================================
  # 5. summarize criterion values and convergence
  # ============================================================

  minimize <- optimality %in% c("c", "a", "mse")
  baseline <- result_even$criterion

  criterion_values <- c(result_schedule$criterion,
                        result_even$criterion,
                        if (has_comp) result_comparison$criterion)

  comparison_to_even <- c(
    summarize_change(result_schedule$criterion, baseline, minimize),
    NA_character_,
    if (has_comp) summarize_change(result_comparison$criterion, baseline, minimize)
  )

  out <- data.frame(
    type = c("schedule", "evenly-spaced", if (has_comp) "comparison"),
    schedules = c(toString(round(schedule, 4)),
                  toString(round(even_schedule, 4)),
                  if (has_comp) toString(round(comparison, 4))),
    criterion = round(criterion_values, 4),
    comparison_to_even_spacing = comparison_to_even,
    pct_convergence = round(100 * c(result_schedule$pct_conv,
                                    result_even$pct_conv,
                                    if (has_comp) result_comparison$pct_conv), 1),
    meets_min_pct_conv = c(result_schedule$eligible,
                           result_even$eligible,
                           if (has_comp) result_comparison$eligible),
    check.names = FALSE
  )

  names(out)[names(out) == "criterion"] <- criterion_label(optimality)

  # ============================================================
  # 6. return output
  # ============================================================

  attr(out, "settings") <- list(
    modform = modform,
    params = params,
    optimality = optimality,
    target = target,
    sigma = sigma,
    reps = reps,
    alpha = alpha,
    min_pct_conv = min_pct_conv
  )

  attr(out, "raw_storage") <- list(
    schedule = result_schedule$storage,
    evenly_spaced = result_even$storage,
    comparison = if (has_comp) result_comparison$storage else NULL
  )

  return(out)
}
