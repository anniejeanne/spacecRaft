#' Compare Measurement Schedules (Multilevel Case)
#'
#' @author
#' Anne-Charlotte Belloeil (\email{acbelloeil@@gmail.com})
#'
#' @description
#' Compare one or two user-specified temporal designs to an equally spaced
#' reference design via Monte Carlo simulation for multilevel longitudinal
#' models, following the comparison calculator described in Belloeil, Preacher,
#' & Tomarken (manuscript in preparation). The function estimates how much a
#' given design is expected to outperform or underperform an equally spaced
#' design on a user-selected metric while optionally incorporating random
#' effects.
#'
#' @details
#' Given a primary \code{schedule} (a vector of time points), the function
#' constructs an equally spaced reference design with the same minimum, maximum,
#' and number of time points. Optionally, a third user-supplied
#' \code{comparison} design can be included. For each design, repeated clustered
#' datasets are simulated from \code{modform} with fixed parameters
#' \code{params}, optional random effects specified by \code{random_params} and
#' \code{cov_matrix}, level-2 sample size \code{n}, and residual standard
#' deviation \code{sigma}. Each simulated dataset is fit with \code{nlme::nlme()}
#' and evaluated on a criterion: A-, c-, D-, or E-optimality, mean squared error
#' (MSE), or power.
#'
#' The function summarizes each design using the median criterion value across
#' converged replications, except for \code{optimality = "power"}, where the
#' criterion is the mean proportion of converged replications in which the target
#' parameter is statistically significant at level \code{alpha}. The function
#' also reports the percentage of attempted replications that converged and
#' whether each design met the user-specified convergence threshold
#' \code{min_pct_conv}. To avoid stalls from difficult mixed-effects model fits,
#' each individual model fit is limited by \code{fit_timeout}.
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
#' @param params A named numeric vector or named list of anticipated fixed-effect
#'   parameter values. Each parameter in \code{modform} should appear as a named
#'   element (e.g., \code{c(a = 1, b = 3, c = 0.5)}). Defaults to
#'   \code{c(a = 0, b = 1)}.
#' @param random_params Character vector naming the parameters in \code{modform}
#'   that should vary randomly across level-2 units. Use \code{NULL} for a
#'   fixed-effects-only model. Defaults to \code{NULL}.
#' @param cov_matrix Numeric variance-covariance matrix for the random effects
#'   named in \code{random_params}. Required when \code{random_params} is not
#'   \code{NULL}. If row or column names are missing, they are assigned from
#'   \code{random_params}. Defaults to \code{NULL}.
#' @param n Numeric scalar specifying the number of level-2 units, such as
#'   participants. Must be an integer greater than 1. Defaults to \code{100}.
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
#'   one of the parameters in \code{modform}. Defaults to \code{"b"}.
#' @param sigma Numeric scalar specifying the residual standard deviation.
#'   Defaults to \code{0.01}.
#' @param reps Numeric scalar specifying the number of Monte Carlo replications.
#'   Defaults to \code{10000}.
#' @param alpha Numeric scalar specifying the two-tailed significance level for
#'   \code{"power"} (ignored otherwise). Defaults to \code{0.05}.
#' @param min_pct_conv Numeric scalar between 0 and 1 specifying the minimum
#'   proportion of replications that must converge for a design to be treated as
#'   meeting the convergence criterion. The function stops evaluating a design
#'   early if this threshold is no longer mathematically reachable. Defaults to
#'   \code{0.90}.
#' @param fit_timeout Numeric scalar specifying the maximum number of seconds
#'   allowed for each individual \code{nlme::nlme()} model fit before it is
#'   treated as failed. Defaults to \code{4}.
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
#' rounded to 6 decimals. The column name depends on \code{optimality}.}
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
#' \item{\code{settings}}{A list storing the model, parameter, random-effect,
#' optimality, and simulation settings used in the comparison.}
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
#' \code{\link{compare_schedules}}
#'
#' @examples
#' set.seed(1)
#' compare_schedules_multilevel(
#'   schedule = c(0, 1, 9),
#'   comparison = c(0, 4, 9),
#'   modform = y ~ a + b * x,
#'   params = c(a = 0, b = 1),
#'   random_params = "b",
#'   cov_matrix = matrix(0.25, nrow = 1),
#'   n = 50,
#'   optimality = "c",
#'   target = "b",
#'   sigma = 0.1,
#'   reps = 10,
#'   min_pct_conv = 0,
#'   progress = FALSE
#' )
#'
#' @export
compare_schedules_multilevel <- function(
    schedule,
    comparison = NA,
    modform = y ~ a + b * x,
    params = c(a = 0, b = 1),
    random_params = NULL,
    cov_matrix = NULL,
    n = 100,
    optimality = "c",       # one of "c", "d", "a", "e", "mse", "power"
    target = "b",           # used for "c", "mse", and "power"
    sigma = 0.01,
    reps = 10000,
    alpha = 0.05,
    min_pct_conv = 0.90,
    fit_timeout = 4,
    progress = TRUE
) {

  # ============================================================
  # Monte Carlo comparison of 1+ schedules using nlme()
  # ============================================================
  # pb note: clean fits vs converged (PNLS step below minimum a pb or no?)

  # ============================================================
  # 1. standardize inputs
  # ============================================================

  if (is.list(params)) params <- unlist(params)
  optimality <- tolower(as.character(optimality))
  target <- tolower(as.character(target))
  modfunc <- deparse(stats::formula(modform)[[3]])
  Tnum <- length(schedule)

  has_comp <- !is.null(comparison) && length(comparison) > 0 && !any(is.na(comparison))
  Tmin <- min(schedule)
  Tmax <- max(schedule)
  even_schedule <- round(seq(Tmin, Tmax, length.out = Tnum), 2)

  # ============================================================
  # 2. check arguments
  # ============================================================

  if (!is.numeric(schedule) || length(schedule) < 3) stop("schedule must be a numeric vector with at least 3 occasions.")
  if (has_comp && length(comparison) != Tnum) stop("comparison must have the same length as schedule.")
  if (!inherits(modform, "formula")) stop("modform must be a formula; e.g., y ~ a + b*x.")
  if (deparse(modform[[2]]) != "y") stop("The left-hand side of modform must be y.")
  if (!"x" %in% all.vars(modform[[3]])) stop("The right-hand side of modform must include x.")
  if (!is.numeric(params) || is.null(names(params))) stop("params must be a named numeric vector or list.")

  needed <- setdiff(all.vars(modform[[3]]), "x")
  missing_params <- setdiff(needed, names(params))
  if (length(missing_params)) stop(sprintf("params is missing: %s", paste(missing_params, collapse = ", ")))

  if (!optimality %in% c("c", "d", "a", "e", "mse", "power")) {
    stop("optimality must be one of 'c', 'd', 'a', 'e', 'mse', or 'power'.")
  }
  if (optimality %in% c("c", "mse", "power") && !target %in% names(params)) {
    stop(sprintf("target must be one of the parameters in modform: %s", paste(names(params), collapse = ", ")))
  }

  if (is.null(random_params) || (length(random_params) == 1 && is.na(random_params))) {
    random_params <- NULL
  } else {
    random_params <- as.character(random_params)
    invalid_re <- setdiff(random_params, names(params))
    if (length(invalid_re)) stop(sprintf("random_params must be a subset of params; invalid: %s", paste(invalid_re, collapse = ", ")))
  }

  if (!is.null(random_params)) {
    if (is.null(cov_matrix)) stop("cov_matrix is required when random_params is not NULL.")
    cov_matrix <- as.matrix(cov_matrix)
    if (!all(dim(cov_matrix) == length(random_params))) stop("cov_matrix dimensions must match length(random_params).")
    if (is.null(rownames(cov_matrix))) rownames(cov_matrix) <- random_params
    if (is.null(colnames(cov_matrix))) colnames(cov_matrix) <- random_params
  }

  if (!is.numeric(n) || length(n) != 1 || is.na(n) || n <= 1 || n != floor(n)) stop("n must be an integer greater than 1.")
  if (!is.numeric(sigma) || length(sigma) != 1 || is.na(sigma) || sigma < 0) stop("sigma must be a non-negative numeric scalar.")
  if (!is.numeric(reps) || length(reps) != 1 || reps < 1 || reps != floor(reps)) stop("reps must be a positive integer.")
  if (!is.numeric(alpha) || length(alpha) != 1 || alpha <= 0 || alpha >= 1) stop("alpha must be between 0 and 1.")
  if (!is.numeric(min_pct_conv) || length(min_pct_conv) != 1 || min_pct_conv < 0 || min_pct_conv > 1) stop("min_pct_conv must be between 0 and 1.")
  if (!is.logical(progress) || length(progress) != 1 || is.na(progress)) stop("progress must be TRUE or FALSE.")

  # ============================================================
  # 3. define helper functions
  # ============================================================

  # label the returned criterion column
  criterion_label <- function(optimality) {
    if (optimality == "c") return("target_variance")
    if (optimality == "a") return("average_variance")
    if (optimality == "d") return("determinant")
    if (optimality == "e") return("eigenvalue")
    if (optimality == "mse") return("MSE")
    if (optimality == "power") return("power")
  }

  # simulate clustered nonlinear data for one schedule
  simulate_nlme_data <- function(x, modform, params, random_params, cov_matrix, n, sigma) {
    id <- rep(seq_len(n), each = length(x))
    x_rep <- rep(x, times = n)
    pars <- as.data.frame(matrix(rep(params, each = n), nrow = n))
    names(pars) <- names(params)

    if (!is.null(random_params)) {
      re <- MASS::mvrnorm(n, mu = rep(0, length(random_params)), Sigma = cov_matrix)
      re <- as.data.frame(re)
      names(re) <- random_params
      for (p in random_params) pars[[p]] <- pars[[p]] + re[[p]]
    }

    pars_long <- pars[id, , drop = FALSE]
    y_mean <- eval(modform[[3]], envir = c(as.list(pars_long), list(x = x_rep)))
    y <- y_mean + stats::rnorm(n * length(x), mean = 0, sd = sigma)
    data.frame(Subject = factor(id), x = x_rep, y = y)
  }

  # fit nlme() for one simulated dataset
  fit_nlme_once <- function(data, modform, params, random_params, fit_timeout) {
    fixed_formula <- stats::as.formula(paste(paste(names(params), collapse = " + "), "~ 1"))
    random_formula <- if (is.null(random_params)) NULL else stats::as.formula(paste(paste(random_params, collapse = " + "), "~ 1"))

    R.utils::withTimeout(
      nlme::nlme(
        model = modform,
        data = data,
        fixed = fixed_formula,
        random = random_formula,
        groups = ~ Subject,
        start = params,
        control = nlme::nlmeControl(returnObject = TRUE, maxIter = 50, pnlsMaxIter = 50, msMaxIter = 50)
      ),
      timeout = fit_timeout,
      onTimeout = "error"
    )
  }

  # compute the raw criterion value from one converged nlme model
  get_crit <- function(modeli, optimality, target, params, alpha) {
    vc <- try(as.matrix(stats::vcov(modeli)), silent = TRUE)
    if (inherits(vc, "try-error") || any(!is.finite(vc))) return(NA_real_)

    if (optimality %in% c("d", "e")) {
      info_matrix <- try(solve(vc), silent = TRUE)
      if (inherits(info_matrix, "try-error") || any(!is.finite(info_matrix))) return(NA_real_)
    }

    if (optimality %in% c("c", "mse", "power")) {
      j <- which(colnames(vc) == target)
      if (length(j) == 0) return(NA_real_)
    }

    if (optimality == "a") return(sum(diag(vc)))
    if (optimality == "c") return(vc[j, j])
    if (optimality == "d") return(det(info_matrix))
    if (optimality == "e") return(min(base::eigen(info_matrix, symmetric = TRUE, only.values = TRUE)$values))
    if (optimality == "mse") return(vc[j, j] + (nlme::fixef(modeli)[target] - params[[target]])^2)
    if (optimality == "power") {
      tt <- try(base::summary(modeli)$tTable, silent = TRUE)
      if (inherits(tt, "try-error") || !target %in% rownames(tt)) return(NA_real_)
      pcol <- grep("p-value|p-value|pval|p.value", colnames(tt), ignore.case = TRUE, value = TRUE)[1]
      if (is.na(pcol)) pcol <- colnames(tt)[ncol(tt)]
      return(as.numeric(tt[target, pcol] < alpha))
    }

    NA_real_
  }

  # evaluate one schedule over Monte Carlo reps
  eval_schedule <- function(x, label, modform, params, random_params, cov_matrix, n, sigma,
                            optimality, target, alpha, reps, min_pct_conv, fit_timeout, progress) {
    storage <- rep(NA_real_, reps)
    n_converged <- 0L

    if (progress) {
      pb <- progress::progress_bar$new(
        format = paste0("  evaluating ", label, " [:bar] :percent eta: :eta"),
        total = reps, clear = FALSE, width = 70
      )
    }

    for (i in seq_len(reps)) {
      try({
        data <- simulate_nlme_data(x, modform, params, random_params, cov_matrix, n, sigma)
        modeli <- fit_nlme_once(data, modform, params, random_params, fit_timeout)
        crit_value <- get_crit(modeli, optimality, target, params, alpha)
        storage[i] <- crit_value
        n_converged <- n_converged + as.integer(is.finite(crit_value))
      }, silent = TRUE)

      # stop if the requested convergence proportion can no longer be reached
      remaining <- reps - i
      max_possible_pct_conv <- (n_converged + remaining) / reps
      if (progress) pb$tick()
      if (max_possible_pct_conv < min_pct_conv) break
    }

    pct_conv <- n_converged / reps
    value <- if (all(is.na(storage))) NA_real_ else {
      if (optimality == "power") mean(storage, na.rm = TRUE) else stats::median(storage, na.rm = TRUE)
    }

    list(value = value, pct_conv = pct_conv, storage = storage)
  }

  # compute comparison string relative to the evenly-spaced schedule
  comparison_string <- function(v, baseline, minimize) {
    denom <- abs(baseline)
    if (!is.finite(v) || !is.finite(denom) || denom <= .Machine$double.eps) return(NA_character_)
    signed <- (v - baseline) / denom * 100
    if (abs(signed) < .Machine$double.eps) return("0.00% equal")
    if (minimize) {
      if (signed < 0) sprintf("%.2f%% better", -signed) else sprintf("%.2f%% worse", signed)
    } else {
      if (signed > 0) sprintf("%.2f%% better", signed) else sprintf("%.2f%% worse", -signed)
    }
  }

  # ============================================================
  # 4. evaluate schedule, evenly-spaced baseline, and comparison
  # ============================================================

  vals1 <- eval_schedule(schedule, "schedule", modform, params, random_params, cov_matrix, n, sigma,
                         optimality, target, alpha, reps, min_pct_conv, fit_timeout, progress)

  vals2 <- eval_schedule(even_schedule, "evenly-spaced", modform, params, random_params, cov_matrix, n, sigma,
                         optimality, target, alpha, reps, min_pct_conv, fit_timeout, progress)

  if (has_comp) {
    vals3 <- eval_schedule(comparison, "comparison", modform, params, random_params, cov_matrix, n, sigma,
                           optimality, target, alpha, reps, min_pct_conv, fit_timeout, progress)
  }

  # ============================================================
  # 5. summarize comparisons
  # ============================================================

  minimize <- optimality %in% c("c", "a", "mse")
  baseline <- vals2$value

  values <- c(vals1$value, vals2$value, if (has_comp) vals3$value)
  pct_conv <- c(vals1$pct_conv, vals2$pct_conv, if (has_comp) vals3$pct_conv)
  schedules <- c(toString(schedule), toString(even_schedule), if (has_comp) toString(comparison))
  types <- c("schedule", "evenly-spaced", if (has_comp) "comparison")

  better_worse <- c(
    comparison_string(vals1$value, baseline, minimize),
    NA_character_,
    if (has_comp) comparison_string(vals3$value, baseline, minimize)
  )

  out <- data.frame(
    type = types,
    schedules = schedules,
    criterion = round(values, 6),
    comparison_to_even_spacing = better_worse,
    pct_convergence = round(100 * pct_conv, 1),
    meets_min_pct_conv = pct_conv >= min_pct_conv,
    stringsAsFactors = FALSE
  )

  names(out)[names(out) == "criterion"] <- criterion_label(optimality)

  attr(out, "settings") <- list(
    modform = modform,
    params = params,
    random_params = random_params,
    cov_matrix = cov_matrix,
    n = n,
    optimality = optimality,
    target = target,
    sigma = sigma,
    reps = reps,
    alpha = alpha,
    min_pct_conv = min_pct_conv,
    fit_timeout = fit_timeout
  )

  attr(out, "raw_storage") <- list(
    schedule = vals1$storage,
    evenly_spaced = vals2$storage,
    comparison = if (has_comp) vals3$storage else NULL
  )

  out
}
