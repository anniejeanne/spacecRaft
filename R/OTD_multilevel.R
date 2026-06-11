#' @title Optimize a Measurement Schedule (Multilevel Case)
#'
#' @author
#' Anne-Charlotte Belloeil (\email{acbelloeil@@gmail.com})
#'
#' @description
#' Implements the algorithm described by Belloeil, Preacher, & Tomarken
#' (manuscript in preparation) to identify an optimal temporal design for
#' studies involving multiple participants, optionally incorporating random
#' effects, under user-specified constraints. By optimizing the spacing of
#' measurement occasions, this approach helps researchers increase statistical
#' efficiency in longitudinal studies and more effectively capture the dynamics
#' of change phenomena.
#'
#' @details
#' This function implements the iterative design-search algorithm described by
#' Belloeil, Preacher, & Tomarken (in prep). In each iteration, the algorithm
#' evaluates how well a proposed set of time points optimizes a specified
#' criterion (e.g., minimizing the variance of a target parameter or minimizing
#' the generalized variance of all fixed-effect parameters). The procedure
#' proceeds through the following stages:
#'
#' \enumerate{
#' \item \strong{Initialization:} A preliminary "grid search" generates
#' candidate time-point configurations spanning the interval from \code{Tmin}
#' to \code{Tmax}. The user can control the initial granularity via the
#' \code{mesh} parameter.
#' \item \strong{Evaluation:} For each candidate configuration, the function
#' simulates multilevel data from the user-specified model (given by
#' \code{modform}), fixed-effect values (given by \code{params}), optional
#' random-effect structure (given by \code{random_params} and
#' \code{cov_matrix}), level-2 sample size (given by \code{n}), and residual
#' standard deviation (given by \code{sigma}). The function then fits the model
#' using \code{nlme::nlme()} and calculates the requested objective.
#' \item \strong{Refinement:} Based on the best-performing configuration, a
#' Gaussian distribution of gridlines is constructed around the most promising
#' region of the design space. The \code{shrink} parameter controls how rapidly
#' this Gaussian search window tightens from iteration to iteration.
#' \item \strong{Convergence Check:} After each iteration, the algorithm checks
#' whether the change in the optimized design is below a user-specified
#' \code{threshold}. The algorithm stops after this criterion is met on two
#' consecutive iterations or when \code{max_iter} has been reached.
#' \item \strong{Padding and final evaluation:} If requested, the final schedule
#' is adjusted to enforce a minimum distance between adjacent time points using
#' \code{padding}. The padded schedule is then re-evaluated.
#' }
#'
#' Candidate schedules are screened using \code{min_pct_conv}. If a schedule can
#' no longer mathematically reach the requested convergence percentage during
#' simulation, evaluation for that schedule stops early. Criterion values are
#' summarized using the median across successful simulation/fitting attempts.
#'
#' Although the function is intended for multilevel longitudinal designs, the
#' model formula itself may be linear or nonlinear. Parameters in \code{modform}
#' should be named with single letters \code{a} through \code{w}; \code{x} is
#' reserved for time and \code{y} is reserved for the outcome.
#'
#' @param Tnum A numeric scalar specifying the total number of measurement
#' occasions, including the first and last. Defaults to \code{3}.
#' @param Tmin A numeric scalar specifying the earliest planned measurement time.
#' Defaults to \code{0}.
#' @param Tmax A numeric scalar specifying the latest planned measurement time.
#' Defaults to \code{1}.
#' @param modform A formula specifying the functional form of the model. It
#' should be written as \code{y ~ <expression in terms of x>}, with parameters
#' denoted by single letters \code{a} through \code{w}. Defaults to
#' \code{y ~ a + b * x}.
#' @param params A named numeric vector or named list of fixed-effect parameter
#' values. Each parameter appearing in \code{modform} must be included. Defaults
#' to \code{c(a = 1, b = 1)}.
#' @param random_params A character vector naming the parameters in
#' \code{modform} that should vary randomly across level-2 units. May also be
#' \code{NULL} or \code{NA} for no random effects. Defaults to \code{"a"}.
#' @param cov_matrix A numeric variance-covariance matrix for the random effects
#' named in \code{random_params}. Its dimensions must match the length of
#' \code{random_params}. Defaults to \code{matrix(0.01, nrow = 1, byrow = TRUE)}.
#' @param n A numeric scalar specifying the level-2 sample size. Defaults to
#' \code{100}.
#' @param optimality A character string specifying the optimality criterion. Must
#' be one of \code{"c"}, \code{"d"}, \code{"a"}, \code{"e"}, or
#' \code{"mse"}. Criteria are interpreted as follows:
#' \itemize{
#' \item \code{"c"}: minimize the variance of a single target fixed-effect parameter,
#' \item \code{"d"}: maximize the determinant of the fixed-effect information matrix,
#' \item \code{"a"}: minimize the sum of fixed-effect variances,
#' \item \code{"e"}: maximize the smallest eigenvalue of the fixed-effect information matrix,
#' \item \code{"mse"}: minimize the variance plus squared bias of a single target fixed-effect parameter.
#' }
#' Defaults to \code{"d"}.
#' @param target A character string specifying the target parameter for
#' \code{"c"}-optimality or \code{"mse"}. Ignored for other criteria. Defaults
#' to \code{"a"}.
#' @param padding A numeric scalar specifying the minimum distance allowed
#' between adjacent time points in the final optimized schedule. If
#' \code{padding = 0}, multiple measurement occasions may coincide at the same
#' time point. Defaults to \code{0}.
#' @param sigma A numeric scalar specifying the residual standard deviation used
#' when simulating outcomes. Defaults to \code{0.01}.
#' @param mesh A positive integer specifying the number of evenly spaced grid
#' points used in the first pass of the grid search. Higher values yield a more
#' granular search but increase runtime. Defaults to \code{10}.
#' @param threshold A numeric scalar specifying the distance threshold used in the
#' stopping rule. If \code{NULL}, defaults to \code{(Tmax - Tmin) / 10}.
#' @param shrink A numeric scalar specifying how quickly the standard deviation
#' of the Gaussian search window shrinks with each iteration. Larger values can
#' tighten the search more quickly. Defaults to \code{1}.
#' @param num_loops A positive integer specifying how many simulated datasets and
#' model fits to attempt for each candidate schedule. Larger values can improve
#' stability but increase computation time. Defaults to \code{100}.
#' @param max_iter A positive integer specifying the maximum number of refinement
#' iterations. Defaults to \code{20}.
#' @param min_pct_conv A numeric scalar between \code{0} and \code{1} specifying
#' the minimum proportion of successful model fits required for a candidate
#' schedule to be eligible. Defaults to \code{0.90}.
#' @param fit_timeout A positive numeric scalar specifying the maximum number of
#' seconds allowed for each \code{nlme::nlme()} fit before the fit is abandoned.
#' Defaults to \code{4}.
#' @param graphing Logical. If \code{TRUE}, plots the fixed-effect generating
#' curve and overlays the algorithm's progress. Defaults to \code{TRUE}.
#' @param progress Logical. If \code{TRUE}, prints progress messages and progress
#' bars. Defaults to \code{TRUE}.
#'
#' @return
#' Invisibly returns a list with the following elements:
#' \itemize{
#' \item \code{optimized_schedule}: numeric vector of optimized measurement times,
#' after any requested padding has been applied;
#' \item \code{final_criterion}: final criterion value for the optimized schedule;
#' \item \code{final_pct_conv}: proportion of successful model fits in the final
#' schedule evaluation;
#' \item \code{final_df}: one-row data frame containing the final schedule,
#' criterion value, and convergence percentage;
#' \item \code{df_history}: list of candidate-schedule results from the first pass
#' and each completed refinement iteration;
#' \item \code{iterations_completed}: number of refinement iterations completed;
#' \item \code{settings}: list of input settings used by the function.
#' }
#'
#' The function also prints the optimized schedule, final criterion value, and
#' final convergence percentage.
#'
#' @references
#' \itemize{
#' \item Belloeil, A.-C., Preacher, K. J., & Tomarken, A. J. (in prep.).
#' Optimal temporal design tools for longitudinal research.
#' \item Sit, V., & Poulin-Costello, M. (1994). \emph{Catalog of curves for curve fitting}. Victoria, BC: Ministry of Forests, Research Program.
#' }
#'
#' @seealso
#' \code{\link{OTD}},
#' \code{\link{compare_schedules}}
#' \code{\link{compare_schedules_multilevel}}
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' OTD_multilevel(
#'   Tnum = 3,
#'   Tmin = 0,
#'   Tmax = 1,
#'   modform = y ~ a + b * x,
#'   params = c(a = 1, b = 1),
#'   random_params = "a",
#'   cov_matrix = matrix(0.01, nrow = 1),
#'   n = 20,
#'   optimality = "d",
#'   sigma = 0.01,
#'   mesh = 4,
#'   num_loops = 5,
#'   max_iter = 2,
#'   min_pct_conv = 0,
#'   fit_timeout = 4,
#'   graphing = FALSE,
#'   progress = FALSE
#' )
#' }
#'
#' @export
OTD_multilevel <- function(Tnum = 3,
                           Tmin = 0,
                           Tmax = 1,
                           modform = y ~ a + b * x,
                           params = c(a = 1, b = 1),
                           random_params = "a",
                           cov_matrix = matrix(0.01, nrow = 1, byrow = TRUE),
                           n = 100,
                           optimality = "d",
                           target = "a",
                           padding = 0,
                           sigma = 0.01,
                           mesh = 10,
                           threshold = NULL,
                           shrink = 1,
                           num_loops = 100,
                           max_iter = 20,
                           min_pct_conv = 0.90,
                           fit_timeout = 4,
                           graphing = TRUE,
                           progress = TRUE) {

  # ============================================================
  # OTD_nlme: optimized temporal design for nonlinear mixed models
  # ============================================================
  # Uses nlme::nlme(), median criterion values, and schedule-level
  # convergence screening with early termination.

  # ============================================================
  # 1. standardize inputs
  # ============================================================

  if (is.null(threshold)) threshold <- (Tmax - Tmin) / 10
  if (!is.list(params) && is.numeric(params) && !is.null(names(params))) params <- as.list(params)
  if (is.list(random_params)) random_params <- unlist(random_params)
  if (length(random_params) == 1 && is.na(random_params)) random_params <- NULL
  if (!is.null(random_params)) random_params <- tolower(as.character(random_params))
  optimality <- tolower(as.character(optimality))
  target <- tolower(as.character(target))

  # ============================================================
  # 2. check arguments
  # ============================================================

  check_args <- function(Tnum, Tmin, Tmax, modform, params, random_params, cov_matrix, n,
                         optimality, target, padding, sigma, mesh, threshold, shrink,
                         num_loops, max_iter, min_pct_conv, fit_timeout, graphing, progress) {

    # Check time window and number of occasions.
    if (!is.numeric(Tnum) || length(Tnum) != 1 || Tnum <= 2) stop("Tnum must be a numeric scalar greater than 2; e.g., Tnum = 5")
    if (Tnum > 6) warning("Linearly increasing Tnum causes exponential increases in computation time; if the algorithm is taking too long, consider decreasing Tnum.")
    if (!is.numeric(Tmin) || length(Tmin) != 1) stop("Tmin must be a numeric scalar; e.g., Tmin = 0")
    if (!is.numeric(Tmax) || length(Tmax) != 1) stop("Tmax must be a numeric scalar; e.g., Tmax = 1")
    if (Tmax <= Tmin) stop("Tmax must be greater than Tmin; e.g., if Tmin = 0 then Tmax = 1")

    # Check model formula.
    if (!inherits(modform, "formula")) stop("modform must be a formula; e.g., y ~ a + b*x")
    if (deparse(modform[[2]]) != "y") stop("The left-hand side of modform must be \"y\"; e.g., y ~ a + b*x")
    rhs_vars <- all.vars(modform[[3]])
    if (!"x" %in% rhs_vars) stop("The right-hand side of modform must include \"x\" as the independent variable; e.g., y ~ a + b*x")

    # Check fixed parameter values.
    if (!is.list(params) || is.null(names(params))) stop("params must be a named list or named numeric vector; e.g., params = c(a = 1, b = 0.5)")
    pnames <- names(params)
    if (any(!grepl("^[a-w]$", pnames))) stop("parameter names must be single letters a through w; e.g., params = c(a = 1, b = 0.5)")
    bad_vals <- !vapply(params, function(z) is.numeric(z) && length(z) == 1 && !is.na(z), logical(1))
    if (any(bad_vals)) stop(sprintf("each params[[\"%s\"]] must be a numeric scalar; e.g., params = c(a = 1, b = 0.5)", names(params)[which(bad_vals)[1]]))
    needed <- setdiff(rhs_vars, "x")
    missing <- setdiff(needed, pnames)
    if (length(missing)) stop(sprintf("params must include all parameters in modform; missing: %s", paste(missing, collapse = ", ")))
    extra <- setdiff(pnames, needed)
    if (length(extra)) stop(sprintf("params includes values for parameters not in modform; extra: %s", paste(extra, collapse = ", ")))

    # Check random-effect specification.
    if (!is.null(random_params)) {
      if (!is.character(random_params) || length(random_params) < 1) stop("random_params must be NULL or a character vector; e.g., random_params = c('a', 'b')")
      invalid <- setdiff(random_params, needed)
      if (length(invalid)) stop(sprintf("random_params must be a subset of the parameters in modform; invalid: %s", paste(invalid, collapse = ", ")))
      if (!is.matrix(cov_matrix) || !is.numeric(cov_matrix)) stop("cov_matrix must be a numeric matrix with one row/column per random parameter")
      if (!all(dim(cov_matrix) == c(length(random_params), length(random_params)))) stop("cov_matrix dimensions must match length(random_params)")
      if (any(!is.finite(cov_matrix))) stop("cov_matrix must contain only finite numeric values")
      if (!isTRUE(all.equal(cov_matrix, t(cov_matrix)))) stop("cov_matrix must be symmetric")
      if (any(base::eigen(cov_matrix, symmetric = TRUE, only.values = TRUE)$values < -1e-8)) stop("cov_matrix must be positive semi-definite")
    }

    # Check level-2 sample size.
    if (!is.numeric(n) || length(n) != 1 || is.na(n)) stop("n must be a numeric scalar; e.g., n = 100")
    if (n != floor(n) || n <= 1) stop("n must be an integer greater than 1; e.g., n = 100")

    # Check optimality and target.
    if (!is.character(optimality) || length(optimality) != 1 || !optimality %in% c("c", "d", "a", "e", "mse")) {
      stop("optimality must be one of \"c\", \"d\", \"a\", \"e\", or \"mse\"; e.g., optimality = \"a\"")
    }
    if (optimality %in% c("c", "mse")) {
      if (!is.character(target) || length(target) != 1) stop("target must be a single parameter name in quotation marks; e.g., target = \"a\"")
      if (!target %in% needed) stop(sprintf("target must be one of the parameters in modform; options are: %s", paste(needed, collapse = ", ")))
    }

    # Check tuning arguments.
    if (!is.numeric(padding) || length(padding) != 1) stop("padding must be a numeric scalar; e.g., padding = 0")
    if (padding < 0) stop("padding must be non-negative; e.g., padding = 0")
    if ((Tmax - Tmin) < padding * (Tnum - 1)) stop("padding is too large for the requested time window and Tnum")
    if (!is.numeric(sigma) || length(sigma) != 1 || is.na(sigma)) stop("sigma must be a numeric scalar; e.g., sigma = 0.1")
    if (sigma < 0) stop("sigma must be non-negative; e.g., sigma = 0.1")
    if (!is.numeric(mesh) || length(mesh) != 1 || is.na(mesh)) stop("mesh must be a numeric scalar; e.g., mesh = 10")
    if (mesh < 3 || mesh != floor(mesh)) stop("mesh must be an integer of at least 3; e.g., mesh = 10")
    if (mesh > 15) warning("Linearly increasing mesh causes exponential increases in computation time; if the algorithm is taking too long, consider decreasing mesh.")
    if (!is.numeric(threshold) || length(threshold) != 1 || is.na(threshold)) stop("threshold must be a numeric scalar; e.g., threshold = 0.1")
    if (threshold < 0) stop("threshold must be non-negative; e.g., threshold = 0.1")
    if (!is.numeric(shrink) || length(shrink) != 1 || is.na(shrink)) stop("shrink must be a numeric scalar; e.g., shrink = 1")
    if (shrink < 0) stop("shrink must be non-negative; e.g., shrink = 0")
    if (shrink > 4) warning("Large shrink values may cause premature convergence; if you observe premature convergence, consider decreasing shrink.")
    if (!is.numeric(num_loops) || length(num_loops) != 1 || is.na(num_loops)) stop("num_loops must be a numeric scalar; e.g., num_loops = 100")
    if (num_loops < 1 || num_loops != floor(num_loops)) stop("num_loops must be a positive integer; e.g., num_loops = 100")
    if (optimality == "c" && num_loops < 100) warning("For c-optimality, fewer than 100 loops could lead to more variable results; consider num_loops >= 100.")
    if (optimality %in% c("a", "d", "e", "mse") && num_loops < 50) warning("For this type of optimality, fewer than 50 loops could lead to more variable results; consider num_loops >= 50.")
    if (!is.numeric(max_iter) || length(max_iter) != 1 || is.na(max_iter)) stop("max_iter must be a numeric scalar; e.g., max_iter = 10")
    if (max_iter < 1 || max_iter != floor(max_iter)) stop("max_iter must be a positive integer; e.g., max_iter = 40")
    if (!is.numeric(min_pct_conv) || length(min_pct_conv) != 1 || is.na(min_pct_conv)) stop("min_pct_conv must be a numeric scalar between 0 and 1; e.g., min_pct_conv = 0.9")
    if (min_pct_conv < 0 || min_pct_conv > 1) stop("min_pct_conv must be between 0 and 1; e.g., min_pct_conv = 0.9")
    if (!is.numeric(fit_timeout) || length(fit_timeout) != 1 || is.na(fit_timeout) || fit_timeout <= 0) stop("fit_timeout must be a positive numeric scalar; e.g., fit_timeout = 4")
    if (!is.logical(graphing) || length(graphing) != 1 || is.na(graphing)) stop("graphing must be either TRUE or FALSE; e.g., graphing = TRUE")
    if (!is.logical(progress) || length(progress) != 1 || is.na(progress)) stop("progress must be either TRUE or FALSE; e.g., progress = TRUE")
  }

  check_args(Tnum, Tmin, Tmax, modform, params, random_params, cov_matrix, n,
             optimality, target, padding, sigma, mesh, threshold, shrink,
             num_loops, max_iter, min_pct_conv, fit_timeout, graphing, progress)

  modfunc <- deparse(stats::formula(modform)[[3]])
  param_names <- setdiff(all.vars(modform[[3]]), "x")

  if (!is.null(random_params)) {
    colnames(cov_matrix) <- rownames(cov_matrix) <- random_params
  }

  # ============================================================
  # 3. define helper functions
  # ============================================================

  # Create evenly spaced candidate points.
  create_even_grid <- function(Tmin, Tmax, mesh) {
    round(seq(Tmin, Tmax, length.out = mesh), 8)
  }

  # Generate first-pass candidate schedules.
  create_even_intersections <- function(points, Tnum, Tmin, Tmax, param_names) {
    intersections <- gtools::combinations(length(points), Tnum - 2, points, repeats.allowed = TRUE)
    intersections <- as.data.frame(intersections)
    intersections <- cbind(Tmin = Tmin, intersections, Tmax = Tmax)
    intersections <- unique(intersections)
    intersections <- intersections[apply(intersections, 1, function(row) length(unique(row)) >= length(param_names)), , drop = FALSE]
    intersections
  }

  # Add criterion and convergence storage columns.
  add_storage <- function(df, Tnum, optimality) {
    criterion_label <- switch(optimality,
                              c = "target_variance",
                              a = "average_variance",
                              d = "determinant",
                              e = "eigenvalue",
                              mse = "MSE")
    df[[criterion_label]] <- NA_real_
    df$pct_conv <- NA_real_
    names(df) <- c(paste0("time", seq_len(Tnum)), criterion_label, "pct_conv")
    df
  }

  # Simulate one nlme dataset for a candidate schedule.
  simulate_nlme_data <- function(x, modform, modfunc, params, random_params, cov_matrix, n, sigma) {
    Tnow <- length(x)
    id <- rep(seq_len(n), each = Tnow)
    x_rep <- rep(x, times = n)

    pars <- as.data.frame(matrix(NA_real_, nrow = n, ncol = length(params)))
    names(pars) <- names(params)
    for (p in names(params)) pars[[p]] <- params[[p]]

    if (!is.null(random_params)) {
      re <- MASS::mvrnorm(n = n, mu = rep(0, length(random_params)), Sigma = cov_matrix)
      re <- as.matrix(re)
      colnames(re) <- random_params
      for (p in random_params) pars[[p]] <- pars[[p]] + re[, p]
    }

    pars_long <- pars[id, , drop = FALSE]
    y_mean <- eval(parse(text = modfunc), envir = c(as.list(pars_long), list(x = x_rep)))
    y <- y_mean + stats::rnorm(n * Tnow, mean = 0, sd = sigma)
    data.frame(Subject = factor(id), x = x_rep, y = y)
  }

  # Fit the nonlinear mixed model using nlme::nlme().
  fit_nlme_model <- function(data, modform, params, param_names, random_params, fit_timeout) {
    fixed_formula <- stats::as.formula(paste(paste(param_names, collapse = " + "), "~ 1"))
    args <- list(model = modform,
                 data = data,
                 fixed = fixed_formula,
                 groups = ~ Subject,
                 start = unlist(params),
                 control = nlme::nlmeControl(returnObject = TRUE,
                                             maxIter = 50,
                                             pnlsMaxIter = 50,
                                             msMaxIter = 50,
                                             tolerance = 1e-6,
                                             pnlsTol = 1e-6))

    if (!is.null(random_params)) {
      args$random <- stats::as.formula(paste(paste(random_params, collapse = " + "), "~ 1"))
    }

    R.utils::withTimeout(do.call(nlme::nlme, args),
                         timeout = fit_timeout,
                         onTimeout = "error")
  }

  # Compute the raw criterion value from one fitted nlme model.
  get_crit <- function(modeli, optimality, target, params) {
    vc <- try(as.matrix(stats::vcov(modeli)), silent = TRUE)
    if (inherits(vc, "try-error")) return(NA_real_)
    if (any(!is.finite(vc))) return(NA_real_)

    if (optimality %in% c("a", "d", "e", "c", "mse")) {
      info_matrix <- try(solve(vc), silent = TRUE)
      if (inherits(info_matrix, "try-error")) return(NA_real_)
    }

    if (optimality %in% c("c", "mse")) {
      j <- which(colnames(vc) == target)
      if (length(j) == 0) return(NA_real_)
    }

    if (optimality == "a") return(sum(diag(vc)))
    if (optimality == "d") return(det(info_matrix))
    if (optimality == "e") return(min(base::eigen(info_matrix, symmetric = TRUE, only.values = TRUE)$values))
    if (optimality == "c") return(vc[j, j])
    if (optimality == "mse") return(vc[j, j] + (nlme::fixef(modeli)[target] - params[[target]])^2)
    NA_real_
  }

  # Evaluate all candidate schedules for one pass/iteration.
  run_nlme_models <- function(df, pass_label, modform, modfunc, params, random_params,
                              cov_matrix, n, sigma, num_loops, Tnum, optimality,
                              target, param_names, min_pct_conv, fit_timeout, progress) {
    criterion_col <- Tnum + 1
    pct_conv_col <- Tnum + 2

    if (progress) {
      pb <- progress::progress_bar$new(
        format = paste0(pass_label, " [:bar] :percent eta: :eta"),
        total = nrow(df), clear = FALSE, width = 75
      )
    }

    for (j in seq_len(nrow(df))) {
      x <- sort(as.numeric(df[j, 1:Tnum]))
      crit_vector <- rep(NA_real_, num_loops)
      n_converged <- 0L

      for (l in seq_len(num_loops)) {
        try({
          data <- simulate_nlme_data(x = x,
                                     modform = modform,
                                     modfunc = modfunc,
                                     params = params,
                                     random_params = random_params,
                                     cov_matrix = cov_matrix,
                                     n = n,
                                     sigma = sigma)
          modeli <- fit_nlme_model(data = data,
                                   modform = modform,
                                   params = params,
                                   param_names = param_names,
                                   random_params = random_params,
                                   fit_timeout = fit_timeout)
          crit_value <- get_crit(modeli, optimality, target, params)
          crit_vector[l] <- crit_value
          n_converged <- n_converged + as.integer(is.finite(crit_value))
        }, silent = TRUE)

        # Stop this schedule if min_pct_conv is no longer mathematically reachable.
        remaining <- num_loops - l
        max_possible_pct_conv <- (n_converged + remaining) / num_loops
        if (max_possible_pct_conv < min_pct_conv) break
      }

      df[j, 1:Tnum] <- x
      df[j, criterion_col] <- if (all(is.na(crit_vector))) NA_real_ else stats::median(crit_vector, na.rm = TRUE)
      df[j, pct_conv_col] <- n_converged / num_loops
      if (progress) pb$tick()
    }

    df
  }

  # Extract the best eligible schedule.
  extract_optimum <- function(df, optimality, Tnum, min_pct_conv) {
    criterion_col <- Tnum + 1
    pct_conv_col <- Tnum + 2
    v <- df[[criterion_col]]
    eligible <- is.finite(v) & is.finite(df[[pct_conv_col]]) & df[[pct_conv_col]] >= min_pct_conv

    if (!any(eligible)) {
      warning("No candidate schedules met the minimum convergence criterion.")
      return(df[integer(0), 1:Tnum, drop = FALSE])
    }

    if (optimality %in% c("c", "a", "mse")) {
      best <- which(eligible)[which.min(v[eligible])]
    } else {
      best <- which(eligible)[which.max(v[eligible])]
    }
    df[best, 1:Tnum, drop = FALSE]
  }

  # Generate the rescaled Gaussian grid around the current optimum.
  create_scaled_grid <- function(optim_values, mesh, shrink, Tmin, Tmax, Tnum, iter) {
    percentiles <- seq(1, mesh - 2) / (mesh - 1)
    points <- matrix(NA_real_, ncol = mesh - 2, nrow = Tnum - 2)
    mu <- as.numeric(optim_values[1, ])

    for (j in 2:(Tnum - 1)) {
      sd_j <- ((1 + shrink) / (5 * iter + shrink)) * (Tmax - Tmin)
      points[j - 1, ] <- stats::qnorm(percentiles, mean = mu[j], sd = sd_j)
      points[j - 1, points[j - 1, ] < Tmin | points[j - 1, ] > Tmax] <- NA
    }
    points
  }

  # Create candidate schedules from the rescaled grid.
  create_scaled_intersections <- function(points, Tnum, Tmin, Tmax, param_names, optim_values) {
    if (is.vector(points)) points <- matrix(points, nrow = 1)

    if (nrow(points) == 1) {
      df <- as.data.frame(matrix(c(Tmin, as.numeric(points), Tmax), nrow = 1))
    } else {
      list_of_vectors <- lapply(seq_len(nrow(points)), function(i) points[i, ])
      intersections <- do.call(expand.grid, list_of_vectors)
      intersections <- stats::na.omit(intersections)
      intersections <- unique(intersections)
      df <- data.frame(matrix(NA_real_, ncol = Tnum, nrow = nrow(intersections)))
      if (nrow(intersections) > 0) df[, 1:Tnum] <- cbind(Tmin, intersections, Tmax)
    }

    df <- as.data.frame(rbind(as.matrix(df), unname(as.matrix(optim_values))))
    df <- unique(df)
    df <- df[apply(df, 1, function(row) length(unique(row)) >= length(param_names)), , drop = FALSE]
    df
  }

  # Count consecutive small changes in optimized schedule.
  convergence_count <- function(shift, below_threshold_count, threshold) {
    if (all(shift <= threshold)) below_threshold_count + 1 else 0
  }

  # Add minimum spacing after the search has converged.
  add_padding <- function(optim_values, padding, Tmin, Tmax) {
    if (is.null(padding) || is.na(padding) || padding == 0) return(as.vector(optim_values))

    result <- sort(as.vector(as.numeric(optim_values)))
    adjust_values <- function(result, padding, Tmin, Tmax) {
      for (i in 2:(length(result) - 1)) {
        if (result[i] - result[i - 1] < padding) {
          diff <- padding - (result[i] - result[i - 1])
          move_left <- diff / 2
          move_right <- diff / 2
          if (result[i - 1] - move_left >= Tmin) {
            result[i - 1] <- result[i - 1] - move_left
            result[i] <- result[i] + move_right
          } else {
            move_left <- result[i - 1] - Tmin
            move_right <- diff - move_left
            result[i - 1] <- Tmin
            result[i] <- result[i] + move_right
          }
        }
      }
      for (i in (length(result) - 1):2) {
        if (result[i + 1] - result[i] < padding) {
          diff <- padding - (result[i + 1] - result[i])
          move_left <- diff / 2
          move_right <- diff / 2
          if (result[i + 1] + move_right <= Tmax) {
            result[i] <- result[i] - move_left
            result[i + 1] <- result[i + 1] + move_right
          } else {
            move_right <- Tmax - result[i + 1]
            move_left <- diff - move_right
            result[i] <- result[i] - move_left
            result[i + 1] <- Tmax
          }
        }
      }
      result
    }

    repeat {
      previous_result <- result
      result <- adjust_values(result, padding, Tmin, Tmax)
      if (all(result == previous_result)) break
    }
    result
  }

  # ============================================================
  # 4. plot the fixed-effect generating curve
  # ============================================================

  if (graphing) {
    x_plot <- seq(Tmin, Tmax, length.out = 101)
    y_plot <- eval(parse(text = modfunc), envir = c(params, list(x = x_plot)))
    graphics::plot(x_plot, y_plot, type = "l", lwd = 3, col = "skyblue", xlab = "x", ylab = "y")
  }

  # ============================================================
  # 5. first-pass grid search
  # ============================================================

  points <- create_even_grid(Tmin, Tmax, mesh)
  df <- create_even_intersections(points, Tnum, Tmin, Tmax, param_names)
  df <- add_storage(df, Tnum, optimality)

  df <- run_nlme_models(df = df,
                        pass_label = "first pass",
                        modform = modform,
                        modfunc = modfunc,
                        params = params,
                        random_params = random_params,
                        cov_matrix = cov_matrix,
                        n = n,
                        sigma = sigma,
                        num_loops = num_loops,
                        Tnum = Tnum,
                        optimality = optimality,
                        target = target,
                        param_names = param_names,
                        min_pct_conv = min_pct_conv,
                        fit_timeout = fit_timeout,
                        progress = progress)

  optim_values <- extract_optimum(df, optimality, Tnum, min_pct_conv)
  if (nrow(optim_values) == 0) stop("No candidate schedules met min_pct_conv in the first pass; try lowering min_pct_conv, increasing n/Tnum, or changing start values.")

  df_history <- list(first_pass = df)

  if (graphing) {
    x <- as.numeric(optim_values)
    graphics::points(x, eval(parse(text = modfunc), envir = c(params, list(x = x))),
                     pch = 16, col = scales::alpha("thistle", 0.8))
  }
  if (progress) print(c("first pass completed:", round(as.numeric(optim_values), 2), ", commencing second pass"))

  # ============================================================
  # 6. iterative rescaled grid search
  # ============================================================

  below_threshold_count <- 0
  iteration_completed <- 0

  for (iteration in seq_len(max_iter)) {
    if (below_threshold_count >= 2 || iteration >= max_iter) break

    points <- create_scaled_grid(optim_values, mesh, shrink, Tmin, Tmax, Tnum, iteration)
    df <- create_scaled_intersections(points, Tnum, Tmin, Tmax, param_names, optim_values)
    df <- add_storage(df, Tnum, optimality)

    df <- run_nlme_models(df = df,
                          pass_label = paste0("iteration ", iteration),
                          modform = modform,
                          modfunc = modfunc,
                          params = params,
                          random_params = random_params,
                          cov_matrix = cov_matrix,
                          n = n,
                          sigma = sigma,
                          num_loops = num_loops,
                          Tnum = Tnum,
                          optimality = optimality,
                          target = target,
                          param_names = param_names,
                          min_pct_conv = min_pct_conv,
                          fit_timeout = fit_timeout,
                          progress = progress)

    new_optim_values <- extract_optimum(df, optimality, Tnum, min_pct_conv)
    if (nrow(new_optim_values) == 0) {
      warning(paste("No candidate schedules met min_pct_conv at iteration", iteration, "; retaining previous optimized schedule."))
      break
    }

    shift <- abs(as.numeric(optim_values) - as.numeric(new_optim_values))
    below_threshold_count <- convergence_count(shift, below_threshold_count, threshold)
    optim_values <- new_optim_values
    df_history[[paste0("iteration_", iteration)]] <- df
    iteration_completed <- iteration

    if (progress) print(c("schedule at iteration =", iteration, round(as.numeric(optim_values), 3)))
    if (graphing) {
      x <- as.numeric(optim_values)
      graphics::points(x, eval(parse(text = modfunc), envir = c(params, list(x = x))),
                       pch = 16, col = scales::alpha("hotpink", min(iteration / 8, 1)))
    }
  }

  # ============================================================
  # 7. add padding and re-evaluate final schedule
  # ============================================================

  optim_values <- add_padding(optim_values, padding, Tmin, Tmax)

  final_df <- as.data.frame(matrix(as.numeric(optim_values), nrow = 1))
  final_df <- add_storage(final_df, Tnum, optimality)
  final_df <- run_nlme_models(df = final_df,
                              pass_label = "final padded schedule",
                              modform = modform,
                              modfunc = modfunc,
                              params = params,
                              random_params = random_params,
                              cov_matrix = cov_matrix,
                              n = n,
                              sigma = sigma,
                              num_loops = num_loops,
                              Tnum = Tnum,
                              optimality = optimality,
                              target = target,
                              param_names = param_names,
                              min_pct_conv = min_pct_conv,
                              fit_timeout = fit_timeout,
                              progress = progress)

  if (graphing) {
    x <- as.numeric(optim_values)
    graphics::points(x, eval(parse(text = modfunc), envir = c(params, list(x = x))),
                     pch = 16, col = scales::alpha("greenyellow", 0.9), cex = 1.5)
  }

  # ============================================================
  # 8. print and return results
  # ============================================================

  criterion_name <- names(final_df)[Tnum + 1]
  pct_conv_name <- names(final_df)[Tnum + 2]

  print(c("Optimized schedule:", as.numeric(optim_values)))
  print(c("Final criterion:", final_df[[criterion_name]]))
  print(c("Final pct_conv:", final_df[[pct_conv_name]]))

  invisible(list(
    optimized_schedule = as.numeric(optim_values),
    final_criterion = final_df[[criterion_name]],
    final_pct_conv = final_df[[pct_conv_name]],
    final_df = final_df,
    df_history = df_history,
    iterations_completed = iteration_completed,
    settings = list(Tnum = Tnum,
                    Tmin = Tmin,
                    Tmax = Tmax,
                    modform = modform,
                    params = params,
                    random_params = random_params,
                    cov_matrix = cov_matrix,
                    n = n,
                    optimality = optimality,
                    target = target,
                    padding = padding,
                    sigma = sigma,
                    mesh = mesh,
                    threshold = threshold,
                    shrink = shrink,
                    num_loops = num_loops,
                    max_iter = max_iter,
                    min_pct_conv = min_pct_conv,
                    fit_timeout = fit_timeout)
  ))
}
