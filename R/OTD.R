#' Optimize a Measurement Schedule (Regression Case)
#'
#' @author
#' Anne-Charlotte Belloeil (\email{acbelloeil@@gmail.com})
#'
#' @description
#' Implements the algorithm described by Belloeil, Preacher, & Tomarken
#' (manuscript in preparation) to identify an optimal temporal design under
#' user-specified constraints. By optimizing the spacing of measurement
#' occasions, this approach helps researchers enhance the statistical efficiency
#' of longitudinal studies and better capture dynamics of change phenomena.
#'
#' @details
#' This function implements the iterative design-search algorithm described by
#' Belloeil, Preacher, and Tomarken (manuscript in preparation). In each
#' iteration, the algorithm evaluates how well a proposed set of time points
#' optimizes a specified criterion, such as minimizing the variance of a target
#' parameter, minimizing the average variance of all parameters, or maximizing
#' the determinant of the information matrix. The procedure proceeds through the
#' following stages:
#'
#' \enumerate{
#' \item \strong{Initialization:} A preliminary grid search generates candidate
#' time-point configurations spanning the interval from \code{Tmin} to
#' \code{Tmax}. The user can control the initial granularity via the
#' \code{mesh} parameter.
#' \item \strong{Evaluation:} For each candidate configuration, the function
#' simulates data from the user-specified model, given by \code{modform},
#' \code{params}, and \code{sigma}. The model is fit using
#' \code{minpack.lm::nlsLM()}, and the requested objective criterion is
#' calculated from each converged model fit.
#' \item \strong{Refinement:} Based on the best-performing configuration, a
#' Gaussian distribution of gridlines is constructed around promising regions of
#' the design space. The \code{shrink} parameter controls how rapidly this
#' Gaussian search window narrows from iteration to iteration, thereby focusing
#' the search more tightly around the most favorable time points discovered so
#' far.
#' \item \strong{Convergence Check:} After each iteration, the algorithm checks
#' whether changes in the optimized schedule are below the user-specified
#' \code{threshold}. The search stops after the schedule remains below this
#' threshold for two consecutive iterations, or once \code{max_iter} has been
#' reached.
#' \item \strong{Padding and Final Evaluation:} If \code{padding > 0}, the final
#' schedule is adjusted to enforce a minimum spacing between adjacent time
#' points. The final schedule is then re-evaluated.
#' }
#'
#' For each candidate schedule, the function runs up to \code{num_loops}
#' simulated datasets and summarizes the converged criterion values using their
#' median. Candidate schedules must meet the minimum convergence proportion
#' specified by \code{min_pct_conv} to be eligible for selection. If that
#' convergence threshold becomes mathematically impossible to reach before all
#' loops have completed, evaluation of that candidate schedule stops early.
#'
#' Although the algorithm is often used for nonlinear functions, \code{modform}
#' may also specify a linear functional form, such as \code{y ~ a + b * x}, as
#' long as it follows the required syntax and can be fit by
#' \code{minpack.lm::nlsLM()}.
#'
#' The supported optimality criteria are:
#' \itemize{
#' \item \code{"c"}: minimize the variance of a single target parameter,
#' \item \code{"a"}: minimize the sum of parameter variances,
#' \item \code{"d"}: maximize the determinant of the information matrix,
#' \item \code{"e"}: maximize the smallest eigenvalue of the information matrix,
#' \item \code{"mse"}: minimize the mean squared error of a single target parameter.
#' }
#'
#' For \code{"c"} and \code{"mse"} optimality, \code{target} must name one of
#' the parameters in \code{modform}. For \code{"a"}, \code{"d"}, and
#' \code{"e"} optimality, \code{target} is ignored.
#'
#' @param Tnum A numeric scalar specifying the total number of measurement
#' occasions, including the first and last. Must be greater than 2. Defaults to
#' \code{3}.
#' @param Tmin A numeric scalar specifying the earliest possible measurement
#' time. Defaults to \code{0}.
#' @param Tmax A numeric scalar specifying the latest possible measurement time.
#' Must be greater than \code{Tmin}. Defaults to \code{1}.
#' @param modform A formula specifying the functional form of the model. It
#' should be written as \code{y ~ <expression in terms of x>}, with parameters
#' denoted by single letters \code{a} through \code{w}. Do not use \code{x},
#' \code{y}, or \code{z} as parameter names, and do not use names such as
#' \code{b0} or \code{b1}. Defaults to \code{y ~ a + b * x}.
#' @param params A named numeric vector or named list of anticipated parameter
#' values. Each parameter in \code{modform} must appear as a named element, for
#' example \code{c(a = 1, b = 3, c = 0.5)}. Defaults to \code{c(a = 1, b = 1)}.
#' @param optimality A character string specifying the optimality criterion. Must
#' be one of \code{"c"}, \code{"d"}, \code{"a"}, \code{"e"}, or
#' \code{"mse"}. Defaults to \code{"d"}.
#' @param target A character string specifying the target parameter for
#' \code{"c"}-optimality or \code{"mse"}-optimality. Must be one of the
#' parameters in \code{modform}. Ignored for \code{"a"}, \code{"d"}, and
#' \code{"e"} optimality. Defaults to \code{"a"}.
#' @param padding A numeric scalar specifying the minimum distance allowed
#' between two adjacent time points in the final schedule. If \code{padding = 0},
#' multiple measurement occasions may coincide at the same time point. Defaults
#' to \code{0}.
#' @param sigma A numeric scalar specifying the residual standard deviation used
#' to simulate outcome data. Must be non-negative. Defaults to \code{0.01}.
#' @param mesh An integer specifying the number of grid points used in the first
#' pass of the grid search and in subsequent rescaled grids. Higher values yield
#' a more granular search but increase runtime. Defaults to \code{10}.
#' @param threshold A numeric scalar specifying the distance threshold used in the
#' stopping rule. Increasing this threshold speeds convergence but may reduce
#' precision. If \code{NULL}, the threshold defaults to \code{(Tmax - Tmin) / 10}.
#' Defaults to \code{NULL}.
#' @param shrink A numeric scalar specifying how quickly the standard deviation
#' of the Gaussian search window shrinks with each iteration. Larger values cause
#' faster tightening around plausible solutions. Defaults to \code{1}.
#' @param num_loops An integer specifying how many simulated datasets and model
#' fits are used to evaluate each candidate schedule. Larger values can improve
#' stability but increase computation time. Defaults to \code{100}.
#' @param max_iter An integer specifying the maximum number of rescaled-grid
#' iterations permitted after the first pass. If the algorithm does not converge
#' by \code{max_iter}, it returns the best schedule found so far. Defaults to
#' \code{20}.
#' @param min_pct_conv A numeric scalar between 0 and 1 specifying the minimum
#' proportion of converged model fits required for a candidate schedule to be
#' eligible for selection. Defaults to \code{0.90}.
#' @param graphing Logical. If \code{TRUE}, the function plots the generating
#' curve and adds points showing the algorithm's progression toward convergence.
#' Defaults to \code{TRUE}.
#' @param progress Logical. If \code{TRUE}, the function prints progress messages
#' and progress bars. Defaults to \code{TRUE}.
#'
#' @return
#' Invisibly returns a list with the following elements:
#' \describe{
#' \item{\code{optimized_schedule}}{A numeric vector of optimized measurement
#' time points.}
#' \item{\code{final_criterion}}{The final criterion value for the optimized
#' schedule after optional padding and re-evaluation.}
#' \item{\code{final_pct_conv}}{The proportion of converged model fits for the
#' final schedule.}
#' \item{\code{final_df}}{A one-row data frame containing the final schedule,
#' final criterion value, and final convergence proportion.}
#' \item{\code{df_history}}{A list of candidate-schedule data frames evaluated
#' during the first pass and each completed iteration.}
#' \item{\code{iterations_completed}}{The number of rescaled-grid iterations
#' completed.}
#' \item{\code{settings}}{A list of the user-specified and internally finalized
#' settings used in the search, including the computed \code{threshold} when
#' \code{threshold = NULL}.}
#' }
#'
#' @references
#' \itemize{
#' \item Belloeil, A.-C., Preacher, K. J., & Tomarken, A. J. (in prep.).
#' Optimal temporal design tools for longitudinal research.
#' \item Sit, V., & Poulin-Costello, M. (1994). \emph{Catalog of curves for
#' curve fitting}. Ministry of Forests, Research Program.
#' }
#'
#' @seealso
#' \code{\link{OTD_multilevel}},
#' \code{\link{compare_schedules}},
#' \code{\link{compare_schedules_multilevel}}
#'
#' @examples
#' set.seed(1)
#' result <- OTD(
#'   Tnum = 3,
#'   Tmin = 0,
#'   Tmax = 1,
#'   modform = y ~ a + b * x,
#'   params = c(a = 1, b = 1),
#'   optimality = "c",
#'   target = "b",
#'   sigma = 0.1,
#'   mesh = 4,
#'   num_loops = 2,
#'   max_iter = 1,
#'   min_pct_conv = 0,
#'   graphing = FALSE,
#'   progress = FALSE
#' )
#' result$optimized_schedule
#'
#' @export
OTD <- function(Tnum = 3,
                Tmin = 0,
                Tmax = 1,
                modform = y ~ a + b * x,
                params = c(a = 1, b = 1),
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
                graphing = TRUE,
                progress = TRUE) {

  # ============================================================
  # OTD_nls: optimized temporal design for nonlinear models
  # ============================================================
  # Uses minpack.lm::nlsLM(), median criterion values, and schedule-level
  # convergence screening with early termination.

  # ============================================================
  # 1. standardize inputs
  # ============================================================

  if (is.null(threshold)) threshold <- (Tmax - Tmin) / 10
  if (!is.list(params) && is.numeric(params) && !is.null(names(params))) params <- as.list(params)
  optimality <- tolower(as.character(optimality))
  target <- tolower(as.character(target))

  # ============================================================
  # 2. check arguments
  # ============================================================

  check_args <- function(Tnum, Tmin, Tmax, modform, params, optimality, target, padding,
                         sigma, mesh, threshold, shrink, num_loops, max_iter,
                         min_pct_conv, graphing, progress) {

    # Check time window and number of occasions.
    if (!is.numeric(Tnum) || length(Tnum) != 1 || Tnum <= 2) stop("Tnum must be a numeric scalar greater than 2; e.g., Tnum = 5")
    if (Tnum > 8) warning("Linearly increasing Tnum causes exponential increases in computation time; if the algorithm is taking too long, consider decreasing Tnum.")
    if (!is.numeric(Tmin) || length(Tmin) != 1) stop("Tmin must be a numeric scalar; e.g., Tmin = 0")
    if (!is.numeric(Tmax) || length(Tmax) != 1) stop("Tmax must be a numeric scalar; e.g., Tmax = 1")
    if (Tmax <= Tmin) stop("Tmax must be greater than Tmin; e.g., if Tmin = 0 then Tmax = 1")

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
    if (!is.logical(graphing) || length(graphing) != 1 || is.na(graphing)) stop("graphing must be either TRUE or FALSE; e.g., graphing = TRUE")
    if (!is.logical(progress) || length(progress) != 1 || is.na(progress)) stop("progress must be either TRUE or FALSE; e.g., progress = TRUE")
  }

  check_args(Tnum, Tmin, Tmax, modform, params, optimality, target, padding,
             sigma, mesh, threshold, shrink, num_loops, max_iter,
             min_pct_conv, graphing, progress)

  modfunc <- deparse(stats::formula(modform)[[3]])
  param_names <- setdiff(all.vars(modform[[3]]), "x")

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
                              a = "average",
                              d = "determinant",
                              e = "eigenvalue",
                              mse = "MSE")
    df[[criterion_label]] <- NA_real_
    df$pct_conv <- NA_real_
    names(df) <- c(paste0("time", seq_len(Tnum)), criterion_label, "pct_conv")
    df
  }

  # Generate outcome data for one candidate schedule.
  generate_y <- function(x, modfunc, params, sigma) {
    mu <- eval(parse(text = modfunc), envir = c(params, list(x = x)))
    stats::rnorm(n = length(x), mean = mu, sd = sigma)
  }

  # Fit the nonlinear model using minpack.lm::nlsLM().
  fit_nls_model <- function(x, y, modform, params) {
    data <- data.frame(x = x, y = y)
    minpack.lm::nlsLM(formula = modform, data = data, start = params,
                      control = minpack.lm::nls.lm.control(maxiter = 300))
  }

  # Compute the raw criterion value from one fitted model.
  get_crit <- function(modeli, optimality, target, params) {
    if (optimality %in% c("a", "d", "e", "c")) {
      info_matrix <- t(modeli$m$gradient()) %*% modeli$m$gradient()
    }
    if (optimality == "a") return(sum(diag(solve(info_matrix))))
    if (optimality == "d") return(det(info_matrix))
    if (optimality == "e") return(min(eigen(info_matrix, symmetric = TRUE, only.values = TRUE)$values))
    if (optimality == "c") {
      j <- which(names(stats::coef(modeli)) == target)
      return(solve(info_matrix)[j, j])
    }
    if (optimality == "mse") return((stats::coef(modeli)[target] - params[[target]])^2)
    NA_real_
  }

  # Evaluate all candidate schedules for one pass/iteration.
  run_nls_models <- function(df, pass_label, modform, modfunc, params, sigma, num_loops,
                             Tnum, optimality, target, min_pct_conv, progress) {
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
          y <- generate_y(x, modfunc, params, sigma)
          modeli <- fit_nls_model(x, y, modform, params)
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
      interior_points <- as.numeric(points)
      interior_points <- interior_points[!is.na(interior_points)]

      df <- data.frame(matrix(NA_real_, ncol = Tnum, nrow = length(interior_points)))
      if (length(interior_points) > 0) {
        df[, 1:Tnum] <- cbind(Tmin, interior_points, Tmax)
      }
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
  # 4. plot the generating curve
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

  df <- run_nls_models(df = df,
                       pass_label = "first pass",
                       modform = modform,
                       modfunc = modfunc,
                       params = params,
                       sigma = sigma,
                       num_loops = num_loops,
                       Tnum = Tnum,
                       optimality = optimality,
                       target = target,
                       min_pct_conv = min_pct_conv,
                       progress = progress)

  optim_values <- extract_optimum(df, optimality, Tnum, min_pct_conv)
  if (nrow(optim_values) == 0) stop("No candidate schedules met min_pct_conv in the first pass; try lowering min_pct_conv, increasing Tnum, or changing start values.")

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

    df <- run_nls_models(df = df,
                         pass_label = paste0("iteration ", iteration),
                         modform = modform,
                         modfunc = modfunc,
                         params = params,
                         sigma = sigma,
                         num_loops = num_loops,
                         Tnum = Tnum,
                         optimality = optimality,
                         target = target,
                         min_pct_conv = min_pct_conv,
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
  final_df <- run_nls_models(df = final_df,
                             pass_label = "final padded schedule",
                             modform = modform,
                             modfunc = modfunc,
                             params = params,
                             sigma = sigma,
                             num_loops = num_loops,
                             Tnum = Tnum,
                             optimality = optimality,
                             target = target,
                             min_pct_conv = min_pct_conv,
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
                    optimality = optimality,
                    target = target,
                    padding = padding,
                    sigma = sigma,
                    mesh = mesh,
                    threshold = threshold,
                    shrink = shrink,
                    num_loops = num_loops,
                    max_iter = max_iter,
                    min_pct_conv = min_pct_conv)
  ))
}

