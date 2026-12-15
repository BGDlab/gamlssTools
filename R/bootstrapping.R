#' Bootstrap GAMLSS Models
#' 
#' Refits GAMLSS model on bootstrapped samples
#' 
#' Performs bootstrap resampling on dataframe B times and then refits gamlss model.
#' Performs regular bootstrapping, bayesian boostrapping (varies weights, as in gamlss::centiles.boot),
#' bootstrapping stratified within a group variable, or leave-one-group-out. 
#' Code pulls heavily from gamlss::centiles.boot() and gamlss.foreach::BayesianBoot().
#' 
#' @param gamlssModel gamlss model object
#' @param df dataframe used to fit `gamlssModel`. If `NULL`, will try to read from `gamlssModel` object
#' @param B number of samples/models to bootstrap. Defaults to 100. if `type = "LOSO"`, B will be updated to 
#' the number of unique values of `group_var`
#' @param type which type of bootstrapping to perform. `resample` performs traditional bootstrapping (resample with replacement)
#' across all groups; alternatively, it may be combined with `stratify=TRUE` and `group_var` args below to bootstrap
#' while maintaining each group's (e.g study's) n. `bayes` keeps the original dataframe but randomizes each observation's
#' weight. `LOSO` drops an entire subset from the sample (indicated by `group_var`) with each bootstrap.
#' @param stratify logical. with `type=resample` will bootstrap within each level of `group_var`. 
#' @param group_var categorical/factor variable that resampling will be stratified within (when `type=resample`) 
#' or that one level will be dropped from in each bootstraped sample (when `type=LOSO`). Can also be a list, allowing
#' stratification within multiple groups e.g. `group_var=c(sex, study)`
#' 
#' @details
#' Refits run through `foreach`, in parallel when a backend is registered (e.g.
#' `doParallel::registerDoParallel()`). Every bootstrap sample (rows, or Bayesian
#' weights) is drawn in the calling session before any refit starts, so
#' `set.seed()` beforehand gives the same models whatever backend is used. The
#' model's call is evaluated by value, so the refits don't need objects from your
#' workspace on the workers. A refit that errors is dropped, with a warning
#' giving how many were.
#'
#' @returns list of gamlss model objects
#' 
#' @examples
#' iris_model <- gamlss(formula = Sepal.Width ~ Sepal.Length + Species, sigma.formula = ~ Sepal.Length, data=iris)
#' bootstrap_gamlss(iris_model, df=iris, type="resample", stratify=TRUE, group_var="Species")
#' 
#' #add another random factor to the iris dataset
#' new_iris <- iris %>% mutate(Region = sample(c("north", "south", "east", "west"), size=nrow(iris), replace=TRUE))
#' iris_model2 <- gamlss(formula = Sepal.Width ~ Sepal.Length + Species + Region, sigma.formula = ~ Sepal.Length, data=new_iris)
#' bootstrap_gamlss(iris_model2, df=new_iris, B=10,  type="resample", stratify=TRUE, group_var=c("Species", "Region"))
#' 
#' @export 
#' @importFrom foreach %dopar%
bootstrap_gamlss <- function(gamlssModel, df=NULL, B=100, 
                             type=c("resample", "bayes", "LOSO"), 
                             stratify=FALSE,
                             group_var=NULL){
  UseMethod("bootstrap_gamlss")
}

# ---- internal: the levels left out, one per LOSO refit -----------------------
#' @keywords internal
#' @noRd
.loso_levels <- function(df, group_var) {
  stopifnot("Please provide single grouping var" = length(group_var) == 1,
            "`group_var` is not a column of the data" = group_var %in% names(df))
  g <- df[[group_var]]
  if (is.factor(g)) levels(droplevels(g)) else sort(unique(g[!is.na(g)]))
}

# ---- internal: argument checks shared by the bootstrap_gamlss() methods ------
# Returns the LOSO levels (NULL for other types). Messages and warnings are
# given once here, not once per refit.
#' @keywords internal
#' @noRd
.boot_checks <- function(df, type, stratify, group_var) {
  loso_levels <- NULL
  if (type == "LOSO") {
    loso_levels <- .loso_levels(df, group_var)
    message("Updating # bootstrapped samples to ", length(loso_levels),
            " to match unique levels of ", group_var)
    if (stratify) message("Stratified LOSO not implemented, ignoring")
  }
  if (type == "bayes") {
    if (stratify || !is.null(group_var))
      message("Stratified Bayesian bootstrapping not implemented, ignoring")
    warning("Unclear if/how weighting necessary for Bayesian bootstrapping will impact 'predict' functions. Use with caution!",
            call. = FALSE)
  }
  if (type == "resample" && !stratify && !is.null(group_var))
    warning("'stratify' == FALSE, ignoring 'group_var' = ", paste(group_var, collapse = ", "),
            call. = FALSE)
  if (type == "resample" && stratify) {
    stopifnot("Please provide grouping var" = !is.null(group_var),
              "`group_var` must name column(s) of the data" = all(group_var %in% names(df)))
  }
  loso_levels
}

# ---- internal: every bootstrap sample, drawn up front -------------------------
# All random draws happen here, in the calling R process, before any refit is
# sent to a worker. So set.seed() before bootstrap_gamlss() makes the samples
# reproducible whatever foreach backend is registered (parallel workers have
# their own RNG streams, which made results differ run to run before).
# Each element is list(rows = <row indices into df>, weights = <NULL or vector>).
#' @keywords internal
#' @noRd
.boot_samples <- function(df, B, type, stratify, group_var, loso_levels = NULL) {
  n <- nrow(df)
  lapply(seq_len(B), function(i) {
    if (type == "resample" && !stratify) {
      list(rows = sample.int(n, n, replace = TRUE), weights = NULL)
    } else if (type == "resample") {
      #resample within each level of the grouping var(s), keeping each level's n
      g <- interaction(df[group_var], drop = TRUE)
      rows <- unlist(lapply(split(seq_len(n), g), function(idx)
        idx[sample.int(length(idx), length(idx), replace = TRUE)]), use.names = FALSE)
      list(rows = rows, weights = NULL)
    } else if (type == "bayes") {
      #Bayesian bootstrap weights, from gamlss.foreach::BayesianBoot()
      u <- sort(stats::runif(n - 1))
      list(rows = seq_len(n), weights = diff(c(0, u, 1)) * n)
    } else {
      list(rows = which(!(df[[group_var]] %in% loso_levels[i])), weights = NULL)
    }
  })
}

# ---- internal: a gamlss call that refits anywhere ------------------------------
# The stored call can name objects from the caller's workspace (a formula held
# in `f`, a family in `fam`), which a parallel worker doesn't have. Evaluate
# every argument except data/weights/control/method by value, in the formula's
# environment (where the model was fit), keeping any that can't be evaluated.
#' @keywords internal
#' @noRd
.portable_call <- function(gamlssModel) {
  cl  <- as.call(gamlssModel$call)
  env <- environment(gamlssModel$mu.formula)
  if (is.null(env)) env <- globalenv()
  nms <- names(cl)
  for (i in seq_along(cl)[-1]) {
    if (!is.null(nms) && nms[i] %in% c("data", "weights", "control", "method")) next
    a <- cl[[i]]
    if (!is.name(a) && !is.call(a)) next
    val <- tryCatch(eval(a, env), error = function(e) NULL)
    if (!is.null(val)) cl[i] <- list(val)
  }
  #formulas: the fitted ones, whatever the call held
  if (is.null(nms) || !"formula" %in% nms) {
    names(cl)[2] <- "formula"
  }
  cl$formula <- gamlssModel$mu.formula
  for (p in setdiff(gamlssModel$parameters, "mu"))
    cl[[paste0(p, ".formula")]] <- gamlssModel[[paste0(p, ".formula")]]
  cl
}

# ---- internal: report refits that errored (dropped by .errorhandling) -------
#' @keywords internal
#' @noRd
.report_failed_boots <- function(mod_list, B) {
  if (length(mod_list) < B)
    warning(B - length(mod_list), " of ", B, " bootstrap refits failed and were dropped",
            call. = FALSE)
  mod_list
}

#' @export
#' @importFrom foreach %dopar%
bootstrap_gamlss.gamlss <- function(gamlssModel, df=NULL, B=100, 
                             type=c("resample", "bayes", "LOSO"), 
                             stratify=FALSE,
                             group_var=NULL){
  
  #make sure args provided
  stopifnot("Not a gamlss model object" = is.gamlss(gamlssModel))
  type <- match.arg(type)
  stopifnot(is.logical(stratify))
  
  if (is.null(df)) {
    df <- eval(gamlssModel$call$data)
  }

  #get gamlss model to refit, with the fit's own control settings (n.cyc etc.),
  #silenced, and every argument by value so it refits on any worker
  mod_call <- .portable_call(gamlssModel)
  ctl <- if (is.null(gamlssModel$control)) gamlss::gamlss.control() else gamlssModel$control
  ctl$trace <- FALSE
  mod_call$control <- ctl
  
  loso_levels <- .boot_checks(df, type, stratify, group_var)
  if (type == "LOSO") B <- length(loso_levels)

  #every random draw happens here, before the refits (see .boot_samples())
  samples <- .boot_samples(df, B, type, stratify, group_var, loso_levels)

  mod_list <- foreach::foreach(s = samples, .packages = "gamlss",
                               .errorhandling = "remove") %dopar%
    {
      mod_call$data <- df[s$rows, , drop = FALSE]
      if (!is.null(s$weights)) mod_call$weights <- s$weights
      eval(mod_call, globalenv())
    }
  
  #warn about any failed models
  .report_failed_boots(mod_list, B)
  
  return(mod_list)
  
}

#' @export
#' @importFrom foreach %dopar%
bootstrap_gamlss.gamlss2 <- function(gamlssModel, df=NULL, B=100, 
                                    type=c("resample", "bayes", "LOSO"), 
                                    stratify=FALSE,
                                    group_var=NULL){
  .require_gamlss2("bootstrapping a gamlss2 model")

  #make sure args provided
  type <- match.arg(type)
  stopifnot(is.logical(stratify))
  
  #get data provided or from gamlssModel
  if (is.null(df)) {
    df <- eval(gamlssModel$call$data)
  }
  
  #get gamlss model to refit
  mod_formula <- gamlssModel$formula
  mod_fam <- gamlssModel$family

  loso_levels <- .boot_checks(df, type, stratify, group_var)
  if (type == "LOSO") B <- length(loso_levels)

  #every random draw happens here, before the refits (see .boot_samples())
  samples <- .boot_samples(df, B, type, stratify, group_var, loso_levels)

  mod_list <- foreach::foreach(s = samples, .packages = "gamlss2",
                               .export = c("df", "mod_formula", "mod_fam"),
                               .errorhandling = "remove") %dopar%
    {
      args <- list(formula = mod_formula, data = df[s$rows, , drop = FALSE], family = mod_fam)
      if (!is.null(s$weights)) args$weights <- s$weights
      do.call(gamlss2::gamlss2, args)
    }

  #warn about any failed models
  .report_failed_boots(mod_list, B)

  return(mod_list)

}

# ---- internal: a bootstrap model's own fitting data, for datafree = FALSE ------
# bootstrap_gamlss() refits each model with its bootstrap sample written into the
# call (`mod_call$data <- bootstrap_df`), so predictAll() can be run on the exact
# rows that model saw. NULL when the rebuilt path is used (datafree = TRUE) or for
# gamlss2 fits, which predict natively.
#' @keywords internal
#' @noRd
.boot_fit_data <- function(m, datafree) {
  if (!isFALSE(datafree) || !inherits(m, "gamlss")) return(NULL)
  d <- m$call$data
  if (!is.data.frame(d))
    stop("`datafree = FALSE` predicts each bootstrap model with gamlss::predictAll() on ",
         "its own bootstrap sample, but this model's call doesn't hold one (models from ",
         "bootstrap_gamlss() do). Use `datafree = TRUE`.", call. = FALSE)
  d
}

# ---- internal: no out-of-range warnings for bootstrap models -----------------
# A bootstrap resample often misses the original data's extreme values, so the
# grid built from the original df reaches just past nearly every bootstrap model,
# and each would warn. Evaluates `expr` (lazily, so after the option is set) with
# out-of-range warnings off (see .range_check_on()) and warns once instead:
# - datafree = FALSE: predictAll() on each model's own sample skips check_range()
# - datafree = TRUE: the rebuild skips its per-term pb()/pvc() warnings; only
#   models with such terms have any to skip
#' @keywords internal
#' @noRd
.boot_skip_range_check <- function(expr, boot_list, datafree) {
  boots <- Filter(function(m) inherits(m, "gamlss"), boot_list)
  has_smooth <- function(m) any(vapply(m$parameters, function(p)
    any(grepl("^(gamlss:{2,3})?(pb|pvc)\\(", colnames(m[[paste0(p, ".s")]]))), logical(1)))
  msg <- if (!length(boots)) NULL
         else if (isFALSE(datafree))
           "skipping check_range() - resampling often misses extreme values, forcing "
         else if (any(vapply(boots, has_smooth, logical(1))))
           "skipping out-of-range warnings for pb()/pvc() terms - resampling often misses extreme values, forcing "
  if (!is.null(msg)) {
    warning(msg, "bootstrapped models to extrapolate on original df", call. = FALSE)
    old <- options(gamlssTools.range_check = FALSE)
    on.exit(options(old), add = TRUE)
  }
  expr
}

# ---- internal: keep only the bootstrap models that converged ------------------
# The rebuild refuses an unconverged model, so rather than stop the whole CI for
# one bad replicate, drop those replicates up front (on both prediction paths,
# so the replicates behind a CI don't depend on `datafree`) and say how many.
# gamlss2 fits are kept: they have no `converged` flag to check.
#' @keywords internal
#' @noRd
.boot_converged <- function(boot_list) {
  ok <- vapply(boot_list, function(m) !inherits(m, "gamlss") || isTRUE(m$converged),
               logical(1))
  if (!any(ok)) stop("none of the ", length(boot_list), " bootstrap models converged",
                     call. = FALSE)
  if (!all(ok))
    warning("skipping ", sum(!ok), " of ", length(boot_list), " bootstrap model(s) that ",
            "did not converge", call. = FALSE)
  boot_list[ok]
}

#' Bootstrap Confidence Intervals
#' 
#' Uses bootstrapped gamlss models to calculate CIs
#' 
#' Takes output of gamlssTools::bootstrap_gamlss() and uses them to calculate confidence intervals for 
#' the 50th percentiles OR sigma across the range of `x_var`.
#' 
#' @param boot_list output of gamlssTools::bootstrap_gamlss(). Bootstrap models that did not converge
#' are skipped, with a warning giving how many; it is an error if none converged. Dropping them can
#' bias the interval slightly, since the resamples that fail to converge tend to be unusual ones.
#' @param x_var numeric variable to plot confidence intervals across
#' @param factor_var categorical variable, CIs will be calculated separately at each level.
#' @param special_term optional, passed to gamlssTools::sim_data()
#' @param moment what moment to get CIs for. `mu` returns CIs around 50th centile, `sigma` returns predicted
#' value of sigma (with link-function applied)
#' @param interval size of confidence interval to calculate. Defaults to 0.95, or 95%
#' @param ci_type options for type of precentile CI to return. `pointwise` (default) calculates percentiles at 500 points
#' along `x_var`. `simultaneous` implements simultaneous CIs along `x_var`
#' as described in Gao et al (doi: 10.3390/sym13071212).
#' @param df true dataframe (optional, must pass this or `sim_data_list`)
#' @param sim_data_list data simulated from true dataframe (optional, must pass this or `df`)
#' @param average_over logical indicating whether to average predicted centiles across each level of `factor_var`.
#' Defaults to `FALSE`, which will plot a different colored centile fan for each level of `factor_var`.
#' @param datafree logical. `TRUE` (default) rebuilds each bootstrap model from its stored
#' coefficients. `FALSE` predicts each with [gamlss::predictAll()] on that model's own bootstrap
#' sample (which [bootstrap_gamlss()] stores in the model's call), the field-standard path. `FALSE`
#' is refused for models with a numeric-`by` `pvc()` term.
#' Out-of-range warnings ([check_range()] with `FALSE`, the per-term `pb()`/`pvc()` warnings with `TRUE`)
#' are skipped for the bootstrap models, with a single warning instead: a resample often misses the
#' original data's extreme values, so its predictions extrapolate slightly.
#' 
#' @returns list of dataframes, with one dataframe for each level of `factor_var`
#' 
#' @examples
#' iris_model <- gamlss(formula = Sepal.Width ~ Sepal.Length + Species, sigma.formula = ~ Sepal.Length, data=iris)
#' boot_out <- bootstrap_gamlss(iris_model, df=iris, type="resample", stratify=TRUE, group_var="Species")
#' gamlss_ci(boot_out, "Sepal.Length", "Species", df=iris)
#' 
#' @export
#' @importFrom purrr map transpose
gamlss_ci <- function(boot_list,
                      x_var,
                      factor_var=NULL,
                      special_term=NULL,
                      moment=c("mu", "sigma"),
                      interval=.95,
                      ci_type = c("pointwise", "simultaneous"),
                      df=NULL,
                      sim_data_list=NULL,
                      average_over=FALSE,
                      datafree=TRUE){
  stopifnot(interval > 0 && interval < 1)
  moment <- match.arg(moment)
  ci_type <- match.arg(ci_type)
  boot_list <- .boot_converged(boot_list)

  #simulate SINGLE df to calculate centiles from
  ## using 1 df makes CI's calculated at the exact same x_var values, prevents weird spiking
  if (!is.null(sim_data_list)){
    .inform("using simulated df provided")
  } else if (!is.null(df)){
    first_mod <- boot_list[[1]]
    sim_data_list <- sim_grid(df, x_var, factor_var, first_mod, special_term)
  } else {
    stop("must provide either df or sim_data_list")
  }
  
  #for mu, estimate 50th percentile from each gamlss model
  if (moment == "mu"){
    #50th centiles
    pred_boot_list <- .boot_skip_range_check(lapply(boot_list, function(m)
      centile_fan_values(m,
                         x_var = x_var,
                         sim_grid_list = sim_data_list,
                         centiles = 0.5,
                         fit_data = .boot_fit_data(m, datafree),
                         average_over = average_over,
                         datafree = datafree)), boot_list, datafree)
    
    #name of column to get ci's over
    col_name <- "cent_0.5"

  } else if (moment == "sigma"){
    #sigma predictions
    pred_boot_list <- .boot_skip_range_check(lapply(boot_list, function(m)
      sigma_values(m,
                   sim_grid_list = sim_data_list,
                   x_var = x_var,
                   fit_data = .boot_fit_data(m, datafree),
                   average_over = average_over,
                   datafree = datafree)), boot_list, datafree)
    
    #name of column to get ci's over
    col_name <- "sigma"
  }
    stopifnot(length(boot_list) == length(pred_boot_list))
    
    #merge across each bootstrap sample, w/in factor_var as necessary
      .inform(paste("merging within", factor_var))
      pred_boot_list2 <- pred_boot_list %>%
        purrr::transpose() %>%
        purrr::map(bind_rows, .id="boot")
      
      #check number of factor levels
      stopifnot(length(pred_boot_list2) == length(pred_boot_list[[1]]))
      
  # group across xvar to get quantiles -> CIs
    ## closer to centiles.boot() from gamlss.foreach
  if (ci_type == "pointwise"){
    ci_df_list <- lapply(pred_boot_list2, pointwise_pct_ci, x_var, col_name, interval)
  } else if (ci_type == "simultaneous"){
    ci_df_list <- lapply(pred_boot_list2, simultaneous_pct_ci, x_var, col_name, interval)
  }

  return(ci_df_list)
}

#' Pointwise Confidence Intervals
#' 
#' Helper function for `gamlss_ci()`, `ci_type` = "pointwise" (default)
#' 
#' @export
pointwise_pct_ci <- function(df, x_var, col_name, interval){
  df_out <- df %>%
    arrange(!!sym(x_var)) %>%
    #grouping x_var to deal with rounding
    mutate(x_bin = cut(!!sym(x_var), breaks = 500)) %>%
    group_by(x_bin) %>%
    summarise(
      lower = quantile(!!sym(col_name), probs = 0.5-(interval/2), na.rm = TRUE),
      med = quantile(!!sym(col_name), probs = 0.5, na.rm = TRUE),
      upper = quantile(!!sym(col_name), probs = 0.5+(interval/2), na.rm = TRUE),
      !!sym(x_var) := mean(!!sym(x_var)),
      .groups = "drop"
    ) %>%
    select(!x_bin)
}

#' Simultaneous Confidence Intervals
#'
#' Helper function for `gamlss_ci()`, `ci_type` = "simultaneous"
#' Implements simultaneous CIs along `x_var` as described in Gao, Konietschke, & Li, 2021 (doi: 10.3390/sym13071212).
#'
#' @details
#' The band is the envelope of exactly `ceiling(B * interval)` whole bootstrap curves:
#' 1. At each value of `x_var`, curves are ranked by `col_name`. The `ceiling(B * (1 - alpha/2))` curves
#'    with the lowest maximum rank (across `x_var`) are kept.
#' 2. Kept curves are re-ranked at each `x_var`, and the `ceiling(B * (1 - alpha))` curves with the highest
#'    minimum rank are kept. This drops `alpha/(2 - alpha)` of the remaining curves, i.e. `alpha/2` of all B.
#' 3. The band is the min and max of the remaining curves at each `x_var`.
#'
#' Curves are ranked at each value of `x_var`, so every bootstrap should be evaluated
#' on the same grid of `x_var` values, with one row per bootstrap per `x_var`. Curves tied at a trimming
#' cutoff (common on fine grids, where many curves are the single highest/lowest at some x) are split at
#' random, as the paper recommends, so results depend on seed when `n_tied_upper` or
#' `n_tied_lower` is > 1.
#'
#' @param df long dataframe with one row per bootstrap per value of `x_var`, with a `boot` column
#' identifying bootstraps
#' @param x_var name of the continuous variable the band is calculated across
#' @param col_name name of the column holding each bootstrap's values (e.g. `cent_0.5` or `sigma`)
#' @param interval size of the band, e.g. 0.95
#'
#' @returns dataframe with one row per value of `x_var` and columns `lower`, `upper`, `x_var`,
#' `n_boot_sim` (curves in the band), and `n_tied_upper`/`n_tied_lower` (curves randomly split at
#' each trimming cutoff; 1 means no tie-break was needed)
#'
#' @export
simultaneous_pct_ci <- function(df, x_var, col_name, interval){
  stopifnot(interval > 0 && interval < 1)
  alpha <- 1 - interval

  df <- df %>%
    dplyr::ungroup() %>%
    dplyr::filter(!is.na(!!sym(col_name)))

  stopifnot("each bootstrap must have exactly one row per value of x_var" =
              !anyDuplicated(df[c("boot", x_var)]))

  n_boot <- dplyr::n_distinct(df$boot)
  stopifnot("no non-missing bootstrap values" = n_boot > 0)
  n_phi <- ceiling(n_boot * (1 - alpha / 2)) #curves kept after the upper trim
  n_final <- ceiling(n_boot * (1 - alpha)) #curves kept in the band

  #subfunction: rank curves at each x, summarise each curve's rank w/ f (max or min),
  #and keep the n_keep curves w/ the lowest (or highest) rank stat. ties at the cutoff split at random
  trim_curves <- function(df, f, n_keep, keep_lowest){
    rank_df <- df %>%
      dplyr::group_by(!!sym(x_var)) %>%
      dplyr::mutate(rank = data.table::frank(!!sym(col_name), ties.method = "random")) %>%
      dplyr::group_by(boot) %>%
      dplyr::summarise(rank_stat = f(rank), .groups = "drop") %>%
      dplyr::mutate(tiebreak = stats::runif(dplyr::n()))

    direction <- if (keep_lowest) 1 else -1
    rank_df <- rank_df %>%
      dplyr::arrange(direction * rank_stat, tiebreak)

    #tie only matters if it straddles the cutoff
    cutoff <- rank_df$rank_stat[n_keep]
    straddles <- n_keep < nrow(rank_df) && rank_df$rank_stat[n_keep + 1] == cutoff
    n_tied <- if (straddles) sum(rank_df$rank_stat == cutoff) else 1L

    list(boot = rank_df$boot[seq_len(n_keep)], n_tied = n_tied)
  }

  #upper trim: keep n_phi curves w/ the lowest max rank
  upper_trim <- trim_curves(df, max, n_phi, keep_lowest = TRUE)
  phi <- df %>% dplyr::filter(boot %in% upper_trim$boot)

  #lower trim: re-rank within phi & keep n_final curves w/ the highest min rank
  lower_trim <- trim_curves(phi, min, n_final, keep_lowest = FALSE)
  final <- phi %>% dplyr::filter(boot %in% lower_trim$boot)

  #band = envelope of the remaining curves at each x
  final %>%
    dplyr::group_by(!!sym(x_var)) %>%
    dplyr::summarise(
      lower = min(!!sym(col_name)),
      upper = max(!!sym(col_name)),
      n_boot_sim = dplyr::n_distinct(boot),
      .groups = "drop"
    ) %>%
    dplyr::arrange(!!sym(x_var)) %>%
    dplyr::relocate(lower, upper, .before = 1) %>%
    dplyr::mutate(n_tied_upper = upper_trim$n_tied,
                  n_tied_lower = lower_trim$n_tied)
}


#' Bootstrap CIs for Peak Values
#' 
#' Calculate CIs around age at peak
#' 
#' Takes output of gamlssTools::bootstrap_gamlss() and uses them to calculate confidence intervals for 
#' the value of `x_var` where the 50th precentile value peaks
#' 
#' @param boot_list output of gamlssTools::bootstrap_gamlss(). Bootstrap models that did not converge
#' are skipped, with a warning giving how many; it is an error if none converged. Dropping them can
#' bias the interval slightly, since the resamples that fail to converge tend to be unusual ones.
#' @param x_var numeric variable to plot confidence intervals across
#' @param factor_var categorical variable, CIs will be calculated separately at each level.
#' @param special_term optional, passed to gamlssTools::sim_data()
#' @param moment what moment to get CIs for. Currently only implemented for mu, which returns 50th percentile CIs
#' @param interval size of confidence interval to calculate. Defaults to 0.95, or 95%
#' @param df true dataframe (optional, must pass this or `sim_data_list`)
#' @param sim_data_list data simulated from true dataframe (optional, must pass this or `df`)
#' @param average_over logical indicating whether to average predicted centiles across each level of `factor_var`.
#' Defaults to `FALSE`, which will plot a different colored centile fan for each level of `factor_var`.
#' @param datafree logical. `TRUE` (default) rebuilds each bootstrap model from its stored
#' coefficients. `FALSE` predicts each with [gamlss::predictAll()] on that model's own bootstrap
#' sample (which [bootstrap_gamlss()] stores in the model's call), the field-standard path. `FALSE`
#' is refused for models with a numeric-`by` `pvc()` term.
#' Out-of-range warnings ([check_range()] with `FALSE`, the per-term `pb()`/`pvc()` warnings with `TRUE`)
#' are skipped for the bootstrap models, with a single warning instead: a resample often misses the
#' original data's extreme values, so its predictions extrapolate slightly.
#' 
#' @returns list of dataframes, with one dataframe for each level of `factor_var`
#' 
#' @examples
#' iris_model <- gamlss(formula = Sepal.Width ~ Sepal.Length + Species, sigma.formula = ~ Sepal.Length, data=iris)
#' boot_out <- bootstrap_gamlss(iris_model, df=iris, type="resample", stratify=TRUE, group_var="Species")
#' peak_ci(boot_out, "Sepal.Length", "Species", df=iris)
#' 
#' @export
#' @importFrom purrr map transpose
peak_ci <- function(boot_list,
                      x_var,
                      factor_var=NULL,
                      special_term=NULL,
                      moment=c("mu", "sigma"),
                      interval=.95,
                      df=NULL,
                      sim_data_list=NULL,
                    average_over = FALSE,
                    datafree = TRUE){
  stopifnot(interval > 0 && interval < 1)
  moment <- match.arg(moment)
  if (moment == "sigma")
    stop("peak_ci() is implemented for moment = \"mu\" only", call. = FALSE)
  boot_list <- .boot_converged(boot_list)
  
  #simulate SINGLE df to calculate centiles from
  ## using 1 df makes CI's calculated at the exact same x_var values, prevents weird spiking
  if (!is.null(sim_data_list)){
    .inform("using simulated df provided")
  } else if (!is.null(df)){
    first_mod <- boot_list[[1]]
    sim_data_list <- sim_grid(df, x_var, factor_var, first_mod, special_term)
  } else {
    stop("must provide either df or sim_data_list")
  }
  
  #for mu, estimate 50th percentile from each gamlss model
  if (moment == "mu"){
    #50th centiles
    cent_boot_list <- .boot_skip_range_check(lapply(boot_list, function(m)
      centile_fan_values(m,
                         sim_grid_list = sim_data_list,
                         x_var=x_var,
                         centiles=0.5,
                         fit_data = .boot_fit_data(m, datafree),
                         average_over = average_over,
                         datafree = datafree)), boot_list, datafree)
    
    stopifnot(length(boot_list) == length(cent_boot_list))
    
    #get peak ages
    peak_list <- purrr::map(cent_boot_list, ~ purrr::map(.x, age_at_peak, x_var = x_var))

    #merge across each bootstrap sample, w/in factor_var as necessary
      .inform(paste("merging within", factor_var))
      peak_list2 <- peak_list %>%
        purrr::transpose() %>%
        purrr::map(bind_rows)
      
      #check number of factor levels
      stopifnot(length(peak_list2) == length(cent_boot_list[[1]]))
    
  }
  
  peak_ci_list <- lapply(peak_list2, function(df){
    df_out <- df %>%
      arrange(!!sym(x_var)) %>%
      summarise(
        lower := quantile(!!sym(x_var), probs = 0.5-(interval/2), na.rm = TRUE),
        med := quantile(!!sym(x_var), probs = 0.5, na.rm = TRUE),
        upper := quantile(!!sym(x_var), probs = 0.5+(interval/2), na.rm = TRUE),
        y := mean(y)
      )
  })
  
  #rename
  names(peak_ci_list) <- gsub("fanCentiles", "peak", names(peak_ci_list))
  
  return(peak_ci_list)
}

#' Test Differences in CI
#' 
#' Uses bootstrapped CIs to assess whether (and where along x) 2 levels of a factor differ.
#' Can be used to test where along x the 50th centiles OR sigma of two factors significantly differ 
#' (using output from `gamlssTools::gamlss_ci()`), or if the values of x where the 50th centiles'
#' peak differ (using output from `gamlssTools::peak_ci()`)
#' 
#' Only works for factors with 2 levels
#' 
#' @param ci_list output of `gamlssTools::gamlss_ci()` or `gamlssTools::gamlss_ci()`
#' 
#' @returns dataframe
#' 
#' @examples
#' iris_model <- gamlss(formula = Sepal.Width ~ Sepal.Length + Species, sigma.formula = ~ Sepal.Length, data=iris)
#' boot_out <- bootstrap_gamlss(iris_model, df=iris, type="resample", stratify=TRUE, group_var="Species")
#' ci_out <- gamlss_ci(boot_out, "Sepal.Length", "Species", df=iris)
#' 
#' #just pick two levels of Species to compare 50th centiles:
#' ci_diffs(ci_out[1:2])
#' 
#' #compare sigmas:
#' ci_sigma_out <- gamlss_ci(boot_out, "Sepal.Length", "Species", df=iris, moment="sigma")
#' ci_diffs(ci_sigma_out[1:2])
#' 
#' #compare values of Sepal.Length where 50th centile peaks:
#' ci_peak_out <- peak_ci(boot_out, "Sepal.Length", "Species", df=iris)
#' ci_diffs(ci_peak_out[1:2])
#' 
#' @export

ci_diffs <- function(ci_list){
  stopifnot(length(ci_list) == 2)
  
  #store original factor level names
  names(ci_list) <- c("A", "B") #rename to generic levels for calculations
  
  ci_df <- bind_rows(ci_list, .id = "factor") %>%
    select(-any_of("y")) %>% #drop y if calculating peak cis
    #simultaneous CIs carry no `med` column, so pivot whichever bounds are present
    tidyr::pivot_wider(names_from="factor",
                       values_from = dplyr::any_of(c("lower", "med", "upper"))) %>%
    #ranges overlap when the larger lower bound is <= the smaller upper bound
    #https://stackoverflow.com/questions/3269434/whats-the-most-efficient-way-to-test-if-two-ranges-overlap
    mutate(overlap = pmax(lower_A, lower_B) <= pmin(upper_A, upper_B),
           sig_diff = !overlap)
  
  return(ci_df)
}

#' Calculate Median Differences
#' 
#' Wrapper function for bootstrapping samples, refitting gamlss models, calculating differences in two 
#' factor levels' trajectories, getting simultaneous CIs around that difference and finding 
#' significant departures from zero
#' 
#' @param gamlssModel gamlss model object
#' @param df dataframe model was originally fit on
#' @param x_var continuous predictor (e.g. 'age'), which `sim_data_list` varies over#' 
#' @param factor_var categorical variable to compare levels within.
#' @param B number of samples/models to bootstrap. Defaults to 100. if `type = "LOSO"`, B will be updated to 
#' the number of unique values of `group_var`
#' @param type which type of bootstrapping to perform. `resample` performs traditional bootstrapping (resample with replacement)
#' across all groups; alternatively, it may be combined with `stratify=TRUE` and `group_var` args below to bootstrap
#' while maintaining each group's (e.g study's) n. `bayes` keeps the original dataframe but randomizes each observation's
#' weight. `LOSO` drops an entire subset from the sample (indicated by `group_var`) with each bootstrap.
#' @param stratify logical. with `type=resample` will bootstrap within each level of `group_var`. 
#' @param boot_group_var categorical/factor variable that resampling will be stratified within (when `type=resample`) 
#' or that one level will be dropped from in each bootstraped sample (when `type=LOSO`). Can also be a list, allowing
#' stratification within multiple groups e.g. `group_var=c(sex, study)`
#' @param sim_data_list list of simulated dataframes returned by `sim_data()` (optional)
#' @param special_term optional, passed to gamlssTools::sim_data()
#' @param moment what moment to get CIs for. `mu` returns CIs around 50th centile, `sigma` returns predicted
#' value of sigma (with link-function applied)
#' @param interval size of confidence interval to calculate. Defaults to 0.95, or 95%
#' @param boot_list output of gamlssTools::bootstrap_gamlss() (optional). Bootstrap models that did not converge
#' are skipped, with a warning giving how many; it is an error if none converged. Dropping them can
#' bias the interval slightly, since the resamples that fail to converge tend to be unusual ones.
#' @param ci_type options for type of precentile CI to return. `pointwise` (default) calculates percentiles at 500 points
#' along `x_var`. `simultaneous` implements simultaneous CIs along `x_var`as described in Gao et al (doi: 10.3390/sym13071212).
#' @param factor_var_levels (optional) specify the order for factor levels. E.g., `factor_var_levels = c("A", "B")`
#' would calculate the difference A - B.
#' @param datafree logical. `TRUE` (default) rebuilds `gamlssModel` and each bootstrap model from their
#' stored coefficients. `FALSE` predicts `gamlssModel` with [gamlss::predictAll()] on `df` and each
#' bootstrap model on its own bootstrap sample (which [bootstrap_gamlss()] stores in the model's call),
#' the field-standard path. `FALSE` is refused for models with a numeric-`by` `pvc()` term.
#' Out-of-range warnings ([check_range()] with `FALSE`, the per-term `pb()`/`pvc()` warnings with `TRUE`)
#' are skipped for the bootstrap models, with a single warning instead: a resample often misses the
#' original data's extreme values, so its predictions extrapolate slightly.
#' 
#' @returns list of dataframes containing differences in trajectories, as well as CIs calculated at each level of `factor_var`
#' 
#' @examples
#' df <- data.frame(
#'  Age = sample(0:36525, 10000, replace = TRUE),
#'  Sex = sample(c("Male", "Female"), 10000, replace = TRUE),
#'  Study = factor(sample(c("Study_A", "Study_B", "Study_C"), 10000, replace = TRUE)))
#'
#' df$Pheno <- ((df$Age)/365)^3 + rnorm(10000, mean = 0, sd = 100000)
#' df$Pheno <- scales::rescale(df$Pheno, to = c(1, 10))
#' 
#' #fit gamlss model
#' pheno_model <- gamlss(formula = Pheno ~ pb(Age) + Sex + random(Study), sigma.formula= ~ pb(Age), data = df, family=BCCG)
#' diffs <- get_median_diffs(pheno_model, df, "Age", "Sex", B=10, stratify=TRUE, boot_group_var=c("Study", "Sex"))
#' 
#' #plot
#' col_name <- names(diffs)[grep("minus", names(diffs))]
#' ggplot(diffs) +
#'     geom_line(aes(x=Age, y=!!sym(col_name))) +
#'     theme_linedraw() +
#'     geom_ribbon(mapping = aes(ymin = lower, ymax = upper, x = Age),
#'     alpha = 0.4)
#'     
#' @export
get_median_diffs <- function(gamlssModel, 
                             df, 
                             x_var, 
                             factor_var, 
                             B=100, 
                             type=c("resample", "bayes", "LOSO"), 
                             stratify=FALSE,
                             boot_group_var = NULL,
                             sim_data_list= NULL,
                             special_term = NULL,
                             moment=c("mu", "sigma"),
                             interval=.95,
                             ci_type = c("pointwise", "simultaneous"),
                             boot_list = NULL,
                             factor_var_levels = NULL,
                             datafree = TRUE){
  #only works for 2-levels
  stopifnot(length(unique(df[[factor_var]])) == 2)
  moment <- match.arg(moment)
  ci_type <- match.arg(ci_type)
  
  #bootstrap models
  if (is.null(boot_list)){
    .inform(paste("fitting", B, "bootstrap models"))
    boot_list <- bootstrap_gamlss(gamlssModel, df, B, type, stratify, boot_group_var)
  }
  boot_list <- .boot_converged(boot_list)
  
  #get differences
  .inform(paste("calculating differences in", factor_var, "levels' trajectories"))
  if (isFALSE(datafree)) {
    #predictAll() needs each bootstrap model's own sample, but the grid and the
    #subtraction order must still come from the original data so every bootstrap
    #model is evaluated, and differenced, the same way
    if (is.null(sim_data_list)) {
      sim_data_list <- do.call(sim_grid, c(list(df, x_var, factor_var, gamlssModel),
                                           list(special_term = special_term)))
    }
    if (is.null(factor_var_levels)) {
      factor_var_levels <- as.character(unique(df[[factor_var]]))
    }
  }
  med_diff_list <- .boot_skip_range_check(lapply(boot_list, function(m)
    trajectory_diff(m,
                    #predictAll() runs on the model's own bootstrap sample
                    if (isFALSE(datafree)) .boot_fit_data(m, datafree) else df,
                    x_var,
                    factor_var,
                    sim_data_list = sim_data_list,
                    special_term = special_term,
                    moment = moment,
                    factor_var_levels = factor_var_levels,
                    datafree = datafree)), boot_list, datafree)
  
  #merge across each bootstrap sample
  med_diff_df <- bind_rows(med_diff_list, .id = "boot")
  
  #get CIs
  col_name <- names(med_diff_df)[grep("minus", names(med_diff_df))]
  .inform(paste("calculating", interval, "CIs for", col_name))
  if (ci_type == "pointwise"){
    ci_df <- pointwise_pct_ci(med_diff_df, x_var, col_name, interval)
  } else if (ci_type == "simultaneous"){
    ci_df <- simultaneous_pct_ci(med_diff_df, x_var, col_name, interval)
  }
  
  #find significant differences
  ci_df_annot <- ci_df %>%
    mutate(sig_diff = !(lower < 0 & upper > 0))
  
  #get trajectory differences on OG sample
  .inform(paste("calculating differences in", factor_var, "levels' trajectories"))
  true_diff_df <- trajectory_diff(gamlssModel,
                                 df,
                                 x_var,
                                 factor_var,
                                 sim_data_list = sim_data_list,
                                 special_term = special_term,
                                 moment = moment,
                                 factor_var_levels = factor_var_levels,
                                 datafree = datafree)
  
  #make sure that factor levels are being ordered consistently before merge
  col_name2 <- names(true_diff_df)[grep("minus", names(true_diff_df))]
  stopifnot(col_name == col_name2)
  
  #merge
  out_df <- full_join(true_diff_df, ci_df_annot) %>%
    select(-any_of(c("x_bin")))
  
  stopifnot(sum(is.na(out_df)) == 0)
  return(out_df)
}
