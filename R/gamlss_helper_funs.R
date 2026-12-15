################################################

# misc. helper functions

################################################
#' Optional dependencies
#'
#' gamlssTools works with only its required dependencies installed. Three packages
#' are Suggests rather than Imports, because each is needed by a subset of
#' functions rather than by the package as a whole.
#'
#' @details
#' [gamlss2](https://github.com/gamlss-dev/gamlss2) is required to:
#'   * fit or work with `gamlss2` model objects at all: every `*.gamlss2` method
#'     here relies on gamlss2's own `predict()`;
#'   * call [cohens_f2_local()], which uses `gamlss2::Rsq()` for *both* gamlss and
#'     gamlss2 fits;
#'   * call [bootstrap_gamlss()] on a `gamlss2` model, which refits with `gamlss2()`.
#'
#' [gamlss2charts](https://github.com/megardn/gamlss2charts) is required only to
#' pass `batch_term` to [score_centiles()] (and so to [centile_coverage()]), which
#' estimates and removes the offsets of unseen batch levels via
#' `gamlss2charts::predict_score()`. For gamlss fits this needs the
#' `predict_score()` list method with `which.params` and `scale`, from the
#' megardn/gamlss2charts@8ce3166 build, plus gamlss2: the batch effect is dropped
#' with [predict_params()] and re-estimated from the rebuilt parameters, so
#' sanitized models need no fitting data. Models that can't be rebuilt without data
#' use `predict_score()`'s gamlss method with `fit_data` instead.
#'
#' [goftest](https://CRAN.R-project.org/package=goftest) is required only for the
#' Anderson-Darling test in [centile_coverage()] (`test = "ad"` or `"both"`). It is on CRAN:
#' `install.packages("goftest")`.
#'
#' Neither gamlss2 nor gamlss2charts is on CRAN, so both are listed under `Remotes:` and install with:
#' ```
#' remotes::install_github("gamlss-dev/gamlss2")
#' remotes::install_github("megardn/gamlss2charts@8ce31665a4fe8ffcdd7fd4686ace96c626dbbf31")
#' ```
#'
#' Functions that need a suggested package check for it first and fail with an
#' install hint, so a missing optional dependency never surfaces as a cryptic
#' error from deep inside a call stack.
#'
#' @name gamlssTools-optional
#' @keywords internal
NULL

# ---- internal: optional-dependency guard -------------------------------------
# gamlss2 and gamlss2charts are Suggests, not Imports: they are needed only by
# the subset of functions that call them directly (see ?gamlssTools-optional).
# Call this before any `pkg::fun()` from a suggested package so users get an
# actionable install message instead of "there is no package called ...".
#' @keywords internal
#' @noRd
.require_pkg <- function(pkg, what, remote = NULL) {
  if (requireNamespace(pkg, quietly = TRUE)) return(invisible(TRUE))

  install_hint <- if (is.null(remote)) {
    paste0('install.packages("', pkg, '")')
  } else {
    paste0('remotes::install_github("', remote, '")')
  }
  stop("Package '", pkg, "' is required for ", what,
       ", but is not installed.\n  Install it with: ", install_hint,
       call. = FALSE)
}

# Convenience wrappers so the install hints stay consistent across call sites.
#' @keywords internal
#' @noRd
.require_gamlss2 <- function(what) {
  .require_pkg("gamlss2", what, remote = "gamlss-dev/gamlss2")
}

#' @keywords internal
#' @noRd
.require_gamlss2charts <- function(what) {
  .require_pkg("gamlss2charts", what, remote = "megardn/gamlss2charts@8ce31665a4fe8ffcdd7fd4686ace96c626dbbf31")
}

# ---- internal: plain-data.frame semantics for a user-supplied frame ---------
# Several functions here index their frames the data.frame way which fail with
# data.tables/tibbles.
#
# Leaves NULL and non-frames (i.e. conditions or formulas) untouched, as both
# are valid options to pass to several args.
#' @keywords internal
#' @noRd
.as_plain_df <- function(x) {
  if (is.data.frame(x) && !identical(class(x), "data.frame")) as.data.frame(x) else x
}

#' Statistical mode
#'
#' `stat_mode()` returns the most frequent value of a vector. (Earlier versions called it `mode()`,
#' which masked [base::mode()].)
#' 
#' Returns mode of numeric vector or vector of characters. If there are 2+ modes,
#' will return the first. Based on code found on StackExchange.
#' 
#' @param x vector of objects
#' 
#' @returns value of same class as input
#' 
#' @examples
#' stat_mode(c(1, 2, 4.5, 3, 3, 7)) #returns: 3
#' stat_mode(c(1, 2, 4.5, 3, 3, "A", 7)) #returns: "3"
#' 
#' # Simulate a vector of categorical values
#' study_vector <- sample(c("Study_A", "Study_B", "Study_C"), 300, replace = TRUE)
#' stat_mode(study_vector) #returns "Study_B"
#' 
#' # Convert the vector to a factor
#' study_factor <- factor(study_vector)
#' stat_mode(study_factor) #returns "Study_B"
#' 
#' @export
stat_mode <- function(x){
  ta = table(x)
  tam = max(ta)
 if(is.numeric(x)){
    mod = as.numeric(names(ta)[ta == tam])
  } else{
    mod = names(ta)[ta == tam]
  }
  
  #if more than 1 mode, return first/smallest value
  if (length(mod) > 1 ) {
    mod <- mod[1]
  }
  
  return(mod)
}

#' un-log
#' 
#' `un_log()` returns 10 raised to the power of a given input
#' 
#' Used to undo log(x, base=10) scaling
#' 
#' @param x numeric
#' 
#' @returns numeric
#' 
#' @examples
#' x <- log(5, base=10)
#' un_log(x) #returns 5
#' 
#' @export
un_log <- function(x){return(10^(x))}

#' Get Coefficient
#' 
#' Extract beta weight of a term in a gamlss model
#' 
#' Only works for fixed effects (not random effects)
#' 
#' @param gamlssModel gamlss model object
#' @param moment moment containing `term`
#' @param term coefficient to return beta of
#' 
#' @returns beta weight for given `term` in `moment` (numeric)
#' 
#' @examples
#' iris_model <- gamlss(formula = Sepal.Width ~ Sepal.Length + Species, sigma.formula = ~ Sepal.Length, data=iris)
#' get_coeff(iris_model, "mu", "Sepal.Length")
#' 
#' @export
get_coeff <- function(gamlssModel, moment, term){
  UseMethod("get_coeff")
}

#' @export
get_coeff.gamlss <- function(gamlssModel, moment, term){
  moment_str <- paste0(moment, ".coefficients")
  return(unname(gamlssModel[[moment_str]][term]))
}

#' @export
get_coeff.gamlss2 <- function(gamlssModel, moment, term){
  return(unname(gamlssModel$coefficients[[moment]][term]))
}

#' GG variance
#' 
#' Extract variance of gamlss model with GG distribution
#' 
#' Written by Simon White and copied from [github](https://github.com/brainchart/Lifespan/blob/bca92bfaad13cada8aad60cd14bc0bdaeb194ad7/102.gamlss-recode.r#L90)
#' 
#' @param mu vector of mu parameter predicted values
#' @param sigma vector of sigma parameter predicted values
#' @param nu vector of nu parameter predicted values
#' 
#' @returns numeric vector of variance values
#' 
#' @export
GGalt.variance <- function(mu, sigma, nu){
  ##AA <- log(mu^2) - log( (1/(sigma^2 * nu^2))^(2/nu) ) - 2*lgamma(1/(sigma^2 * nu^2)) [fixed in v10]
  AA <- 2*log(mu) - ((2/nu)*(-1)*log( (sigma^2 * nu^2) )) - 2*lgamma(1/(sigma^2 * nu^2))
  ww <- lgamma(1/(sigma^2 * nu^2) + 2/nu) + lgamma(1/(sigma^2 * nu^2))
  uu <- 2*lgamma(1/(sigma^2 * nu^2) + 1/nu)
  BB <- ww + log( (1 - exp( uu - ww )) )
  YES <- AA + BB
  
  ifelse(nu > 0 | (nu < 0 & sigma^2 * abs(nu) < 0.5),
         ifelse(is.nan(BB),NA,exp( YES )),
         Inf)
}

#' Mean and SD of any gamlss distribution
#'
#' Computes the mean and standard deviation of a gamlss.dist distribution from its
#' density, for families without a closed-form variance (e.g. BCT, BCPE):
#' E(Y) = integral of y f(y), Var(Y) = integral of \[y - E(Y)\]^2 f(y), SD(Y) = sqrt(Var(Y)).
#' Continuous families are integrated numerically over their support (the whole real line,
#' positive values, or (0, 1)); discrete families are summed over 0, 1, 2, ... until the
#' remaining probability is negligible. Mixed distributions (e.g. zero-adjusted) are not
#' supported.
#'
#' Heavy-tailed distributions may not have a finite mean or variance (e.g. BCT with small
#' tau, especially with negative nu). These return `NA` with a warning; a centile-based
#' measure of spread is safer there.
#'
#' @param family gamlss family name, e.g. "BCTo", "GG", "NO", "PO"
#' @param params named list of parameter values, e.g. `list(mu = 100, sigma = 0.1, nu = 0.5, tau = 10)`
#'
#' @returns named numeric vector with `mean` and `sd`
#'
#' @examples
#' dist_moments("BCTo", list(mu = 100, sigma = 0.1, nu = 0.5, tau = 10))
#'
#' @seealso [dist_sd()] for a vectorized SD, [GGalt.variance()] for the closed-form GG variance
#'
#' @export
dist_moments <- function(family, params) {
  fam <- gamlss.dist::as.gamlss.family(family)
  #look in gamlss.dist first, then anywhere on the search path (e.g. user-defined families)
  get_fun <- function(prefix) {
    fname <- paste0(prefix, family)
    if (exists(fname, envir = asNamespace("gamlss.dist"), inherits = FALSE)) {
      get(fname, envir = asNamespace("gamlss.dist"))
    } else {
      get(fname, mode = "function")
    }
  }
  dfun <- get_fun("d")
  qfun <- get_fun("q")
  f <- function(y) do.call(dfun, c(list(y), params))
  q <- function(p) do.call(qfun, c(list(p), params))

  if (fam$type == "Discrete") {
    #sum over the support 0, 1, 2, ... up to where the remaining probability is negligible
    y <- seq(0, q(1 - 1e-12))
    m1 <- sum(y * f(y))
    v <- sum((y - m1)^2 * f(y))
  } else if (fam$type == "Continuous") {
    #support: whole real line, positive values, or (0, 1)
    lower <- if (fam$y.valid(-1)) -Inf else 0
    upper <- if (fam$y.valid(2)) Inf else 1
    #split at central quantiles so integrate() finds the mass wherever it sits
    breaks <- c(lower, q(c(0.001, 0.5, 0.999)), upper)
    piece_int <- function(g) {
      sum(sapply(seq_len(length(breaks) - 1),
                 function(i) stats::integrate(g, breaks[i], breaks[i + 1])$value))
    }
    #integrate() fails when the mean or variance is infinite (heavy tails), so return NA
    out <- tryCatch({
      m1 <- piece_int(function(y) y * f(y))
      v <- piece_int(function(y) (y - m1)^2 * f(y))
      c(m1, v)
    }, error = function(e) {
      warning("mean/variance not finite for ", family, "(",
              paste(names(params), signif(unlist(params), 3), sep = "=", collapse = ", "),
              "): ", conditionMessage(e), call. = FALSE)
      c(NA, NA)
    })
    m1 <- out[1]
    v <- out[2]
  } else {
    stop("mixed distributions (e.g. zero-adjusted) are not supported")
  }
  c(mean = m1, sd = sqrt(v))
}

#' SD of any gamlss distribution
#'
#' Vectorized wrapper around [dist_moments()], e.g. to get one SD per row of
#' [gamlss::predictAll()] output.
#'
#' @param family gamlss family name, e.g. "BCTo", "GG", "NO", "PO"
#' @param mu vector of mu parameter values
#' @param sigma vector of sigma parameter values, if the family has one
#' @param nu vector of nu parameter values, if the family has one
#' @param tau vector of tau parameter values, if the family has one
#'
#' @returns numeric vector of SDs (`NA` where the variance is not finite)
#'
#' @examples
#' dist_sd("BCTo", mu = c(100, 500), sigma = c(0.06, 0.1), nu = 0.5, tau = 10)
#'
#' @export
dist_sd <- function(family, mu, sigma = NULL, nu = NULL, tau = NULL) {
  params <- Filter(Negate(is.null), list(mu = mu, sigma = sigma, nu = nu, tau = tau))
  do.call(mapply, c(list(FUN = function(...) dist_moments(family, list(...))[["sd"]]), params))
}


#' drop1 across all terms and moments
#' 
#' Performs [stats::drop1()]	function across all specified moments
#' 
#' @details
#' Should be used with caution depending on the smooths included in the model. From "Flexible
#' Regression and Smoothing using GAMLSS in R": " "in the presence of smoothing terms... 
#' drop1() could be used as a rough guide to the significance of each of the parametric terms,
#' with the smoothing degrees of freedom fixed at their values chosen from the model prior to drop1()".
#'
#' `drop1()` refits each reduced model by re-evaluating the model's call, which looks the fitting
#' data up BY NAME in the global environment. If that data is no longer in scope (e.g. on an HPC,
#' or when the model was loaded from disk), supply it via `fit_data`. 
#' 
#' You can also label the model with a string via `name` (useful when applying across many models).
#'
#' @param gamlssModel gamlss model object
#' @param list list of moments that `drop1()` will be applied across. Defaults to mu and sigma
#' @param fit_data (optional) dataframe used to fit `gamlssModel`; needed only when that data is not
#' already in the global environment
#' @param name (optional) name to label output with. stored in 'Model' column. Defaults to the name
#' of the `gamlssModel` object
#' @param ... additional arguments
#' 
#' @returns dataframe with outputs of `drop1()` for each moment and term
#' 
#' @examples
#' iris_model <- gamlss(formula = Sepal.Width ~ Sepal.Length + Species, sigma.formula = ~ Sepal.Length, data=iris)
#' drop1_all(iris_model)
#' 
#' @importFrom tibble rownames_to_column
#' 
#' @export
drop1_all <- function(gamlssModel, list = c("mu", "sigma"), fit_data, name = NA, ...){
  if (is.na(name)){
    n <- deparse(substitute(gamlssModel))
  } else {
    n <- name
  }

  # gamlss::drop1() refits every reduced model by re-evaluating the model's call,
  # so embed fit_data in the call itself (by value): the refits then find it
  # wherever they are evaluated, with nothing written to the global environment
  if (!missing(fit_data)) {
    gamlssModel$call$data <- fit_data
  }

  df <- data.frame("Model"=character(),
                   "Term"=character(),
                   "Df"=double(),
                   "AIC"=double(),
                   "LRT"=double(),
                   "Pr(Chi)"=double(),
                   "Moment"=character())

  for (m in list){
    #nothing to drop from a parameter the model lacks, or an intercept-only one
    fo <- gamlssModel[[paste0(m, ".formula")]]
    if (!m %in% gamlssModel$parameters || is.null(fo) ||
        !length(attr(stats::terms(fo), "term.labels"))) {
      message("skipping ", m, ": no terms to drop")
      next
    }
    message("drop1 from ", m)
    drop.obj<-drop1(gamlssModel, what = m, ...)
    df2 <- drop.obj %>%
      as.data.frame() %>%
      mutate(Moment=attributes(drop.obj)$heading[2],
             Model=n) %>%
      tibble::rownames_to_column("Term") %>%
      na.omit()
    df <- rbind(df, df2)
  }

  # fail loudly
  if (nrow(df) == 0) {
    stop("drop1() produced no usable output: every reduced-model refit failed. ",
         "This usually means the data used to fit `gamlssModel` is not in scope -- ",
         "supply it via `fit_data`.")
  }

  return(df)
}

# ---- internal: variable names out of a model formula -------------------------
# helper for list_predictors(). Like all.vars(), but resolves a data object's 
# column to the column name & ignores df name
#' @keywords internal
#' @noRd
.formula_vars <- function(x) {
  #empty symbols show up as the missing index in `df[, "Age"]`
  if (is.name(x)) {
    nm <- as.character(x)
    return(if (nzchar(nm)) nm else character(0))
  }
  #string and numeric literals are not variables (e.g. bs = "re")
  if (!is.call(x)) return(character(0))
  
  op <- x[[1]]
  #`$` indexes with a literal name (df$Age) or, rarely, a string (df$"Age")
  if (identical(op, quote(`$`))) {
    idx <- x[[3]]
    return(if (is.name(idx) || is.character(idx)) as.character(idx) else character(0))
  }
  #`[[` indexes with a string. A variable holding the name (df[[v]]) can't be
  #resolved without evaluating it, so report nothing rather than guess "v".
  if (identical(op, quote(`[[`))) {
    idx <- x[[3]]
    return(if (is.character(idx)) as.character(idx) else character(0))
  }
  
  #otherwise recurse into the arguments, skipping the function being called &
  #control params
  args <- as.list(x)[-1]
  nms <- names(args)
  
  ignore_args <- c("k", "method", "lambda", "df", "max.df", "control", "inter", "degree", "order")
  if (!is.null(nms)) args <- args[!nms %in% ignore_args]
  out <- unlist(lapply(args, .formula_vars), use.names = FALSE)
  if (is.null(out)) character(0) else unique(out)
}

#' List all predictors
#' 
#' Lists every covariate in any moment of a gamlss model. 
#' 
#' Does not distinguish smooth, fixed, or random effects.
#' 
#' @param gamlssModel gamlss model object
#' @param moment moment to return predictors from. Defaults to "all"
#' 
#' @returns a list of character strings
#' 
#' @examples
#' iris_model <- gamlss(formula = Sepal.Width ~ Sepal.Length + Species, sigma.formula = ~ Sepal.Length, data=iris)
#' list_predictors(iris_model)
#' 
#' @export
list_predictors <- function(gamlssModel, moment=c("all", "mu", "sigma", "nu", "tau")){
  UseMethod("list_predictors")
}

#' @export
list_predictors.gamlss <- function(gamlssModel, moment=c("all", "mu", "sigma", "nu", "tau")){
  #list moments
  moment <- match.arg(moment)
  if (moment == "all"){
    terms_list <- gamlssModel$parameters
  } else {
    if (!moment %in% gamlssModel$parameters)
      stop("`", moment, "` is not a parameter of this model's family (",
           paste(gamlssModel$parameters, collapse = ", "), ")", call. = FALSE)
    terms_list <- moment
  }
  
  cov_list <- c()
  for (term in terms_list){
    f_string <- paste0(term, ".formula")
    #.formula_vars() rather than all.vars(): it resolves `df$col` to "col", so the
    #data object never enters the list and there is nothing to strip back out
    vars <- .formula_vars(gamlssModel[[f_string]])
    cov_list <- c(cov_list, vars)
  }

  #remove y (.formula_vars() unwraps a transformed response: log(Pheno) -> "Pheno")
  pheno <- .formula_vars(gamlssModel$mu.terms[[2]])
  cov_list <- setdiff(cov_list, pheno)
  #remove NAs
  cov_list <- cov_list[!is.na(cov_list)]
  
  #finally drop duplicates
  term_vector_clean <- unique(cov_list)
  
  return(term_vector_clean)
}

#' @export
list_predictors.gamlss2 <- function(gamlssModel, moment=c("all", "mu", "sigma", "nu", "tau")){
  #list moments
  moment <- match.arg(moment)
  #moments are stored positionally in the fake formula's rhs, in family order.
  #(Not $terms: in current gamlss2 that is a per-parameter list, which gave
  #character(0) for "all" and so switched off score_centiles()'s column checks.)
  rhs <- attributes(gamlssModel$fake_formula)$rhs
  if (moment == "all"){
    cov_list <- unique(unlist(lapply(rhs, .formula_vars), use.names = FALSE))
    lhs <- gamlssModel$formula[[2]]
    if (!is.null(lhs)) cov_list <- setdiff(cov_list, .formula_vars(lhs))
    return(if (is.null(cov_list)) character(0) else cov_list)
  }

  param_names <- gamlssModel$family$names
  if (is.null(param_names)) {
    param_names <- c("mu", "sigma", "nu", "tau")[seq_along(rhs)]
  }

  i <- match(moment, param_names)
  if (is.na(i) || i > length(rhs)) {
    stop("`", moment, "` is not a parameter of this model's family (",
         paste(param_names, collapse = ", "), ")")
  }

  #each rhs element is an unevaluated call, not a vector of terms, so pull the
  #variable names out of it. Intercept-only moments give character(0).
  return(.formula_vars(rhs[[i]]))
}

# ---- internal: progress messages ---------------------------------------------
# Progress chatter goes through message(), so suppressMessages() or
# options(gamlssTools.verbose = FALSE) silences it.
#' @keywords internal
#' @noRd
.inform <- function(...) {
  if (isTRUE(getOption("gamlssTools.verbose", TRUE))) message(...)
  invisible(NULL)
}

# ---- internal: the response column's name ------------------------------------
# gamlssTools needs the response to be a plain column (y ~ ...). A transformed
# response (log(y) ~ ...) is not supported: fail here, with a clear message,
# rather than deep inside a data.frame lookup.
#' @keywords internal
#' @noRd
.response_name <- function(gamlssModel) {
  lhs <- if (inherits(gamlssModel, "gamlss2")) gamlssModel$formula[[2]] else gamlssModel$mu.terms[[2]]
  if (!is.name(lhs))
    stop("the model's response is `", paste(deparse(lhs), collapse = " "), "`, but gamlssTools ",
         "only supports an untransformed response column (e.g. `y ~ ...`). Store the ",
         "transformed response as its own column and refit.", call. = FALSE)
  as.character(lhs)
}

#' Get y
#' 
#' Silly little function to extract y from gamlss model 
#' 
#' @param gamlssModel gamlss model object
#' 
#' @returns y variable name
#' 
#' @export
get_y <- function(gamlssModel){
  UseMethod("get_y")
}

#' @export
get_y.gamlss <- function(gamlssModel){
  return(gamlssModel$mu.terms[[2]])
}

#' @export
get_y.gamlss2 <- function(gamlssModel){
  return(gamlssModel$formula[[2]])
}

#' Cohen's Fsquared Local
#' 
#' Calculate effect size (cohen's fsq) of a covariate using the difference in Rsq of full and nested models.
#' 
#' See Equation 2 in [Selya et al, 2012](https://www.frontiersin.org/journals/psychology/articles/10.3389/fpsyg.2012.00111/full)
#'
#' @section Optional dependency:
#' Requires the suggested package gamlss2, whose `Rsq()` has methods for both
#' gamlss and gamlss2 fits. See [gamlssTools-optional].
#'
#' @param full_mod full gamlss model object
#' @param null_mod null gamlss model object (refit without covariate of interest)
#' 
#' @returns numeric fsquared value
#' 
#' @examples
#' iris_model_full <- gamlss(formula = Sepal.Width ~ Sepal.Length + Species, sigma.formula = ~ Sepal.Length, data=iris)
#' iris_model_null <- gamlss(formula = Sepal.Width ~ Sepal.Length, sigma.formula = ~ Sepal.Length, data=iris)
#' 
#' cohens_f2_local(iris_model_full, iris_model_null)
#' 
#' @export
cohens_f2_local <- function(full_mod, null_mod){
  .require_gamlss2("cohens_f2_local()")

  #gamlss2 version of Rsq() has methods for both gamlss and gamlss2 objs
  full_rsq <- gamlss2::Rsq(full_mod)
  null_rsq <- gamlss2::Rsq(null_mod)
  
  fsq <- (full_rsq - null_rsq)/(1-full_rsq)
  return(fsq)
}

#' Check Range
#' 
#' See whether column names/value ranges are encompassed by another dataframe
#' 
#' Check to make sure that the column names and values in a new dataframe are included in an original
#' dataframe. Checks that numeric values are within expected range and that no new levels have been introduced
#' for character/factor variables. Every column of `old_df` is checked, and all mismatches are reported
#' together in a single warning. Written with help from ChatGPT.
#' 
#' @param old_df original dataframe (base of comparison)
#' @param new_df new dataframe
#' 
#' @returns logical: `TRUE` if `new_df` is covered by `old_df`; otherwise `FALSE`, with a warning
#' listing every mismatched column: numeric columns outside `old_df`'s range (with both ranges),
#' character/factor columns with values not in `old_df` (up to five shown), columns missing from
#' `new_df`, and columns of an unsupported type
#' 
#' @examples
#' iris_new_species <- iris %>% sample_n(10) %>% mutate(Species = "Undiscovered")
#' iris_new_species <- rbind(iris_new_species, iris)
#' 
#' check_range(iris, iris_new_species)
#' 
#' @export
check_range <- function(old_df, new_df) {
  out_range   <- character() # numeric columns beyond old_df's range
  new_values  <- character() # character/factor columns with unseen values
  not_found   <- character() # columns missing from new_df
  unsupported <- character() # columns of another type

  for (col in colnames(old_df)) {
    if (!col %in% colnames(new_df)) {
      not_found <- c(not_found, col)
      next
    }
    old <- old_df[[col]]
    new <- new_df[[col]]
    if (is.numeric(old)) {
      # all values in new_df must be within the range of old_df
      old_range <- range(old, na.rm = TRUE)
      new_range <- range(new, na.rm = TRUE)
      if (new_range[1] < old_range[1] || new_range[2] > old_range[2])
        out_range <- c(out_range, sprintf("%s (new %s to %s; reference %s to %s)", col,
                                          signif(new_range[1], 4), signif(new_range[2], 4),
                                          signif(old_range[1], 4), signif(old_range[2], 4)))
    } else if (is.character(old) || is.factor(old)) {
      # all values in new_df must appear in old_df
      unseen <- setdiff(as.character(unique(new)), as.character(unique(old)))
      if (length(unseen)) {
        shown <- paste(utils::head(unseen, 5), collapse = ", ")
        if (length(unseen) > 5) shown <- paste0(shown, ", ... (", length(unseen), " in all)")
        new_values <- c(new_values, sprintf("%s (%s)", col, shown))
      }
    } else {
      unsupported <- c(unsupported, col)
    }
  }

  problems <- c(
    if (length(out_range))   paste("- outside the numeric range:", paste(out_range, collapse = "; ")),
    if (length(new_values))  paste("- new categorical values:", paste(new_values, collapse = "; ")),
    if (length(not_found))   paste("- not found in new data:", paste(not_found, collapse = ", ")),
    if (length(unsupported)) paste("- unsupported column type:", paste(unsupported, collapse = ", ")))
  if (length(problems)) {
    warning(paste(c("Mismatch between the new and reference data:", problems), collapse = "\n"),
            call. = FALSE)
    return(FALSE)
  }
  TRUE
}

#' Truncate by Coverage
#' 
#' Remove data points at either end of 1+ variable's range(s) that have sparse coverage
#' 
#' Iteratively breaks data into even groups along one or more variable's ranges, then
#' removes the first and/or last group if the number of datapoints in that group fail to
#' meet a certain threshold. Can be useful for dealing with boundary effects in gamlss:::pb(),
#' for example, which places knots evenly along the x axis (rather than by quantiles)
#' and might have issues if the high and/or low ends of x don't have adequate coverage.
#' Made into function with help from GPT.
#'
#'@param df dataframe
#'@param vars a variable name or list of variable names for which coverage will be tested
#'@param breaks number of groups to split vars into. Defaults to 20 to match default gamlss:::pb.control(inter=20) 
#'@param n_min minimum number of points required in the first/last groups. Default is 5.
#'@param max_loops number of times to resplit and check coverage. Default is 10
#'
#'@returns updated dataframe df
#'
#'@examples
#'outliers <- data.frame(
#' Sepal.Length = sample(iris$Sepal.Length, 3),  # Randomly chosen normal values
#' Sepal.Width = c(11, 8, 6),  
#' Petal.Length = c(10, 12, 14),  # Extreme values
#' Petal.Width = sample(iris$Petal.Width, 3),  
#' Species = factor(c("setosa", "versicolor", "virginica"))  # Random species
#')
#'
#'# Combine with the original dataset
#'iris_outlier <- rbind(iris, outliers)
#'
#'iris_clean <- trunc_coverage(iris_outlier, vars=c("Sepal.Width", "Petal.Length"), breaks=10)
#'
#'@export
trunc_coverage <- function(df,
                        vars, 
                        breaks = 20,
                        n_min = 5,
                        max_loops = 10) {
  stopifnot(all(vars %in% names(df)), breaks >= 2, n_min >= 1, max_loops >= 0)
  #bin of each row for one var (no columns added, so the user's data is untouched)
  bins <- function(x) cut(x, breaks = breaks, labels = FALSE)

  n_loops <- 0
  while (TRUE) {
    # Check coverage of the first and last bin of every variable
    group_counts <- vapply(vars, function(var) {
      g <- bins(df[[var]])
      c(first = sum(g == 1, na.rm = TRUE), last = sum(g == breaks, na.rm = TRUE))
    }, numeric(2))
    message("Current group counts:\n", paste(utils::capture.output(print(group_counts)),
                                             collapse = "\n"))

    # Find vars that need filtering
    to_remove <- vars[apply(group_counts, 2, function(x) any(x < n_min))]
    if (length(to_remove) == 0) break
    if (n_loops >= max_loops)
      stop("trunc_coverage() reached max_loops = ", max_loops, " with sparse end bins ",
           "still in: ", paste(to_remove, collapse = ", "), ". Raise `max_loops`, or ",
           "lower `breaks`/`n_min`", call. = FALSE)

    for (var in to_remove) {
      x <- df[[var]]
      g <- bins(x)
      drop <- integer(0)
      if (group_counts["first", var] < n_min) {
        message("Removing first group for ", var)
        #the ceiling(half) smallest values of the sparse first bin
        idx  <- which(g == 1)
        drop <- c(drop, idx[order(x[idx])][seq_len(ceiling(length(idx) / 2))])
      }
      if (group_counts["last", var] < n_min) {
        message("Removing last group for ", var)
        idx  <- which(g == breaks)
        drop <- c(drop, idx[order(x[idx], decreasing = TRUE)][seq_len(ceiling(length(idx) / 2))])
      }
      if (length(drop)) df <- df[-unique(drop), , drop = FALSE]
    }
    n_loops <- n_loops + 1
  }

  message("Rows remaining after iteration ", n_loops, ": ", nrow(df))
  return(df)
}

#' Get Diffs in Trajectories
#' 
#' Calculate differences in 50th centile (mu) or sigma trajectories between 2 factor levels
#' 
#' To test significance, see [gamlssTools::ci_diffs()]
#'
#' @details
#' To run fully data-free, supply a pre-built `sim_data_list` from [sim_grid()] and leave `df`
#' as `NULL`. In that case the two factor levels are taken from `factor_var_levels` if supplied,
#' otherwise from the names of `sim_data_list`.
#'
#' @param gamlssModel gamlss model object
#' @param df (optional) dataframe model was originally fit on. Needed to simulate a grid when
#' `sim_data_list` is not supplied, and as the reference data when `datafree = FALSE` (or when the
#' model contains a non-reconstructable smoother). Can be left `NULL` for fully data-free use when
#' `sim_data_list` is provided.
#' @param x_var continuous predictor (e.g. 'age'), which `sim_data_list` varies over
#' @param factor_var categorical variable to compare levels within.
#' @param sim_data_list list of simulated dataframes returned by `sim_grid()`
#' @param moment what moment to get differences for. `mu` calculates differences in 50th centile,
#' `sigma` calculates differences in predicted value of sigma (with link-function applied)
#' @param factor_var_levels (optional) specify the order for factor levels. E.g., `factor_var_levels = c("A", "B")`
#' would calculate the difference A - B. Required (or inferred from `names(sim_data_list)`) when `df` is `NULL`.
#' @param datafree logical; `TRUE` (default) predicts the trajectories WITHOUT the original data,
#' falling back to `df` as the fitting data only when the model can't be rebuilt. `FALSE` predicts with
#' [gamlss::predictAll()] on `df`.
#' @param ... additional arguments passed to `sim_grid()` (e.g. `special_term`)
#'
#' @returns dataframe
#'
#' @export
trajectory_diff <- function(gamlssModel,
                            df = NULL,
                            x_var,
                            factor_var,
                            sim_data_list = NULL,
                            moment=c("mu", "sigma"),
                            factor_var_levels = NULL,
                            datafree = TRUE,
                            ...){
  moment <- match.arg(moment)
  opt_args_list <- list(...)

  # need either the fitting data (to simulate a grid) or a pre-built grid
  if (is.null(df) && is.null(sim_data_list)) {
    stop("Supply either `df` or a pre-built `sim_data_list` (for fully data-free use).")
  }

  # trajectory_diff compares exactly two factor levels
  if (!is.null(df)) {
    stopifnot(length(unique(df[[factor_var]])) == 2)
  } else {
    stopifnot(length(sim_data_list) == 2)
  }

  # resolve the two levels (and their subtraction order). With `df` they come from
  # the data; data-free they come from `factor_var_levels` or the grid's names.
  if (!is.null(factor_var_levels)){
    L1 <- factor_var_levels[[1]]
    L2 <- factor_var_levels[[2]]
  } else if (!is.null(df)) {
    L1 <- as.character(unique(df[[factor_var]])[1])
    L2 <- as.character(unique(df[[factor_var]])[2])
  } else {
    L1 <- names(sim_data_list)[1]
    L2 <- names(sim_data_list)[2]
  }

  # datafree prediction determination
  if (isTRUE(datafree)) {
    if (inherits(gamlssModel, "gamlss") && !.datafree_eligible_gamlss(gamlssModel)) {
      warning("Model can't be predicted from its coefficients alone; using `df` as the fitting data")
      pred_ref <- df
    } else {
      pred_ref <- NULL
    }
  } else {
    pred_ref <- df
  }

  ##get 50th percentiles##
  #simulate dataset(s) if not already supplied
  if (is.null(sim_data_list)) {
    .inform("simulating data")
    sim_args <- opt_args_list[names(opt_args_list) %in% c("special_term")]
    sim_list <- do.call(sim_grid, c(list(df, x_var, factor_var, gamlssModel),
                                    sim_args))
  } else if (!is.null(sim_data_list)) {
    sim_list <- sim_data_list
  }

  if (moment == "mu"){
    #predict centiles
    pred_dfs <- centile_fan_values(gamlssModel = gamlssModel,
                                sim_grid_list = sim_list,
                                x_var = x_var,
                                centiles = c(0.5),
                                fit_data = pred_ref,
                                average_over = FALSE,
                                datafree = datafree)
    val_col_name <- "cent_0.5"
    names(pred_dfs) <- sub("fanCentiles_", "", names(pred_dfs)) #drop prefix
  } else if (moment == "sigma"){
    #predict sigma
    pred_dfs <- sigma_values(gamlssModel = gamlssModel,
                              sim_grid_list = sim_list,
                              x_var = x_var,
                              fit_data = pred_ref,
                              average_over = FALSE,
                              datafree = datafree)
    val_col_name <- "sigma"
    names(pred_dfs) <- sub("sigma_", "", names(pred_dfs)) #drop prefix
  }
  
  diff_col_name <- paste(L1, "minus", L2, sep="_")
  
  ##get differences across x axis##
  diff_df <- bind_rows(pred_dfs, .id = factor_var) %>%
    tidyr::pivot_wider(names_from=factor_var, values_from = c(val_col_name)) %>%
    mutate(!!sym(diff_col_name) := !!sym(L1) - !!sym(L2))
  
  return(diff_df)
}