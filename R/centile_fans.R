################################################

# make_centile_fan() and related wrapper functions

################################################

#' Plot residualized centile fan
#' 
#' Wrapper function to make it easier to plot centile fans in which the
#' effects of nuisance covariates are residualized out.
#' 
#' Calls [make_centile_fan()] but with different args/defaults. Uses covariates specified in
#' `resid_effect` (which takes straightforward variable names) to find and residualize
#' effects from original datapoints and centile curves, as needed.
#' 
#' @param gamlssModel gamlss model object
#' @param df dataframe used to fit the gamlss model
#' @param x_var continuous predictor (e.g. 'age') that will be plotted on the x axis
#' @param color_var (optional) categorical predictor (e.g. 'sex') that will be used to determine the color of
#' points/centile lines. Alternatively, you can average over each level of this variable
#' to return a single set of centile lines (see `average_over`).
#' @param get_peaks logical to indicate whether to add a point at the median centile's peak value
#' @param x_axis optional pre-formatted options for x-axis tick marks, labels, etc. Defaults to 'custom',
#' which is, actually, no specific formatting. NOTE: options "lifespan" and "log_lifespan" assume that 
#' age is formatted in days post-birth. if age is formatted in days post-conception 
#' (i.e. age post-birth + 280 days), use options ending in "_fetal".
#' @param desiredCentiles list of percentiles as values between 0 and 1 that will be
#' calculated and returned. Defaults to c(0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99),
#' which returns the 1st percentile, 5th percentile, 10th percentile, etc.
#' @param average_over logical indicating whether to average predicted centiles across each level of `color_var`.
#' Defaults to `FALSE`, which will plot a different colored centile fan for each level of `color_var`.
#' @param sim_data_list optional argument that takes the output of `sim_data()`. Can be useful when you're plotting
#' many models fit on the same dataframe 
#' @param show_points logical indicating whether to plot data points below centile fans. Defaults to `TRUE`
#' @param label_centiles label the percentile corresponding to each centile line(`label`), map thickness in legend(`legend`), or neither(`none`). 
#' Defaults to `label`.
#' @param resid_effect name(s) of the predictor variable(s) whose estimated effects are removed from the points
#' (held at their mean/mode, see [remove_effects()])
#' 
#' @returns ggplot object
#' 
#' @inheritParams make_centile_fan
#' @export
centile_fan_resid <- function(gamlssModel, df, x_var, 
                                   color_var=NULL,
                                   get_peaks=FALSE,
                                   x_axis = c("custom",
                                              "lifespan", "log_lifespan", 
                                              "lifespan_fetal", "log_lifespan_fetal"),
                                   desiredCentiles = c(0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99),
                                   average_over = FALSE,
                                   sim_grid_list = NULL,
                                   show_points = TRUE,
                                   label_centiles = c("label", "legend", "none"),
                                   resid_effect,
                                   title = NULL,
                             ...){
  if (is.null(title)) title <- paste(deparse(substitute(gamlssModel)), collapse = "")
  label_centiles <- match.arg(label_centiles)

  #remove_effects() works on columns, so resid_effect must name model predictors
  bad <- setdiff(resid_effect, list_predictors(gamlssModel))
  if (length(bad))
    stop("`resid_effect` must name predictors of the model; not found: ",
         paste(bad, collapse = ", "), call. = FALSE)

  plot <- make_centile_fan(gamlssModel, df, x_var, 
                           color_var = color_var,
                           get_peaks = get_peaks,
                           x_axis = x_axis,
                           desiredCentiles = desiredCentiles,
                           average_over = average_over,
                           sim_grid_list = sim_grid_list,
                           show_points = show_points,
                           label_centiles = label_centiles,
                           remove_point_effect = if (show_points) resid_effect,
                           title = title,
                           ...)
  return(plot)
}

#' Plot minimalist centile fan
#' 
#' Wrapper function for [make_centile_fan()] with different defaults.
#' 
#' @returns ggplot object
#' 
#' @inheritParams make_centile_fan
#' @export
centile_fan_minimal <- function(gamlssModel, df, x_var, 
                              color_var=NULL,
                              desiredCentiles = c(0.05, 0.5, 0.95),
                              average_over = FALSE,
                              sim_grid_list = NULL,
                              title = NULL,
                             ...){
  if (is.null(title)) title <- paste(deparse(substitute(gamlssModel)), collapse = "")

  plot <- make_centile_fan(gamlssModel, df, x_var, 
                           color_var = color_var,
                           get_peaks = FALSE,
                           x_axis = "custom",
                           desiredCentiles = desiredCentiles,
                           average_over = average_over,
                           sim_grid_list = sim_grid_list,
                           show_points = FALSE,
                           label_centiles = "none",
                           remove_point_effect = NULL,
                           title = title,
                           ...)
  return(plot)
}

#' Plot brain chart
#' 
#' Plot centiles in the style of Bethlehem, Seidletz & White et al's 2022 Nature paper.
#' 
#' @details
#' Wrapper function for [make_centile_fan()] with different defaults. Assumes age is 
#' log-scaled and in days post-conception (birth + 280).
#' 
#' Bethlehem RAI, Seidlitz J, White SR, et al. Brain charts for the human lifespan.
#' Nature 2022 604:7906. 2022;604(7906):525-533. doi:10.1038/s41586-022-04554-y
#' 
#' @returns ggplot object
#'
#' @examples
#' #simulate a lifespan dataframe
#' n <- 1000
#' df <- data.frame(
#'  Age = sample(-280:36525, n, replace = TRUE),
#'  Sex = sample(c("Male", "Female"), n, replace = TRUE),
#'  Study = factor(sample(c("Study_A", "Study_B", "Study_C"), n, replace = TRUE)))
#'
#' #log-age in days post-conception (birth = 280 days), matching the fetal log x-axis
#' df$logAge <- log(df$Age + 280, base = 10)
#' df$Pheno <- 6 + 4 * (df$logAge - 2.4) - 1.6 * (df$logAge - 3.6)^2 +
#'   ifelse(df$Sex == "Male", 0.6, 0) + rnorm(n, mean = 0, sd = 0.4)
#' df$Pheno <- scales::rescale(df$Pheno, to = c(1, 10))
#'
#' #fit a model on log-age and plot a lifespan-style centile fan
#' pheno_model <- gamlss(formula = Pheno ~ pb(logAge) + Sex + random(Study), sigma.formula= ~ pb(logAge), data = df, family=BCCG)
#' centile_fan_brainchart(pheno_model, df, color_var="Sex")
#'
#' @export
centile_fan_brainchart <- function(gamlssModel, df, x_var ="logAge",
                                color_var="sex",
                                desiredCentiles = c(0.025, 0.5, 0.975),
                                sim_grid_list = NULL,
                                ...){
  pheno <- .response_name(gamlssModel)
  birth <- log(280, base=10)
  eighteen <- log(280+18*365.25, base=10)
  tickMarks <-c()
  for (year in c(0, 1, 2, 18, 35, 80)) {
    tickMarks <- append(tickMarks, log(year * 365.25 + 280, base = 10))
  }
  tickLabels <- c("Birth", "1", "2", "18", "35", "80")

  plot <- make_centile_fan(gamlssModel, df, x_var,
                           color_var = color_var,
                           get_peaks = FALSE,
                           x_axis = "custom",
                           desiredCentiles = desiredCentiles,
                           average_over = FALSE,
                           sim_grid_list = sim_grid_list,
                           show_points = FALSE,
                           label_centiles = "none",
                           remove_point_effect = NULL,
                           ...) +
    theme_classic() +
    labs(title=pheno) +
    theme(axis.title.x=element_blank(), 
          axis.title.y=element_blank(), 
          legend.position = "bottom") +
    scale_x_continuous(breaks = tickMarks, labels = tickLabels) + 
    geom_vline(xintercept=birth, color="lightgray", linetype = "dashed") +
    geom_vline(xintercept=eighteen, color="lightgray", linetype = "dashed")
  return(plot)
}

#' Plot Derivatives
#' 
#' Plot 1st derivative of centile line
#' 
#' Wrapper function for [make_centile_fan()] with different defaults. Defaults
#' to plotting only derivative of median line, but can be updated via `desiredCentiles` arg.
#' 
#' @returns ggplot object
#'
#' @examples
#' iris_model <- gamlss(formula = Sepal.Width ~ Sepal.Length + Species, sigma.formula = ~ Sepal.Length, data=iris, family=BCCG)
#' plot_centile_deriv(iris_model, iris, "Sepal.Length", "Species")
#' 
#' @inheritParams make_centile_fan
#' @export
plot_centile_deriv <- function(gamlssModel, df, x_var, 
                                 color_var,
                                 desiredCentiles = c(0.5),
                                 sim_grid_list = NULL,
                                 title = NULL,
                             ...){
  if (is.null(title)) title <- paste(deparse(substitute(gamlssModel)), collapse = "")
  
  plot <- make_centile_fan(gamlssModel, df, x_var, 
                           color_var = color_var,
                           get_peaks = TRUE,
                           desiredCentiles = desiredCentiles,
                           average_over = FALSE,
                           sim_grid_list = sim_grid_list,
                           show_points = FALSE,
                           label_centiles = "none",
                           remove_point_effect = NULL,
                           color_manual = NULL,
                           get_derivs = TRUE,
                           title = title,
                           ...)
  return(plot)
}


#' Plot Centiles with CIs
#' 
#' Plot centile fan with confidence intervals on 50th centile
#' 
#' @param gamlssModel gamlss model object
#' @param df dataframe used to fit the gamlss model
#' @param x_var continuous predictor (e.g. 'age') that will be plotted on the x axis
#' @param color_var (optional) categorical predictor (e.g. 'sex') that will be used to determine the color of
#' points/centile lines. Alternatively, you can average over each level of this variable
#' to return a single set of centile lines (see `average_over`).
#' @param desiredCentiles list of percentiles as values between 0 and 1 that will be
#' calculated and returned. Defaults to c(0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99),
#' which returns the 1st percentile, 5th percentile, 10th percentile, etc.
#' @param interval size of confidence interval to calculate. Defaults to 0.95, or 95%
#' @param B number of samples/models to bootstrap. Defaults to 100. if `type = "LOSO"`, B will be updated to 
#' the number of unique values of `group_var`
#' @param sim_data_list (optional) output of `sim_data()`
#' @param type which type of bootstrapping to perform. `resample` performs traditional bootstrapping (resample with replacement)
#' across all groups; alternatively, it may be combined with `stratify=TRUE` and `group_var` args below to bootstrap
#' while maintaining each group's (e.g study's) n. `bayes` keeps the original dataframe but randomizes each observation's
#' weight. `LOSO` drops an entire subset from the sample (indicated by `group_var`) with each bootstrap.
#' @param stratify logical. with `type=resample` will bootstrap within each level of `group_var`. 
#' @param boot_group_var categorical/factor variable that resampling will be stratified within (when `type=resample`) 
#' or that one level will be dropped from in each bootstraped sample (when `type=LOSO`). Can also be a list, allowing
#' stratification within multiple groups e.g. `group_var=c(sex, study)`
#' @param special_term optional, passed to gamlssTools::sim_data()
#' @param boot_list (optional) output of gamlssTools::bootstrap_gamlss(). Bootstrap models that did not converge
#' are skipped, with a warning giving how many; it is an error if none converged. Dropping them can
#' bias the interval slightly, since the resamples that fail to converge tend to be unusual ones.
#' @param average_over logical indicating whether to average predicted centiles across each level of `color_var`.
#' Defaults to `FALSE`, which will plot a different colored centile fan for each level of `color_var`.
#' @param datafree logical. `TRUE` (default) rebuilds `gamlssModel` and the bootstrap models from their stored
#' coefficients. `FALSE` predicts the centile line with [gamlss::predictAll()] on `df` and each bootstrap model
#' on its own bootstrap sample.
#' 
#' @returns ggplot object
#'
#' @examples
#' iris_model <- gamlss(formula = Sepal.Width ~ Sepal.Length + Species, sigma.formula = ~ Sepal.Length, data=iris, family=BCCG)
#' plot_centile_cis(iris_model, iris, "Sepal.Length", "Species", stratify=TRUE, boot_group_var="Species")
#' 
#' @param ci_type `"pointwise"` (default) or `"simultaneous"` CIs, passed to [gamlss_ci()].
#' @inheritParams make_centile_fan
#' @export
plot_centile_cis <- function(gamlssModel, df, x_var, 
                             color_var,
                             desiredCentiles = c(0.5),
                             interval = .95,
                             B = 100,
                             sim_data_list = NULL,
                             type = c("resample", "bayes", "LOSO"), 
                             stratify = FALSE,
                             boot_group_var = NULL,
                             special_term = NULL,
                             boot_list = NULL,
                             average_over = FALSE,
                             ci_type = c("pointwise", "simultaneous"),
                             datafree = TRUE,
                             title = NULL,
                             ...){
  if (is.null(title)) title <- paste(deparse(substitute(gamlssModel)), collapse = "")
  ci_type <- match.arg(ci_type)
  opt_args_list <- list(...)
    #bootstrap models
  if (is.null(boot_list)){
    .inform(paste("fitting", B, "bootstrap models"))
    boot_list <- bootstrap_gamlss(gamlssModel, df, B, type, stratify, boot_group_var)
  }
    #if no sim_data_list, get that once now to pass to both gamlss_ci() and make_centile_fan()
    if (is.null(sim_data_list)){
      .inform("simulating data")
      sim_args <- opt_args_list[names(opt_args_list) %in% c("special_term")] 
      sim_data_list <- sim_grid(df, x_var, color_var, gamlssModel, special_term)
    }
    
    #get CIs
    .inform(paste("calculating", interval, "CIs"))
    ci_list <- gamlss_ci(boot_list, 
                         x_var, 
                         color_var, 
                         special_term, 
                         moment = "mu", 
                         interval, 
                         ci_type = ci_type,
                         sim_data_list = sim_data_list,
                         average_over = average_over,
                         datafree = datafree)
    names(ci_list) <- sub("fanCentiles_", "", names(ci_list)) #drop prefix
    ci_df <- bind_rows(ci_list, .id = color_var)
  
  plot <- make_centile_fan(gamlssModel, df, x_var, 
                           color_var = color_var,
                           get_peaks = TRUE,
                           desiredCentiles = desiredCentiles,
                           average_over = average_over,
                           sim_data_list = sim_data_list,
                           show_points = FALSE,
                           label_centiles = "none",
                           remove_point_effect = NULL,
                           color_manual = NULL,
                           datafree = datafree,
                           title = title,
                           ...)
  
  plot_full <- plot +
    geom_ribbon(aes(ymin=ci_df$lower, ymax=ci_df$upper, x=ci_df[[x_var]], fill=ci_df[[color_var]]), alpha=0.4)
  return(plot_full)
}

#' Overlay the centile fans of two models
#' 
#' Draw the centile fans of two gamlss models on one set of axes. 
#' 
#' @details
#' Wrapper for [make_centile_fan()], called once per model. The first model's call
#' builds the plot and the second model contributes only its centile lines (plus its peak
#' points, when `get_peaks = TRUE`) on top. Since models are distinguished by color,
#' `facet_var` (passed to `make_centile_fan()`'s `color_var`) is used for faceting instead. 
#' By default, both models are treated as being fit on the same dataframe (`df`, `sim_grid_list`),
#' but any two models with the same `x_var` and dependent variable can be used.
#' 
#' Points, when drawn, are from `df` only.
#' 
#' @param gamlssModel1,gamlssModel2 the two fitted gamlss models to overlay
#' @param df dataframe used to fit `gamlssModel1`. Data points, when shown, are drawn from
#' this dataframe only.
#' @param x_var continuous predictor (e.g. 'age') that will be plotted on the x axis
#' @param facet_var (optional) categorical predictor (e.g. 'sex') that the plot is FACETED
#' by, one panel per level. See `average_over`.
#' @param df2 (optional) dataframe used to fit `gamlssModel2`. Defaults to `df`.
#' @param model_names length-2 character vector naming the two models in the legend and
#' title. Defaults to the names of the objects passed as `gamlssModel1` and `gamlssModel2`.
#' @param model_colors length-2 vector of colors, one per model. Defaults to
#' `c("blue", "red")`.
#' @param alpha opacity of the centile lines, so that both models stay visible where they
#' overlap. Defaults to 0.6.
#' @param model_legend_title title of the legend distinguishing the two models. Defaults to
#' "Model".
#' @param facet_scales passed to [ggplot2::facet_wrap()] as `scales`. Defaults to "fixed",
#' which keeps the panels comparable.
#' @param get_peaks logical to indicate whether to add a point at each model's median centile
#' peak (a diamond for `gamlssModel1`, a triangle for `gamlssModel2`). Defaults to `FALSE`.
#' @param desiredCentiles list of percentiles as values between 0 and 1 that will be
#' calculated and returned for both models. Defaults to c(0.05, 0.5, 0.95), since overlaid
#' fans get unreadable quickly.
#' @param average_over logical indicating whether to average each model's predicted centiles
#' across the levels of `facet_var`. Defaults to `FALSE`.
#' @param show_points logical indicating whether to plot `df`'s data points. Defaults to `FALSE`.
#' @param point_color color of the data points. Defaults to "grey30".
#' @param label_centiles label the percentile corresponding to each centile line(`label`),
#' map thickness in legend(`legend`), or neither(`none`). Labels are drawn once, off the
#' first model's fan. Defaults to `legend`.
#' @param ... (optional) any additional arguments, passed to both [make_centile_fan()] calls
#' @param sim_grid_list,sim_grid_list2 (optional) output of [sim_grid()] for each model. Must
#' be named in full. Only share one grid between the two models if they were fit on the
#' same predictors.
#' 
#' @returns ggplot object
#' 
#' @seealso [make_centile_fan()], [compare_scores()] to quantify the difference the plot shows
#' 
#' @examples
#' iris_model <- gamlss(formula = Sepal.Width ~ Sepal.Length + Species, sigma.formula = ~ Sepal.Length, data=iris, family=BCCG)
#' iris_model2 <- gamlss(formula = Sepal.Width ~ pb(Sepal.Length) + Species, sigma.formula = ~ Sepal.Length, data=iris, family=BCCG)
#' 
#' #one panel per species, both models overlaid in each
#' compare_centile_fans(iris_model, iris_model2, iris, "Sepal.Length", "Species")
#' 
#' #average over species instead: one panel, one fan per model
#' compare_centile_fans(iris_model, iris_model2, iris, "Sepal.Length", "Species",
#'                      average_over=TRUE, model_names=c("linear", "spline"))
#' 
#' #show points
#' compare_centile_fans(iris_model, iris_model2, iris, "Sepal.Length", "Species",
#'                      model_names=c("linear", "spline"),
#'                      show_points=TRUE,
#'                      get_peaks=TRUE,
#'                      model_colors=c("green", "orange")) +
#'                      theme_bw()                     
#' 
#' @export
compare_centile_fans <- function(gamlssModel1, gamlssModel2, df, x_var,
                                 facet_var = NULL,
                                 df2 = NULL,
                                 model_names = NULL,
                                 model_colors = c("blue", "red"),
                                 alpha = 0.6,
                                 model_legend_title = "Model",
                                 facet_scales = c("fixed", "free", "free_x", "free_y"),
                                 get_peaks = FALSE,
                                 desiredCentiles = c(0.05, 0.5, 0.95),
                                 average_over = FALSE,
                                 show_points = FALSE,
                                 point_color = "grey30",
                                 label_centiles = c("legend", "none", "label"),
                                 ...,
                                 sim_grid_list = NULL,
                                 sim_grid_list2 = NULL){
  
  #name the models after the objects passed in, unless told otherwise
  if (is.null(model_names)){
    model_names <- c(paste(deparse(substitute(gamlssModel1)), collapse = ""),
                     paste(deparse(substitute(gamlssModel2)), collapse = ""))
  }
  stopifnot(length(model_names) == 2, length(model_colors) == 2)
  model_names <- as.character(model_names)
  #a legend needs two distinct keys, and the same model can legitimately be passed twice
  if (model_names[1] == model_names[2]){
    model_names <- paste0(model_names, c(" (1)", " (2)"))
  }
  
  label_centiles <- match.arg(label_centiles)
  facet_scales <- match.arg(facet_scales)
  if (is.null(df2)) df2 <- df
  if (is.null(sim_grid_list2) && !is.null(sim_grid_list)) sim_grid_list2 <- sim_grid_list

  #these reach make_centile_fan by a per-model name instead; passing the make_centile_fan
  #name through `...` would hand each call the same argument twice
  clash <- intersect(names(list(...)),
                     c("sim_data_list", "color_manual", "point_color_manual"))
  if (length(clash) > 0){
    stop("`", clash[1], "` is set per model here: use ",
         if (clash[1] %in% c("color_manual", "point_color_manual")) "`model_colors` and `point_color`"
         else "`sim_grid_list` and `sim_grid_list2`", call. = FALSE)
  }

  base_plot <- make_centile_fan(gamlssModel1, df, x_var,
                                color_var = facet_var,
                                get_peaks = get_peaks,
                                desiredCentiles = desiredCentiles,
                                average_over = average_over,
                                show_points = show_points,
                                label_centiles = label_centiles,
                                sim_grid_list = sim_grid_list,
                                ...)
  
  overlay_plot <- make_centile_fan(gamlssModel2, df2, x_var,
                                   color_var = facet_var,
                                   get_peaks = get_peaks,
                                   desiredCentiles = desiredCentiles,
                                   average_over = average_over,
                                   show_points = FALSE,
                                   label_centiles = "none",
                                   sim_grid_list = sim_grid_list2,
                                   ...)
  
  #make_centile_fan spends color on color_var (or on its own "navy" default). Drop those
  #mappings so color is free to carry the model, and pin each layer to a fixed color: a
  #mapped color would need a second discrete scale on the same aesthetic.
  #layers are ggproto environments, so assigning into one changes it in place
  #(and in the plot make_centile_fan() returned). Change a copy instead.
  copy_layer <- function(l) {
    l2 <- list2env(as.list.environment(l, all.names = TRUE), parent = parent.env(l))
    attributes(l2) <- attributes(l)
    l2
  }
  pin_color <- function(l, col, layer_alpha = NULL){
    l <- copy_layer(l)
    l$mapping$colour <- NULL
    l$mapping$fill <- NULL
    l$aes_params$colour <- col
    l$aes_params$fill <- col
    l$aes_params$linetype <- "solid"
    if (!is.null(layer_alpha)) l$aes_params$alpha <- layer_alpha
    l
  }
  
  #peaks are the only points make_centile_fan draws with a fixed shape (18), which is how
  #they are told apart from the data points here
  is_peak <- function(l) inherits(l$geom, "GeomPoint") && !is.null(l$aes_params$shape)
  
  overlay_layers <- Filter(function(l){
    inherits(l$geom, "GeomLine") || inherits(l$geom, "GeomPoint")
  }, overlay_plot$layers)
  
  if (length(overlay_layers) == 0){
    stop("no centile layers found for `gamlssModel2`", call. = FALSE)
  }
  
  overlay_layers <- lapply(overlay_layers, function(l){
    if (inherits(l$geom, "GeomLine")){
      pin_color(l, model_colors[[2]], alpha)
    } else {
      #peaks: triangle for model 2, make_centile_fan's diamond for model 1
      l2 <- pin_color(l, model_colors[[2]])
      l2$aes_params$shape <- 17   #l2 is a copy: safe to set
      l2
    }
  })
  
  base_plot$layers <- lapply(base_plot$layers, function(l){
    if (inherits(l$geom, "GeomLine")){
      pin_color(l, model_colors[[1]], alpha)
    } else if (is_peak(l)){
      pin_color(l, model_colors[[1]])
    } else if (inherits(l$geom, "GeomPoint")){
      #the raw data, shown once and belonging to neither model
      pin_color(l, point_color)
    } else {
      l
    }
  })
  
  #an all-NA layer that draws nothing, purely so the fixed colors above get a legend
  legend_df <- data.frame(x = c(NA_real_, NA_real_),
                          y = c(NA_real_, NA_real_),
                          model = factor(model_names, levels = model_names))
  
  final_plot_obj <- base_plot +
    overlay_layers +
    geom_line(data = legend_df,
              mapping = aes(x = x, y = y, colour = model),
              inherit.aes = FALSE, na.rm = TRUE) +
    labs(title = paste(model_names, collapse = " vs. "))

  #make_centile_fan adds scale_color_identity() on the single-fan path, which has no
  #layers left to act on once the mappings above are dropped; replacing it is intended
  final_plot_obj <- suppressMessages(
    final_plot_obj +
      scale_color_manual(values = stats::setNames(model_colors, model_names),
                         name = model_legend_title) +
      guides(color = guide_legend(override.aes = list(alpha = 1, linewidth = 1.2))))

  #the percentile keys otherwise inherit the first model's color, reading as though line
  #thickness belonged to that model. Only touch the guide when that legend is actually
  #drawn: a plot-level guides() overrides the scale's own guide = "none" and would bring
  #the legend back for the other `label_centiles` options.
  if (label_centiles == "legend"){
    final_plot_obj <- final_plot_obj +
      guides(linewidth = guide_legend(override.aes = list(colour = "black")))
  }

  #with color spent on the model, facet_var is shown as panels instead
  if (!is.null(facet_var) && !isTRUE(average_over)){
    final_plot_obj <- final_plot_obj +
      facet_wrap(vars(!!sym(facet_var)), scales = facet_scales)
  }

  return(final_plot_obj)
}

#' Plot centile fan using ggplot
#' 
#' `make_centile_fan` takes a gamlss model and creates a basic centile fan for it in ggplot
#' 
#' @details
#' The resulting ggplot object can be further modified as needed (see example). There are several built-in formatting
#' options for the x-axis that can be accessed using the `x_axis` argument. Alternatively, the default value of 'custom'
#' will allow you to further adjust the formatting of the resulting ggplot object yourself, as usual. Can also be used
#' to plot 1st derivative of centile lines using `get_derivs` argument. You can save 
#' time when plotting the same model with multiple aes() values or multiple models fit on the same data/predictors
#' by first running [sim_grid()] and supplying the output to arg `sim_grid_list`.
#' 
#' There are multiple ways to "residualize" certain effects from your visualization. If you want to remove estimated effects
#' from the datapoints themselves, you can use `remove_point_effect` (set effects to their population mean/mode) or 
#' `zero_effect` (set numeric effects to 0). To zero a numeric term's contribution to the centile line(s) itself, 
#' use `special_term` instead (e.g. `special_term = "eTIV = 0"`). These last two should be used with caution, as 0 is often 
#' outside the range of the data the model was trained on an thus estimates can be unstable. 
#' 
#' @param gamlssModel gamlss model object
#' @param df dataframe used to fit the gamlss model
#' @param x_var continuous predictor (e.g. 'age') that will be plotted on the x axis
#' @param color_var (optional) categorical predictor (e.g. 'sex') that will be used to determine the color of
#' points/centile lines. Alternatively, you can average over each level of this variable
#' to return a single set of centile lines (see `average_over`).
#' @param get_peaks logical to indicate whether to add a point at the median centile's peak value
#' @param desiredCentiles list of percentiles as values between 0 and 1 that will be
#' calculated and returned. Defaults to c(0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99),
#' which returns the 1st percentile, 5th percentile, 10th percentile, etc.
#' @param average_over logical indicating whether to average predicted centiles across each level of `color_var`.
#' Defaults to `FALSE`, which will plot a different colored centile fan for each level of `color_var`.
#' @param show_points logical indicating whether to plot data points below centile fans. Defaults to `TRUE`
#' @param remove_point_effect list of term(s) whose effects are to be residualized (set to mean/mode) from points 
#' for visualization
#' @param zero_effect list of numeric term(s) whose effects will be zeroed (set to 0) from points for visualization 
#' (via `remove_effects()`).
#' @param datafree logical controlling how the centile lines and residualized points are predicted. `TRUE`
#' (default) rebuilds the model from its stored coefficients, falling back to `df` as the fitting data only
#' when it can't be rebuilt. `FALSE` predicts with [gamlss::predictAll()] on `df`.
#' @param sim_grid_list (optional) output of [sim_grid()]
#' @param get_derivs plot 1st derivative of centile lines instead of the centile lines themselves
#' @param x_axis optional pre-formatted options for x-axis tick marks, labels, etc. Defaults to 'custom',
#' which is, actually, no specific formatting. NOTE: options "lifespan" and "log_lifespan" assume that
#' age is formatted in days post-birth. if age is formatted in days post-conception
#' (i.e. age post-birth + 280 days), use options ending in "_fetal".
#' @param label_centiles label the percentile corresponding to each centile line(`label`), map thickness in legend(`legend`), 
#' or neither(`none`). Defaults to `label`.
#' @param color_manual (optional) arg to specify color for centile lines ONLY. Will override `color_var`.
#' Takes hex color codes or color names (e.g. "red")
#' @param point_color_manual (optional) arg to specify color for points ONLY. Will override `color_var`.
#' Takes hex color codes or color names (e.g. "red")
#' @param color_name (optional) passed to `scale_discrete_manual()` to re-title legend.
#' Requires `color_manual` or `point_color_manual`
#' @param color_labels (optional) vector passed to `scale_discrete_manual()` to re-label levels of `color_var`.
#' Requires `color_manual` or `point_color_manual`
#' @param y_scale function to be applied to rescale dependent variable (y axis)
#' @param title plot title. Defaults to the name of the model object passed in.
#' @param x_scale function to be applied to rescale variable on x axis
#' @param ... (optional) any additional arguments
#' 
#' @returns ggplot object
#' 
#' @examples
#' iris_model <- gamlss(formula = Sepal.Width ~ Sepal.Length + Species, sigma.formula = ~ Sepal.Length, data=iris, family=BCCG)
#' iris_fan_plot <- make_centile_fan(iris_model, iris, "Sepal.Length", "Species")
#' 
#' #print as-is
#' print(iris_fan_plot)
#' 
#' #or make the axes and legends prettier
#' iris_fan_plot + 
#'  labs(title="Normative Sepal Width by Length",
#'  x ="Sepal Length", y = "Sepal Width",
#'  color = "Species", fill="Species")
#'  
#' #add facets
#' iris_fan_plot + facet_wrap(~Species)
#'#################################
#' #conditioning time 2 model on time 1 -> residualize point effects
#' iris$Sepal.Width_t2 <- iris$Sepal.Width  + rnorm(nrow(iris), mean = 0.1, sd = 0.05)
#' iris_model_long <- gamlss(formula = Sepal.Width_t2 ~ Sepal.Width + Sepal.Length + re(random=~1|Species), 
#' sigma.formula = ~ Sepal.Length, data=iris, family=BCCG)
#' 
#' #Looks bad:
#' make_centile_fan(iris_model_long, iris, "Sepal.Length", "Species", desiredCentiles=c(0.05, .5, 0.95), datafree=FALSE)
#' 
#' #Looks good:
#' make_centile_fan(iris_model_long, iris, "Sepal.Length", "Species", remove_point_effect = "Sepal.Width", desiredCentiles=c(0.05, .5, 0.95), datafree=FALSE)
#' 
#' #################################
#' #simulate a lifespan dataframe to use x_axis options
#' df <- data.frame(
#'  Age = sample(0:36525, 10000, replace = TRUE),
#'  Sex = sample(c("Male", "Female"), 10000, replace = TRUE),
#'  Study = factor(sample(c("Study_A", "Study_B", "Study_C"), 10000, replace = TRUE)))
#'
#' df$Pheno <- ((df$Age)/365)^3 + rnorm(10000, mean = 0, sd = 100000) 
#' df$Pheno <- scales::rescale(df$Pheno, to = c(1, 10)) +
#'   ifelse(df$Sex == "Male", 0.6, 0)
#'
#' #fit gamlss model on raw age
#' pheno_model <- gamlss(formula = Pheno ~ pb(Age) + Sex + random(Study), sigma.formula= ~ pb(Age), data = df, family=BCCG)
#'
#' make_centile_fan(pheno_model, df, "Age", "Sex", x_axis="lifespan")
#'
#' #average over each sex and choose color
#' make_centile_fan(pheno_model, df, "Age", "Sex", average_over=TRUE, x_axis="lifespan", color_manual="#4B644BFF")
#' 
#' @importFrom tidyr gather
#' 
#' @export
make_centile_fan <- function(gamlssModel, df, x_var, 
                             color_var=NULL,
                             get_peaks=TRUE,
                             desiredCentiles = c(0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99),
                             average_over = FALSE,
                             show_points = TRUE,
                             remove_point_effect = NULL,
                             zero_effect = NULL,
                             datafree = TRUE,
                             sim_grid_list = NULL,
                             get_derivs = FALSE,
                             x_axis = c("custom",
                                        "lifespan", "log_lifespan", 
                                        "lifespan_fetal", "log_lifespan_fetal"),
                             label_centiles = c("label", "legend", "none"),
                             color_manual = NULL,
                             point_color_manual = NULL,
                             color_name = waiver(),
                             color_labels = waiver(),
                             y_scale = NULL,
                             x_scale = NULL,
                             title = NULL,
                             ...){
  if (is.null(title)) title <- paste(deparse(substitute(gamlssModel)), collapse = "")
  
  #handle args
  opt_args_list <- list(...)
  if ("remove_cent_effect" %in% names(opt_args_list)) {
    warning("The 'remove_cent_effect' argument is deprecated, ignoring.", call. = FALSE)
  }
  # --- backwards compatibility for renamed argument ---
  if ("sim_data_list" %in% names(opt_args_list)) {
    warning("`sim_data_list` is deprecated; use `sim_grid_list` instead.", call. = FALSE)
    if (is.null(sim_grid_list)) sim_grid_list <- opt_args_list$sim_data_list
  }
  pheno <- .response_name(gamlssModel)
  x_axis <- match.arg(x_axis)
  label_centiles <- match.arg(label_centiles)
  #reorder centiles from largest to smallest
  desiredCentiles_reord <- sort(desiredCentiles, decreasing = TRUE)

  #check that var names are input correctly
  stopifnot(is.character(x_var))

  # check datafree prediction
  if (isTRUE(datafree)) {
    if (.datafree_eligible_gamlss(gamlssModel)){
      pred_ref <- NULL
    } else{
      warning("Model can't be predicted from its coefficients alone; using `df` ",
              "as the fitting data")
      pred_ref <- df
    }
  } else {
    pred_ref <- df
  }
  
  #simulate dataset(s) if not already supplied
  if (is.null(sim_grid_list)) {
    .inform("simulating data")
    sim_args <- opt_args_list[names(opt_args_list) %in% c("special_term")] 
    sim_list <- do.call(sim_grid, c(list(df, x_var, color_var, gamlssModel),
                                    sim_args))
  } else if (!is.null(sim_grid_list)) {
    sim_list <- sim_grid_list
  }
  
  #predict centiles
  pred_args <- opt_args_list[names(opt_args_list) %in% c("special_term")]
  centile_dfs <- centile_fan_values(gamlssModel = gamlssModel,
                               sim_grid_list = sim_list,
                               x_var = x_var,
                               centiles = desiredCentiles_reord,
                               fit_data = pred_ref,
                               average_over = average_over,
                               datafree = datafree)
  
  names(centile_dfs) <- sub("fanCentiles_", "", names(centile_dfs)) #drop prefix
  
  #get derivatives as needed
  if (get_derivs == TRUE){
    .inform("taking derivatives")
    line_dfs <- lapply(centile_dfs, get_derivatives, x_var = x_var)
  } else {
    #rename centile dfs
    line_dfs <- centile_dfs
  }
  
  if (!is.null(color_var)){
    #merge across levels of color_var
    merged_centile_df <- bind_rows(line_dfs, .id = color_var)
    # Ensure color_var matches original data type
    if (is.factor(df[[color_var]])) {
      merged_centile_df[[color_var]] <- factor(merged_centile_df[[color_var]], 
                                             levels = levels(df[[color_var]]))
    }
  } else {
    merged_centile_df <- line_dfs[[1]]
    #change average_over to TRUE to easily skip color selection
    average_over <- TRUE
  }
    #now make long so centile lines connect
    if (!is.null(color_var)) {
      long_centile_df <- merged_centile_df %>%
        tidyr::gather(id.vars, values, !any_of(c(color_var, x_var)))
    } else {
      long_centile_df <- merged_centile_df %>%
        tidyr::gather(id.vars, values, !any_of(c(x_var)))
    }
    
  # subfunction to define thickness of each centile line, with the 50th being thickest
  map_thickness <- function(x){
    if (x == 0.5){
      return(1.75)
    } else if (x < 0.1 || x > 0.9){
      return (0.25)
    } else if (x < 0.25 || x > 0.75){
      return (0.5)
    } else {
      return(1)
    }
  }
  
  centile_linewidth <- sapply(desiredCentiles_reord, map_thickness)
  names(centile_linewidth) <- unique(long_centile_df$id.vars)
  
  #remove effects from points if necessary
  if (show_points == TRUE && (!is.null(remove_point_effect) | !is.null(zero_effect))) {
    .inform(paste("Residualizing", remove_point_effect, "from data points"))
    point_df <- remove_effects(gamlssModel, data=df, fit_data=pred_ref, rm_terms=remove_point_effect,
                               zero_terms = zero_effect, datafree = datafree)
    .inform("success")
  } else {
    point_df <- df
  }
  
  #convert color_var to factor as needed
  if (!is.null(color_var) && is.numeric(df[[color_var]])){
    point_df[[color_var]] <- as.factor(point_df[[color_var]])
  } 

  #scale y if necessary
  if (!is.null(y_scale) & is.function(y_scale)){
    .inform("scaling y")
    point_df[[pheno]] <- unlist(lapply(point_df[[pheno]], y_scale))
    long_centile_df$values <- unlist(lapply(long_centile_df$values, y_scale))
  }
  
  #scale x if necessary
  if (!is.null(x_scale) & is.function(x_scale)){
    .inform("scaling x")
    point_df[[x_var]] <- unlist(lapply(point_df[[x_var]], x_scale))
    long_centile_df[[x_var]] <- unlist(lapply(long_centile_df[[x_var]], x_scale))
  }
  
  #def base gg object (w/ or w/o points)
  if (average_over == FALSE){
    .inform("plotting centile fans...")
    if (show_points == TRUE & is.null(point_color_manual) & is.null(color_var)){
      #showing points without color_var or manually-specified color
      base_plot_obj <- ggplot() +
        geom_point(data = point_df,
                   mapping = aes(y = !!sym(pheno), x = !!sym(x_var)), 
                   alpha=0.3)
    
    } else if (show_points == TRUE){
      base_plot_obj <- ggplot() +
        geom_point(data = point_df,
                   mapping = aes(y = !!sym(pheno), x = !!sym(x_var), 
                       color = !!sym(color_var), 
                       fill = !!sym(color_var)), alpha=0.3)
      
      #second level of logic to control color scale
      if (!is.null(point_color_manual)){
        base_plot_obj <- base_plot_obj +
          scale_discrete_manual(
            aesthetics = c("fill", "color"),
            values = point_color_manual,
            name = color_name,
            labels = color_labels
          ) + 
          ggnewscale::new_scale_fill() +
          ggnewscale::new_scale_color()
      }

    } else if (show_points==FALSE) {
      base_plot_obj <- ggplot()
    }
    
    #now add centile fans
    if (!is.null(color_var)) {
      base_plot_obj <- base_plot_obj +
        geom_line(data = long_centile_df,
                mapping = aes(x = !!sym(x_var), y = values,
                group = interaction(id.vars, !!sym(color_var)),
                color = !!sym(color_var),
                linewidth = id.vars))
      
      #second layer of logic to manually specify color
      if (!is.null(color_manual)){
        base_plot_obj <- base_plot_obj +
          scale_discrete_manual(
            aesthetics = c("fill", "color"),
            values = color_manual,
            name = color_name,
            labels = color_labels
          )
      }
      
    } else if (is.null(color_var)){
      # Fallback when color_var is NULL but average_over is FALSE (shouldn't happen, but handle it)
      base_plot_obj <- base_plot_obj +
        geom_line(data = long_centile_df,
                  mapping = aes(x = !!sym(x_var), y = values,
                      group = id.vars,
                      linewidth = id.vars),
                      color = if(!is.null(color_manual)) color_manual else "black")
    }
    
  } else if (average_over == TRUE){
    .inform("plotting one centile fan...")
    if (show_points == TRUE){
      base_plot_obj <- ggplot() +
        geom_point(aes(y = point_df[[pheno]], x = point_df[[x_var]], color = if(!is.null(point_color_manual)) point_color_manual 
                       else "navy"), alpha=0.3)
    } else if (show_points==FALSE) {
      base_plot_obj <- ggplot()
    }
  
    #now add centile fans
    base_plot_obj <- base_plot_obj +
      geom_line(aes(x = long_centile_df[[x_var]], y = long_centile_df$values,
                    group = long_centile_df$id.vars,
                    linewidth = long_centile_df$id.vars,
                    color=if(!is.null(color_manual)) color_manual else "navy")) + 
      scale_color_identity()
    
  } else {
    stop(paste0("Do you want to average over values of ", color_var, "?"))
  }
  
  #linewidths
  if(label_centiles == "legend"){
    base_plot_obj <- base_plot_obj +
      scale_linewidth_manual(values = centile_linewidth,
                             breaks = names(centile_linewidth),
                             guide = "legend",
                             name = "Percentile",
                             label = scales::percent(as.numeric(gsub("cent_|deriv_", 
                                                                   "", 
                                                                   unique(long_centile_df$id.vars)))))
  } else {
    base_plot_obj <- base_plot_obj +
      scale_linewidth_manual(values = centile_linewidth,
                             guide = "none")
  }
  
  #label centile curves as needed
  if (label_centiles == "label"){
    #find farthest point on x axis for each centile
    x_var_s <- sym(x_var)

    if (!is.null(color_var)){
      data_end <- long_centile_df %>%
        dplyr::group_by(!!sym(color_var), id.vars) %>%
        dplyr::filter(!!x_var_s == max(!!x_var_s, na.rm=TRUE)) %>%
        ungroup() %>%
        mutate(id.vars = as.numeric(gsub("cent_|deriv_", "", id.vars))) #make centile labels prettier
    } else {
      data_end <- long_centile_df %>%
        dplyr::group_by(id.vars) %>%
        dplyr::filter(!!x_var_s == max(!!x_var_s, na.rm=TRUE)) %>%
        ungroup() %>%
        mutate(id.vars = as.numeric(gsub("cent_|deriv_", "", id.vars))) #make centile labels prettier
    }

    base_plot_obj <- base_plot_obj +
      ggrepel::geom_text_repel(aes(x=.data[[x_var_s]], 
                                   y=values, 
                                   label=scales::percent(id.vars)),
                               data = data_end,
                               nudge_x=(data_end[[x_var_s]]*.05), 
                               box.padding=0.15,
                               size=3)
  }
  
  #add peak points as needed
  if (get_peaks == TRUE){
    peak_dfs <- lapply(line_dfs, age_at_peak, x_var = x_var)
    
    if (!is.null(color_var) & average_over==FALSE){
      merged_peak_df <- bind_rows(peak_dfs, .id = color_var)
    } else {
      merged_peak_df <- peak_dfs[[1]]
    }
    
    if (!is.null(y_scale)){
      merged_peak_df$y <- unlist(lapply(merged_peak_df$y, y_scale))
    }
    
    if (!is.null(x_scale)){
      merged_peak_df[[x_var]] <- unlist(lapply(merged_peak_df[[x_var]], x_scale))
    }
    
    if (!is.null(color_var) & average_over==FALSE){
      base_plot_obj <- base_plot_obj +
        geom_point(aes(x=.data[[x_var]], 
                       y=y,
                       fill=.data[[color_var]],
                       color=.data[[color_var]]),
                   data=merged_peak_df,
                   size=5,
                   shape=18)
    } else {
      base_plot_obj <- base_plot_obj +
        geom_point(aes(x=.data[[x_var]], 
                       y=y),
                   data=merged_peak_df,
                   size=5,
                   shape=18,
                   color=if(!is.null(color_manual)) color_manual else "navy")
    }
  }

  #format x-axis (pad the right only when centile labels are drawn there)
  axis_obj <- format_x_axis(x_axis, point_df[[x_var]],
                            pad_right = (label_centiles == "label"))
  
  final_plot_obj <- base_plot_obj +
    axis_obj +
    labs(title = title) +
    ylab(pheno)

  #the averaged branch builds its aes from vectors (point_df[[x_var]]), so ggplot derives
  #that expression as the x label. format_x_axis() names the axis itself for its preset
  #options, but returns NULL for "custom", so only patch the label when it did not.
  if (is.null(axis_obj)) final_plot_obj <- final_plot_obj + xlab(x_var)

  warnings()
  
  return(final_plot_obj)
  
}
