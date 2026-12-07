ValidateEpisodes <- function (df) {
  if (anyNA(df)) {
    stop("Episode times and states must not contain NAs.", call. = FALSE)
  }
  if (!is.numeric(df$t_in) || !is.numeric(df$t_out) ||
      any(!is.finite(df$t_in)) || any(!is.finite(df$t_out))) {
    stop("Episode times must be numeric and finite.", call. = FALSE)
  }
  if (any(df$t_out <= df$t_in)) {
    stop("Each episode must have t_out > t_in.", call. = FALSE)
  }
}

ValidateBreaks <- function (breaks) {
  if (!is.numeric(breaks) || length(breaks) < 2 ||
      any(!is.finite(breaks)) || any(diff(breaks) <= 0)) {
    stop("breaks must be numeric, finite, strictly increasing, and contain at least two values.",
         call. = FALSE)
  }
}
