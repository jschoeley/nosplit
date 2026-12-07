#' Netherlands Family and Fertility Survey 1998 life histories
#'
#' Episode-level life histories for 500 respondents from the Netherlands Family
#' and Fertility Survey 1998, derived from the `NLOG98` example data distributed
#' with Biograph 2.0.6.
#'
#' @format A data frame with 1,646 rows and 7 variables:
#' \describe{
#'   \item{ID}{Respondent identifier.}
#'   \item{per}{Calendar time at episode entry, in decimal years.}
#'   \item{age}{Age at episode entry, calculated from calendar-date decimal years.}
#'   \item{OR}{Origin state: H (parental home), A (outside the parental home
#'     without a partner), C (cohabiting), M (married), or K (first child).}
#'   \item{DES}{Destination state, using the same codes as OR; `cens` denotes
#'     censoring.}
#'   \item{Tstarta}{Age at episode entry, in years, calculated as the difference
#'     between entry and birth century-month codes divided by 12.}
#'   \item{Tstopa}{Age at episode exit, in years, calculated as the difference
#'     between exit and birth century-month codes divided by 12.}
#' }
#'
#' @details
#' Each row describes an episode in an origin state ending in a transition or
#' censoring. First parenthood (K) is treated as an absorbing state.
#'
#' These data are a seven-column subset of `Biograph::Biograph.Lexis(NLOG98)`.
#' Numeric values are rounded to three decimal places. The conversion omits
#' one zero-duration episode (respondent 558, A to K). The calendar-based `age`
#' and month-based `Tstarta` use different time conventions and need not agree.
#'
#' @source
#' Statistics Netherlands; life-history preparation by Matsuo and Willekens
#' (2003). Extracted from the `NLOG98` dataset in
#' \url{https://cran.r-project.org/src/contrib/Archive/Biograph/Biograph_2.0.6.tar.gz}.
#'
#' @references
#' Matsuo, H. and Willekens, F. (2003). *Event histories in the Netherlands
#' Fertility and Family Survey 1998: A technical report.* PRC Research Report
#' 03-1. Population Research Centre, University of Groningen.
#'
#' @examples
#' data(nlog98)
#' head(nlog98)
"nlog98"
