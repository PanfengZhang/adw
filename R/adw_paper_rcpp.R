#' @rdname adw_paper_r
#' @useDynLib adw, .registration = TRUE
#' @importFrom Rcpp evalCpp
#' @export
adw_paper_rcpp <- function(grd_stn, dd, month = 1, m = 4, nmin = 3, nmax = 10,
                           candidate_limit = 500) {
  inputs <- prepare_adw_paper(grd_stn, dd, month, m, nmin, nmax, candidate_limit)
  adw_paper_cpp(inputs, m, nmin, nmax)
}
