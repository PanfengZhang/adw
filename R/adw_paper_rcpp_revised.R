#' @rdname adw_paper_r_revised
#' @export
adw_paper_rcpp_revised <- function(grd_stn, dd, month = 1, m = 4, nmin = 3,
                                   nmax = 12, candidate_limit = NULL, check = TRUE) {
  inputs <- prepare_adw_revised(grd_stn, dd, month, m, nmin, nmax, candidate_limit,
                               check, cpp = TRUE)
  adw_paper_cpp_revised(inputs, m, nmin, nmax)
}
