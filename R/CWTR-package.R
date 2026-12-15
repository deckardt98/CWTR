#' Learn one treatment decision for each cluster
#'
#' CWTR implements IPW, ODRL, and AIPW direct learners for common cluster
#' treatment decisions. Start with [cwtr_simulate()], fit a rule with [cwtr()],
#' and obtain recommendations with [predict.cwtr_fit()]. Use
#' [cwtr_aggregate()] for member records and [cwtr_value()] for evaluation
#' on independent clusters.
#'
#' The methods accompany *Estimating optimal cluster-wide treatment rules*
#' by Jiaqi Tong and Fan Li.
#' @importFrom stats predict
#' @importFrom utils head tail
#' @keywords internal
"_PACKAGE"
