#' Module descriptor for `jaspProcessNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name     = "jaspProcessNg",
  version  = "0.1.0",
  analyses = list(
    ClassicProcess  = ClassicProcess,
    BayesianProcess = BayesianProcess
  )
)

.onLoad <- function(libname, pkgname) {
  jaspNg::jasp_bind_package_metadata(asNamespace(pkgname), pkgname)
}
