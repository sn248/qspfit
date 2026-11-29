.onLoad <- function(libname, pkgname) {
  # Wire the package's S7 methods (e.g. print.qsp_observable) onto the
  # base generics they extend.
  S7::methods_register()
}
