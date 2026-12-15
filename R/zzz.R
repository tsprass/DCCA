# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Internal
# One-time notice: some 0.1.1 functions kept their name but changed output
# shape, so .Deprecated() doesn't apply. Fires once per session, not per
# call. Remove once users have migrated.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
.onAttach <- function(libname, pkgname) {
  paragraphs <- list(
    list(text = paste0(
      "\nDCCA ", utils::packageVersion("DCCA"), ": since the last CRAN release ",
      "(0.1.1), a few function outputs changed shape, not just new ",
      "functions were added:"
    ), exdent = 0),
    list(text = paste0(
      "- rhoE()'s list is now named m/F2dfa1/F2dfa2/Fdcca/rhodcca ",
      "(was EF2dfa1/EF2dfa2/EFdcca/rhoE, without m)."
    ), exdent = 2),
    list(text = paste0(
      "- F2dfaCov()/FdccaCov() (and their deprecated aliases ",
      "covF2dfa()/covFdcca()) no longer set row/column names on the ",
      "returned matrix; the window sizes and lags used are now in ",
      "attr(x, \"m\")/attr(x, \"h\")."
    ), exdent = 2),
    list(text = paste0(
      "- EF2dfa(), EFdcca(), covF2dfa() and covFdcca() are deprecated; use ",
      "F2dfaE(), FdccaE(), F2dfaCov() and FdccaCov() instead."
    ), exdent = 2),
    list(text = paste0(
      "See news(package = \"DCCA\") for the full list of changes. ",
      "(This message will be removed in a future release.)\n"
    ), exdent = 0)
  )

  width <- getOption("width")
  wrapped <- vapply(paragraphs, function(p) {
    paste(strwrap(p$text, width = width, exdent = p$exdent), collapse = "\n")
  }, character(1))

  packageStartupMessage(paste(wrapped, collapse = "\n"))
}
