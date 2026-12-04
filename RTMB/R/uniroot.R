## Generate context dependent dispatch method
## - Respects all arguments of original method (e.g. stats::uniroot) in non-AD mode.
## - Should keep working even if orignial method is changed upstream.
gen_method <- function(FUN, ADCASE) {
  funcall <- substitute(FUN)
  fm <- formals( FUN )
  fm[] <- lapply(names(fm), str2lang)
  names(fm)[names(fm)=="..."] <- ""
  STD <- as.call(c(list( funcall ), fm   ))
  bdy <- substitute(if (!ad_context()) {
                      STANDARD
                    } else {
                      ADCASE
                    }, list(STANDARD=STD,
                            ADCASE=body(ADCASE)))
  ans <- args(FUN)
  body(ans) <- bdy
  environment(ans) <- asNamespace("RTMB")
  ans
}

##' AD one-dimensional root finding.
##'
##' Univariate root finding extending R's native \link[stats]{uniroot} function to work in both *standard* and *AD* evaluation modes.
##' @rdname ADuniroot
##' @name ADuniroot
##' @aliases uniroot,ANY-method
##' @examples
##' F <- MakeTape(function(p) uniroot(function(x) pnorm(x) - p , c(-10, 10))$root, 0)
##' F(.1) ## qnorm(.1)
##' F$jacobian(.1)
##' @return List with component `"root"`.
NULL
setMethod("uniroot",
          c(f="ANY"),
          gen_method(FUN = stats::uniroot,
                     ADCASE = function() {
                       if (!missing(extendInt))
                         stop("Argument 'extendInt' not available in AD mode")
                       ## Pass ...
                       f <- dotfun(f, ...) ## See integrate.R
                       ## Tape function
                       F <- MakeTape(f, numeric(1))
                       F$simplify()
                       decompose_refs(.pointer(environment(F)$mod))
                       F$reorder() ## Move x parameters up front
                       parms <- resolve_refs(.pointer(environment(F)$mod))
                       ptr <- .pointer(environment(F)$mod)
                       ## Config
                       cfg <- list(tol=as.double(tol), maxiter=as.integer(maxiter))
                       ans <- list(root = ad_uniroot(ptr, lower, upper, parms, cfg))
                       ans
                     }))
