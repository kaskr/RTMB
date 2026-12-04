## Testing RTMB::uniroot

library(tinytest)
library(RTMB)

if (at_home()) {
  expect_silent(example(uniroot,"stats",ask=FALSE,echo=FALSE),
                info="stats::uniroot not broken")
}

expect_error(uniroot(sin), info="Error handling")

expect_true(uniroot(sin, c(-1, .1), tol=1e-10)$root < 1e-10,
            info="Standard uniroot working")

expect_silent(F <- MakeTape(function(x)uniroot(sin, c(-1, .1), tol=1e-10)$root, 0), info="AD uniroot evaluation")

expect_true("RootOp" %in% F$data.frame()$OpName,
            info="RootOp on tape")

qbeta2 <- function(p, shape1, shape2) {
  pbeta2 <- function(q) {
    ans <- integrate(dbeta, 0, q, shape1, shape2)
    ans$value
  }
  uniroot(function(q)pbeta(q,shape1,shape2)-p, c(0,1))$root
}
F <- MakeTape(function(x)qbeta2(x,2,2),.1)
expect_true(abs(F(.2) - qbeta(.2,2,2)) < 1e-4,
            info="uniroot pbeta test")
