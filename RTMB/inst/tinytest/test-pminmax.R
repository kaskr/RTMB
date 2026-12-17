## Test elementwise min and max

library(RTMB)

## Regular numeric input gives the base version
expect_identical(pmin(c(a=1, b=NA, c=3), 2, na.rm=TRUE),
                 base::pmin(c(a=1, b=NA, c=3), 2, na.rm=TRUE))
expect_identical(pmax(1:3, 2L), base::pmax(1:3, 2L))
expect_identical(pmin(as.Date("2026-01-02"), as.Date("2026-01-01")), as.Date("2026-01-01"))

## AD input: tape at 'x0' and evaluate at 'x', where other arguments are selected
x0 <- c(.5, 2, .5, 2, .5, 2)
x <- c(-Inf, -2, 0, .2, 3, Inf)
y <- c(1, -3, 1, 1, 1, 1)
check <- function(f, g) expect_equal(MakeTape(f, x0)(x), g(x))
check(function(x) pmin(x, 1),    function(x) base::pmin(x, 1))
check(function(x) pmax(x, 1),    function(x) base::pmax(x, 1))
check(function(x) pmin(1, x),    function(x) base::pmin(1, x))
check(function(x) pmax(y, x),    function(x) base::pmax(y, x))
check(function(x) pmin(x, y, 2), function(x) base::pmin(x, y, 2))
check(function(x) pmax(x, 1:2),  function(x) base::pmax(x, 1:2))
check(function(x) pmin(x),       function(x) base::pmin(x))

## Derivative is the one of the selected argument
F <- MakeTape(function(x) pmin(x, 1), c(.5, 2))
expect_equal(as.vector(F$jacfun()(c(3, .2))), c(0, 0, 0, 1))

## Shape of first argument is kept
F <- MakeTape(function(x) {
    M <- pmax(matrix(x, 2), 2)
    expect_true(is(M, "advector"))
    expect_equal(dim(M), c(2L, 2L))
    M %*% c(1, 10)
}, numeric(4))
expect_equal(as.vector(F(1:4)), as.vector(base::pmax(matrix(1:4, 2), 2) %*% c(1, 10)))

## Outside AD context
a <- advector(c(1, 3))
expect_true(is(pmin(a, 2), "advector"))
expect_equal(RTMB:::getValues(pmin(a, 2)), c(1, 2))
expect_equal(RTMB:::getValues(pmax(a, 2)), c(2, 3))

## Empty input and 'na.rm'
expect_equal(length(pmin(a, numeric(0))), 0L)
expect_error(pmin(a, 2, na.rm=TRUE))

## Elementwise, so independent random effects have a diagonal hessian
obj <- MakeADFun(function(p) sum(p$u^2) + sum(pmax(p$u, 0)^2),
                 list(u=rep(.1, 10)), random="u", silent=TRUE)
expect_equal(length(obj$env$spHess(random=TRUE)@x), 10L)
