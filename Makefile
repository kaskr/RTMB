PACKAGE=RTMB
VERSION := $(shell sed -n '/^Version: /s///p' RTMB/DESCRIPTION)
DATE := $(shell sed -n '/^Date: /s///p' RTMB/DESCRIPTION)

install:
	R CMD INSTALL RTMB

doc-update:
	echo "library(roxygen2);suppressWarnings(roxygenize(\"RTMB\",roclets = c(\"collate\", \"rd\"), load_code=load_installed))" | R --slave
	sed -i '/RoxygenNote/d' RTMB/DESCRIPTION
	sed -i '/Config.roxygen2.*/d' RTMB/DESCRIPTION

unexport TEXINPUTS
pdf:
	rm -f RTMB.pdf
	R CMD Rd2pdf --no-preview RTMB

distributions:
	R --slave < distr.R

rcpp:
	echo 'Rcpp::compileAttributes("RTMB", verbose=TRUE)' | R --slave
	sed -i '/RcppEigen/d' RTMB/src/RcppExports.cpp
	sed -i '/inst.include.RTMB/d' RTMB/src/RcppExports.cpp
	sed -i '/R_CallMethodDef/ s/$$/\n    TMB_CALLDEFS,/' RTMB/src/RcppExports.cpp
	sed -i '/include.*Rcpp/ s/$$/\n#include "RTMB.h"/' RTMB/src/RcppExports.cpp
	sed -i '/R_useDynamicSymbols/ s/$$/\n    RTMB_CCALLABLES;/' RTMB/src/RcppExports.cpp

rtmb-stubs:
	cat RTMB/src/TMB.cpp > RTMB/inst/include/RTMB_stubs.cpp
	cat RTMB/src/RTMB.cpp >> RTMB/inst/include/RTMB_stubs.cpp
	echo '#include "rtmb_set_shared_pointers.cpp"' >> RTMB/inst/include/RTMB_stubs.cpp
	echo '#define TMB_SKINNY' > RTMB/inst/include/TMB.h
	cat RTMB/src/TMB.h >> RTMB/inst/include/TMB.h
	cp RTMB/src/config.h RTMB/inst/include
	cp RTMB/src/RTMB.h RTMB/inst/include

test:
	R -s -e "tinytest::test_package('RTMB')"

test-at-home:
	R -s -e "tinytest::test_package('RTMB',at_home=TRUE)"

test-all: linreg spatial mvrw spde sdv_multi test-sparse

test-sparse:
	R --slave < tests/test-sparse.R

linreg:
	cd tmb_examples; R --slave < linreg.R

spatial:
	cd tmb_examples; R --slave < spatial.R

mvrw:
	cd tmb_examples; R --slave < mvrw.R

spde:
	cd tmb_examples; R --slave < spde.R

sdv_multi:
	cd tmb_examples; R --slave < sdv_multi.R

cran-version:
	R CMD build RTMB

cran-check:
	R CMD check --as-cran RTMB*.tar.gz

parallel-version:
	rm -rf RTMBp
	cp -r RTMB RTMBp
	sed -i 's/RTMB::/RTMBp::/g' RTMBp/R/*.R
	sed -i 's/"RTMB"/"RTMBp"/g' RTMBp/R/*.R
	sed -i 's/library(RTMB)/library(RTMBp);TMB::openmp(1,DLL="RTMBp")/g' RTMBp/vignettes/*.rmd
	sed -i 's/RTMB/RTMBp/g' RTMBp/inst/tinytest/*.R
	sed -i 's/RTMB/RTMBp/g' RTMBp/tests/tinytest.R
	sed -i 's/RTMB/RTMBp/g' RTMBp/DESCRIPTION
	sed -i 's/RTMB/RTMBp/g' RTMBp/NAMESPACE
	sed -i 's/"RTMB"/"RTMBp"/g' RTMBp/src/RTMB.h
	sed -i 's/R_init_RTMB/R_init_RTMBp/g' RTMBp/src/RcppExports.cpp
	echo 'SystemRequirements: GNU make' >> RTMBp/DESCRIPTION
	echo 'PKG_LIBS+=$$(SHLIB_OPENMP_CXXFLAGS)' >> RTMBp/src/Makevars
	echo 'PKG_CXXFLAGS+=$$(SHLIB_OPENMP_CXXFLAGS)' >> RTMBp/src/Makevars
	echo 'PKG_LIBS+=$$(SHLIB_OPENMP_CXXFLAGS)' >> RTMBp/src/Makevars.win
	echo 'PKG_CXXFLAGS+=$$(SHLIB_OPENMP_CXXFLAGS)' >> RTMBp/src/Makevars.win
	echo '.onLoad <- function(libname, pkgname) { TMB::openmp(parallel::detectCores(), autopar=TRUE, DLL="RTMBp") }' >> RTMBp/R/zzz.R
	git branch -D RTMBp
	git checkout -b RTMBp
	git add `git ls-files RTMB | sed 's/^RTMB/RTMBp/g'`
	git reset RTMBp/inst/tinytest/test-integration_methods.R
	git reset RTMBp/inst/tinytest/test-ridge_correct.R
	git reset RTMBp/vignettes
	git commit -m "autogenerate"
	cd RTMBp; git clean -xdf
	git checkout master

## vignettes
%.html: %.rmd
	cd RTMB/vignettes; echo "rmarkdown::render(basename(\"$<\"))" | R --slave
vignettes-build: RTMB/vignettes/RTMB-introduction.html RTMB/vignettes/RTMB-advanced.html RTMB/vignettes/RTMB-tips.html RTMB/vignettes/RTMB-ridge_correct.html

rcpp-rtmbXtra:
	echo 'Rcpp::compileAttributes("rtmbXtra", verbose=TRUE)' | R --slave
	sed -i '/RcppExport void R_init/ s/^/void rtmb_set_shared_pointers();\n/' rtmbXtra/src/RcppExports.cpp
	sed -i '/R_useDynamicSymbols/ s/$$/\n    rtmb_set_shared_pointers();/' rtmbXtra/src/RcppExports.cpp

## Get a rough changelog since most recent github revision tag
## (Use as starting point when updating NEWS file)
## NOTE: Run *after* updating version and date in DESCRIPTION.
changelog:
	echo; \
	echo "------------------------------------------------------------------------"; \
	echo RTMB $(VERSION) \($(DATE)\); \
	echo "------------------------------------------------------------------------"; \
	echo; \
	git --no-pager log --format="o %B" `git describe --abbrev=0 --tags`..HEAD | sed s/^-/\ \ -/g
