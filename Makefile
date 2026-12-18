# Makefile for generating R packages.
# 2017 Rob J Hyndman
#
# Assumes Makefile is in top folder of package

PKG_NAME=$(shell grep -i ^package DESCRIPTION | cut -d : -d \  -f 2)

default: build

check:
	Rscript -e "rcmdcheck::rcmdcheck()"

build:
	-rm -f rstudio
	-Rscript -e "devtools::build(args = c('--compact-vignettes=both'))"

install:
	R CMD INSTALL .

clean:
	-rm -f ../$(PKG_NAME)_*.tar.gz
	-rm -r -f man/*.Rd
	-rm -r -f NAMESPACE

docs:
	Rscript -e "roxygen2::roxygenize()"

pkgdown:
	FONTCONFIG_FILE=$(CURDIR)/pkgdown/fonts.conf Rscript -e "pkgdown::build_site()"

revdep:
	Rscript -e "revdepcheck::revdep_check(num_workers=3)"

# submit_cran() asks for confirmation, so needs an interactive session rather than Rscript.
# R_PROFILE_USER is unset so that R processes started by the build don't also submit.
release: SHELL := /bin/bash
release:
	-rm -f rstudio
	R_PROFILE_USER=<(echo '.First <- function() { Sys.unsetenv("R_PROFILE_USER"); .First.sys(); devtools::submit_cran(); q("no") }') R -q --no-save
