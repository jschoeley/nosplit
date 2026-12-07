.PHONY: build document test install

build: document test
	R CMD build .

document:
	Rscript -e 'roxygen2::roxygenise()'

test:
	Rscript -e 'testthat::test_local()'

install: document
	R CMD INSTALL .
