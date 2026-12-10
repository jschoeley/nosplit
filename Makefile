.PHONY: build document test readme install

build: document test readme
	R CMD build .

document:
	Rscript -e 'roxygen2::roxygenise()'

test:
	Rscript -e 'testthat::test_local()'

readme:
	quarto render README.qmd

install: document
	R CMD INSTALL .
