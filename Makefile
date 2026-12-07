.PHONY: build document install

build: document
	R CMD build .

document:
	Rscript -e 'roxygen2::roxygenise()'

install: document
	R CMD INSTALL .
