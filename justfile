# Task runner. `just --list` for recipes. Needs the package's dependencies, rcmdcheck and quarto.

default:
    @just --list

# the R CMD check that .github/workflows/R-CMD-check.yaml runs (r-lib/actions/check-r-package)
check:
    Rscript -e 'rcmdcheck::rcmdcheck(args = c("--no-manual", "--as-cran"), build_args = c("--no-manual", "--compact-vignettes=gs+qpdf"), error_on = "warning")'
