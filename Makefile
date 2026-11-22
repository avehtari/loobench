# loobench --- package Makefile (tests, documentation, matrix, audit)
#
# Settings (override on the command line or in the environment):
#   REFS_ROOT   results root, default refs_loobench
#
# The targets here run on this machine. A checkout can add make files
# in mk/ for its own cluster: for example targets that copy the package
# tree to a login node, submit job scripts and fetch the results. The
# `-include mk/*.mk` line at the end reads every such file.

REFS_ROOT      ?= refs_loobench
# `sbatch --export=ALL,K=V,K2=V2` splits its value on commas, so the
# make files that submit jobs send list values with `+`. They use these
# two names for the comma.
COMMA          := ,
comma          := ,

.PHONY: help test document models-matrix

help:
	@grep -hE '^[a-z-]+:.*## ' $(MAKEFILE_LIST) | sed 's/:.*## / — /'

test: ## run the local test suite
	Rscript -e 'devtools::load_all(".", quiet = TRUE); testthat::test_dir("tests/testthat", reporter = "summary")'

document: ## regenerate NAMESPACE and man/
	Rscript -e 'roxygen2::roxygenise()'

models-matrix: ## [AUDIT=<audit_table.rds>]: write MODELS_METHODS_MATRIX.md from the registries
	Rscript exec/render_models_matrix.R $(if $(AUDIT),--audit $(AUDIT))

# ── Included fragments ────────────────────────────────────────────────
#
# `mk/*.mk` holds the targets that have their own file (the audit table)
# and the make files that a checkout adds. `-include` (with the leading
# dash) does not fail when the directory is empty or absent. It is last
# on purpose: the first target of a makefile is its default goal, and
# `help` must stay that target.
-include mk/*.mk
