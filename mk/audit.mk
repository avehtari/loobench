# mk/audit.mk --- the unified audit table and report (AUDIT.md)
#
# Included by the top-level Makefile through `-include mk/*.mk`. Every
# variable is `?=`, so the Makefile's own settings have priority and
# nothing here overrides them.
#
# `audit-table` runs on this machine, on a results tree that is already
# local. The table reads thousands of per-rep files. For a tree on a
# cluster, run `exec/build_audit.R` as one SLURM job there (not on the
# login node) and copy the three artifacts back.
#
#   make audit-table                      every registry cell with a reference
#   make audit-table ROOT=refs_loobench   another results root
#   make audit-table CELLS=sleep,voice    two cells
#   make audit-table DRIFT=1              also the reference drift table
#   make audit-table DRY=1                plan and render, write nothing
#   make audit-table-help                 the flag list of the CLI
#
# Exit status 0 when every requested cell produced rows, 2 when a cell
# was skipped, 1 when the table is empty. `make` stops on 1 and on 2, so
# the target is usable as a check in a chain of make steps.
#
# `S` is the method draw count. Another make file can set `S ?= 400`
# for its smoke tests, and then a plain `S ?= 4000` here would never
# apply. `$(origin S)` is "command line" only when the caller passed
# `S=...`.

REFS_ROOT   ?= refs_loobench
ROOT        ?= $(REFS_ROOT)
OUT         ?= $(ROOT)
AUDIT_S     ?= $(if $(findstring command,$(origin S)),$(S),4000)
AUDIT_REF_S ?= 16000
CELLS_AUDIT ?=
METHODS_AUDIT ?=
MD          ?=
DRIFT       ?=
DRY         ?=
AUDIT_ARGS   = --root $(ROOT) --out $(OUT) --S $(AUDIT_S) \
               --ref-S $(AUDIT_REF_S) \
               $(if $(strip $(CELLS_AUDIT)),--cells $(CELLS_AUDIT)) \
               $(if $(strip $(METHODS_AUDIT)),--methods $(METHODS_AUDIT)) \
               $(if $(strip $(MD)),--md $(MD)) \
               $(if $(strip $(DRIFT)),--drift) \
               $(if $(strip $(ARM_PRIORITY)),--arm-priority $(ARM_PRIORITY)) \
               $(if $(strip $(DRY)),--dry-run)

.PHONY: audit-table audit-table-help audit-table-show audit-table-test

audit-table: ## build $(OUT)/audit_table.rds and audit_report.md from $(ROOT)
	REFS_ROOT=$(REFS_ROOT) Rscript exec/build_audit.R $(AUDIT_ARGS)

audit-table-help: ## print the flags and the exit codes of exec/build_audit.R
	@Rscript exec/build_audit.R --help
	@echo ""
	@echo "make variables: ROOT OUT S CELLS_AUDIT METHODS_AUDIT MD DRIFT DRY"
	@echo "  ROOT=$(ROOT) OUT=$(OUT) S=$(AUDIT_S) ref-S=$(AUDIT_REF_S)"

audit-table-show: ## print the last report
	@test -f $(OUT)/audit_report.md || { \
	  echo "no $(OUT)/audit_report.md; run make audit-table"; exit 2; }
	@cat $(OUT)/audit_report.md

audit-table-test: ## the unit tests of R/audit.R and R/audit_report.R
	Rscript -e 'devtools::load_all(".", quiet = TRUE); \
	  testthat::test_dir("tests/testthat", filter = "audit")'
