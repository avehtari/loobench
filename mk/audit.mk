# mk/audit.mk --- the unified audit table and report (AUDIT.md)
#
# Included by the top-level Makefile through `-include mk/*.mk`. Every
# variable is `?=`, so the Makefile's own settings have priority and
# nothing here overrides them.
#
# `audit-table` runs on the local machine, on a results tree that is
# already local. `audit-table-cluster` runs the same CLI as one sbatch
# job on Cluster and `fetch-audit` brings the three artifacts back. Use
# the cluster target whenever the tree is on Cluster: the table reads
# thousands of per-rep files, which is not login-node work.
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
# `S` is the method draw count. The top-level Makefile already sets
# `S ?= 400` for the smoke-test targets, so a plain `S ?= 4000` here would
# never apply. `$(origin S)` is "command line" only when the caller
# passed `S=...`; `PROBE_S` in mk/probe.mk uses the same construction.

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

.PHONY: audit-table audit-table-help audit-table-show audit-table-test \
        audit-table-cluster audit-table-cluster-log fetch-audit

AUDIT_OUT_REMOTE ?= $(REFS_ROOT)/_audit

audit-table-cluster: deploy ## submit exec/build_audit.sbatch (one job, no login-node work)
	$(DEPLOY_SUBMIT) submit --dir $(CLUSTER_DIR) --job exec/build_audit.sbatch \
	  --tag audit --export S=$(AUDIT_S) --export REF_S=$(AUDIT_REF_S) \
	  --export OUT=$(AUDIT_OUT_REMOTE) \
	  $(if $(strip $(CELLS_AUDIT)),--export CELLS=$(subst $(COMMA),+,$(CELLS_AUDIT))) \
	  $(if $(strip $(METHODS_AUDIT)),--export METHODS=$(subst $(COMMA),+,$(METHODS_AUDIT))) \
	  $(if $(strip $(DRIFT)),--export DRIFT=1) \
	  $(if $(strip $(ARM_PRIORITY)),--export ARM_PRIORITY=$(subst $(COMMA),+,$(ARM_PRIORITY)))

audit-table-cluster-log: ## print the log of the last cluster audit build
	$(DEPLOY_SUBMIT) log audit

fetch-audit: ## copy the three audit artifacts back, without the tree they came from
	mkdir -p $(OUT)
	rsync -az --include 'audit_table.rds' --include 'audit_report.md' \
	  --include 'reference_drift_table.rds' --exclude '*' \
	  $(CLUSTER):~/$(CLUSTER_DIR)/$(AUDIT_OUT_REMOTE)/ $(OUT)/
	@ls -la $(OUT) | tail -4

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
