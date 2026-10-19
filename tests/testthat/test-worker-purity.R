## test-worker-purity.R --- the worker is generic: it has no
## per-cell or per-method branch.
##
## `R/worker.R` must contain none of the five patterns below. Each of
## them is a branch the worker must not make. A cell id, a model family,
## a model name or a fold kind is a registry field. A runtime option is
## an entry of the `runtime` list and not an environment variable
## (`R/config.R` is the only file that reads the environment).
##
## The patterns are built from parts so that this file does not match
## itself when a check greps the whole test directory.

worker_source_path <- function() {
  cands <- c(test_path("..", "..", "R", "worker.R"),
             file.path(getOption("loobench.root", "."), "R", "worker.R"),
             "R/worker.R")
  hit <- cands[file.exists(cands)]
  if (!length(hit)) return(NA_character_)
  hit[[1L]]
}

## Assembled at runtime; the literal patterns never appear in this file.
forbidden_patterns <- function() {
  eq <- paste0(" ", "==")
  c(paste0("spec\\$id", eq),
    paste0("family", eq),
    paste0("model_name", eq),
    paste0("fold_kind", eq),
    paste0("Sys", "\\.getenv\\("))
}

test_that("the worker source is found", {
  expect_true(!is.na(worker_source_path()))
})

test_that("R/worker.R has no cell, family, model or fold-kind branch", {
  path <- worker_source_path()
  skip_if(is.na(path), "R/worker.R not reachable from the test directory")
  src <- readLines(path, warn = FALSE)
  for (pat in forbidden_patterns()) {
    hits <- grep(pat, src, value = TRUE)
    expect_identical(hits, character(0),
                     info = sprintf("pattern %s matched %d line(s)", pat,
                                    length(hits)))
  }
})

test_that("R/worker.R reads no environment variable at all", {
  path <- worker_source_path()
  skip_if(is.na(path), "R/worker.R not reachable from the test directory")
  src <- readLines(path, warn = FALSE)
  ## `Sys.setenv`, `Sys.unsetenv` and `environment variable` prose are
  ## also not permitted here: only `R/config.R` uses the process
  ## environment.
  expect_identical(grep(paste0("Sys", "\\.(set|unset)env\\("), src,
                        value = TRUE),
                   character(0))
})
