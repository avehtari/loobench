## folds.R --- what one fold leaves out.
##
## `fold_kind` is a registry field. The adapters receive observation
## indices and do not read it (`R/adapter.R`). These four functions are
## the only code that reads the loo/logo distinction.
##
## The functions take the cell data as an argument and do not read it
## from disk. The adapter has already loaded the data, and a new read of
## the rds in each fold costs measurable time.

## ── Fold count ────────────────────────────────────────────────────────

#' Number of folds of a cell
#'
#' LOO: one fold per observation. LOGO: one fold per group.
#'
#' The observation count comes from the class-specific data shape:
#' `brms` cells carry a data frame in `$data`; `stan` cells are Stan data
#' lists; by convention every cell's data builder initializes a
#' `weights` vector, with `N` as the fallback.
#'
#' An estimator in a methods file ([read_methods()]) calls this function
#' for the fold count of the cell, for example to check a fold id. It
#' reads the cell data through the memo, under the key `"data"`, so the
#' methods of one fold load it once.
#'
#' @param spec cell id or registry entry.
#' @param data the cell's data, as loaded by the adapter: a list with
#'   `$data` (`brms`) or a Stan data list (`stan`).
#' @return Integer fold count.
#' @export
#' @examples
#' spec <- resolve_model("sleep")
#' n_folds(spec, list(data = data.frame(y = 1:180)))
#' \dontrun{
#' ## Inside the `estimate` function of a method entry.
#' data <- memo_get(memo, "data", function() ad$load_data(spec))
#' nf <- n_folds(spec, data)
#' }
n_folds <- function(spec, data) {
  spec <- resolve_model(spec)
  if (identical(spec$class, "brms")) {
    df <- data$data
    if (is.null(df))
      stop(sprintf("n_folds(%s): brms data has no $data element", spec$id))
    if (identical(spec$fold_kind, "loo")) return(nrow(df))
    ## Through `.lb_group_vector()`, so that the group column of a brms
    ## cell takes the same checks as the group vector of a stan cell.
    return(length(unique(.lb_group_vector(spec, data, "n_folds"))))
  }
  if (identical(spec$class, "stan")) {
    if (identical(spec$fold_kind, "logo"))
      return(length(unique(.lb_group_vector(spec, data, "n_folds"))))
    if (!is.null(data$weights)) return(length(data$weights))
    if (!is.null(data$N))       return(as.integer(data$N))
    stop(sprintf("n_folds(%s): stan data has neither $weights nor $N",
                 spec$id))
  }
  stop(sprintf("n_folds(%s): unknown class %s", spec$id, spec$class))
}

## The group of every observation of a LOGO cell. Class `brms`: the
## column `group_col` of the data frame `$data`. Class `stan`: the
## element `group_col` of the Stan data list, an integer vector with
## the values 1 to G, one value per observation; fold g holds the
## observations with value g ([check_cell()] checks the vector).
.lb_group_vector <- function(spec, data, who) {
  col <- if (identical(spec$class, "stan")) data[[spec$group_col]]
         else data$data[[spec$group_col]]
  what <- if (identical(spec$class, "stan")) "vector" else "column"
  if (is.null(col))
    stop(sprintf("%s(%s): group %s %s not found in the data", who, spec$id,
                 what, spec$group_col))
  ## An NA names no group. `unique()` counts it as one group and `sort()`
  ## drops it, so the last fold id would hold out no observation.
  if (anyNA(col))
    stop(sprintf(paste0("%s(%s): group %s %s has NA in %d of %d entries; ",
                        "every observation needs a group"),
                 who, spec$id, what, spec$group_col, sum(is.na(col)),
                 length(col)))
  col
}

## ── Fold membership ───────────────────────────────────────────────────

#' Group index of every observation
#'
#' Fold membership as a vector: `group_index(spec, data)[i]` is the fold
#' observation `i` belongs to. The group order is
#' `sort(unique(<group column>))`; for a factor, this is the level order
#' of the levels present. This order defines fold 1, 2, ... . Do not
#' change it, or the fold ids no longer match the stored results.
#'
#' LOO cells return `seq_len(n_folds)`: each observation is its own
#' fold.
#'
#' @inheritParams n_folds
#' @return Integer vector, one entry per observation.
#' @export
#' @examples
#' spec <- resolve_model("sleep_group")
#' group_index(spec, list(data = data.frame(Subject = c("b", "a", "b"))))
group_index <- function(spec, data) {
  spec <- resolve_model(spec)
  if (identical(spec$fold_kind, "loo"))
    return(seq_len(n_folds(spec, data)))
  col <- .lb_group_vector(spec, data, "group_index")
  as.integer(match(col, sort(unique(col))))
}

#' Observation indices held out by one fold
#'
#' LOO: the fold id itself. LOGO: every observation of the fold's group,
#' with groups ordered as in [group_index()].
#'
#' @inheritParams n_folds
#' @param fold fold id, in `1:n_folds(spec, data)`.
#' @return Integer vector of observation indices.
#' @export
#' @examples
#' spec <- resolve_model("sleep_group")
#' fold_obs(spec, list(data = data.frame(Subject = c("b", "a", "b"))), 2)
fold_obs <- function(spec, data, fold) {
  spec <- resolve_model(spec)
  fold <- as.integer(fold)
  nf <- n_folds(spec, data)
  if (is.na(fold) || fold < 1L || fold > nf)
    stop(sprintf("fold_obs(%s): fold %s outside 1:%d", spec$id,
                 format(fold), nf))
  if (identical(spec$fold_kind, "loo")) return(fold)
  col <- .lb_group_vector(spec, data, "fold_obs")
  groups <- sort(unique(col))
  out <- as.integer(which(col == groups[fold]))
  ## An empty fold would select no log-likelihood column and give a fold
  ## score of 0, so it is an error here.
  if (length(out) == 0L)
    stop(sprintf(paste0("fold_obs(%s): fold %d holds no observation; the ",
                        "group %s %s has %d distinct values, the cell has %d ",
                        "folds"),
                 spec$id, fold,
                 if (identical(spec$class, "stan")) "vector" else "column",
                 spec$group_col, length(groups), nf))
  out
}

## ── Dispatch ──────────────────────────────────────────────────────────

#' Partition fold ids into dispatch batches
#'
#' One task per batch: the master's unit of work. The last batch is
#' short when `batch_size` does not divide the fold count, and a
#' `batch_size` at or above the fold count gives a single batch (one
#' task per rep, which is what methods with `needs = "all_folds"` require).
#'
#' @param n_folds fold count, usually from [n_folds()].
#' @param batch_size folds per task.
#' @param fold_subset optional fold ids to partition instead of
#'   `seq_len(n_folds)`, for resuming a partially finished rep.
#' @return An unnamed list of integer vectors.
#' @export
#' @examples
#' partition_folds(10, 4)
partition_folds <- function(n_folds, batch_size, fold_subset = NULL) {
  batch_size <- as.integer(batch_size)
  if (is.na(batch_size) || batch_size < 1L)
    stop(sprintf("partition_folds: batch_size must be >= 1, got %s",
                 format(batch_size)))
  fold_ids <- if (is.null(fold_subset)) seq_len(as.integer(n_folds))
              else as.integer(fold_subset)
  if (length(fold_ids) == 0L) return(list())
  if (batch_size >= length(fold_ids)) return(list(fold_ids))
  unname(split(fold_ids, ceiling(seq_along(fold_ids) / batch_size)))
}
