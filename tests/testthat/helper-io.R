## Fresh scratch directory per test; the session tempdir is removed on exit.
new_tempdir <- function() {
  d <- tempfile("lb-io-")
  dir.create(d, recursive = TRUE)
  d
}
