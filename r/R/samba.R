#' SAMBA: Sampling And Measuring Balance Across languages
#'
#' Draws language samples and measures how balanced they are. Every
#' computation is in the SAMBA C library, compiled into the package, so a
#' request gives the same sample here as in Python and in the browser.
#'
#' @keywords internal
"_PACKAGE"

#' @useDynLib sambasampler, .registration = TRUE
NULL

samba_strategies <- c("random", "genus", "family", "greedy-pd", "maxmin", "samba", "samba-progressive",
                      "weighted", "grid", "quota", "gm", "dv", "perkins")

# A parameter value as the C library reads it (as samba_sampler._param in Python).
param_value <- function(key, value) {
  if (is.logical(value)) stop(key, ": logical values are not parameters", call. = FALSE)
  if (is.list(value)) {
    if (is.null(names(value)) || any(names(value) == "")) stop(key, ": a list must be named", call. = FALSE)
    if (key == "where") {
      parts <- vapply(names(value), function(col) {
        op <- if (endsWith(col, "!")) "!=" else "="
        paste0(sub("!$", "", col), op, paste(as.character(value[[col]]), collapse = "|"))
      }, character(1))
      return(paste(parts, collapse = ","))
    }
    if (key == "distance") {
      parts <- vapply(names(value), function(src) {
        w <- value[[src]]
        if (w == 1) src else paste0(src, "*", format(w, digits = 15))
      }, character(1))
      return(paste(parts, collapse = ","))
    }
    stop(key, ": a list is only accepted for where and distance", call. = FALSE)
  }
  if (is.numeric(value)) {
    value <- if (all(value == round(value)) && all(abs(value) < 1e15)) format(value, scientific = FALSE, trim = TRUE)
             else format(value, digits = 17, trim = TRUE)
  }
  paste(as.character(value), collapse = ",")
}

params_of <- function(params) {
  params <- params[!vapply(params, is.null, logical(1))]
  keys <- names(params)
  if (length(params) && (is.null(keys) || any(keys == ""))) stop("parameters must be named", call. = FALSE)
  values <- vapply(seq_along(params), function(i) param_value(keys[[i]], params[[i]]), character(1))
  list(keys = as.character(keys), values = unname(values))
}

#' A SAMBA dataset from text
#'
#' @param languages A TSV table (one string) whose first column is the identifier; `latitude` and
#'   `longitude` are coordinates, every other column an attribute.
#' @param trees A named list of Newick strings.
#' @param matrices A named list of TSV strings with rows `id1`, `id2`, `distance`.
#' @param label A label recorded in every recipe.
#' @return A `samba_dataset`.
#' @export
samba_dataset <- function(languages, trees = list(), matrices = list(), label = "") {
  ptr <- .Call(r_sb_dataset_new)
  .Call(r_sb_load_languages, ptr, paste(languages, collapse = "\n"))
  if (nzchar(label)) .Call(r_sb_set_label, ptr, label)
  for (name in names(trees)) .Call(r_sb_add_tree, ptr, name, paste(trees[[name]], collapse = "\n"))
  for (name in names(matrices)) .Call(r_sb_add_matrix, ptr, name, paste(matrices[[name]], collapse = "\n"))
  structure(list(ptr = ptr, ids = .Call(r_sb_ids, ptr), label = label), class = "samba_dataset")
}

read_text <- function(path) paste(readLines(path, encoding = "UTF-8", warn = FALSE), collapse = "\n")

#' The bundled dataset (glottogenera), or a bundle directory
#'
#' @param path A directory with `languages.tsv`, `trees/` and `trees.txt`; by default the bundle
#'   installed with the package.
#' @return A `samba_dataset`.
#' @export
samba_load <- function(path = NULL) {
  if (is.null(path)) path <- system.file("bundle", package = "sambasampler")
  ids <- readLines(file.path(path, "trees.txt"), warn = FALSE)
  trees <- stats::setNames(lapply(ids, function(id) read_text(file.path(path, "trees", paste0(id, ".nwk")))), ids)
  label <- readLines(file.path(path, "label.txt"), warn = FALSE)[1]
  samba_dataset(read_text(file.path(path, "languages.tsv")), trees, label = label)
}

#' @export
print.samba_dataset <- function(x, ...) {
  cat(sprintf("<samba_dataset %s: %d languages; trees: %s>\n", x$label, length(x$ids),
              paste(samba_trees(x), collapse = ", ")))
  invisible(x)
}

#' @export
length.samba_dataset <- function(x) length(x$ids)

#' The trees of a dataset
#' @param ds A `samba_dataset`.
#' @export
samba_trees <- function(ds) .Call(r_sb_trees, ds$ptr)

#' The values of an attribute column, in the order of the dataset
#' @param ds A `samba_dataset`.
#' @param name The column.
#' @export
samba_column <- function(ds, name) stats::setNames(.Call(r_sb_column, ds$ptr, name), ds$ids)

#' Adds a distance matrix to a dataset
#' @param ds A `samba_dataset`.
#' @param name Its name, used as `distance = "matrix:<name>"`.
#' @param tsv TSV rows `id1`, `id2`, `distance`.
#' @export
samba_add_matrix <- function(ds, name, tsv) {
  .Call(r_sb_add_matrix, ds$ptr, name, paste(tsv, collapse = "\n"))
  invisible(ds)
}

#' Draws language samples
#'
#' @param ds A `samba_dataset`.
#' @param strategy One of `random`, `genus`, `family`, `greedy-pd`, `maxmin`, `samba`,
#'   `samba-progressive`, `weighted`, `grid`, `quota`, `gm`, `dv`, `perkins`.
#' @param ... Parameters: `k`, `seed`, `samples`, `where` (a string, or a named list such as
#'   `list(macroarea = c("Africa", "Eurasia"))`), `require`, `ids`, `exclude`, `max_per_genus`,
#'   `max_per_family`, `genus`, `tree`, `between`, `distance` (a string or a named list of
#'   weights), `scaling`, `candidates`, `pool`. See the package documentation of SAMBA.
#' @return A list with `samples` (a list of character vectors of identifiers) and `recipe`.
#' @export
samba_sample <- function(ds, strategy = "random", ...) {
  p <- params_of(c(list(strategy = strategy), list(...)))
  .Call(r_sb_sample, ds$ptr, p$keys, p$values)
}

#' Measures of a sample
#'
#' @param ds A `samba_dataset`.
#' @param ids The sample: a character vector of identifiers.
#' @param ... Parameters: the filters of the universe, `tree`, `between`, `distance`, `scaling`,
#'   `baseline` (the number of random samples for percentiles) and `seed`.
#' @return A named numeric vector (NaN where a measure does not apply).
#' @export
samba_evaluate <- function(ds, ids, ...) {
  p <- params_of(list(...))
  .Call(r_sb_evaluate, ds$ptr, p$keys, p$values, as.character(ids))
}

#' The great-circle distance SAMBA uses, identical on every platform
#' @param lat1,lon1,lat2,lon2 Decimal degrees.
#' @export
samba_great_circle_km <- function(lat1, lon1, lat2, lon2) .Call(r_sb_great_circle_km, lat1, lon1, lat2, lon2)

#' The version of the SAMBA C library
#' @export
samba_version <- function() .Call(r_sb_version)
