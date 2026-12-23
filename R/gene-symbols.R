# Use the same HGNC snapshot as matrispace-app (blob 66b5115).
# A current symbol takes precedence over a previous name in the same assay.
.harmonize_symbols <- function(features) {
  hgnc <- readRDS(system.file("extdata", "hgnc_long_data.rds", package = "matrispace",
                              mustWork = TRUE))
  map <- unique(hgnc[, c("prev_symbol", "symbol")])
  map <- map[!map$prev_symbol %in% hgnc$symbol, ]
  ambiguous <- duplicated(map$prev_symbol) | duplicated(map$prev_symbol, fromLast = TRUE)
  map <- map[!ambiguous, ]
  target <- map$symbol[match(features, map$prev_symbol)]
  target[features == "HSPC159"] <- "LGALSL"
  replace <- !is.na(target) & !target %in% features & !duplicated(target)
  features[replace] <- target[replace]
  features
}

#' Check canonical matrisome coverage in an assay
#'
#' Matches the six main categories against assay row names. A gene can be
#' present even when all its counts are zero. Functional and niche signatures
#' may also contain F8 and USH2A, which are outside the canonical set.
#'
#' @param features Unique gene symbols, typically the row names of an assay.
#' @return One row per canonical gene with the original assay feature and a
#'   logical `present` column. Use `sum(x$present)` for the number represented.
#' @export
matrisome_coverage <- function(features) {
  if (!is.character(features) || anyNA(features) || any(!nzchar(features)) ||
      anyDuplicated(features)) {
    stop("Supply unique, non-empty gene symbols.")
  }
  genes <- .get_ecm_genes()
  idx <- match(genes, .harmonize_symbols(features))
  data.frame(gene = genes, feature = features[idx], present = !is.na(idx))
}
