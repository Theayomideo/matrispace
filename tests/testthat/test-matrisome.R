# Tests for matrisome scoring functions

test_that("matrisome_db loads correctly", {
  data(matrisome_db)
  expect_s3_class(matrisome_db, "data.frame")
  expect_true("gene" %in% colnames(matrisome_db))
  expect_gt(nrow(matrisome_db), 1000)
})

test_that("matrisome_signatures loads correctly", {
  data(matrisome_signatures)
  expect_type(matrisome_signatures, "list")
  expect_gt(length(matrisome_signatures), 20)
  expect_true(all(sapply(matrisome_signatures, is.character)))
})

test_that("ecm_signatures loads correctly", {
  data(ecm_signatures)
  expect_type(ecm_signatures, "list")
  expect_true("Vascular" %in% names(ecm_signatures))
  expect_true("Basement" %in% names(ecm_signatures))
  expect_true("Interstitial" %in% names(ecm_signatures))
})

test_that("translate_signatures handles empty input", {
  skip_if_not_installed("Seurat")

  # Create minimal Seurat object
  counts <- Matrix::Matrix(matrix(seq_len(100), 10, 10), sparse = TRUE)
  rownames(counts) <- paste0("Gene", 1:10)
  colnames(counts) <- paste0("Cell", 1:10)
  obj <- Seurat::CreateSeuratObject(counts = counts)

  expect_length(translate_signatures(obj, list()), 0)
  expect_length(translate_signatures(obj, list(test = "COL1A1")), 0)
})

test_that("expression metrics align counts to spots and count matched aliases once", {
  obj <- readRDS(system.file("testdata", "test_seurat.rds", package = "matrispace"))
  counts <- matrix(seq_len(ncol(obj)), 1, dimnames = list("APM-1", rev(colnames(obj))))
  result <- compute_expression_metrics(c("ADIPOQ", "APM-1"), obj, "test", counts)
  expect_equal(result$spot, colnames(obj))
  expect_equal(result$base_counts, rev(seq_len(ncol(obj))))
  expect_error(compute_expression_metrics("ADIPOQ", obj, "test", counts[, -1, drop = FALSE]),
               "uniquely identify")
})

test_that("prepare_object fills missing signatures without replacing existing scores", {
  counts <- matrix(seq_len(30), 3, dimnames = list(c("COL1A1", "AGRN", "DCN"), letters[1:10]))
  obj <- Seurat::CreateSeuratObject(counts = Matrix::Matrix(counts, sparse = TRUE))
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  obj$ecm_niche <- "test"
  obj$collagens_score <- 0.125
  obj$Interstitial_UCell <- 0.75
  result <- prepare_object(obj, list(collagens = "COL1A1", proteoglycans = "DCN"),
                           list(Interstitial = "COL1A1", Basement = "AGRN"), verbose = FALSE)
  expect_true(all(result$collagens_score == 0.125))
  expect_true(all(result$Interstitial_UCell == 0.75))
  expect_true(all(c("proteoglycans_score", "Basement_UCell") %in% names(result[[]])))
})

test_that("palette_annotation returns valid colors", {
  colors <- palette_annotation(c("A", "B", "C", "not.assigned"))
  expect_length(colors, 4)
  expect_true(all(grepl("^#", colors)))
  expect_equal(unname(colors["not.assigned"]), "#7f7f7f")
})

test_that("palette_ecm returns correct domain colors", {
  colors <- palette_ecm(c("Vascular ECM", "Basement ECM", "Interstitial ECM", "not.assigned"))
  expect_length(colors, 4)
  expect_true(grepl("#d42626", colors["Vascular ECM"]))
  expect_true(grepl("#6a3d9a", colors["Basement ECM"]))
  expect_true(grepl("#2b9e2b", colors["Interstitial ECM"]))
})
