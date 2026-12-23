# Tests for spatial analysis functions

test_that("compute_lisa runs on bundled Visium object", {
  skip_if_not_installed("Seurat")

  test_path <- system.file("testdata", "test_seurat.rds", package = "matrispace")
  skip_if(test_path == "", "bundled test_seurat.rds not available")

  obj <- readRDS(test_path)
  coords <- Seurat::GetTissueCoordinates(obj)
  result <- compute_lisa(obj, "COL1A1", "gene", "S100A4", "gene")

  expect_s3_class(result, "data.frame")
  expect_equal(nrow(result), ncol(obj))
  expect_true(all(c("feature1", "feature2", "LISA") %in% colnames(result)))
  expect_equal(result$row, coords[rownames(result), "imagerow"])
  expect_equal(result$col, coords[rownames(result), "imagecol"])
  expect_setequal(unique(result$LISA), c("High.High", "Low.Low", "High.Low", "Low.High"))
})

test_that("LISA uses the centroids of a Seurat field of view", {
  obj <- spatial_fixture()
  coords <- Seurat::GetTissueCoordinates(obj)
  result <- compute_lisa(obj, "COL1A1", "gene", "S100A4", "gene")
  expect_equal(result$col, coords$x[match(rownames(result), coords$cell)])
  expect_equal(result$row, coords$y[match(rownames(result), coords$cell)])
  expect_gt(length(unique(result$LISA)), 1L)
})

test_that("compute_morans_i returns NULL without MERINGUE", {
  skip_if_not_installed("Seurat")
  skip_if(requireNamespace("MERINGUE", quietly = TRUE),
          "MERINGUE installed; this test covers the missing-dependency path")

  counts <- Matrix::Matrix(matrix(seq_len(100), 10, 10), sparse = TRUE)
  rownames(counts) <- paste0("Gene", 1:10)
  colnames(counts) <- paste0("Cell", 1:10)
  obj <- Seurat::CreateSeuratObject(counts = counts)

  expect_warning(result <- compute_morans_i(obj), "MERINGUE")
  expect_null(result)
})

test_that("Moran's I uses image coordinates and drops the same spots on both axes", {
  skip_if_not_installed("MERINGUE")
  skip_if_not_installed("Seurat")

  obj <- spatial_fixture()
  coords <- Seurat::GetTissueCoordinates(obj)
  xy <- coords[match(colnames(obj), coords$cell), c("x", "y")]
  rownames(xy) <- colnames(obj)
  weights <- MERINGUE::getSpatialNeighbors(as.matrix(xy))
  scores <- setNames(xy$x, colnames(obj))
  scores[c(1, 7)] <- c(NA, Inf)
  obj$collagens_score <- scores
  obj$unrelated_score <- seq_along(scores)

  keep <- is.finite(scores)
  expected <- MERINGUE::moranTest(scores[keep], weights[keep, keep])
  result <- compute_morans_i(obj)
  expect_identical(result$category, "collagens_score")
  expect_equal(result$morans_I, expected[["observed"]])
  expect_equal(result$p_value, expected[["p.value"]])

  obj$test_robust_score <- scores
  expect_identical(compute_morans_i(obj)$category, "test_robust_score")
})
