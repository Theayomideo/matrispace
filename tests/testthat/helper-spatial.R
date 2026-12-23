spatial_fixture <- function() {
  spots <- paste0("spot", 1:12)
  counts <- rbind(COL1A1 = 1:12, S100A4 = rep(c(9, 2, 1, 4), 3))
  colnames(counts) <- spots
  obj <- Seurat::CreateSeuratObject(Matrix::Matrix(counts, sparse = TRUE))
  obj <- Seurat::NormalizeData(obj, verbose = FALSE)
  xy <- data.frame(x = rep(1:4, 3) + rep(c(0, 0.4, 0), each = 4),
                   y = rep(1:3, each = 4), row.names = spots)
  obj[["slice"]] <- SeuratObject::CreateFOV(coords = xy, type = "centroids",
                                            assay = "RNA", key = "slice_")
  obj
}
