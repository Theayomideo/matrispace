test_that("coverage counts canonical genes once and retains the input symbols", {
  coverage <- matrisome_coverage(c("SSPO", "HSPC159", "LGALSL", "F8", "USH2A"))
  expect_equal(nrow(coverage), 1027L)
  expect_setequal(coverage$gene[coverage$present], c("SSPOP", "LGALSL"))
  expect_equal(coverage$feature[coverage$gene == "SSPOP"], "SSPO")
  expect_equal(coverage$feature[coverage$gene == "LGALSL"], "LGALSL")
  expect_equal(.harmonize_symbols(c("CFAG", "HSPC159")), c("CFAG", "LGALSL"))
  expect_error(matrisome_coverage(c("SSPO", "SSPO")), "unique")
})
