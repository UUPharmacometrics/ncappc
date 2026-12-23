test_that("nca.npde preserves all rows for a single PDE column", {
  pdedata <- data.frame(ID = 1:6, A = (0:5) / 5)
  expected <- c(0, qnorm(c(0.2, 0.4, 0.6, 0.8)), 0)

  res_name <- nca.npde(pdedata = pdedata, pdecol = "A")
  expect_equal(names(res_name), c("ID", "npdeA"))
  expect_equal(res_name$ID, 1:6)
  expect_equal(res_name$npdeA, expected)

  res_idx <- nca.npde(pdedata = pdedata, pdecol = 2)
  expect_equal(res_idx, res_name)

  res_single_col_df <- nca.npde(pdedata = data.frame(A = (0:5) / 5), pdecol = NULL)
  expect_equal(names(res_single_col_df), "npdeA")
  expect_equal(res_single_col_df$npdeA, expected)
})

test_that("nca.npde computes NPDE across multiple PDE columns", {
  pdedata <- data.frame(A = (0:5) / 5, B = 1)
  expected_a <- c(0, qnorm(c(0.2, 0.4, 0.6, 0.8)), 0)

  res <- nca.npde(pdedata = pdedata, pdecol = c("A", "B"))
  expect_equal(names(res), c("npdeA", "npdeB"))
  expect_equal(res$npdeA, expected_a)
  expect_equal(res$npdeB, rep(0, 6))
})
