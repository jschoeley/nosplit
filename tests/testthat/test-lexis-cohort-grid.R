test_that("fractional cohort grids retain all observations", {
  data("nlog98", package = "nosplit", envir = environment())
  nlog98$birth <- nlog98$per[match(nlog98$ID, nlog98$ID)]

  result <- NosplitAggregateLexis(
    nlog98, birth, Tstarta, OR, Tstopa, DES, lexis_width = 9.9999
  )

  expect_false(anyNA(result$orig))
  expect_false(anyNA(result$O))
  expect_equal(sum(result$O), sum(nlog98$Tstopa - nlog98$Tstarta))
})
