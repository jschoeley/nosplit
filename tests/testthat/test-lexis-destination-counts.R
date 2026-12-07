test_that("Lexis aggregation counts absent cohort destinations as zero", {
  # Cohort 0 has an A -> B transition; cohort 1 only has A -> cens.
  episodes <- data.frame(
    birth = c(0.25, 0.25, 1.25),
    entry = c(0, 0.5, 0),
    exit = c(0.5, 1.5, 1.5),
    origin = c("A", "B", "A"),
    destination = c("B", "cens", "cens")
  )

  result <- NosplitAggregateLexis(
    episodes, birth, entry, origin, exit, destination
  )

  expect_equal(sum(result$to_B[result$cohort == 0 & result$orig == "A"]), 1)
  expect_equal(result$to_B[result$cohort == 1], rep(0, 4))
})
