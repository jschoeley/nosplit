test_that("boundary populations exclude episodes exiting at the boundary", {
  # One person changes A -> B at time 1, then returns to A at time 1.5.
  # Population at time 1 should be 0 for state A (which was just left),
  # and 1 for state B (which was just entered). This is under a definition where
  # P_k(x) measures the population in state k at time x where entry <= x < exit.
  # Occupancy time O should be 0.5 for each state in interval [1,2).
  episodes <- data.frame(
    t_in = c(0, 1, 1.5),
    d_in = c("A", "B", "A"),
    t_out = c(1, 1.5, 2.5),
    d_out = c("B", "A", "cens")
  )

  result <- NosplitAggregate(
    episodes, t_in, d_in, t_out, d_out, breaks = 0:3
  )
  boundary <- result[result$x == 1, ]
  boundary <- boundary[match(c("A", "B"), boundary$orig), ]

  expect_equal(boundary$O, c(0.5, 0.5))
  expect_equal(boundary$P, c(0, 1))
})
