episodes <- data.frame(
  entry = c(0, 0.5), exit = c(0.5, 1.5),
  from = c("A", "B"), to = c("B", "cens"),
  birth = 2000, unused = NA
)

test_that("interval aggregation rejects missing entry times", {
  df <- episodes
  df$entry[1] <- NA
  expect_error(
    NosplitAggregate(df, entry, from, exit, to, breaks = 0:2),
    "must not contain NAs", fixed = TRUE
  )
})

test_that("interval aggregation rejects missing exit times", {
  df <- episodes
  df$exit[1] <- NA
  expect_error(
    NosplitAggregate(df, entry, from, exit, to, breaks = 0:2),
    "must not contain NAs", fixed = TRUE
  )
})

test_that("interval aggregation rejects missing origin states", {
  df <- episodes
  df$from[1] <- NA
  expect_error(
    NosplitAggregate(df, entry, from, exit, to, breaks = 0:2),
    "must not contain NAs", fixed = TRUE
  )
})

test_that("interval aggregation rejects missing destination states", {
  df <- episodes
  df$to[1] <- NA
  expect_error(
    NosplitAggregate(df, entry, from, exit, to, breaks = 0:2),
    "must not contain NAs", fixed = TRUE
  )
})

test_that("interval aggregation rejects zero-duration episodes", {
  df <- episodes
  df$exit[1] <- df$entry[1]
  expect_error(
    NosplitAggregate(df, entry, from, exit, to, breaks = 0:2),
    "must have t_out > t_in", fixed = TRUE
  )
})

test_that("interval aggregation rejects negative-duration episodes", {
  df <- episodes
  df$exit[1] <- -0.5
  expect_error(
    NosplitAggregate(df, entry, from, exit, to, breaks = 0:2),
    "must have t_out > t_in", fixed = TRUE
  )
})

test_that("interval aggregation allows shared boundaries and unrelated NAs", {
  expect_no_error(
    NosplitAggregate(episodes, entry, from, exit, to, breaks = 0:2)
  )
})

test_that("Lexis aggregation rejects missing entry times", {
  df <- episodes
  df$entry[1] <- NA
  expect_error(
    NosplitAggregateLexis(df, birth, entry, from, exit, to),
    "must not contain NAs", fixed = TRUE
  )
})

test_that("Lexis aggregation rejects missing exit times", {
  df <- episodes
  df$exit[1] <- NA
  expect_error(
    NosplitAggregateLexis(df, birth, entry, from, exit, to),
    "must not contain NAs", fixed = TRUE
  )
})

test_that("Lexis aggregation rejects missing origin states", {
  df <- episodes
  df$from[1] <- NA
  expect_error(
    NosplitAggregateLexis(df, birth, entry, from, exit, to),
    "must not contain NAs", fixed = TRUE
  )
})

test_that("Lexis aggregation rejects missing destination states", {
  df <- episodes
  df$to[1] <- NA
  expect_error(
    NosplitAggregateLexis(df, birth, entry, from, exit, to),
    "must not contain NAs", fixed = TRUE
  )
})

test_that("Lexis aggregation rejects zero-duration episodes", {
  df <- episodes
  df$exit[1] <- df$entry[1]
  expect_error(
    NosplitAggregateLexis(df, birth, entry, from, exit, to),
    "must have t_out > t_in", fixed = TRUE
  )
})

test_that("Lexis aggregation rejects negative-duration episodes", {
  df <- episodes
  df$exit[1] <- -0.5
  expect_error(
    NosplitAggregateLexis(df, birth, entry, from, exit, to),
    "must have t_out > t_in", fixed = TRUE
  )
})

test_that("Lexis aggregation allows shared boundaries and unrelated NAs", {
  expect_no_error(
    NosplitAggregateLexis(episodes, birth, entry, from, exit, to)
  )
})

time_episodes <- data.frame(
  entry = c(0, 0.5), exit = c(0.5, 1.5),
  from = c("A", "B"), to = c("B", "cens"), birth = 2000
)

test_that("interval aggregation rejects character entry times", {
  df <- time_episodes
  df$entry <- as.character(df$entry)
  expect_error(
    NosplitAggregate(df, entry, from, exit, to, breaks = 0:2),
    "Episode times must be numeric and finite.", fixed = TRUE
  )
})

test_that("interval aggregation rejects character exit times", {
  df <- time_episodes
  df$exit <- as.character(df$exit)
  expect_error(
    NosplitAggregate(df, entry, from, exit, to, breaks = 0:2),
    "Episode times must be numeric and finite.", fixed = TRUE
  )
})

test_that("interval aggregation rejects factor entry times", {
  df <- time_episodes
  df$entry <- factor(df$entry)
  expect_error(
    NosplitAggregate(df, entry, from, exit, to, breaks = 0:2),
    "Episode times must be numeric and finite.", fixed = TRUE
  )
})

test_that("interval aggregation rejects factor exit times", {
  df <- time_episodes
  df$exit <- factor(df$exit)
  expect_error(
    NosplitAggregate(df, entry, from, exit, to, breaks = 0:2),
    "Episode times must be numeric and finite.", fixed = TRUE
  )
})

test_that("interval aggregation rejects infinite entry times", {
  df <- time_episodes
  df$entry[1] <- -Inf
  expect_error(
    NosplitAggregate(df, entry, from, exit, to, breaks = 0:2),
    "Episode times must be numeric and finite.", fixed = TRUE
  )
})

test_that("interval aggregation rejects infinite exit times", {
  df <- time_episodes
  df$exit[1] <- Inf
  expect_error(
    NosplitAggregate(df, entry, from, exit, to, breaks = 0:2),
    "Episode times must be numeric and finite.", fixed = TRUE
  )
})

test_that("interval aggregation accepts integer times", {
  df <- time_episodes
  df$entry <- c(0L, 1L)
  df$exit <- c(1L, 2L)
  expect_no_error(
    NosplitAggregate(df, entry, from, exit, to, breaks = 0:3)
  )
})

test_that("Lexis aggregation rejects character entry times", {
  df <- time_episodes
  df$entry <- as.character(df$entry)
  expect_error(
    NosplitAggregateLexis(df, birth, entry, from, exit, to),
    "Episode times must be numeric and finite.", fixed = TRUE
  )
})

test_that("Lexis aggregation rejects character exit times", {
  df <- time_episodes
  df$exit <- as.character(df$exit)
  expect_error(
    NosplitAggregateLexis(df, birth, entry, from, exit, to),
    "Episode times must be numeric and finite.", fixed = TRUE
  )
})

test_that("Lexis aggregation rejects factor entry times", {
  df <- time_episodes
  df$entry <- factor(df$entry)
  expect_error(
    NosplitAggregateLexis(df, birth, entry, from, exit, to),
    "Episode times must be numeric and finite.", fixed = TRUE
  )
})

test_that("Lexis aggregation rejects factor exit times", {
  df <- time_episodes
  df$exit <- factor(df$exit)
  expect_error(
    NosplitAggregateLexis(df, birth, entry, from, exit, to),
    "Episode times must be numeric and finite.", fixed = TRUE
  )
})

test_that("Lexis aggregation rejects infinite entry times", {
  df <- time_episodes
  df$entry[1] <- -Inf
  expect_error(
    NosplitAggregateLexis(df, birth, entry, from, exit, to),
    "Episode times must be numeric and finite.", fixed = TRUE
  )
})

test_that("Lexis aggregation rejects infinite exit times", {
  df <- time_episodes
  df$exit[1] <- Inf
  expect_error(
    NosplitAggregateLexis(df, birth, entry, from, exit, to),
    "Episode times must be numeric and finite.", fixed = TRUE
  )
})

test_that("Lexis aggregation accepts integer times", {
  df <- time_episodes
  df$entry <- c(0L, 1L)
  df$exit <- c(1L, 2L)
  expect_no_error(
    NosplitAggregateLexis(df, birth, entry, from, exit, to)
  )
})

test_that("interval aggregation rejects character breaks", {
  expect_error(
    NosplitAggregate(episodes, entry, from, exit, to, breaks = c("0", "2")),
    "breaks must be numeric", fixed = TRUE
  )
})

test_that("interval aggregation rejects empty breaks", {
  expect_error(
    NosplitAggregate(episodes, entry, from, exit, to, breaks = numeric(0)),
    "contain at least two values", fixed = TRUE
  )
})

test_that("interval aggregation rejects a single break", {
  expect_error(
    NosplitAggregate(episodes, entry, from, exit, to, breaks = 0),
    "contain at least two values", fixed = TRUE
  )
})

test_that("interval aggregation rejects missing breaks", {
  expect_error(
    NosplitAggregate(episodes, entry, from, exit, to, breaks = c(0, NA, 2)),
    "breaks must be numeric, finite", fixed = TRUE
  )
})

test_that("interval aggregation rejects infinite breaks", {
  expect_error(
    NosplitAggregate(episodes, entry, from, exit, to, breaks = c(0, Inf)),
    "breaks must be numeric, finite", fixed = TRUE
  )
})

test_that("interval aggregation rejects duplicate breaks", {
  expect_error(
    NosplitAggregate(episodes, entry, from, exit, to, breaks = c(0, 1, 1, 2)),
    "strictly increasing", fixed = TRUE
  )
})

test_that("interval aggregation rejects decreasing breaks", {
  expect_error(
    NosplitAggregate(episodes, entry, from, exit, to, breaks = c(2, 1, 0)),
    "strictly increasing", fixed = TRUE
  )
})

test_that("interval aggregation rejects unsorted breaks", {
  expect_error(
    NosplitAggregate(episodes, entry, from, exit, to, breaks = c(0, 2, 1, 3)),
    "strictly increasing", fixed = TRUE
  )
})

test_that("interval aggregation accepts two breaks", {
  expect_no_error(
    NosplitAggregate(episodes, entry, from, exit, to, breaks = c(0, 2))
  )
})

test_that("interval aggregation accepts unequal interval widths", {
  expect_no_error(
    NosplitAggregate(episodes, entry, from, exit, to, breaks = c(0, 0.75, 2))
  )
})

test_that("disabling interval validation preserves valid results", {
  expect_equal(
    NosplitAggregate(episodes, entry, from, exit, to,
                     breaks = 0:2, validate = FALSE),
    NosplitAggregate(episodes, entry, from, exit, to, breaks = 0:2)
  )
})

test_that("disabling Lexis validation preserves valid results", {
  expect_equal(
    NosplitAggregateLexis(episodes, birth, entry, from, exit, to,
                          validate = FALSE),
    NosplitAggregateLexis(episodes, birth, entry, from, exit, to)
  )
})

test_that("interval validation can skip both validators", {
  local_mocked_bindings(
    ValidateEpisodes = function(...) stop("episode validation called"),
    ValidateBreaks = function(...) stop("break validation called")
  )
  expect_no_error(
    NosplitAggregate(episodes, entry, from, exit, to,
                     breaks = 0:2, validate = FALSE)
  )
})

test_that("Lexis validation can skip validators including nested calls", {
  local_mocked_bindings(
    ValidateEpisodes = function(...) stop("episode validation called"),
    ValidateBreaks = function(...) stop("break validation called")
  )
  expect_no_error(
    NosplitAggregateLexis(episodes, birth, entry, from, exit, to,
                          validate = FALSE)
  )
})
