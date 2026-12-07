skip_if_not_installed("Epi")
skip_if_not_installed("popEpi")
data("nlog98", package = "nosplit", envir = environment())
breaks <- seq(0, 60, 10)

# Match Epi/popEpi's right-closed event intervals.
actual <- NosplitAggregate(
  nlog98, Tstarta, OR, Tstopa, DES,
  breaks = breaks, closed_left = FALSE
)

states <- sort(unique(c(nlog98$OR, nlog98$DES)))
lexis <- Epi::Lexis(
  entry = list(x = nlog98$Tstarta),
  exit = list(x = nlog98$Tstopa),
  entry.status = factor(nlog98$OR, levels = states),
  exit.status = factor(nlog98$DES, levels = states),
  tol = 0
)
split <- popEpi::splitLexisDT(lexis, breaks = breaks, timeScale = "x")
reference <- as.data.frame(popEpi::aggre(
  split, by = list(orig = lex.Cst, x = x), type = "unique"
))

actual <- actual[order(actual$orig, actual$x), ]
reference <- reference[order(reference$orig, reference$x), ]
rownames(reference) <- NULL

test_that("nlog98 origin and age keys agree with popEpi", {
  expect_equal(actual$orig, as.character(reference$orig))
  expect_equal(actual$x, reference$x)
})

test_that("nlog98 exposure agrees with popEpi", {
  expect_true(all(abs(actual$O - reference$pyrs) < 1e-6))
})

test_that("nlog98 boundary populations agree with popEpi", {
  expect_equal(actual$P, reference$at.risk)
})

test_that("nlog98 total exits agree with popEpi", {
  expect_equal(actual$W, rowSums(reference[grep("^from", names(reference))]))
})

test_that("nlog98 censorings agree with popEpi", {
  # Keep cens as an explicit destination, separate from same-state events.
  expect_equal(
    actual$to_cens,
    rowSums(reference[grep("tocens$", names(reference))])
  )
})

# nosplit's counts include continuation into the same state, pop Epi's do not.
# so only compare between-state transitions for each destination.
test_that("nlog98 transitions to A agree with popEpi", {
  keep <- actual$orig != "A"
  expect_equal(
    actual$to_A[keep],
    rowSums(reference[grep("toA$", names(reference))])[keep]
  )
})

test_that("nlog98 transitions to C agree with popEpi", {
  keep <- actual$orig != "C"
  expect_equal(
    actual$to_C[keep],
    rowSums(reference[grep("toC$", names(reference))])[keep]
  )
})

test_that("nlog98 transitions to K agree with popEpi", {
  keep <- actual$orig != "K"
  expect_equal(
    actual$to_K[keep],
    rowSums(reference[grep("toK$", names(reference))])[keep]
  )
})

test_that("nlog98 transitions to M agree with popEpi", {
  keep <- actual$orig != "M"
  expect_equal(
    actual$to_M[keep],
    rowSums(reference[grep("toM$", names(reference))])[keep]
  )
})
