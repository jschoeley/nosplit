skip_if_not_installed("Epi")
skip_if_not_installed("popEpi")
data("nlog98", package = "nosplit", envir = environment())

# Each person's first episode starts at birth. Use one birth time per person
# and the same month-based ages in both implementations.
nlog98$birth <- nlog98$per[match(nlog98$ID, nlog98$ID)]

# A binary-exact, slightly offset ten-year grid avoids events on boundaries,
# where nosplit and popEpi use different event-counting conventions.
width <- 10 + 1 / 64
age_breaks <- seq(0, (max(nlog98$Tstopa) %/% width + 1) * width, width)
period_breaks <- seq(
  (min(nlog98$birth) %/% width) * width,
  ((max(nlog98$birth) + max(nlog98$Tstopa)) %/% width + 1) * width,
  width
)

actual <- NosplitAggregateLexis(
  nlog98, birth, Tstarta, OR, Tstopa, DES, lexis_width = width
)

states <- sort(unique(c(nlog98$OR, nlog98$DES)))
lexis <- Epi::Lexis(
  entry = list(age = nlog98$Tstarta, period = nlog98$birth + nlog98$Tstarta),
  exit = list(age = nlog98$Tstopa),
  entry.status = factor(nlog98$OR, levels = states),
  exit.status = factor(nlog98$DES, levels = states),
  data = data.frame(cohort = (nlog98$birth %/% width) * width),
  tol = 0
)
split <- popEpi::splitMulti(
  lexis, breaks = list(age = age_breaks, period = period_breaks)
)
reference <- as.data.frame(popEpi::aggre(
  split, by = list(orig = lex.Cst, cohort = cohort, period = period, age = age),
  type = "unique"
))
reference$orig <- as.character(reference$orig)
reference$triangle <- round(2 * reference$age / width + 1 +
  (reference$period - reference$cohort - reference$age) / width)

# popEpi omits empty cells. Complete the reference on an independently
# constructed grid, keeping all observed origin/cohort combinations.
origin_cohorts <- unique(data.frame(
  orig = nlog98$OR, cohort = (nlog98$birth %/% width) * width
))
grid <- merge(
  origin_cohorts, data.frame(triangle = seq_len(2 * (length(age_breaks) - 1)))
)
grid$age <- ((grid$triangle - 1) %/% 2) * width
grid$period <- grid$cohort + (grid$triangle %/% 2) * width
keys <- c("orig", "cohort", "triangle", "age", "period")
reference <- merge(grid, reference, by = keys, all = TRUE)
reference[is.na(reference)] <- 0

actual <- actual[order(actual$orig, actual$cohort, actual$triangle), ]
reference <- reference[order(reference$orig, reference$cohort, reference$triangle), ]
rownames(reference) <- NULL

test_that("nlog98 Lexis triangle keys agree with popEpi", {
  expect_equal(actual$orig, reference$orig)
  expect_equal(actual$cohort, reference$cohort)
  expect_equal(actual$triangle, reference$triangle)
  expect_equal(actual$age, reference$age)
  expect_equal(actual$period, reference$period)
})

test_that("nlog98 Lexis triangle exposure agrees with popEpi", {
  expect_true(all(abs(actual$O - reference$pyrs) < 1e-6))
  expect_equal(sum(actual$O), sum(nlog98$Tstopa - nlog98$Tstarta))
})

test_that("nlog98 cohort-age exposure agrees with popEpi", {
  actual_ca <- aggregate(O ~ orig + cohort + age, data = actual, FUN = sum)
  reference_ca <- aggregate(pyrs ~ orig + cohort + age, data = reference, FUN = sum)
  expect_equal(actual_ca$orig, reference_ca$orig)
  expect_equal(actual_ca$cohort, reference_ca$cohort)
  expect_equal(actual_ca$age, reference_ca$age)
  expect_true(all(abs(actual_ca$O - reference_ca$pyrs) < 1e-6))
})

test_that("nlog98 Lexis triangle censorings agree with popEpi", {
  expect_equal(
    actual$to_cens,
    rowSums(reference[grep("tocens$", names(reference))])
  )
})

# Diagonal continuation counts do not have the same meaning in both packages.
test_that("nlog98 Lexis triangle transitions to A agree with popEpi", {
  keep <- actual$orig != "A"
  expect_equal(
    actual$to_A[keep],
    rowSums(reference[grep("toA$", names(reference))])[keep]
  )
})

test_that("nlog98 Lexis triangle transitions to C agree with popEpi", {
  keep <- actual$orig != "C"
  expect_equal(
    actual$to_C[keep],
    rowSums(reference[grep("toC$", names(reference))])[keep]
  )
})

test_that("nlog98 Lexis triangle transitions to K agree with popEpi", {
  keep <- actual$orig != "K"
  expect_equal(
    actual$to_K[keep],
    rowSums(reference[grep("toK$", names(reference))])[keep]
  )
})

test_that("nlog98 Lexis triangle transitions to M agree with popEpi", {
  keep <- actual$orig != "M"
  expect_equal(
    actual$to_M[keep],
    rowSums(reference[grep("toM$", names(reference))])[keep]
  )
})
