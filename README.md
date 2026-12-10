

# nosplit <img src="logo/png_output/logo.png" align="right" width="150" height="173" alt="nosplit logo" />

Jonas Schöley
[![ORCID](https://info.orcid.org/wp-content/uploads/2019/11/orcid_16x16.png)](https://orcid.org/0000-0002-3340-8518)
[jschoeley.com](https://www.jschoeley.com/)

`nosplit` implements an efficient algorithm to compute multi-state
occurrence-exposure tables from individual event history data.

## Problem description

Reconstructing the health or labor market history of every person in a
population register can easily produce a data set with hundreds of
millions of rows, one for each time a person transitioned from one state
to another. Aggregating this individual level data into time intervals
is often a necessity both due to an interest in empirical
occurrence-exposure rates and due to the prohibitive computational costs
of fitting models to the individual level data set.

The state-of-the-art for aggregation of multistate life history data
into age-period and cohort intervals is the “split-aggregate” method
whereby first the individual level data-set is expanded into a single
row per individual per time interval visited and then transition counts
and state occupancy times per time interval are calculated from this
expanded data set. The split step expands an already large data set even
further and thus can be extremely costly in memory usage and processor
time.

## Solution

I present an episode-split free method to aggregate multi-state
life-history data into time intervals. The “nosplit-aggregate” method
first produces summary tables from the unaltered individual level data
set and then derives the interval and state specific risk sets, exposure
times and transition counts via elementary calculations on the
aggregated tables.

## Installation

You can install the development version of nosplit from
[GitHub](https://github.com/) with:

``` r
# install.packages("pak")
pak::pak("jschoeley/nosplit")
```

## Demonstration

We demonstrate how to use the `NosplitAggregate()` function to aggregate
individual level survival data across a range of situations. We validate
the correctness and performance of `NosplitAggregate()` against the
aggregation routines implemented in the `Epi` and `popEpi` packages,
which require the data to be episode-split prior to aggregation.

``` r
# I've implemented the aggregation algorithm in dplyr
library(nosplit)
library(dplyr)
library(tidyr)
library(tibble)
library(purrr)
library(ggplot2)
library(rlang)

# these packages implement the episode split method
# of aggregation and serve as benchmark
library(Epi)
library(popEpi)

# for speed comparison
library(microbenchmark)
```

### Left-truncation and right-censoring

`NosplitAggregate()` can be used to quickly estimate cohort life tables
from survival data subject to left truncation and right censoring.

First we simulate 10,000 survival times drawn from a Weibull
distribution which are subject to random left truncation and right
censoring.

``` r
# 10,000 simulated survival times
N = 1e4

# "true" survival and hazard curves corresponding to simulated data
true_dat <-
  tribble(
    ~orig, ~dest, ~dist, ~shape, ~scale,
    'alive', 'censored', 'gamma', 0.5, 20,
    'alive', 'dead', 'weibull', 1.5, 20,
  ) %>%
  group_by(orig, dest) %>%
  group_modify(
    ~ tibble(
      x = seq(0, 100, 0.1),
      s = 1-get(paste0('p',.$dist))(x, shape = .$shape, scale = .$scale),
      h = get(paste0('d',.$dist))(x, shape = .$shape, scale = .$scale)/s
    )
  )

sim_dat <-
  tibble(
    # event time
    t_event = rweibull(N, shape = 1.5, scale = 20),
    # censoring time
    t_cens = rgamma(N, shape = 0.5, scale = 20),
    # entry time
    t_in = rexp(N, 0.1),
    # entry state
    d_in = 'alive',
    # exit state
    d_out = ifelse(t_event < t_cens, 'dead', 'censored'),
    # survival time
    t_out = ifelse(d_out == 'dead', t_event, t_cens)
  ) %>%
  select(t_in, d_in, t_out, d_out) %>%
  # left truncation
  filter(
    t_out >= t_in
  )

sim_dat
```

    # A tibble: 3,602 × 4
          t_in d_in  t_out d_out   
         <dbl> <chr> <dbl> <chr>   
     1  0.238  alive  3.48 censored
     2  0.0736 alive  5.08 dead    
     3  0.673  alive  8.57 dead    
     4  1.03   alive  8.12 censored
     5  3.06   alive 25.1  dead    
     6  6.77   alive  6.91 censored
     7  4.12   alive  7.63 dead    
     8  1.34   alive  2.57 censored
     9  2.80   alive  3.88 censored
    10 12.2    alive 30.5  dead    
    # ℹ 3,592 more rows

Using the `NosplitAggregate()` function we calculate a single-decrement
cohort life-table.

``` r
# aggregate individual level transitions
lt <-
  NosplitAggregate(
    sim_dat, t_in, d_in, t_out, d_out,
    breaks = c(0, 1, 5, 10, seq(20, 100, 20)),
    wide = FALSE
  )
lt
```

    # A tibble: 14 × 10
       orig  dest         j     x     n     Z     W     P       O   W_k
       <chr> <chr>    <int> <dbl> <dbl> <int> <int> <dbl>   <dbl> <int>
     1 alive censored     1     0     1   797    63     0  392.      58
     2 alive dead         1     0     1   797    63     0  392.       5
     3 alive censored     2     1     4  1711   763   734 5568.     610
     4 alive dead         2     1     4  1711   763   734 5568.     153
     5 alive censored     3     5     5   738   999  1682 8018.     653
     6 alive dead         3     5     5   738   999  1682 8018.     346
     7 alive censored     4    10    10   325  1274  1421 9138.     669
     8 alive dead         4    10    10   325  1274  1421 9138.     605
     9 alive censored     5    20    20    31   477   472 3159.     187
    10 alive dead         5    20    20    31   477   472 3159.     290
    11 alive censored     6    40    20     0    25    26  133.       6
    12 alive dead         6    40    20     0    25    26  133.      19
    13 alive censored     7    60    20     0     1     1    6.49     0
    14 alive dead         7    60    20     0     1     1    6.49     1

Using the piecewise-exponential assumption, we can estimate the original
hazard and survivorship functions from the aggregated counts. Note that
estimated hazards in the highest age group can deviate quite a bit from
the true values, due to low sample sizes.

``` r
# estimate true versus estimated survival and hazard from
# aggregated counts, assuming a piecewise exponential model
lt_pwe <-
  lt %>%
  group_by(dest) %>%
  mutate(
    m = W_k/O,
    p = exp(-m*n),
    l = c(1, cumprod(head(p, -1)))
  )

# true vs. estimated survival
ggplot(lt_pwe) +
  geom_line(
    aes(x = x, y = s, group = dest),
    data = true_dat, color = 'red'
  ) +
  geom_point(aes(x = x, y = l)) +
  facet_wrap(~dest)
```

![](README_files/figure-commonmark/plot-surv-lt-rc-1.png)

``` r
# true vs. estimated hazard
ggplot(lt_pwe) +
  geom_line(
    aes(x = x, y = h, group = dest),
    data = true_dat, color = 'red'
  ) +
  geom_segment(aes(x = x, xend = x+n, y = m, yend = m)) +
  facet_wrap(~dest)
```

![](README_files/figure-commonmark/plot-surv-lt-rc-2.png)

### Multiple decrements

Here we simulate an independent competing risks scenario with 4 ways of
exiting the population under observation (including censoring). The data
are subject to left-truncation.

``` r
N = 1e4

# true cause specific hazards and survival
true_dat <-
  tribble(
    ~orig, ~dest, ~dist, ~shape, ~scale,
    'alive', 0, 'gamma', 0.5, 20,
    'alive', 1, 'weibull', 1.5, 20,
    'alive', 2, 'weibull', 1.5, 15,
    'alive', 3, 'weibull', 0.9, 20
  ) %>%
  group_by(orig, dest) %>%
  group_modify(
    ~ tibble(
      x = seq(0, 100, 0.1),
      s = 1-get(paste0('p',.$dist))(x, shape = .$shape, scale = .$scale),
      h = get(paste0('d',.$dist))(x, shape = .$shape, scale = .$scale)/s
    )
  )

sim_dat <-
  tibble(
    # censoring time
    t0 = rgamma(N, shape = 0.5, scale = 20),
    # time events 1:3
    t1 = rweibull(N, shape = 1.5, scale = 20),
    t2 = rweibull(N, shape = 1.5, scale = 15),
    t3 = rweibull(N, shape = 0.9, scale = 20),
    # entry time
    t_in = rexp(N, 0.1),
    # entry state
    d_in = 'alive',
    # exit state
    d_out = apply(cbind(t0, t1, t2, t3), 1, which.min)-1,
    # survival time
    t_out = pmin.int(t0, t1, t2, t3)
  ) %>%
  # some left truncation
  filter(
    t_out >= t_in
  ) %>%
  select(t_in, d_in, t_out, d_out)

sim_dat
```

    # A tibble: 2,594 × 4
           t_in d_in  t_out d_out
          <dbl> <chr> <dbl> <dbl>
     1 11.7     alive 13.9      0
     2  1.88    alive  2.79     0
     3  2.83    alive  4.62     0
     4  0.00266 alive  2.49     0
     5  3.98    alive 14.5      1
     6  4.38    alive  7.50     1
     7  0.572   alive  3.84     3
     8  6.08    alive  7.76     0
     9  4.80    alive 11.9      2
    10  0.241   alive  4.30     3
    # ℹ 2,584 more rows

Once again we aggregate the data using `NosplitAggregate()` and
approximate the true survival curve using the piecewise-exponential
assumption.

``` r
# aggregate individual level transitions
lt <-
  NosplitAggregate(
    sim_dat, t_in, d_in, t_out, d_out,
    breaks = c(0, 1, 5, 10, seq(20, 100, 20)),
    wide = FALSE
  )
lt
```

    # A tibble: 20 × 10
       orig   dest     j     x     n     Z     W     P     O   W_k
       <chr> <dbl> <int> <dbl> <dbl> <int> <int> <dbl> <dbl> <int>
     1 alive     0     1     0     1   820   116     0  396.    71
     2 alive     1     1     0     1   820   116     0  396.     7
     3 alive     2     1     0     1   820   116     0  396.     9
     4 alive     3     1     0     1   820   116     0  396.    29
     5 alive     0     2     1     4  1329  1008   704 4148.   472
     6 alive     1     2     1     4  1329  1008   704 4148.   125
     7 alive     2     2     1     4  1329  1008   704 4148.   183
     8 alive     3     2     1     4  1329  1008   704 4148.   228
     9 alive     0     3     5     5   380   929  1025 3790.   335
    10 alive     1     3     5     5   380   929  1025 3790.   162
    11 alive     2     3     5     5   380   929  1025 3790.   235
    12 alive     3     3     5     5   380   929  1025 3790.   197
    13 alive     0     4    10    10    65   497   476 1883.   134
    14 alive     1     4    10    10    65   497   476 1883.   111
    15 alive     2     4    10    10    65   497   476 1883.   155
    16 alive     3     4    10    10    65   497   476 1883.    97
    17 alive     0     5    20    20     0    44    44  129.     7
    18 alive     1     5    20    20     0    44    44  129.    12
    19 alive     2     5    20    20     0    44    44  129.    15
    20 alive     3     5    20    20     0    44    44  129.    10

Here are the estimated hazards and survival curves against their true
counterparts.

``` r
# estimate true versus estimated survival and hazard from
# aggregated counts, assuming a piecewise exponential model
lt_pwe <-
  lt %>%
  group_by(dest) %>%
  mutate(
    m = W_k/O,
    p = exp(-m*n),
    l = c(1, cumprod(head(p, -1)))
  )

# true vs. estimated survival
ggplot(lt_pwe) +
  geom_line(
    aes(x = x, y = s, group = dest),
    data = true_dat, color = 'red'
  ) +
  geom_point(aes(x = x, y = l)) +
  facet_wrap(~dest)
```

![](README_files/figure-commonmark/plot-surv-md-1.png)

``` r
# true vs. estimated hazard
ggplot(lt_pwe) +
  geom_line(
    aes(x = x, y = h, group = dest),
    data = true_dat, color = 'red'
  ) +
  geom_segment(aes(x = x, xend = x+n, y = m, yend = m)) +
  facet_wrap(~dest)
```

![](README_files/figure-commonmark/plot-surv-md-2.png)

### Multiple entry-states

Same as before (independent competing risks, left-truncation,
right-censoring), but now we simulate data with two different entry
states and survival times depending on the entry state.

``` r
N = 1e4

# true cause and entry state specific hazards and survival
true_dat <-
  tribble(
    ~orig, ~dest, ~dist, ~shape, ~scale,
    'low', 0, 'gamma', 0.5, 20,
    'low', 1, 'weibull', 1.5, 20,
    'low', 2, 'weibull', 1.5, 10,
    'low', 3, 'weibull', 0.9, 20,
    'high', 0, 'gamma', 0.5, 20,
    'high', 1, 'weibull', 1.5, 30,
    'high', 2, 'weibull', 1.5, 15,
    'high', 3, 'weibull', 0.9, 25
  ) %>%
  group_by(orig, dest) %>%
  group_modify(
    ~ tibble(
      x = seq(0, 100, 0.1),
      s = 1-get(paste0('p',.$dist))(x, shape = .$shape, scale = .$scale),
      h = get(paste0('d',.$dist))(x, shape = .$shape, scale = .$scale)/s
    )
  )

sim_dat <-
  tibble(
    # entry state
    d_in = sample(c('low', 'high'), N, replace = TRUE)
  ) %>% 
  group_by(d_in) %>%
  mutate(
    # censoring time
    t0 = rgamma(n(), shape = 0.5, scale = 20),
    # time events 1:3
    t1 = rweibull(n(), shape = 1.5,
                  scale = if(d_in[1] == 'low') 20 else 30),
    t2 = rweibull(n(), shape = 1.5,
                  scale = if(d_in[1] == 'low') 10 else 15),
    t3 = rweibull(n(), shape = 0.9,
                  scale = if(d_in[1] == 'low') 20 else 25),
    # entry time
    t_in = rexp(n(), 0.1),
    # exit state
    d_out = apply(cbind(t0, t1, t2, t3), 1, which.min)-1,
    # survival time
    t_out = pmin.int(t0, t1, t2, t3)
  ) %>%
  ungroup() %>%
  # some left truncation
  filter(
    t_out >= t_in
  ) %>%
  select(t_in, d_in, t_out, d_out)

sim_dat
```

    # A tibble: 2,562 × 4
        t_in d_in  t_out d_out
       <dbl> <chr> <dbl> <dbl>
     1 0.662 high   3.18     0
     2 3.04  low   13.2      2
     3 1.65  high   6.74     3
     4 0.148 low    9.67     3
     5 4.52  high   5.52     0
     6 0.116 low    6.42     0
     7 1.22  low    1.57     0
     8 1.81  low    8.68     0
     9 1.26  low    2.68     2
    10 5.20  high   5.46     3
    # ℹ 2,552 more rows

Aggregate…

``` r
# aggregate individual level transitions
lt <-
  NosplitAggregate(
    sim_dat, t_in, d_in, t_out, d_out,
    breaks = c(0, 1, 5, 10, seq(20, 100, 20)),
    wide = FALSE
  )
lt
```

    # A tibble: 40 × 10
       orig   dest     j     x     n     Z     W     P     O   W_k
       <chr> <dbl> <int> <dbl> <dbl> <int> <int> <dbl> <dbl> <int>
     1 high      0     1     0     1   362    63     0  177.    41
     2 high      1     1     0     1   362    63     0  177.     1
     3 high      2     1     0     1   362    63     0  177.     5
     4 high      3     1     0     1   362    63     0  177.    16
     5 high      0     2     1     4   715   442   299 2054.   226
     6 high      1     2     1     4   715   442   299 2054.    32
     7 high      2     2     1     4   715   442   299 2054.    88
     8 high      3     2     1     4   715   442   299 2054.    96
     9 high      0     3     5     5   253   505   572 2300.   180
    10 high      1     3     5     5   253   505   572 2300.    62
    # ℹ 30 more rows

… and estimate survival from the aggregated data via PWE under
assumption of independent decrements.

``` r
# estimated versus true survival
lt %>%
  group_by(orig, dest) %>%
  mutate(
    m = W_k/O,
    p = exp(-m*n),
    l = c(1, cumprod(head(p, -1)))
  ) %>%
  ggplot() +
  geom_line(
    aes(x = x, y = s, color = orig),
    data = true_dat
  ) +
  geom_point(
    aes(
      x = x, y = l, color = orig
    )
  ) +
  facet_wrap(
    ~dest
  )
```

![](README_files/figure-commonmark/plot-surv-me-1.png)

### Full multi-state

Simulating true multi-state data where the number of transitions is not
fixed is not trivial and I won’t implement it here. Instead I’ll use a
small example dataset – `nlog98` – on life histories in the Netherlands,
aggregate it with my algorithm and compare the results to the
episode-split approach implemented in the `Epi` and `popEpi` packages.

``` r
data("nlog98", package = "nosplit")
```

The individual level data in `nlog98` specifies origin `OR` and
destination `DES` states and associated ages at entry `Tstarta` and exit
`Tstopa`. As a second timescale the year at entry is given `per`. The
`ID` variable identifies individuals.

The events and implied exposure times can easily be aggregated using
`NosplitAggregate()`.

``` r
lt_nosplit <-
  NosplitAggregate(
    nlog98,
    t_in = Tstarta, t_out = Tstopa,
    d_in = OR, d_out = DES,
    breaks = seq(0, 60, 9.99),
    wide = FALSE, drop0exp = FALSE
  )
```

From the aggregated data we estimate the state to state transition rates
within an age group. In the multi-state case the calculation of survival
curves is more complicated compared to the simple independent risks
cases before and we won’t demonstrate it here.

``` r
# transition rates
lt_nosplit %>%
  mutate(
    m = ifelse(O==0, 0, W_k/O)
  ) %>%
  ggplot(aes(x = x, y = m, color = dest)) +
  geom_point() +
  geom_line() +
  facet_grid(orig~dest, labeller = 'label_both') +
  scale_y_log10()
```

![](README_files/figure-commonmark/unnamed-chunk-1-1.png)

We can easily calculate the state distribution by age.

``` r
# state prevalence by age
lt_nosplit %>%
  pivot_wider(names_from = dest, values_from = W_k, names_sort = TRUE) %>%
  group_by(j) %>%
  mutate(
    prevalence = O/sum(O)
  ) %>%
  ggplot(aes(x = x, y = prevalence, color = orig)) +
  geom_line() +
  geom_point()
```

![](README_files/figure-commonmark/unnamed-chunk-2-1.png)

#### Validate against `popEpi`

Below is an implementation of a survival time aggregation function based
upon the functionality provided by the `Epi` and `popEpi` packages. It
requires an episode split of the data (`splitLexisDT`) prior to
aggregation (`aggre`).

``` r
# Aggregate transitions counts and state occupancy times over time intervals
PopEpiAggregate <- function (df, t_in, t_out, d_in, d_out, breaks) {
  v <- enquos(t_in=t_in, t_out=t_out, d_in=d_in, d_out=d_out)
  states <- sort(unique(c(pull(df, !!v$d_in), pull(df, !!v$d_out))))
  Lexis(
    entry = list(x = pull(df, !!v$t_in)),
    exit = list(x = pull(df, !!v$t_out)),
    entry.status = factor(pull(df, !!v$d_in), levels = states),
    exit.status = factor(pull(df, !!v$d_out), levels = states),
    tol = 0
  ) %>%
    splitLexisDT(breaks = breaks, timeScale = 'x') %>%
    aggre(by = list(orig = lex.Cst, x = x), type = 'unique') %>%
    as.data.frame()
}
```

Aggregate `nlog98` via the `nosplit` and via the `popEpi` approach.

``` r
microbenchmark(list = alist(
  nosplit = {
  lt_nosplit <-
    NosplitAggregate(
      nlog98,
      t_in = Tstarta, t_out = Tstopa,
      d_in = OR, d_out = DES,
      breaks = seq(0, 60, 10),
      drop0exp = TRUE,
      closed_left = FALSE
    )    
  },
  popepi = {
      lt_epi <-
    PopEpiAggregate(
      nlog98,
      t_in = Tstarta, t_out = Tstopa,
      d_in = OR, d_out = DES,
      breaks = seq(0, 60, 10)
    )
  }
), times = 3)
```

    Unit: milliseconds
        expr      min       lq     mean   median       uq      max neval
     nosplit 35.38288 36.02409 38.44109 36.66529 39.97019 43.27509     3
      popepi 28.69353 30.29852 37.03940 31.90351 41.21233 50.52115     3

``` r
lt_nosplit
```

    # A tibble: 24 × 13
       orig      j     x     n     Z     W     P       O  to_A  to_C to_cens  to_K
       <chr> <int> <dbl> <dbl> <int> <int> <dbl>   <dbl> <dbl> <dbl>   <dbl> <dbl>
     1 A         2    10    10   113    16     0 172.       97    11       4     0
     2 A         3    20    10   104   171    97 589.       30    97      33     2
     3 A         4    30    10    16    40    30 123.        6    20      14     2
     4 A         5    40    10     3     8     6  32         1     3       5     0
     5 A         6    50    10     0     1     1   0.583     0     0       1     0
     6 C         2    10    10    46    15     0  44.8       3    31       1     2
     7 C         3    20    10   167   169    31 575.       33    29      25    13
     8 C         4    30    10    25    50    29 129.        9     4      10     4
     9 C         5    40    10     3     6     4  22.2       1     1       5     0
    10 C         6    50    10     0     1     1   0.25      0     0       1     0
    # ℹ 14 more rows
    # ℹ 1 more variable: to_M <dbl>

``` r
lt_epi
```

       orig  x     pyrs at.risk fromAtoC fromAtocens fromAtoK fromAtoM fromCtoA
    1     A 10  171.910       0       11           4        0        1        0
    2     A 20  588.833      97       97          33        2       39        0
    3     A 30  122.581      30       20          14        2        4        0
    4     A 40   32.000       6        3           5        0        0        0
    5     A 50    0.583       1        0           1        0        0        0
    6     C 10   44.836       0        0           0        0        0        3
    7     C 20  575.004      31        0           0        0        0       33
    8     C 30  128.748      29        0           0        0        0        9
    9     C 40   22.250       4        0           0        0        0        1
    10    C 50    0.250       1        0           0        0        0        0
    11    H  0 5000.000     500        0           0        0        0        0
    12    H 10 4694.591     500        0           0        0        0        0
    13    H 20  817.582     291        0           0        0        0        0
    14    H 30   13.917       7        0           0        0        0        0
    15    K 10   30.918       0        0           0        0        0        0
    16    K 20 1349.915      22        0           0        0        0        0
    17    K 30 2203.916     244        0           0        0        0        0
    18    K 40  973.669     159        0           0        0        0        0
    19    K 50   78.006      44        0           0        0        0        0
    20    M 10   38.329       0        0           0        0        0        0
    21    M 20  856.251      36        0           0        0        0        0
    22    M 30  230.585      45        0           0        0        0        0
    23    M 40   64.749      14        0           0        0        0        0
    24    M 50    3.167       1        0           0        0        0        0
       fromCtoC fromCtocens fromCtoK fromCtoM fromHtoA fromHtoC fromHtocens
    1         0           0        0        0        0        0           0
    2         0           0        0        0        0        0           0
    3         0           0        0        0        0        0           0
    4         0           0        0        0        0        0           0
    5         0           0        0        0        0        0           0
    6         0           1        2        9        0        0           0
    7         2          25       13       96        0        0           0
    8         0          10        4       27        0        0           0
    9         0           5        0        0        0        0           0
    10        0           1        0        0        0        0           0
    11        0           0        0        0        0        0           0
    12        0           0        0        0      108       35          18
    13        0           0        0        0       63       67          25
    14        0           0        0        0        1        4           1
    15        0           0        0        0        0        0           0
    16        0           0        0        0        0        0           0
    17        0           0        0        0        0        0           0
    18        0           0        0        0        0        0           0
    19        0           0        0        0        0        0           0
    20        0           0        0        0        0        0           0
    21        0           0        0        0        0        0           0
    22        0           0        0        0        0        0           0
    23        0           0        0        0        0        0           0
    24        0           0        0        0        0        0           0
       fromHtoK fromHtoM fromKtocens fromMtoA fromMtoC fromMtocens fromMtoK
    1         0        0           0        0        0           0        0
    2         0        0           0        0        0           0        0
    3         0        0           0        0        0           0        0
    4         0        0           0        0        0           0        0
    5         0        0           0        0        0           0        0
    6         0        0           0        0        0           0        0
    7         0        0           0        0        0           0        0
    8         0        0           0        0        0           0        0
    9         0        0           0        0        0           0        0
    10        0        0           0        0        0           0        0
    11        0        0           0        0        0           0        0
    12        3       45           0        0        0           0        0
    13        3      126           0        0        0           0        0
    14        0        1           0        0        0           0        0
    15        0        0           0        0        0           0        0
    16        0        0          28        0        0           0        0
    17        0        0         134        0        0           0        0
    18        0        0         115        0        0           0        0
    19        0        0          44        0        0           0        0
    20        0        0           0        2        0           0       17
    21        0        0           0        9        1          11      231
    22        0        0           0        6        1          13       43
    23        0        0           0        2        0          11        0
    24        0        0           0        0        0           1        0

According to the benchmark on this small data-set the performance of the
nosplit- and the aggregate-split aggregation approach are comparable.
The performance advantage of nosplit emerges with increasing size of the
event-history data as demonstrated below with data sets of up to 100,000
rows replicated from `nlog98`.

``` r
nlog98_varying_length <-
  map(list(1, 1e1, 1e2, 1e3), ~{
    
    nlog98_first1000rows <- slice(nlog98, 1:1000)
    nlog98_extended <-
      vector(mode = 'list', length = .x) %>%
      map(~nlog98_first1000rows) %>%
      bind_rows()
    
    benchmark <- microbenchmark(list = alist(
      
      nosplit = {NosplitAggregate(
        nlog98_extended,
        t_in = Tstarta, t_out = Tstopa,
        d_in = OR, d_out = DES,
        breaks = seq(0, 60, 10),
        drop0exp = TRUE,
        closed_left = FALSE
      )},
      
      popepi = {PopEpiAggregate(
        nlog98_extended,
        t_in = Tstarta, t_out = Tstopa,
        d_in = OR, d_out = DES,
        breaks = seq(0, 60, 10)
      )}
      
    ), times = 1, unit = 's') %>% summary()
    
    benchmark$nrow <- .x*1000
    
    return(benchmark)
    
  }) %>%
  bind_rows()

nlog98_varying_length %>%
  ggplot(aes(x = nrow, y = median, color = expr)) +
  geom_point() +
  geom_line() +
  scale_y_continuous(breaks = seq(0, 10, 1)) +
  scale_x_continuous(trans = 'log10') +
  labs(
    title = 'nosplit vs. popEpi performance on multistate aggregation task',
    subtitle = 'Seconds until aggregation of individual level multistate transition data\ninto multistate occurence-exposure table',
    y = 'Execution time in seconds',
    x = 'Rows in individual level data set (log-scaled)',
    color = NULL
  )
```

![](README_files/figure-commonmark/unnamed-chunk-5-1.png)

Extreme performance gains of `nosplit` over the `PopEpi` approach can be
observed once the data becomes so large that the main memory is
exhausted during the episode splitting operation and slower virtual/swap
memory is used.

Both aggregation approaches yield virtually identical results with tiny
differences in the observation times explained by floating point errors.

``` r
# are the differences in calculated exposures between
# `NosplitAggregate()` and `PopEpiAggregate` always smaller
# than 1 millionth person-years?
all(abs(lt_nosplit$O - lt_epi$pyrs) < 1e-6)
```

    [1] TRUE

The number of persons at risk at the start of every interval are
identical. Note however that this does not have to be the case as `Epi`
treats time intervals as open to the left and closed to the right,
`(x, x+n]`, whereas `NosplitAggregate`, by default, does the opposite,
`[x, x+n)`. For this comparison I changed the defaults.

``` r
all(lt_nosplit$P == lt_epi$at.risk)
```

    [1] TRUE

Censorings in `Epi` are given in destination columns ending in `tocens`.
Keeping this in mind, here’s the proof that `Epi` and `nosplit` count
the censorings the same

``` r
all(
  lt_nosplit$to_cens ==
    rowSums(lt_epi[grep('tocens$', names(lt_epi))])
)
```

    [1] TRUE

Intrastate-age-transitions, i.e. transitions into the next age group
while staying in the same state, are not counted by `Epi` whereas they
are by `NosplitAggregate`. Due to this different behavior I’ll exclude
intrastate transitions from the following comparison of destination
state counts by age and origin state.

All the transitions to `K` state are counted the same.

``` r
lt_nosplit %>%
  full_join(lt_epi, by = c('orig', 'x')) %>%
  filter(
    orig != 'K'
  ) %>%
  mutate(
    same_destination_counts =
      to_K ==
      (fromAtoK + fromCtoK + fromHtoK + fromMtoK)
  ) %>%
  pull(same_destination_counts) %>%
  all()
```

    [1] TRUE

All the transitions to `M` state are counted the same.

``` r
lt_nosplit %>%
  full_join(lt_epi, by = c('orig', 'x')) %>%
  filter(
    orig != 'M'
  ) %>%
  mutate(
    same_destination_counts =
      to_M ==
      (fromAtoM + fromCtoM + fromHtoM)
  ) %>%
  pull(same_destination_counts) %>%
  all()
```

    [1] TRUE

All the transitions to `A` state are counted the same.

``` r
lt_nosplit %>%
  full_join(lt_epi, by = c('orig', 'x')) %>%
  filter(
    orig != 'A'
  ) %>%
  mutate(
    same_destination_counts =
      to_A ==
      (fromCtoA + fromHtoA + fromMtoA)
  ) %>%
  pull(same_destination_counts) %>%
  all()
```

    [1] TRUE

### Lexis triangles

A common scenario in demography is the aggregation of events and
exposure times into intersecting intervals across multiple time-scales,
namely age, calendar time and birth cohort. Any such intersection is
called a Lexis-triangle. The no-split algorithm is designed to aggregate
across a single time scale but can still be used for Lexis-triangle
aggregation. In order to do so one separates the data set by birth
cohort and runs the nosplit algorithm twice for each cohort subset,
first with time on an age scale and then with time on a calendar scale.
From the resulting age-cohort and period-cohort aggregates the
corresponding events and exposure times under each age-period-cohort
intersection can be inferred.

Here’s the implementation:

``` r
NosplitAggregateLexis
```

    function (
      df, cohort, age_in, state_in, age_out, state_out,
      lexis_width = 1, precision = 1e-8, validate = TRUE
    ) {

      cohort_ <- enquo(cohort)
      age_in_ <- enquo(age_in); state_in_ <- enquo(state_in)
      age_out_ <- enquo(age_out); state_out_ <- enquo(state_out)

      if (validate) {
        ValidateEpisodes(select(
          df, t_in = !!age_in_, d_in = !!state_in_,
          t_out = !!age_out_, d_out = !!state_out_
        ))
      }
      
      # dimensions of Lexis surface
      min_cohort <- min(pull(df, !!cohort_))
      max_cohort <- max(pull(df, !!cohort_))
      min_age <- 0
      max_age <- max(pull(df, !!age_out_))
      min_period <- min_cohort
      max_period <- max_cohort + max_age
      
      # regular grid with width lexis_width where
      # all event times are contained within grid
      breaks_cohort =
        seq(
          min_cohort%/%lexis_width,
          max_cohort%/%lexis_width+1
        )*lexis_width
      breaks_age =
        seq(
          0,
          (max_age%/%lexis_width)*lexis_width+lexis_width,
          lexis_width
        )
      breaks_period =
        seq(
          (min_period%/%lexis_width)*lexis_width,
          (max_period%/%lexis_width)*lexis_width+lexis_width,
          lexis_width
        )
      
      # cohort-age counts
      ca_counts <-
        df %>%
        mutate(
          # quantize cohort to Lexis grid
          cohort = (!!cohort_%/%lexis_width)*lexis_width
        ) %>%
        group_by(cohort) %>%
        group_modify(
          ~ NosplitAggregate(
            ., !!age_in_, !!state_in_, !!age_out_, !!state_out_,
            breaks = breaks_age,
            drop0exp = FALSE, closed_left = TRUE, validate = validate
          )
        ) %>%
        ungroup() %>%
        mutate(
          triangle = 2*j
        )
      
      # cohort-period-counts
      cp_counts <-
        df %>%
        mutate(
          # translate age into period
          period_in = !!cohort_ + !!age_in_,
          period_out = !!cohort_ + !!age_out_,
          # quantize cohort to Lexis grid
          cohort = (!!cohort_%/%lexis_width)*lexis_width,
        ) %>%
        group_by(cohort) %>%
        group_modify(
          ~ NosplitAggregate(
            ., period_in, !!state_in_, period_out, !!state_out_,
            breaks =
              # period must be larger or equal to cohort
              breaks_period[breaks_period >= pull(.y, cohort)],
            drop0exp = FALSE, closed_left = TRUE, wide = TRUE,
            validate = validate
          )
        ) %>%
        ungroup() %>%
        mutate(
          triangle = 2*(j-1)+1
        )
      
      RecursiveDiff <- function (x) {
        k = length(x)
        y = vector(mode = 'numeric', length = k)
        y[1] = x[1]
        for (i in 2:k) {
          y[i] = x[i]-y[i-1]
        }
        return(y)
      }
      
      # empty surface of Lexis triangles
      # covering the smallest paralelogram shaped region
      # on the Lexis surface that contains all transition time
      # observations and is aligned with the Lexis grid intervals
      lexis_surface <-
        crossing(
          cohort = head(breaks_cohort, -1),
          triangle = seq(1, (length(breaks_age)-1)*2)
        ) %>%
        group_by(cohort) %>%
        mutate(
          age = rep(head(breaks_age, -1), each = 2),
          period = cohort + (triangle %/% 2)*lexis_width
        ) %>%
        ungroup()
      
      # infer total occupany times and state counts by Lexis triangle
      lexis_counts <-
        left_join(
          lexis_surface,
          bind_rows(
            ca_counts %>%
              select(orig, cohort, triangle, O, starts_with('to')),
            cp_counts %>%
              select(orig, cohort, triangle, O, starts_with('to'))
          ) %>%
            mutate(across(starts_with('to_'), ~ replace_na(.x, 0))),
          by = c('cohort', 'triangle')
        ) %>%
        arrange(orig, cohort, triangle) %>%
        group_by(orig, cohort) %>%
        mutate(across(c(O, starts_with('to')), RecursiveDiff)) %>%
        mutate(O = ifelse(O < precision, 0, O)) %>%
        ungroup() %>%
        select(orig, cohort, period, age, triangle, O, starts_with('to'))
      
      return(lexis_counts)
      
    }
    <environment: namespace:nosplit>

We simulate data on the survival of 20,000 individuals born 1900 until
1910. For each individual we know

- <cohort>: the exact date of birth in fractional years,
- <d_in>: the mode they entered observation (by immigration or by
  birth),
- <t_in>: the age they entered observation,
- <d_out>: the mode of exiting observation (death, emigration),
- <t_out>: the age at exiting observation

``` r
N = 2e4
sim_dat <-
  tibble(
    # birth cohort
    cohort =
      # uniform distribution of births from 1900 to 1910
      runif(N, min = 1900, max = 1910),
    # entry state
    d_in =
      # 10% immigrated into population, 90% were born into it
      sample(c('immigration', 'birth'),
             size = N, replace = TRUE,
             prob = c(0.1, 0.9)),
    # exit state
    d_out =
      # 5% outmigrate, 95% die in country
      sample(c('emigration', 'death'),
             size = N, replace = TRUE,
             prob = c(0.05, 0.95))
  ) %>%
  group_by(d_in) %>%
  mutate(
    # entry time
    t_in =
      # uniform immigration across ages 0 to 80, none after age 80.
      # entry age is 0 if born into population under observation
      if (d_in[1] == 'immigration')
        runif(n(), min = 0, max = 80) else 0
  ) %>%
  group_by(d_out) %>%
  mutate(
    # exit time
    t_out =
      if (d_out[1] == 'death')
        rweibull(n(), shape = 1.5, scale = 20) else
          rweibull(n(), shape = 2, scale = 40)
  ) %>%
  # left truncation
  filter(
    t_out >= t_in
  ) %>%
  ungroup()
```

#### Validate against `PopEpi`

And now the episode-split solution to Lexis triangle aggregation as
implemented by `PopEpi`.

``` r
LexisBreaks <- function (lexis_min, lexis_max, lexis_width) {
  seq(
    (lexis_min%/%lexis_width)*lexis_width,
    (lexis_max%/%lexis_width)*lexis_width+lexis_width,
    lexis_width
  )  
}

microbenchmark(list = alist(
  nosplit = {
    lt_nosplit <-
      NosplitAggregateLexis(
        sim_dat, cohort, t_in, d_in, t_out, d_out,
        lexis_width = 5
      )
  },
  popepi = {
    lt_epi <-
      sim_dat %>%
      Lexis(
        entry = list(age = t_in, period = cohort + t_in),
        exit = list(age = t_out, period = cohort + t_out),
        entry.status = d_in,
        exit.status = d_out,
        data = .
      ) %>%
      splitMulti(
        breaks =
          list(
            age = LexisBreaks(0, max(sim_dat$t_out), 5),
            period = LexisBreaks(min(sim_dat$cohort),
                                 max(sim_dat$cohort) + max(sim_dat$t_out), 5)
          ),
        timeScale = 'age'
      )
    # five year cohort intervals
    lt_epi$cohort <- lt_epi$cohort%/%5*5
    lt_epi <-
      aggre(
        lt_epi,
        by = list(state = lex.Cst,
                  cohort = cohort,
                  age = age,
                  period = period)
      )
  }
), times = 1)
```

    Incompatible factor levels in entry.status and exit.status:
     both lex.Cst and lex.Xst now have levels:
     birth immigration death emigration 

    Unit: milliseconds
        expr      min       lq     mean   median       uq      max neval
     nosplit 200.2131 200.2131 200.2131 200.2131 200.2131 200.2131     1
      popepi 517.9782 517.9782 517.9782 517.9782 517.9782 517.9782     1

We can see that the `nosplit` approach is faster at this task compared
to the approach requiring an episode split first. The remaining exposure
differences are due to floating point errors.

``` r
# compare with nosplit
lt_nosplit %>%
  left_join(
    lt_epi %>%
      select(state, cohort, age, period, pyrs, starts_with('from')),
    by = c('orig' = 'state', 'cohort', 'period', 'age')
  ) %>%
  mutate(across(c(pyrs, starts_with('from')), ~ replace_na(.x, 0))) %>%
  mutate(
    epi_to_death = frombirthtodeath + fromimmigrationtodeath,
    epi_to_emigration =
      frombirthtoemigration + fromimmigrationtoemigration,
    diff_O = abs(O - pyrs),
    diff_to_death = abs(to_death - epi_to_death),
    diff_to_emigration = abs(to_emigration - epi_to_emigration)
  ) %>%
  select(
    orig, cohort, period, age,
    diff_O, diff_to_death, diff_to_emigration
  ) %>%
  arrange(-diff_O, -diff_to_death)
```

    # A tibble: 200 × 7
       orig  cohort period   age   diff_O diff_to_death diff_to_emigration
       <chr>  <dbl>  <dbl> <dbl>    <dbl>         <dbl>              <dbl>
     1 birth   1900   1910     5 7.28e-12             0                  0
     2 birth   1900   1910    10 5.46e-12             0                  0
     3 birth   1900   1915    10 5.46e-12             0                  0
     4 birth   1900   1915    15 5.46e-12             0                  0
     5 birth   1905   1925    20 5.46e-12             0                  0
     6 birth   1905   1930    20 4.55e-12             0                  0
     7 birth   1900   1905     5 3.64e-12             0                  0
     8 birth   1900   1920    15 3.64e-12             0                  0
     9 birth   1900   1920    20 3.64e-12             0                  0
    10 birth   1905   1910     0 3.64e-12             0                  0
    # ℹ 190 more rows
