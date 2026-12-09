# nosplit <img src="logo/png_output/logo.png" align="right" width="150" height="173" alt="nosplit logo" />

Jonas Schöley
[![ORCID](https://info.orcid.org/wp-content/uploads/2019/11/orcid_16x16.png)](https://orcid.org/0000-0002-3340-8518)
[jschoeley.com](https://www.jschoeley.com/)

<!-- badges: start -->
<!-- badges: end -->

`nosplit` implements an efficient algorithm to compute multi-state occurrence-exposure tables from individual event history data.

## Problem description

Reconstructing the health or labor market history of every person in a population register can easily produce a data set with hundreds of millions of rows, one for each time a person transitioned from one state to another. Aggregating this individual level data into time intervals is often a necessity both due to an interest in empirical occurrence-exposure rates and due to the prohibitive computational costs of fitting models to the individual level data set.

The state-of-the-art for aggregation of multistate life history data into age-period and cohort intervals is the "split-aggregate" method whereby first the individual level data-set is expanded into a single row per individual per time interval visited and then transition counts and state occupancy times per time interval are calculated from this expanded data set. The split step expands an already large data set even further and thus can be extremely costly in memory usage and processor time.

## Solution

I present an episode-split free method to aggregate multi-state life-history data into time intervals. The "nosplit-aggregate" method first produces three summary tables from the unaltered individual level data set and then derives the interval and state specific risk sets, exposure times and transition counts via elementary calculations on the aggregated tables.

## Installation

You can install the development version of nosplit from [GitHub](https://github.com/) with:

``` r
# install.packages("pak")
pak::pak("jschoeley/nosplit")
```

