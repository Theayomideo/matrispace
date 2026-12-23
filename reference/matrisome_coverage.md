# Check canonical matrisome coverage in an assay

Matches the six main categories against assay row names. A gene can be
present even when all its counts are zero. Functional and niche
signatures may also contain F8 and USH2A, which are outside the
canonical set.

## Usage

``` r
matrisome_coverage(features)
```

## Arguments

- features:

  Unique gene symbols, typically the row names of an assay.

## Value

One row per canonical gene with the original assay feature and a logical
`present` column. Use `sum(x$present)` for the number represented.
