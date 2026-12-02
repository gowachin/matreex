# Init population with precise distribution

Init population with precise distribution

## Usage

``` r
def_init_k(x)
```

## Arguments

- x:

  Distribution to draw systematically. This distribution should be
  composed of values in `[0, Inf]` values with a sum superior to 0. This
  is the distribution per hectare and not for the sampled plot.

## Value

Function similar def_init but with no random effect anymore.

## Details

The resulting function will check if the provided vector is the same
length as mesh.

## See also

Other functions for initiating species population during simulation:
[`def_init()`](def_init.md), [`def_initBA()`](def_initBA.md),
[`def_initBA_pop()`](def_initBA_pop.md),
[`def_init_even()`](def_init_even.md),
[`def_init_kpop()`](def_init_kpop.md),
[`def_init_pop()`](def_init_pop.md), [`species()`](species.md)
