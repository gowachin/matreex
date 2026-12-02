# Default individual population initialization

The population will initiate with a random distribution to match a basal
area of 1.

## Usage

``` r
def_init_pop(mesh, SurfEch = 0.03)
```

## Arguments

- mesh:

  all possible states of a population, based on an IPM. Minimal and
  maximal values are respectively U and L, for a total number of m
  states.

- SurfEch:

  Value of plot size surface in \\m^2\\

## See also

Other functions for initiating species population during simulation:
[`def_init()`](def_init.md), [`def_initBA()`](def_initBA.md),
[`def_initBA_pop()`](def_initBA_pop.md),
[`def_init_even()`](def_init_even.md), [`def_init_k()`](def_init_k.md),
[`def_init_kpop()`](def_init_kpop.md), [`species()`](species.md)
