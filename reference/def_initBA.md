# Init population at BA

This function modify the def_init function to start at a given BA with
the same process of random distribution.

## Usage

``` r
def_initBA(BA = 1, fun = c("def_init", "def_init_even"))
```

## Arguments

- BA:

  Basal area targeted. This single value must be above 0 but can be very
  close (minimal accepted value is 1e-10)

- fun:

  Function to modify, single chr in choices.

## Value

Function similar to def_init

## See also

Other functions for initiating species population during simulation:
[`def_init()`](def_init.md), [`def_initBA_pop()`](def_initBA_pop.md),
[`def_init_even()`](def_init_even.md), [`def_init_k()`](def_init_k.md),
[`def_init_kpop()`](def_init_kpop.md),
[`def_init_pop()`](def_init_pop.md), [`species()`](species.md)
