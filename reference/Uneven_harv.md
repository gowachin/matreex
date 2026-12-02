# Perform the harvest Uneven

Perform the harvest Uneven

## Usage

``` r
Uneven_harv(x, species, ...)
```

## Arguments

- x:

  population state distribution at time t

- species:

  The species class object of interest to get mesh and harv_lim values
  from.

- ...:

  Variables used in this case of Uneven harvest

  targetBAcut

  :   Basal Area to cut.

  ct

  :   is the vector to compute BA with x (ct = Buildct(mesh, SurfEch))

## See also

Other functions that defines harvest rules for a species.:
[`Even_harv()`](Even_harv.md), [`def_harv()`](def_harv.md),
[`species()`](species.md)
