# Compute RDI and Kg from simulations output

Compute RDI and Kg from simulations output

## Usage

``` r
sim_rdikg(sim, rdi_c = NULL)
```

## Arguments

- sim:

  simulation output table.

- rdi_c:

  rdic coefficients for all species. Named vector. If NULL (default, the
  values are taken from matreex::rdi_coef)
