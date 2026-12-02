# Disturbance function

Disturbance function

## Usage

``` r
disturb_fun_mixt(x, species, disturb = NULL, ...)
```

## Arguments

- x:

  population state distribution at time t

- species:

  The species class object of interest to get mesh and RDIcoef values
  from. RDIcoef is a one line dataframe with RDI coefficient for one
  species.

- disturb:

  Disturbance parameters. Highly depend on the disturbance impact
  parameters given to the species.

- ...:

  Not used in this case.

  qmd

  :   Forest Quadratic Mean Diameter

## Details

Delayed mesh cells takes the value of the minimal mesh size.
