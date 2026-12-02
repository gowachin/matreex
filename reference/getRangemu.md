# Get mu range for a species

Get mu range for a species

## Usage

``` r
getRangemu(climate, fit, BA = 0:200, mesh = seq(90, 900, by = 10))
```

## Arguments

- climate:

  climate table for the species.

- fit:

  Fitted model for growth and survival of the species and climate given.
  Functions will depend on size and basal area.

- BA:

  Vector of basal area to integrate on. Integrating on 0 is important so
  use it. Integrating above 200 is absurd.

- mesh:

  vector of mesh variables. m is the number of bins, L is the minimum
  size and U the maximum size. h will be defined in the function as \\h
  \<- (U - L) / m\\.
