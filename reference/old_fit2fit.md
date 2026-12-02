# load old fitted models

load old fitted models

## Usage

``` r
old_fit2fit(species, path = here(), replicat = 42, mean = FALSE)
```

## Arguments

- species:

  Name of the species to run simulation on. Single char.

- path:

  Place to save the resulting file. Single Char.

- replicat:

  Numeric for the simulation to select. By default, the 42th.

- mean:

  Should the return element be a mean of all models or a single value.
  FALSE by default, TRUE will ignore replicat argument
