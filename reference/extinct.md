# Extract extinction time for a simulation.

Extinction time is time when there is a total population of 0, for all
species bu default.

## Usage

``` r
extinct(sim, all = TRUE)
```

## Arguments

- sim:

  Simulation output from sim_indiv_forest

- all:

  TRUE will return single value for all species, FALSE return named
  vector with the value for each species.

## Value

time at which populations were extinct. If the simulation ended with
any(N \> 0), returns NA.
