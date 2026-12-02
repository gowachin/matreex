# Dev function to read old ipm

Read old ipm and put them in the new class format.

## Usage

``` r
old_ipm2forest(sp_name, climatic = 1, path = here(), replicat = 42)
```

## Arguments

- sp_name:

  Name of the species to add in a single forest object. char.

- climatic:

  Vector of climatic situations to run on. IPM must exist for each one
  or else this climatic value will be skipped. int.

- path:

  Place to save the resulting file. Single Char.

- replicat:

  Numeric for the simulation to select. By default, the 42th.
