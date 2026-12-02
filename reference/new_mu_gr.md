# Constructor of mu_gr class

Constructor of mu_gr class

## Usage

``` r
new_mu_gr(
  mu_gr,
  BA,
  mesh,
  mu_tab,
  mu_step,
  fit,
  species,
  correction,
  surv = TRUE,
  int
)
```

## Arguments

- mu_gr:

  Matrix of computed mesh values along a mu gradient.

- BA:

  values of BA used to get the range of mu for this species. num.

- mesh:

  vector of mesh variables. m is the number of bins, L is the minimum
  size and U the maximum size. h will be defined in the function as \\h
  \<- (U - L) / m\\.

- mu_tab:

  Mu values for which the values are computed. Each row of mu_gr matrix
  is for a given mu.

- fit:

  fit_sgr model for survival growth and recruitment for the given
  species.

- species:

  Name of the species to run simulation on. Single char.

- correction:

  IPM correction wanted for this species. Single char.

- int:

  Integration information about levels and dimension of integration.
