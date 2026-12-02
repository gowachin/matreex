# Create a new species for simulation

Species are defined by an IPM which is a transition matrix from size
between t and t+1, recruitment and harvest functions (see Details). Each
species has these items defined for a given climate. An additionnal
vector of harvest parameters is required with minimal size to harvest
(dth), size above wich harvest is constant (dha).

## Usage

``` r
species(
  IPM,
  init_pop = def_init,
  harvest_fun = def_harv,
  disturb_fun = def_disturb,
  harv_lim = c(dth = 175, dha = 575, hmax = 1),
  rdi_coef = NULL,
  disturb_coef = NULL,
  mat_size = NULL,
  type = c("Undefined", "Broadleaf", "Coniferous")
)
```

## Arguments

- IPM:

  ipm class object from the matreex package.

- init_pop:

  Function to initiate the population at simulation start. Arguments
  must be `mesh` and `SurfEch`. Using the arguments is not mandatory,
  it's most useful when creating random population.

- harvest_fun:

  Function to impact the population with harvest rule. Argument must be
  `x`, `species`, `...`,

- disturb_fun:

  Function to impact the population with possibles disturbances. Extra
  care is needed to give this function all needed parameters. Default is
  `def_disturb`.

- harv_lim:

  Limits of harvest for a population size distribution.

  dth

  :   minimum diameter at which we cut the size distribution

  dha

  :   harvest diameter

  hmax

  :   maximum harvest rate for a size class

- rdi_coef:

  Coefficient for RDI curve used in even harvest. The model require the
  intercept and slope. Fitted values are associated to this package, see
  details.

- disturb_coef:

  Species coefficient for disturbance reaction. These values and names
  are highly dependent on the disturbance function. `BAtarget`, `ct` and
  `t`. Fitted values are associated to this package, see details. Should
  return a population state as it's take it in input, with less
  population than before. Unless you want zombie trees. It represent the
  distribution of the population to harvest

- mat_size:

  Size above which the individual of this species are mature and
  contribute to fecundity. Fitted values are associated to this package,
  see details.

- type:

  Type of the tree, choosing between "Broadleaf" and "Coniferous". This
  value is only used during biotic disturbance with a specific
  disturb_fun. This is experimental.

## Details

A species is defined by an IPM that is an integrated prediction matrix
for growth and survival functions of the species. Since the species has
other functions defined, they are accessible and editable.

- `init_pop`:

  Function to initiate a new population. Default is
  [`def_init`](def_init.md).

- `recruit_fun`:

  Function that give a distribution for recruits. The default is defined
  from models associated with the IPM (`x$IPM$rec`) but it's possible to
  replace it. For example you can nullify the recruitment to simulate
  extinction.

- `harvest_fun`:

  Function that give harvest density distribution when an harvest event
  occurs (this frequence is set at the forest scale.). The default
  function is [`def_harv`](def_harv.md) with a constant harvest rate of
  0.6 percent. Other functions are [`Uneven_harv`](Uneven_harv.md) and
  [`Even_harv`](Even_harv.md).

Fitted values for rdi_coef, disturb_coef and mat_size are associated
with the package with the names `data("rdi_coef")`
`data("disturb_coef")` and `data("species_maturity")`. When using the
`species()` function providing `species(..., rdi_coef = "sp")` allow the
function to load the data from the package if the species is present in
`data("fit_species")`.

## See also

Other functions for initiating species population during simulation:
[`def_init()`](def_init.md), [`def_initBA()`](def_initBA.md),
[`def_initBA_pop()`](def_initBA_pop.md),
[`def_init_even()`](def_init_even.md), [`def_init_k()`](def_init_k.md),
[`def_init_kpop()`](def_init_kpop.md),
[`def_init_pop()`](def_init_pop.md)

Other functions that defines harvest rules for a species.:
[`Even_harv()`](Even_harv.md), [`Uneven_harv()`](Uneven_harv.md),
[`def_harv()`](def_harv.md)
