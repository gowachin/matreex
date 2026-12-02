# Package index

## Main package documentation.

- [`matreex-package`](matreex.md) [`matreex`](matreex.md) : matreex

## Working with IPMs

Function used to create and modify IPMs

- [`make_IPM()`](make_IPM.md) : Build IPM for a given species and
  climate
- [`get_step_IPM()`](get_step_IPM.md) : Extract an IPM matrix
- [`make_mu_gr()`](make_mu_gr.md) : Build IPM for a given species and
  climate

## Species functions

Functions for building species object, default functions used for
initiation of population, harvesting and disturbance.

- [`species()`](species.md) : Create a new species for simulation
- [`def_init()`](def_init.md) : Default population initialization
- [`def_initBA()`](def_initBA.md) : Init population at BA
- [`def_init_even()`](def_init_even.md) : Default even population
  initialization
- [`def_init_k()`](def_init_k.md) : Init population with precise
  distribution
- [`def_init_pop()`](def_init_pop.md) : Default individual population
  initialization
- [`def_initBA_pop()`](def_initBA_pop.md) : Init population at BA
- [`def_init_kpop()`](def_init_kpop.md) : Init population with precise
  distribution
- [`def_harv()`](def_harv.md) : Default population harvest
- [`def_disturb()`](def_disturb.md) : Default disturbance function
- [`def_init_planting()`](def_init_planting.md) : Init population from
  plantation, after even clear cut

## Running a simulation.

Takes a forest class object to run a simulation.

- [`forest()`](forest.md) : Create a new forest for simulation
- [`sim_deter_forest()`](sim_deter_forest.md) : Deterministic Tree
  population simulation
- [`sim_indiv_forest()`](sim_indiv_forest.md) : Deterministic Tree
  population simulation
- [`clim_gradient()`](clim_gradient.md) : Build climatic gradient

## Harvesting

Function for harvesting models during simulations.

- [`Uneven_harv()`](Uneven_harv.md) : Perform the harvest Uneven
- [`Even_harv()`](Even_harv.md) : Perform the harvest Even
- [`sim_rdikg()`](sim_rdikg.md) : Compute RDI and Kg from simulations
  output

## Disturbance

Function for disturbance models during simulations.

- [`disturb_fun()`](disturb_fun.md) : Disturbance function
- [`disturb_fun_mixt()`](disturb_fun_mixt.md) : Disturbance function

## Example dataset

Species vital traits models and various datasets.

- [`fit_species`](fit_data.md) [`lag_species`](fit_data.md)
  [`fit_Pinus_sylvestris`](fit_data.md)
  [`fit_Pinus_pinaster`](fit_data.md) [`fit_Picea_abies`](fit_data.md)
  [`fit_Pinus_nigra`](fit_data.md) [`fit_Pinus_halepensis`](fit_data.md)
  [`fit_Quercus_ilex`](fit_data.md) [`fit_Fagus_sylvatica`](fit_data.md)
  [`fit_Quercus_robur`](fit_data.md) [`fit_Betula`](fit_data.md)
  [`fit_Quercus_petraea`](fit_data.md)
  [`fit_Quercus_pubescens`](fit_data.md)
  [`fit_Quercus_pyrenaica`](fit_data.md)
  [`fit_Quercus_suber`](fit_data.md) [`fit_Pinus_pinea`](fit_data.md)
  [`fit_Abies_alba`](fit_data.md) [`fit_Carpinus_betulus`](fit_data.md)
  [`fit_Pinus_uncinata`](fit_data.md)
  [`fit_Fraxinus_excelsior`](fit_data.md)
  [`fit_Quercus_faginea`](fit_data.md)
  [`fit_Alnus_glutinosa`](fit_data.md)
  [`fit_Populus_tremula`](fit_data.md)
  [`fit_Acer_campestre`](fit_data.md)
  [`fit_Acer_pseudoplatanus`](fit_data.md)
  [`fit_Larix_decidua`](fit_data.md) [`fit_Salix_caprea`](fit_data.md)
  [`fit_Prunus_padus`](fit_data.md) : Species fited models dataset.
- [`tree_type`](tree_type.md) : Species type.
- [`disturb_coef`](disturb_coef.md) : Species disturbance parameters.
- [`rdi_coef`](rdi_coef.md) : Species Rdi intercept and slope.
- [`climate_species`](climate_species.md) : Species climate optimum
  dataset.
- [`species_maturity`](species_maturity.md) : Species maturity size.
- [`distrib_planting`](distrib_planting.md) : Species distribution
  parameter for young stands.

## Loading old objects

IPMs have been build with the functions before creating {matreex}. These
functions allow to load them and format them into the recent classes.

- [`old_fit2fit()`](old_fit2fit.md) : load old fitted models
- [`old_ipm2species()`](old_ipm2species.md) : Dev function to read old
  ipm
- [`old_ipm2forest()`](old_ipm2forest.md) : Dev function to read old ipm

## Misc

- [`fit_sgr()`](fit_sgr.md) : Create a new fitted models from
- [`delay()`](delay.md) : Add delay states to a system
- [`correction()`](correction.md) : Add correction states to a system
- [`QMD()`](QMD.md) : get Quadratic Mean Diameter
- [`get_maxdbh()`](get_maxdbh.md) : Get the max_dbh of a fitted species
- [`climatic()`](climatic.md) : Get climatic values in matreex class
  object
- [`sp_name()`](sp_name.md) : List the species in matreex class object
- [`extinct()`](extinct.md) : Extract extinction time for a simulation.

## Deprecated Functions

- [`tree_format()`](tree_format.md) : tree_format generic
