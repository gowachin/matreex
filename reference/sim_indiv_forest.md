# Deterministic Tree population simulation

Simulate a population size state during \\\[1, t\_{lim}\]\\ times. The
state at time \\t+1\\ is dependent on state at time \\t\\ and the
projection matrix (IPM). The simulation will run until \\t\_{lim}\\ and
if the equilibrium is not reached, it will continue. Only simulation in
\\\[1, t\_{lim}\]\\, and equilibrium state are returned.

## Usage

``` r
sim_indiv_forest(
  Forest,
  tlim = 3000,
  climate = NULL,
  disturbance = NULL,
  harvest = 0.006,
  SurfEch = 0.03,
  verbose = FALSE
)
```

## Arguments

- Forest:

  Group of species that each contains IPM for deterministic transition
  for \\Z\_{t}\\ state in a population to \\Z\_{t+1}\\ state. A species
  is also defined with recruitment and harvest functions, please see
  [`species`](species.md) for more information.

- tlim:

  Number of simulation iterations (years) in the future. single int.

- climate:

  Optional, climate matrix if climate variation along time is needed.
  Climate variation rely on species created with mu_gr class objects.
  This matrix require as many rows as time steps until equil_time. If
  the climate does not variate, a single row can given and will be
  reused.

- disturbance:

  **\[experimental\]** parameter.

- harvest:

  Basal harvest rate. Happens each year, not complexe harvesting process
  is yet implemented.

- SurfEch:

  Value of plot size surface in ha

- verbose:

  Print message. FALSE by default

## Value

Data.frame with long tidyverse format : a row for each observation and a
column per variable. Columns are listed below, some may contains NA
values, as for example species when there is a non-specific variable
(BA).

- species:

  Name of the species.

- var:

  Variable of interest

- time:

  Time step of the simulation. If the equilibrium is the last time in
  `tlim` input, this time will occur twice in the table.

- mesh:

  Mesh class number, from 1 to n class. NA for variable for individual

- size:

  Size corresponding to the mesh class. NA for variable for individual

- equil:

  Logical if this time step is the equilibrium or last step of
  simulation

- value:

  Numeric values of the variables.

The variables are :

- N:

  Sum of density for sampled area (SurfEch).

- BAsp:

  Basal area of the population per sampled area (SurfEch) and species

- BAstand:

  Basal area of the population per sampled area (SurfEch) and species
  when excluding size class below dth. See Harvesting vignette.

- H:

  Sum of harvested density per sampled area (SurfEch).

## Details

At each iteration, the basal area is evaluated to select the
corresponding IPM matrix.

Basic simulations input are illustrated in the main vignette.
