# Individual based model version

This vignette illustrates the difference between functions used to run
simulations with IPM and IBM (individual based models) in the
[matreex](https://forge.inrae.fr/lessem/rpackages/matreex) package. The
package can model the dynamics of monospecific or plurispecific tree
communities. IBM is simpler than IPM in its use of the different modules
for harvesting and disturbances.

The basic [matreex](https://forge.inrae.fr/lessem/rpackages/matreex)
functions are shown in [a previous introductory vignette](matreex.md).

## Rapid description of the Individual Based Model

Details on the fitting and the integration of IPM model can be found in
Ellner et al. ([2016](#ref-ellner2016)). Briefly, an IPM predicts the
size distribution, $`n(z', t+1)`$, of a population at time t+1 from its
size distribution at time t, $`n(z, t)`$, with $`z`$ the size at t and
$`z'`$ the size at $`t + 1`$, based on the following equation (Ellner et
al. ([2016](#ref-ellner2016))):

``` math
n(z', t+1) = \int_{L}^{U} K(z', z) n(z, t) dz 
```

with $`L`$ and $`U`$ being, respectively, the lower and upper observed
sizes for integration of the kernel $`K`$.

The kernel $`K(z' ,z)`$ can be split into the survival and growth kernel
$`P(z' ,z)`$ and the fecundity kernel $`F(z', z)`$, as follows :
$`K(z' ,z) = P(z' ,z) + F(z' ,z)`$ .

The IBM use the same functions as the kernels but apply them on
numerical vectors of individual sizes instead of a continuous size
distribution $`n`$. Details on the numerical integration are given below
and in Kunstler et al. ([2021](#ref-kunstler2021)) and Guyennon et al.
([2023](#ref-guyennon2023)) . Note, that this package do not cover the
statistical fitting of the vital rates functions.

## Simulations input

### Define a species

The first step is the IPM integration. This part is common with basic
usage of the package, so nothing is very important here.

**Please keep in mind this computation is intensive and may take few
minutes !** If you only use the IBM function to simulate later, the IPM
integration can be done for a single basal area `BA = 0`.

``` r

library(matreex)
library(dplyr)
#> 
#> Attaching package: 'dplyr'
#> The following objects are masked from 'package:stats':
#> 
#>     filter, lag
#> The following objects are masked from 'package:base':
#> 
#>     intersect, setdiff, setequal, union
library(ggplot2)

# Load fitted model for a species
# fit_species # list of all species in dataset
data("fit_Picea_abies")

# Load associated climate
data("climate_species")
climate <- subset(
    climate_species, 
    climate_label == "optimum" & sp == "Picea_abies", 
    select = -c(sp, climate_label)
)
climate
#>        sgdd       wai        sgddb      waib      wai2   sgdd2      PC1
#> 56 1444.667 0.4519387 0.0006922012 0.6887343 0.2042486 2087062 1.671498
#>           PC2 N       SDM
#> 56 0.02602064 2 0.6760556

Picea_ipm <- make_IPM(
    species = "Picea_abies", 
    climate = climate, 
    fit = fit_Picea_abies,
    clim_lab = "optimum clim", 
    mesh = c(m = 700, L = 90, U = get_maxdbh(fit_Picea_abies) * 1.1),
    BA = 0:80, # Default values are 0:200, smaller values speed up this vignette.
    verbose = TRUE
)
#> Launching integration loop
#> GL integration occur on 32 cells
#> midbin integration occur on 25 cells
#> Loop done.
#> Time difference of 55.5 secs
```

The IPM is used to have a common base with other functions. However, the
IBM simulation does not allow to use some modules from the package :

- `init_pop` : When initiating the size distribution, the continuous
  distribution is drawn for a basal area and transformed into an
  individual distribution via a Poisson distribution inside the size
  classes ([`def_init_pop()`](../reference/def_init_pop.md)). It’s
  possible to rewrite this function by replacing the first line with
  other initiation functions of the package.
  [`def_init_k()`](../reference/def_init_k.md) is discussed later on.

``` r

def_init_pop
#> function (mesh, SurfEch = 0.03) 
#> {
#>     x <- def_init(mesh = mesh, SurfEch = SurfEch)
#>     res <- X2Pop(x, mesh)
#>     return(res)
#> }
#> <bytecode: 0x56ece00215c8>
#> <environment: namespace:matreex>
```

- `harvest_fun` : The harvest is only possible with a constant rate
  given as an entry of the simulation function.

- `disturb_fun` : No disturbance is possible.

For this example, we will just modify the initial size distribution to
start at a basal area of 30 $`m^2/ha`$.

``` r

Picea_sp <- species(IPM = Picea_ipm, mat_size = "sp")
```

### Define a forest

Once each species objects are built, we can assemble them in a `forest`
object.

``` r

Picea_for <- forest(species = list(Picea = Picea_sp))
```

## Running simulations

A simulation runs as before but ends at `tlim`, because no equilibrium
is reachable by definition. The simulated surface `SurfEch` is an
important parameter because it will drive the drift toward extinction.
The default value is $`300m^2`$ since the models were fitted on this
size of plot.

For this example, we will just modify the initial size distribution to
start at a basal area of 30 $`m^2/ha`$.

``` r

Picea_for$species$Picea_abies$init_pop <- def_initBA(30)
set.seed(42) # The seed is here for initial population random functions.
Picea_sim <- sim_deter_forest(
    Picea_for, 
    tlim = 300, 
    equil_time = 300, equil_dist = 50, equil_diff = 1,
    SurfEch = 0.03,
    verbose = TRUE
) 
#> Starting while loop. Maximum t = 300
#> Simulation ended after time 300
#> BA stabilized at 33.11 with diff of 3.39 at time 300
#> Time difference of 1.48 secs
Picea_for$species$Picea_abies$init_pop <- def_initBA_pop(30)
set.seed(42)
Picea_indiv <- sim_indiv_forest(Picea_for, tlim = 300,  SurfEch = 0.03,
                                harvest = 0.006, verbose = TRUE)
#> Starting while loop. Maximum t = 300
#> Simulation ended after time 299
#> Time difference of 0.306 secs
```

In the code above, we simulate for 200 years (`tlim`) years

The output of a simulation is a data.frame in long format (according to
tidyverse style). This is very helpful to filter the output and plot it
with [ggplot2](https://ggplot2.tidyverse.org). Variables exported are
the basal area per species `BAsp`, and `N` and `H` the total number of
alive and dead individuals in the forest (per hectare). Individual
information are not saved.

Note that we need to scale down the deterministic simulation in order to
compare both simulations.

``` r

All_sims <- dplyr::bind_rows(deter = Picea_sim, indiv = Picea_indiv, .id = "type")
All_sims %>%
    dplyr::filter(var %in% c("BAsp", "N")) %>%
    # modify output for SurfEch and not per ha in the deterministic sim.
    dplyr::mutate(value = ifelse(type == "deter" & var == "N", 
                                 value * 0.03, value)) %>%
    ggplot(aes(x = time, y = value, color = type)) +
    geom_line(linewidth = .4) + 
    facet_wrap(~ var, scales = "free_y")
#> Warning: Removed 2 rows containing missing values or values outside the scale range
#> (`geom_line()`).
```

![](Individuals_files/figure-html/sp1plot-1.png)

## Customizing the simulations

### Multiple species

Multi-specific simulations are performed like the simulations previously
illustrated. The only difference is in the construction of the forest
object. This explains why the `species` argument for
[`forest()`](../reference/forest.md) function requires a list for input.

We need to model a second species. Be careful to select the same climate
as the first species.

``` r

data("fit_Abies_alba")

Abies_ipm <- make_IPM(
    species = "Abies_alba", 
    climate = climate, # this variable is defined at the top of the doc.
    fit = fit_Abies_alba,
    clim_lab = "optimum clim",
    mesh = c(m = 700, L = 90, U = get_maxdbh(fit_Abies_alba) * 1.1),
    BA = 0, # Default values are 0:200, smaller values speed up this vignette.
    verbose = TRUE
)
#> Launching integration loop
#> GL integration occur on 24 cells
#> midbin integration occur on 25 cells
#> Loop done.
#> Time difference of 0.614 secs
Abies_sp <- species(IPM = Abies_ipm, init_pop = def_initBA_pop(35), 
                    mat_size = "sp")
```

``` r

# We edit back the init_fun for Picea
Picea_sp$init_pop <- def_initBA_pop(15)
Picea_Abies_for <- forest(species = list(Picea = Picea_sp, Abies = Abies_sp))

set.seed(8)
Picea_Abies_sim <- sim_indiv_forest(
    Picea_Abies_for, 
    tlim = 500, 
    SurfEch = 0.03,
    harvest = 0.006,
    verbose = TRUE
)
#> Starting while loop. Maximum t = 500
#> Simulation ended after time 499
#> Time difference of 0.863 secs

Picea_Abies_sim  %>%
    dplyr::filter(var %in% c("BAsp", "N"), !equil) %>%
    ggplot(aes(x = time, y = value, color = species)) +
    geom_line(linewidth = .4) +
    facet_wrap(~ var, scales = "free_y") +
    stat_summary(fun = "sum",  aes(col="Total"),
                 geom ='line', linetype = "dashed", linewidth = .3)
#> Warning: Removed 4 rows containing non-finite outside the scale range
#> (`stat_summary()`).
#> Warning: Removed 4 rows containing missing values or values outside the scale range
#> (`geom_line()`).
```

![](Individuals_files/figure-html/nsp_forest-1.png)

### Climate variation

This is only to test if climate variation is possible. Answer is yes
but, need to hack the IPM class before simulation.

``` r

# future function for the package matreex. 
# I may need some help on what's needed or usefull

library(checkmate)
#' @param x a named values for a climatic variable. 
#' @param inv_null If TRUE, the inverse variable is \code{varb = 1/(var+1)}, in
#' case of var can take 0 for value.
#' Example : \code{x = c(sgdd = 2000)}
value2sqb <- function(x, inv_null = FALSE){
    
    nms <- names(x)
    res <- numeric(3)
    names(res) <- c(nms, paste0(nms, c("2", "b")))
    res[nms] <- x
    res[paste0(nms, "2")] <- x^2
    res[paste0(nms, "b")] <- 1/(x + inv_null)
    
    res
}

#' @param climate Named vector of climatic variables.
#' @param inv_null If TRUE, the inverse variable is \code{varb = 1/(var+1)}, in
#' case of var can take 0 for value.
#' Example : \code {climate = c(sgdd = 2000, wai = 0.16) ; in_null = c(sgdd = FALSE, wai = TRUE)}
expand_clim <- function(climate, inv_null){
    
    assertNumeric(climate, any.missing = FALSE)
    assertLogical(inv_null, any.missing = FALSE)
    
    nms <- names(climate)
    res <- vector("list", length(climate))
    for(x in seq_along(nms)){
        res[[x]] <- value2sqb(climate[nms[x]], inv_null[nms[x]])
    }
    res <- unlist(res)
    
    return(res)
}
# May be usefull to create the same function but to work on data.frame 
# or matrices likes below code
tlim <- 300

wai <- climate$wai + runif(tlim, -0.5, 0.5)
wai <- pmax(wai, 0) ; wai <- pmin(wai, 1) # range the values after runif
sim_clim <- as.matrix(data.frame(
    sgdd = climate$sgdd + runif(tlim, -500, 500),
    wai = wai, 
    t = 1:tlim
))
# We need to specify if variables can be set 0 for variable compution of
# varb = 1 / var. If true varb = 1 / (var + 1)
inv_null <- c(sgdd = FALSE, wai = TRUE)

exp_clim <- vector("list", tlim)
for(i in 1:tlim){
    exp_clim[[i]] <- c(expand_clim(sim_clim[i, -3], inv_null), t = i)
}
exp_clim <- do.call("rbind", exp_clim)
exp_clim[c(1:3, 297:300),]
#>          sgdd   sgdd2        sgddb       wai       wai2      waib   t
#> [1,] 1841.932 3392712 0.0005429083 0.4373839 0.19130470 0.6957084   1
#> [2,] 1444.014 2085176 0.0006925142 0.2448924 0.05997227 0.8032823   2
#> [3,] 1154.936 1333877 0.0008658487 0.0000000 0.00000000 1.0000000   3
#> [4,] 1258.287 1583286 0.0007947312 0.6553202 0.42944462 0.6041127 297
#> [5,] 1147.044 1315711 0.0008718058 0.1975746 0.03903573 0.8350210 298
#> [6,] 1332.794 1776340 0.0007503034 0.5347833 0.28599315 0.6515578 299
#> [7,] 1222.756 1495133 0.0008178244 0.1439338 0.02071694 0.8741764 300


set.seed(42)
class(Picea_for$species[[1]]$IPM) <- "fake_ipm"
Picea_indiv_clim <- sim_indiv_forest(Picea_for, tlim = tlim,  SurfEch = 0.03,
                                climate = exp_clim,
                                harvest = 0.006, verbose = TRUE)
#> Starting while loop. Maximum t = 300
#> Simulation ended after time 299
#> Time difference of 0.268 secs

All_sims <- dplyr::bind_rows(indiv = Picea_indiv, clim = Picea_indiv_clim, 
                             .id = "type")
All_sims %>%
    dplyr::filter(var %in% c("BAsp", "N")) %>%
    # modify output for SurfEch and not per ha in the deterministic sim.
    dplyr::mutate(value = ifelse(type == "deter" & var == "N", 
                                 value * 0.03, value)) %>%
    ggplot(aes(x = time, y = value, color = type)) +
    geom_line(linewidth = .4) + 
    facet_wrap(~ var, scales = "free_y")
#> Warning: Removed 4 rows containing missing values or values outside the scale range
#> (`geom_line()`).
```

![](Individuals_files/figure-html/climate-1.png)

A function to extract the time to extinction will be added to the
package. It requires the simulation and output the time when all
populations are equal to 0. If there is no extinction, this function
returns NA.

``` r

class(Picea_for$species[[1]]$IPM) <- "ipm"
set.seed(9)
# extinct on 9
Picea_indiv <- sim_indiv_forest(Picea_for, tlim = 300,  SurfEch = 0.03,
                                harvest = 0.006, verbose = TRUE)
#> Starting while loop. Maximum t = 300
#> Simulation ended after time 299
#> Time difference of 0.268 secs

max(Picea_indiv$time)
#> [1] 300
Picea_indiv$time[Picea_indiv$equil]
#> [1] 299 299 299 299

extinct(Picea_indiv)
#> [1] NA

Picea_indiv %>%
    dplyr::filter(var == "N") %>%
    ggplot(aes(x = time, y = value)) +
    geom_line(linewidth = .4) 
#> Warning: Removed 1 row containing missing values or values outside the scale range
#> (`geom_line()`).
```

![](Individuals_files/figure-html/unnamed-chunk-3-1.png)

### Time to extinction

The main goal of IBM in the present package is to compute extinction
time for tree species. Previous work was done in Guyennon et al.
([2023](#ref-guyennon2023)) , based on Grimm and Wissel
([2004](#ref-Grimm2004)) intrinsic mean time to extinction.

For these simulations, the stand needs to be initiated with the same
population each time. To replace
[`def_init_k()`](../reference/def_init_k.md) function, `def_init_kpop`
is defined and require a population vector with a size value for each
individual.

- $`size \in [1; inf[`$ : diameter in $`mm`$ for a single tree

- $`size \in ]-lag; -1]`$ : coded value for individual in the lag. When
  a new individual is recruited, it will start at the maximum lag value
  ($`-lag`$) and grow with $`s_{t+1} = s_t + 1`$. When $`s_t = 1`$,
  $`s_{t+1} = 90`$.

- $`size = 0`$ : coded value for a dead individual. These individuals
  are removed from memory during a simulation.

``` r

Picea_for$species[[1]]$init_pop <- def_init_kpop(x = c(-12, -5, 100, 300))
```

This is an example where I compute the intrinsic mean time to
extinction. We can see that the starting population is not viable.

``` r

# test for mean time 
n <- 50
sims <- vector("list", n)
for(i in seq_along(sims)){
    print(i)
    sims[[i]] <- sim_indiv_forest(Picea_for, tlim = 1000,  SurfEch = 0.01,
                                harvest = 0.006, verbose = FALSE)
}
ext <- purrr::map_dbl(sims, extinct)
sum(is.na(ext)) / n * 100 # number of viable sims
sum(ext[!is.na(ext)] == 1) / n * 100 # number of sim extinct time 1.

# plot of all simulations
all_sims <- bind_rows(sims, .id = "sim") 
all_sims %>%
    filter(!equil, var == 'N') %>%
    mutate(ext = is.na(rep(ext, each = 1000))) %>%
    ggplot(aes(x = time, y = value, group = sim, color = ext)) +
    geom_line(alpha = .3) 
    
e <- ext[!is.na(ext)]
hist(e)
em <- data.frame(date = e) %>% 
    group_by(date) %>% count(name = "nb") %>% ungroup() %>% 
    mutate(p_t = cumsum(nb) /sum(n), ln = -log(1 - p_t))
ggplot(em, aes(x = date)) + 
    geom_line(aes(y = ln)) 

lin <- lm(ln ~ date, em)
(Tm <- 1/lin$coefficients["date"])
```

## References

Ellner, Stephen P., Dylan Z. Childs, and Mark Rees. 2016. *Data-Driven
Modelling of Structured Populations: A Practical Guide to the Integral
Projection Model*. Lecture Notes on Mathematical Modelling in the Life
Sciences. Springer International Publishing.
<https://doi.org/10.1007/978-3-319-28893-2>.

Grimm, Volker, and Christian Wissel. 2004. “The Intrinsic Mean Time to
Extinction: A Unifying Approach to Analysing Persistence and Viability
of Populations.” *Oikos* 105 (3): 501–11.
https://doi.org/<https://doi.org/10.1111/j.0030-1299.2004.12606.x>.

Guyennon, Arnaud, Björn Reineking, Roberto Salguero-Gomez, et al. 2023.
“Beyond Mean Fitness: Demographic Stochasticity and Resilience Matter at
Tree Species Climatic Edges.” *Global Ecology and Biogeography* n/a
(n/a). https://doi.org/<https://doi.org/10.1111/geb.13640>.

Kunstler, Georges, Arnaud Guyennon, Sophia Ratcliffe, et al. 2021.
“Demographic Performance of European Tree Species at Their Hot and Cold
Climatic Edges.” *Journal of Ecology* 109 (2): 1041–54.
<https://doi.org/10.1111/1365-2745.13533>.
