# Climate variation

This vignette illustrates how to use climate variation scenarii with
[matreex](https://forge.inrae.fr/lessem/rpackages/matreex) package. A
climate variation scenario provides simulation context where climatic
variable (*sgdd* and *wai*) may fluctuate. This type of scenario require
a different integration methods that is explained below.

The basic [matreex](https://forge.inrae.fr/lessem/rpackages/matreex)
functions are shown in [a previous introduction vignette](matreex.md).

## $`\mu_G`$ integration principle

When we integrate an IPM, we compute the distribution of $`z_{t+1}`$ for
each value of $`z_t`$. This distribution is based on a normal kernel as
:

``` math
f(log(\frac{z_{t+y} - z_t}{y})) \sim \mathcal{N}(\mu,\sigma^2)
```

Here, $`f(log(\frac{z_{t+y} - z_t}{y}))`$ is given for each climate
situation, and it is the computation of the distribution that is the
longest part of the integration. This limit give us a very long time if
we need to integrate a matrix per year and basal area, in case of
climate variation.

However we observe that there are two dimension here : a distribution of
$`\mu_G`$ for each climate and a distribution of $`z_{t+1}`$ for each
$`\mu_G`$ value. On the schematic illustration below, we can observe
that depending on the climate $`\alpha`$ and $`\beta`$, different
$`\mu`$ values are given on the $`z_t`$ axis, but the $`z_{t+1}`$ will
be the same for a given $`\mu`$ value.

![Schematic illustration of difference between \$\mu_G\$ distributions
and distribution of \$z\_{t+1}\$ for a given \$\mu
value.\$](mu_simulation_files/figure-html/mu_distribution-1.png)

Schematic illustration of difference between $`\mu_G`$ distributions and
distribution of $`z_{t+1}`$ for a given $`\mu value.`$

From this observation, we don’t need to compute twice the distribution
for $`\mu = x`$. If we compute all the $`z_{t+1}`$ distribution for each
$`\mu`$ we expect, and compute $`\mu`$ vector as the climate variate, we
can then *fill* the kernel.

## $`\mu_G`$ simulations

For this example we will use the species *Fagus abies* as an example.

``` r

# Libraries
library(ggplot2)
library(dplyr)
#> 
#> Attaching package: 'dplyr'
#> The following objects are masked from 'package:stats':
#> 
#>     filter, lag
#> The following objects are masked from 'package:base':
#> 
#>     intersect, setdiff, setequal, union
library(matreex)

data("fit_Fagus_sylvatica")

# Load associated climate
data("climate_species")
climate <- subset(climate_species, sp == "Fagus_sylvatica", select = -sp)
```

### Get $`\mu_G`$ range

The first step consists of computing all $`\mu_G`$ values for a species
in its climatic and basal area range. For this, we compute the $`\mu_G`$
range of the species and simulate a matrix for each values of $`\mu_G`$,
with a small step. Keep in mind that the time of this computation rely
mostly on the step and this step will influence the precision of the
simulation later. The mu range step is done inside the `make_mu_gr`
function call, but it’s possible to check it before.

``` r

mu_range <- getRangemu(
    climate = climate, fit = fit_Fagus_sylvatica, BA = seq(0, 200, by = 10), 
    mesh = seq(90, get_maxdbh(fit_Fagus_sylvatica) * 1.1, by = 2))
mu_range
#>        min        max        sig 
#> -3.0816495  1.9396032  0.6229244
```

*Note : Low values highly depend on maximum basal area, so, one can
limit the $`\mu_G`$ computation time if he expect the basal area to stay
low during simulation.*

Making the mu matrix takes more or less the same arguments as the
function `make_IPM` in term of integration levels for Gauss-Legendre and
mid-bin methods. The important argument that limit computation time is
`stepMu` variable.

``` r

mu_Fagus_sylvatica <- make_mu_gr(
    species = "Fagus_sylvatica", fit = fit_Fagus_sylvatica,
    mesh = c(m = 700, L = 90, U = get_maxdbh(fit_Fagus_sylvatica) * 1.1),
    verbose = TRUE, stepMu = 0.1)
#> Mu range done
#> Launching mu computation loop
#> GL integration occur on 21 cells
#> midbin integration occur on 25 cells
#> Loop done.
#> Time difference of 0.841 secs
```

This object is a matrix with as many row as integrated cells for a given
$`\mu_G`$, and a range of $`\mu_G`$ in column. During simulation, the
loop will compute the $`\mu_G`$ needed for climate and basal area for a
given time and extract from the matrix the required columns.

**This step is 5 times longer than extracting the IPM matrix, this is
the bottleneck during simulation.**

``` r

step_climate <- subset(
    climate, 
    climate_label == "optimum", 
    select = -climate_label
)
step_climate <- drop(as.matrix(step_climate))
Fagus_IPM_BA20 <- get_step_IPM(x = mu_Fagus_sylvatica, BA = 20, 
                               climate = step_climate, sim_corr = "cut")
Fagus_IPM_BA20[12:17, 12:17]
#> 6 x 6 sparse Matrix of class "dgCMatrix"
#>                 
#> [1,] . . . . . .
#> [2,] 1 . . . . .
#> [3,] . 1 . . . .
#> [4,] . . 1 . . .
#> [5,] . . . 1 . .
#> [6,] . . . . 1 .
dim(Fagus_IPM_BA20)
#> [1] 748 748
```

### Simulations

Once the $`\mu_G`$ matrix is created, creating species and simulating is
really close to simulating with IPM. Because the $`\mu_G`$ matrices are
not defined for a specific climate, we need to set one to simulate on
it. For now we only set a single climate that will not change during
simulation.

``` r

time <- 100

Fagus_sylvatica <- species(IPM = mu_Fagus_sylvatica, init_pop = def_initBA(20), 
                       harvest_fun = def_harv)

forest <- forest(species = list(mu_Fagus = Fagus_sylvatica))
set.seed(42)
memor_mu <- sim_deter_forest(forest, tlim = time, climate = step_climate,
                                    equil_dist = time, equil_time = time,
                                    verbose = TRUE, correction = "cut")
#> Warning in sim_deter_forest.forest(forest, tlim = time, climate = step_climate, : The equil_dist value is low and could lead to inappropriate equilibrium states. A recommended value is 1000. 
#> This warning  will be printed once by session and is desactivable with options(W_matreex_edist = FALSE)
#> apply a IPM cut correction
#> Starting while loop. Maximum t = 100
#> Simulation ended after time 100
#> BA stabilized at 10.47 with diff of 10.84 at time 100
#> Time difference of 3.47 secs

memor_mu %>%
    filter(var %in% c("BAsp", "H", "N"), ! equil, value != 0) %>%
    ggplot(aes(x = time, y = value)) +
    facet_wrap(~ var, scales = "free_y") +
    geom_line(linewidth = .4) + geom_point(size = .4)
```

![](mu_simulation_files/figure-html/simulation-1.png)

We can compare this with a classical IPM simulation to see that it’s not
so different. Obviously this takes some times since integration takes
longer. To limit this, we only integrate for basal area up to 40.

``` r

ipm_Fagus <- make_IPM(
    "Fagus_sylvatica", step_climate, "opt_Fagus_clim", fit = fit_Fagus_sylvatica,
    mesh = c(m = 700, L = 90, U = get_maxdbh(fit_Fagus_sylvatica) * 1.1),
    BA = 0:40, verbose = TRUE
)
#> Launching integration loop
#> GL integration occur on 21 cells
#> midbin integration occur on 25 cells
#> Loop done.
#> Time difference of 22.7 secs
Fagus_sylvatica_ipm <- species(IPM = ipm_Fagus, init_pop = def_initBA(20), 
                               harvest_fun = def_harv)
forest_ipm <- forest(species = list(ipm_Fagus = Fagus_sylvatica_ipm))
set.seed(42)
memor_ipm <- sim_deter_forest(forest_ipm, tlim = time, 
                                     equil_dist = time, equil_time = time,
                                     verbose = TRUE, correction = "cut")
#> apply a IPM cut correction
#> Starting while loop. Maximum t = 100
#> Simulation ended after time 100
#> BA stabilized at 10.85 with diff of 10.65 at time 100
#> Time difference of 0.507 secs
```

``` r

e_memor <- dplyr::bind_rows(ipm = memor_ipm, mu = memor_mu, .id = "meth")
par(mfrow= c(1, 2))
e_memor %>%
    filter(var %in% c("BAsp", "N"), ! equil, value != 0) %>%
    ggplot(aes(x = time, y = value, color = meth)) +
    facet_wrap(~ var, scales = "free_y") +
    geom_line(linewidth = .4, linetype = "dotted") + geom_point(size = .4)
```

![comparison of simulations with integrated matrix and \$\mu_G\$
approximation](mu_simulation_files/figure-html/compare_plot-1.png)

comparison of simulations with integrated matrix and $`\mu_G`$
approximation

``` r


e_memor %>%
    filter(var %in% c("BAsp"), ! equil) %>%
    group_by(time) %>% summarise(value = diff(value)) %>%
    ggplot(aes(x = time, y = value)) +
    ylab("BA difference") +
    geom_line(linewidth = .4, linetype = "dotted") + geom_point(size = .4)
```

![comparison of simulations with integrated matrix and \$\mu_G\$
approximation](mu_simulation_files/figure-html/compare_plot-2.png)

comparison of simulations with integrated matrix and $`\mu_G`$
approximation

### Climate evolution in time

Previous simulation specified a single climate that is used from start
to finish, with only a variation on BA. The interest of using
pre-computed values is too create new IPM matrix for a lot more
climates. But as integrating an IPM takes around 2 or minutes,
integrating a climate gradient would takes way too long, and only to use
few basal area values when we integrate between 0 and 200.

Of course we now need to define a climate at each time step of the
future simulation. For example, the simulation will start on optimum and
migrate to hot edge in a hundred years, with a small random effect.

*It’s possible to build this table by hand or provide a precise climate
evolution table, the function shown is a quick example to add noise into
a simulation*

``` r

exp_clim <- clim_gradient(climate,  start_clim = "opti", end_clim = "hot",
                           times = time, noise = rnorm, sigma = c(100, 0.01), 
                          seed = 42)

par(mfrow= c(1, 2))
plot(1:time, exp_clim$sgdd, type = "l", ylab = "sgdd", xlab = "time")
plot(1:time, exp_clim$wai, type = "l", ylab = "wai", xlab = "time")
```

![](mu_simulation_files/figure-html/build_climate-1.png)

Once the climate is set, we can simulate a species. I recreate the
species to start with a size distribution closer to the equilibrium
reached in previous simulations.

``` r

distrib <- filter(memor_mu, equil, var == "n") %>% pull(value)
Fagus_sylvatica <- species(IPM = mu_Fagus_sylvatica, init_pop = def_init_k(distrib), 
                       harvest_fun = def_harv)
clim_forest <- forest(species = list(clim_Fagus = Fagus_sylvatica))
set.seed(42)
memor_clim <- sim_deter_forest(clim_forest, tlim = time, climate = exp_clim,
                                      equil_dist = time, equil_time = time,
                                      verbose = TRUE, correction = "cut")
#> apply a IPM cut correction
#> Starting while loop. Maximum t = 100
#> Simulation ended after time 100
#> BA stabilized at 36.87 with diff of 26.40 at time 100
#> Time difference of 2.59 secs

memor_clim %>%
    filter(var %in% c("BAsp", "N"), ! equil, value != 0) %>%
    ggplot(aes(x = time, y = value)) +
    facet_wrap(~ var, scales = "free_y") +
    geom_line(linewidth = .4) + geom_point(size = .4) +
    NULL
```

![](mu_simulation_files/figure-html/clim_sim-1.png)

### Testing effect of stepMu

The BA difference is already pretty low between IPM and $`\mu_G`$
simulations, but this section will illustrate that it’s directly linked
with `stepMu` value. Error is negligible for stepMu of 0.0001, but
computing $`\mu_G`$ values takes around 2 minutes.

Code to generate figure

``` r

# Computation is long here
steps <- c(0.05, 0.01, 0.005, 0.001, 0.0005)
diff_list <- vector("list", length(steps))

for(s in seq_along(steps)){
    cat(sprintf(" %.4f", steps[s]))
    mu_Fagus <- make_mu_gr(
        species = "Fagus_sylvatica", fit = fit_Fagus_sylvatica,
        mesh = c(m = 700, L = 90, U = get_maxdbh(fit_Fagus_sylvatica) * 1.1),
        stepMu = steps[s])
    
    Fagus <- species(IPM = mu_Fagus, init_pop = def_initBA(20), 
                     harvest_fun = def_harv)
    
    forest <- forest(species = list(Fagus = Fagus))
    set.seed(42)
    memor <- sim_deter_forest(forest, tlim = time, 
                                     climate = step_climate,
                                     equil_dist = time, equil_time = time,
                                     correction = "cut") 
    
    diff_list[[s]] <- dplyr::bind_rows(ipm = memor_ipm, mu = memor, 
                                       .id = "meth") %>%
        filter(var %in% c("BAsp"), ! equil) %>%
        group_by(time) %>% summarise(value = diff(value))
}

names(diff_list) <- c("a: 5e-2", "b: 1e-2", "c: 5e-3", "d: 1e-3", "e: 5e-4")
res <- do.call("bind_rows", c(diff_list, list(.id = "stepMu")))

p <- res %>%
    ggplot(aes(x = time, y = value, color = stepMu)) +
    ylab("BA difference") +
    geom_line(linewidth = .4)
# png("stepMu.png")
p
# dev.off()
summary <- res %>% group_by(stepMu) %>%
    summarise(min = min(value), max = max(value), d = max - min)
```

![](../../../_temp/Library/matreex/extdata/stepMu.png)

    #> # A tibble: 5 × 4
    #>   stepMu      min   max      d
    #>   <chr>     <dbl> <dbl>  <dbl>
    #> 1 a: 5e-2 -0.198      0 0.198 
    #> 2 b: 1e-2 -0.0637     0 0.0637
    #> 3 c: 5e-3 -0.0456     0 0.0456
    #> 4 d: 1e-3 -0.0312     0 0.0312
    #> 5 e: 5e-4 -0.0294     0 0.0294

### Multiple species simulations

We had a second species with $`\mu_G`$ values. This is just so we can
have a distribution from species equilibrium at the climate given at
very start of this document.

``` r

data("fit_Abies_alba")
mu_Abies_alba <- make_mu_gr(
    species = "Abies_alba", fit = fit_Abies_alba,
    mesh = c(m = 700, L = 90, U = get_maxdbh(fit_Abies_alba) * 1.1),
    verbose = TRUE, stepMu = 0.001)
#> Mu range done
#> Launching mu computation loop
#> GL integration occur on 24 cells
#> midbin integration occur on 25 cells
#> Loop done.
#> Time difference of 8.9 secs

Abies_alba <- species(IPM = mu_Abies_alba, init_pop = def_initBA(20), 
                      harvest_fun = def_harv)

forest <- forest(species = list(mu_Abies = Abies_alba))
set.seed(42)
memor_abies <- sim_deter_forest(forest, tlim = time, climate = step_climate,
                                       equil_dist = time, equil_time = time,
                                       verbose = TRUE, correction = "cut")
#> apply a IPM cut correction
#> Starting while loop. Maximum t = 100
#> Simulation ended after time 100
#> BA stabilized at 24.18 with diff of 6.50 at time 100
#> Time difference of 1.91 secs

distrib_abies <- filter(memor_abies, equil, var == "n") %>% pull(value) 
Abies_alba <- species(IPM = mu_Abies_alba, 
                      init_pop = def_init_k(distrib_abies), 
                      harvest_fun = def_harv)
```

We create a forest with 2 species integrated with $`\mu_G`$ values. From
this, we just need to run the simulation. Please note that the climate
can be modified along time as before because all species use $`\mu_G`$
values. Another thing to note is the simulation time that is correlated
with the number of $`\mu_G`$ species used.

``` r

nsp_forest <- forest(species = list(Fagus = Fagus_sylvatica, Abies = Abies_alba))
set.seed(42)
memor_nsp <- sim_deter_forest(nsp_forest, tlim = time, climate = exp_clim,
                                     equil_dist = time, equil_time = time,
                                     verbose = TRUE, correction = "cut") 
#> apply a IPM cut correction
#> Starting while loop. Maximum t = 100
#> Simulation ended after time 100
#> BA stabilized at 55.81 with diff of 21.16 at time 100
#> Time difference of 4.33 secs

memor_nsp %>%
    filter(var %in% c("BAsp", "N"), ! equil, value != 0) %>%
    ggplot(aes(x = time, y = value, color = species)) +
    facet_wrap(~ var, scales = "free_y") +
    geom_line(linewidth = .4) + geom_point(size = .4)
```

![](mu_simulation_files/figure-html/unnamed-chunk-3-1.png)

If we want to simulate with species defined from $`\mu_G`$ and IPM, we
can mix them but the climate used to integrate the IPM will be used.
Providing a climate is thus useless in this case.

``` r

Fagus_sylvatica_ipm$init_pop <- def_init_k(distrib)
msp_forest <- forest(species = list(Fagus = Fagus_sylvatica_ipm, Abies = Abies_alba))
set.seed(42)
memor_msp <- sim_deter_forest(msp_forest, tlim = time, climate = exp_clim,
                                     equil_dist = time, equil_time = time,
                                     verbose = TRUE, correction = "cut")
#> Warning in sim_deter_forest.forest(msp_forest, tlim = time, climate = exp_clim,
#> : At least one species is fully integrated on a climate, so this climate will
#> be used for simulation
#> apply a IPM cut correction
#> Starting while loop. Maximum t = 100
#> Warning in sim_deter_forest.forest(msp_forest, tlim = time, climate = exp_clim,
#> : Maximum Basal Area reached for this simulation.
#> Simulation ended after time 23
#> BA stabilized at 39.78 with diff of 5.13 at time 22
#> Time difference of 0.572 secs

memor_msp %>%
    filter(var %in% c("BAsp", "N"), ! equil, value != 0) %>%
    ggplot(aes(x = time, y = value, color = species)) +
    facet_wrap(~ var, scales = "free_y") +
    geom_line(linewidth = .4) + geom_point(size = .4)
```

![](mu_simulation_files/figure-html/unnamed-chunk-4-1.png)
