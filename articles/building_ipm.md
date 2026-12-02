# Building IPM

This vignette exposes how the **integral projection models** (later
named IPM) are built and some mathematical explanations of the
integration within
[matreex](https://forge.inrae.fr/lessem/rpackages/matreex) package. The
package can model the dynamics of monospecific or multispecific tree
communities. It comprises four chapters about 1. default function call,
2. methods for Gauss Legendre, 3. midbin integration, and 4. more code
examples for specific calls.

The basic [matreex](https://forge.inrae.fr/lessem/rpackages/matreex)
functions are shown in [a previous introductory vignette](matreex.md).

## Rapid description of the Integral Projection Model

Details on the fitting and the integration of IPM model can be found in
Ellner et al. ([2016](#ref-ellner2016)). Briefly, an IPM predicts the
size distribution, $`n(z', t+1)`$, of a population at time t+1 from its
size distribution at time t, $`n(z, t)`$, with $`z`$ the size at t and
$`z'`$ the size at $`t + 1`$, based on the following equation (Ellner et
al. ([2016](#ref-ellner2016))):

``` math
n(z', t+1) = \int_{L}^{U} K(z', z) n(z, t) dz 
```

with $`L`$ and $`U`$ being, respectively, the lower and upper
integration sizes for the kernel $`K`$.

The kernel $`K(z' ,z)`$ can be split into the survival and growth kernel
$`P(z' ,z)`$ and the fecundity kernel $`F(z', z)`$, as follows :
$`K(z' ,z) = P(z' ,z) + F(z' ,z)`$ .

The fecundity kernel $`F(z', z)`$ gives the size distribution of newly
recruited trees at time $`t+1`$ as a function of the size distribution
at time t. The survival and growth kernel $`P(z', z)`$ is defined as
$`P(z', z) = s(z) \times G(z', z)`$, $`s`$ being the survival function
and $`G`$ the growth function. The kernel $`K(z' ,z)`$, thus, integrates
three key vital rate functions: growth, survival, and recruitment. The
kernel $`P`$ is numerically approximated with a big iteration matrix and
the continuous size distribution $`n`$ is approximated by a big state
vector. The dimension and width of the size classes are selected to
ensure an accurate numerical integration of the kernel $`P`$. Details on
the numerical integration are given below and in Kunstler et al.
([2021](#ref-kunstler2021)) and Guyennon et al.
([2023](#ref-guyennon2023)) . Note, that this package does not cover the
statistical fitting of the vital rates functions.

## Methods

To build the IPM we combine two different integration approaches in this
package: Gauss-Legendre (GL) and Mid-bin. The first one is more precise
but takes a lot more time, whereas the second is rapid but results in
poorer approximation, particularly for complex shapes of the growth
kernel.

### Band matrix

To speed up computations, several methods are used :

- The upper half of the matrix is not integrated because it represents
  negative growth which is impossible with our fitted models.

- Only cells next to the diagonal are integrated because tree growth is
  very slow. These cells are integrated either with Gauss-Legendre or
  Mid-bin methods. Gauss-Legendre is used close to the diagonal,
  corresponding to small growth values, for which we expect the largest
  probabilities in the growth kernel. The number of cells integrated in
  GL is named $`N_{int}`$ and covers growth up $`50 mm`$ by default.
  After $`50 mm`$ growth, the integration is done with the Mid-bin
  method, for 25 cells.

- Since the integration takes place over a band matrix parallel to the
  diagonal, it is possible to integrate a matrix along $`z`$ and
  $`\delta_z`$ using a change of dimension where
  $`\delta_z = z_{t+1} - z_t`$. This allows to vectorise the
  computation.

- The GL method uses different levels of integration for the two
  dimensions of integration. This will be explained in more detail in
  the next chapters.

![Transition between IPM and the integrated band matrix. Dashed line is
the identity where \$z_t = z\_{t+1}\$ and dark blue distribution is an
expected distribution of the growth
kernel.](building_ipm_files/figure-html/band_matrix-1.png)

Transition between IPM and the integrated band matrix. Dashed line is
the identity where $`z_t = z_{t+1}`$ and dark blue distribution is an
expected distribution of the growth kernel.

### Gauss Legendre

$`N_{int}`$ is defined by the `mesh` argument of the functions. From the
`mesh` argument, a $`mesh_{size}`$ vector is defined by values between
$`L+h`$ and $`U-h`$, with $`h = \frac{U - L}{m}`$. $`N_{int}`$ is the
index of the last cell for which
$`(mesh_{size} - (L + \frac{h}{2}) < tresh`$ is true. Where $`tresh`$ is
the maximum growth for which GL is applied (by default 50mm). We can
also understand it as

``` math
N_{int} \approx \frac{tresh}{h}  \approx \frac{tresh \times m}{U - L}
```

For each cell under Gauss-Legendre integration method, multiple
integration levels are used: on $`size_t`$ we integrate at $`level = 3`$
whereas on $`\delta_z`$ we integrate at
$`level = \frac{level_{param}}{3}`$. The input parameter
$`level_{param}`$ default value is 420. This is used because as seen
earlier we expect most variation to exist along the $`\delta_z`$ axis.

The position of the nodes and their weights is given by the
[`statmod::gauss.quad()`](https://rdrr.io/pkg/statmod/man/gauss.quad.html)
function. A correction is however applied in order to offset the
position of the nodes on the $`\delta_z`$ axis because the growth to
reach the same value of $`z_{t+1}`$ is larger for a point corresponding
to a smaller value of $`z_{t}`$ within the cell than for a point at
larger value of $`z_{t}`$ within the cell. The offset value is the
position of the nodes on $`z_t`$.

![Integration offset on \$\delta_z\$ for a single cell \$y\$. Level for
\$\delta_z\$ is an example. The diagonal dashed line is the identity
where \$\delta_z = z_t\$ and the horizontal dotted line marks the cell
limit.](building_ipm_files/figure-html/gauss_legendre_offset-1.png)

Integration offset on $`\delta_z`$ for a single cell $`y`$. Level for
$`\delta_z`$ is an example. The diagonal dashed line is the identity
where $`\delta_z = z_t`$ and the horizontal dotted line marks the cell
limit.

What we need to compute is the predicted size $`g(z_{t+1})`$ depending
on the mean annual growth $`\mu_G(z)`$ at each node. Because the log
diameter growth follows a normal kernel as :

``` math
f(log(\frac{\delta_z}{y})) \sim \mathcal{N}(\mu,\sigma^2)
```
We can write the kernel of diameter $`z_{t+1}`$ as :

``` math
g(z_{t+1}) = \frac{f(\mu_G(z))}{\delta_z} = \frac{f(log(\delta_z))}{\delta_z}
```

### Midbin

For each cell under Mid-bin integration method, a single level is used
on $`z_{t+1}`$, and on $`size_t`$ we integrate at $`level = 3`$.

The position of the nodes is regular, in order to space them equally
between $`L - h/2`$ and $`U = h/2`$. Each node has the same weight.

![Mid bin
integration.](building_ipm_files/figure-html/unnamed-chunk-3-1.png)

Mid bin integration.

### Code option examples

Few specific settings allow to test partial integration, this section
will list few of them.

Beyond some points, the levels values cancel integration. For example we
can deactivate the Gauss-Legendre integration with a negative
`diag_tresh`. If the mid-bin integration has values abose `0.001`, a
message will indicate an insufficient integration.

``` r

IPM <- make_IPM(
    species = species, climate = climate, fit =  fit_Pinus_pinea,
    clim_lab = "optimum clim",
    mesh = c(m = 700, L = 90,
             U = as.numeric(fit_Pinus_pinea$info[["max_dbh"]]) * 1.1),
    BA = 0:30,
    diag_tresh = -1
)
#> Warning in make_IPM(species = species, climate = climate, fit =
#> fit_Pinus_pinea, : At least one mid_bin integration has values above 1e-2. This
#> is linked with insufficient Gauss-Legendre integration treshold. value : -1 mm.

#> Launching integration loop
#> GL integration won't occur because of negative treshold
#> midbin integration occur on 25 cells
#> Loop done.
#> Time difference of 1.49 secs
```

To deactivate mid-bin integration, the `midbin_tresh` must be set to 0.

``` r

IPM <- make_IPM(
    species = species, climate = climate, fit =  fit_Pinus_pinea,
    clim_lab = "optimum clim",
    mesh = c(m = 700, L = 90,
             U = as.numeric(fit_Pinus_pinea$info[["max_dbh"]]) * 1.1),
    BA = 0:30,
    midbin_tresh = 0
)

#> Launching integration loop
#> GL integration occur on 27 cells
#> midbin integration won't occur because of treshold at 0
#> Loop done.
#> Time difference of 21.2 secs
```

Obviously we can integrate with everything desactivated, which is really
fast and not really helpfull.

``` r

IPM <- make_IPM(
    species = species, climate = climate, fit =  fit_Pinus_pinea,
    clim_lab = "optimum clim",
    mesh = c(m = 700, L = 90,
             U = as.numeric(fit_Pinus_pinea$info[["max_dbh"]]) * 1.1),
    BA = 0:30,
    diag_tresh = -1,
    midbin_tresh = 0
)

#> Launching integration loop
#> GL integration occur on 27 cells
#> midbin integration won't occur because of treshold at 0
#> Loop done.
#> Time difference of 21.2 secs
```

Ellner, Stephen P., Dylan Z. Childs, and Mark Rees. 2016. *Data-Driven
Modelling of Structured Populations: A Practical Guide to the Integral
Projection Model*. Lecture Notes on Mathematical Modelling in the Life
Sciences. Springer International Publishing.
<https://doi.org/10.1007/978-3-319-28893-2>.

Guyennon, Arnaud, Björn Reineking, Roberto Salguero-Gomez, et al. 2023.
“Beyond Mean Fitness: Demographic Stochasticity and Resilience Matter at
Tree Species Climatic Edges.” *Global Ecology and Biogeography* n/a
(n/a). https://doi.org/<https://doi.org/10.1111/geb.13640>.

Kunstler, Georges, Arnaud Guyennon, Sophia Ratcliffe, et al. 2021.
“Demographic Performance of European Tree Species at Their Hot and Cold
Climatic Edges.” *Journal of Ecology* 109 (2): 1041–54.
<https://doi.org/10.1111/1365-2745.13533>.
