# {matreex}

This R package aims to simulate tree population dynamics with integral
projection models for single or multiple species, both including density
dependence. The simulations return the size distribution of each species
at each time step. These models can include different harvest and
disturbance events. The package includes a function to run the model
until equilibrium.

The growth,survival, and recruitment functions for key European tree
species have been developed in [Kunstler *et al*
(2020)](https://doi.org/10.1111/1365-2745.13533), [Guyennon *et al*
2023](https://onlinelibrary.wiley.com/doi/10.1111/geb.13640), and
[Barrere *et al*
2024](https://besjournals.onlinelibrary.wiley.com/doi/full/10.1111/1365-2435.14489).

## Installation

### Dependencies

This package relies on very few packages listed below, that you can
install with the following code.

`{r} deps <- c('checkmate', 'cli', 'dplyr', 'here', 'Matrix', 'purrr', 'rlang', 'statmod', 'stats', 'tidyr') for (i in deps ){ if(!require(i,character.only = TRUE)) install.packages(i) }`

### Stable version

You can install the
[matreex](https://forge.inrae.fr/lessem/rpackages/matreex) package from
[GitLab](https://forge.inrae.fr/lessem/rpackages/matreex) with :

`{r} # install.packages("remotes") remotes::install_gitlab("lessem/rpackages/matreex", host = "https://forge.inrae.fr")`

### Development version

You can install the development version of
[matreex](https://forge.inrae.fr/lessem/rpackages/matreex) from GitLab
with : It require you to have git installed.

`{r} # install.packages("remotes") remotes::install_git("https://forge.inrae.fr/lessem/rpackages/matreex", ref = "dev")`

**If you install the development version of this package, please check
the NEWS.md or
[changelog](https://lessem.pages-forge.inrae.fr/rpackages/matreex/index.html)
regularly. The package is in active development and some changes may
break your code !**

## Usage Guide

[Getting started
vignette](https://lessem.pages-forge.inrae.fr/rpackages/matreex/articles/matreex.html)
is now available to run basic simulations with
[matreex](https://forge.inrae.fr/lessem/rpackages/matreex) package.

For more scenario customisation, two vignettes about
[harvesting](https://lessem.pages-forge.inrae.fr/rpackages/matreex/articles/Harvesting.html)
and
[disturbance](https://lessem.pages-forge.inrae.fr/rpackages/matreex/articles/Disturbance.html)
are availables.

Lastly, few vignettes introduce more in depth explanation about [IPM
integration](https://lessem.pages-forge.inrae.fr/rpackages/matreex/articles/building_ipm.html),
the possibility of [climatic
variation](https://lessem.pages-forge.inrae.fr/rpackages/matreex/articles/mu_simulation.html)
and [Individual Based Model
(IBM)](https://lessem.pages-forge.inrae.fr/rpackages/matreex/articles/Individuals.html).

## Support

Issues are centralized on [the GitHub mirror
project](https://github.com/gowachin/matreex/issues).

## Roadmap

Future dev is listed on the GitLab repository project to keep track of
what we are working on. All tasks are [linked to this issue
board.](https://forge.inrae.fr/lessem/rpackages/matreex/-/boards)

## Contribution

External contributions are welcome on the [public GitHub
repository](https://github.com/gowachin/matreex/), where any user can
reports bugs, request features and contribute code. Contributions are
accepted when coming from [GitHub
pull-requests](https://docs.github.com/en/pull-requests/how-tos/create-pull-requests/creating-a-pull-request)

This package is actively developped in [INRAE
GitLab](https://forge.inrae.fr/lessem/rpackages/matreex/). This GitLab
instance is reserved to academics contributions and thus require a
French research institute account for contribution or reporting issues.
Accounts can be openned for major contributions, during academic
projects and paper publication.

A script is available to run tests and see if the package documentation
works once you have edited it. It is available in `dev/run_all_test.R`.

## License

Project is under MIT Licence.
