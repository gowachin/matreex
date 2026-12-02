# Species fited models dataset.

Reformated fitted models from Kunstler et al. 2021. Each species is
fitted for growth, survival and recruitment along climatic conditions
based on sgdd and wai. All objects were modified with the oldfit2fit
function from this package.

## Usage

``` r
fit_species

lag_species

fit_Pinus_sylvestris

fit_Pinus_pinaster

fit_Picea_abies

fit_Pinus_nigra

fit_Pinus_halepensis

fit_Quercus_ilex

fit_Fagus_sylvatica

fit_Quercus_robur

fit_Betula

fit_Quercus_petraea

fit_Quercus_pubescens

fit_Quercus_pyrenaica

fit_Quercus_suber

fit_Pinus_pinea

fit_Abies_alba

fit_Carpinus_betulus

fit_Pinus_uncinata

fit_Fraxinus_excelsior

fit_Quercus_faginea

fit_Alnus_glutinosa

fit_Populus_tremula

fit_Acer_campestre

fit_Acer_pseudoplatanus

fit_Larix_decidua

fit_Salix_caprea

fit_Prunus_padus
```

## Format

An object of class `character` of length 26.

An object of class `numeric` of length 27.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

An object of class `fit_sgr` of length 4.

## Source

https://doi.org/10.1111/1365-2745.13533

## Details

The fit_species dataset contains the vector of species stored with the
package. The lag_species dataset contains the vector of default delay
for each species.

The lag was computed by Kunstler and missing values for Betula,
Juniperus_thurifera, Prunus_padus, Quercus_faginea and Quercus_pyrenaica
are set with the mean of other species. More details is given in
https://forge.inrae.fr/lessem/rpackages/matreex/-/issues/10
