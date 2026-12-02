# Init population with precise distribution

Init population with precise distribution

## Usage

``` r
def_init_kpop(x)
```

## Arguments

- x:

  Population to draw systematically. This vector should be composed of
  values in `[-lag, maxdbh]` values. This is the distribution for the
  sampled plot.

## Value

Function similar def_init but with no random effect anymore.

## Details

Possible values are :

- size in \\\[1; \inf \[\\:

  diameter in \$mm\$ for a single tree

- size in \\\]-lag; -1\]\\:

  coded value for individual in the lag. When a new individual is
  recruited, it will start at the maximum lag value (-lag) and grow with
  \\s\_{t+1} = s_t + 1\\. When \\s_t = 1\\, then \\s\_{t+1} = 90\\.

- size = 0:

  coded value for a dead individual. These individuals are removed from
  memory during a simulation.

## See also

Other functions for initiating species population during simulation:
[`def_init()`](def_init.md), [`def_initBA()`](def_initBA.md),
[`def_initBA_pop()`](def_initBA_pop.md),
[`def_init_even()`](def_init_even.md), [`def_init_k()`](def_init_k.md),
[`def_init_pop()`](def_init_pop.md), [`species()`](species.md)
