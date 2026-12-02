# Delay dgCMatrix

Adding a topleft corner to a matrix filled with 0.

## Usage

``` r
# S3 method for class 'dgCMatrix'
delay(x, delay = 0)
```

## Arguments

- x:

  an object that require a delay addition

- delay:

  the number of time delay to add. single int. Its possible to give
  negative values to remove delay from previously delayed objects.
  However final delay must be positive (0 is acceptable).

## Examples

``` r
x <- new("dtCMatrix", i = c(0L, 1L, 2L, 1L, 2L, 2L), p = c(0L, 3L,  5L, 6L),
         Dim = c(3L, 3L), x = c(0.1, 0.2, 0.3, 0.1, 0.2, 0.1), uplo = "L", diag = "N")
x <- delay(x, 2)
delay(x, -1)
#> 4 x 4 sparse Matrix of class "dtCMatrix"
#>                   
#> [1,] . .   .   .  
#> [2,] 1 0.1 .   .  
#> [3,] . 0.2 0.1 .  
#> [4,] . 0.3 0.2 0.1
```
