MIA Method via the NICE and ICE Approaches
================

In this vignette, we illustrate the use of the noniterative conditional
expectation (NICE) and iterative conditional expectation (ICE)
approaches to estimate the MIA functional.

## Example

We first load the package.

``` r
library(miapack)
```

#### Data Set

We use the same example dataset, `dat.sim`, as in the README file. The
dataset contains 9,297 observations with a continuous outcome `Y`, a
binary auxiliary variable `W`, and binary predictors `X1` and `X2`. The
first 10 rows of `dat.sim` are:

``` r
dat.sim[1:10,]
#>           Y X1 X2  W
#> 1        NA  0 NA  0
#> 2        NA  1  1 NA
#> 3  6.066826  1  1  1
#> 4  6.113787  1  1  1
#> 5        NA  1  1 NA
#> 6        NA NA NA  0
#> 7        NA NA NA  0
#> 8        NA  1 NA  0
#> 9  6.439700  1  1 NA
#> 10 6.859992  1 NA  1
```

#### MIA Method

The MIA method estimates the conditional outcome mean
$`\mu_{\text{MIA}}(x)`$, which is identified by
``` math
\int_{w} E [ Y | X=x, W=w, M=1 ] p( w | X=x, R_W = R_X = 1 ) dw
```
where $`R_W`$ and $`R_X`$ are indicators of non-missing values of $`W`$
and $`X`$, respectively, and $`M`$ is an indicator of a complete case
pattern (i.e., $`Y`$, $`X`$, and $`W`$ are non-missing).

#### MIA Method via Noniterative Conditional Expectation

The `mia_nice` function implements the NICE approach to estimate
$`\mu_{\text{MIA}}(x)`$, which is based on fitting models for the
conditional mean of $`Y`$ and the conditional density of $`W`$ and
performing Monte Carlo integration to compute the integral. The
`mia_nice` function requires specifying the following regression models:

- `Y_model`: Formula for the outcome model
- `W_model`: Formula for the auxiliary model when the auxiliary variable
  is univariate, or a list of formulas for each component of the
  auxiliary variable

It also requires specifying the names of the variable(s) $`X`$ by
`X_names` and their values $`x_1`$ and $`x_2`$ by `X_values_1` and
`X_values_2`, respectively.

An application of `mia_nice` to estimate
$`\mu_{\text{MIA}}(x_{1,1} = 0, x_{1,2} = 1)`$ and
$`\mu_{\text{MIA}}(x_{2,1} = 0, x_{2,2} = 0)`$ as well as their
difference is given below. Note that we set a random number seed because
the function involves performing Monte Carlo integration.

``` r
set.seed(1234)
res <- mia_nice(data = dat.sim,
                X_names = c("X1", "X2"), 
                X_values_1 = c(0, 1), X_values_2 = c(0, 0),
                Y_model = Y ~ W + X1 + X2, W_model = W ~ X1 + X2)
res
#> MIA METHOD FOR CONDITIONAL MEAN ESTIMATION
#> ==========================================
#> 
#> Setting:
#>   Method:                      Noniterative conditional expectation (NICE)
#>   Outcome variable type:       continuous
#>   Auxiliary variable(s) type:  binary (W)
#> 
#> Results:
#>   Predictor values:            X1=0, X2=1
#>   Mean estimate:               2.1335
#> 
#>   Predictor values:            X1=0, X2=0
#>   Mean estimate:               -0.1636
#> 
#>   Mean difference estimate:    2.2971
```

We can obtain 95% confidence intervals around our estimates by applying
the `get_CI` function to the output of the `mia_nice` function. The
`get_CI` function performs nonparametric bootstrap. Here, we use the
percentile method with 100 bootstrap replicates for ease of computation.

``` r
get_CI(res, n_boot = 100, type = 'perc')
#>   Bootstrapping [--------------------]   1% | Elapsed:  0s | Time Remaining:  0s  Bootstrapping [--------------------]   2% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [>-------------------]   3% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [>-------------------]   4% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [>-------------------]   5% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [>-------------------]   6% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [>-------------------]   7% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [=>------------------]   8% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [=>------------------]   9% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [=>------------------]  10% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [=>------------------]  11% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [=>------------------]  12% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [==>-----------------]  13% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [==>-----------------]  14% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [==>-----------------]  15% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [==>-----------------]  16% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [==>-----------------]  17% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [===>----------------]  18% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [===>----------------]  19% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [===>----------------]  20% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [===>----------------]  21% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [===>----------------]  22% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [====>---------------]  23% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [====>---------------]  24% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [====>---------------]  25% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [====>---------------]  26% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [====>---------------]  27% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [=====>--------------]  28% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [=====>--------------]  29% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [=====>--------------]  30% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [=====>--------------]  31% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [=====>--------------]  32% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [======>-------------]  33% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [======>-------------]  34% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [======>-------------]  35% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [======>-------------]  36% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [======>-------------]  37% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [=======>------------]  38% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [=======>------------]  39% | Elapsed:  1s | Time Remaining:  2s  Bootstrapping [=======>------------]  40% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=======>------------]  41% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=======>------------]  42% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [========>-----------]  43% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [========>-----------]  44% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [========>-----------]  45% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [========>-----------]  46% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [========>-----------]  47% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=========>----------]  48% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=========>----------]  49% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=========>----------]  50% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=========>----------]  51% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=========>----------]  52% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [==========>---------]  53% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [==========>---------]  54% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [==========>---------]  55% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [==========>---------]  56% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [==========>---------]  57% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [===========>--------]  58% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [===========>--------]  59% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [===========>--------]  60% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [===========>--------]  61% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [===========>--------]  62% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [============>-------]  63% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [============>-------]  64% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [============>-------]  65% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [============>-------]  66% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [============>-------]  67% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [=============>------]  68% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [=============>------]  69% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [=============>------]  70% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [=============>------]  71% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [=============>------]  72% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [==============>-----]  73% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [==============>-----]  74% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [==============>-----]  75% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [==============>-----]  76% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [==============>-----]  77% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [===============>----]  78% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [===============>----]  79% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [===============>----]  80% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [===============>----]  81% | Elapsed:  2s | Time Remaining:  1s  Bootstrapping [===============>----]  82% | Elapsed:  2s | Time Remaining:  0s  Bootstrapping [================>---]  83% | Elapsed:  2s | Time Remaining:  0s  Bootstrapping [================>---]  84% | Elapsed:  2s | Time Remaining:  0s  Bootstrapping [================>---]  85% | Elapsed:  2s | Time Remaining:  0s  Bootstrapping [================>---]  86% | Elapsed:  2s | Time Remaining:  0s  Bootstrapping [================>---]  87% | Elapsed:  2s | Time Remaining:  0s  Bootstrapping [=================>--]  88% | Elapsed:  2s | Time Remaining:  0s  Bootstrapping [=================>--]  89% | Elapsed:  2s | Time Remaining:  0s  Bootstrapping [=================>--]  90% | Elapsed:  2s | Time Remaining:  0s  Bootstrapping [=================>--]  91% | Elapsed:  2s | Time Remaining:  0s  Bootstrapping [=================>--]  92% | Elapsed:  2s | Time Remaining:  0s  Bootstrapping [==================>-]  93% | Elapsed:  2s | Time Remaining:  0s  Bootstrapping [==================>-]  94% | Elapsed:  3s | Time Remaining:  0s  Bootstrapping [==================>-]  95% | Elapsed:  3s | Time Remaining:  0s  Bootstrapping [==================>-]  96% | Elapsed:  3s | Time Remaining:  0s  Bootstrapping [==================>-]  97% | Elapsed:  3s | Time Remaining:  0s  Bootstrapping [===================>]  98% | Elapsed:  3s | Time Remaining:  0s  Bootstrapping [===================>]  99% | Elapsed:  3s | Time Remaining:  0s  Bootstrapping [====================] 100% | Elapsed:  3s | Time Remaining:  0s
#> BOOTSTRAP CONFIDENCE INTERVALS FOR MIA METHOD
#> =============================================
#> 
#> Setting:
#>   Confidence level:        0.95
#>   Interval type:           perc
#>   Number of replicates:    100
#> 
#> Results:
#>   Predictor values:        X1=0, X2=1
#>   CI for mean:             (2.0350, 2.2495)
#> 
#>   Predictor values:        X1=0, X2=0
#>   CI for mean:             (-0.2638, -0.0588)
#> 
#>   CI for difference:       (2.1565, 2.4539)
```

#### MIA Method via Iterative Conditional Expectation

The `mia_ice` function implements the ICE approach to estimate
$`\mu_{\text{MIA}}(x)`$. The ICE approach is based on re-expressing the
identifying functional as
``` math
\mu_{\text{MIA}}(x) = E \left[ \, E [ Y | X, W, M=1 ] \mid X=x, R_W = R_X = 1 \, \right]
```
and fitting regression models for each of the conditional expectations.
Specifically, the ICE approach involves the following steps: (1) fit a
model for the conditional outcome mean
$`g(x, w) = E [ Y | X=x, W=w, M=1 ]`$ using the complete cases; (2) for
every unit with $`X`$ and $`W`$ observed, compute the fitted outcome
mean $`\hat{g}(X, W)`$ at the unit’s observed $`X`$ and $`W`$; and (3)
regress these fitted outcome means on $`X`$ and take the prediction at
$`X = x`$ as the estimate.

The `mia_ice` function requires specifying the following regression
models:

- `Y_model`: Formula for the outcome model
- `outer_model`: Formula for the outer regression of the fitted outcome
  mean on $`X`$. The left-hand side must be `g_hat`, which denotes the
  fitted outcome mean $`\hat{E}[ Y | X, W, M = 1 ]`$, and the right-hand
  side may depend only on the variable(s) in `X_names`.

As with the `mia_nice` function, the `mia_ice` function requires
specifying the names of the variable(s) $`X`$ by `X_names` and their
values $`x_1`$ and $`x_2`$ by `X_values_1` and `X_values_2`.

An application of `mia_ice` to the same estimands is given below. Here
we use an `outer_model` that is saturated with respect to the binary
predictors `X1` and `X2`.

``` r
res_ice <- mia_ice(data = dat.sim,
                  X_names = c("X1", "X2"), 
                  X_values_1 = c(0, 1), X_values_2 = c(0, 0),
                  Y_model = Y ~ W + X1 + X2, outer_model = g_hat ~ X1 * X2)
res_ice
#> MIA METHOD FOR CONDITIONAL MEAN ESTIMATION
#> ==========================================
#> 
#> Setting:
#>   Method:                      Iterative conditional expectation (ICE)
#>   Outcome variable type:       continuous
#> 
#> Results:
#>   Predictor values:            X1=0, X2=1
#>   Mean estimate:               2.1337
#> 
#>   Predictor values:            X1=0, X2=0
#>   Mean estimate:               -0.1637
#> 
#>   Mean difference estimate:    2.2974
```

As with `mia_nice`, confidence intervals can be obtained by applying the
`get_CI` function to the output of `mia_ice`.

``` r
set.seed(1234)
get_CI(res_ice, n_boot = 100, type = 'perc')
#>   Bootstrapping [--------------------]   1% | Elapsed:  0s | Time Remaining:  0s  Bootstrapping [--------------------]   2% | Elapsed:  0s | Time Remaining:  0s  Bootstrapping [>-------------------]   3% | Elapsed:  0s | Time Remaining:  0s  Bootstrapping [>-------------------]   4% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [>-------------------]   5% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [>-------------------]   6% | Elapsed:  0s | Time Remaining:  4s  Bootstrapping [>-------------------]   7% | Elapsed:  0s | Time Remaining:  3s  Bootstrapping [=>------------------]   8% | Elapsed:  0s | Time Remaining:  3s  Bootstrapping [=>------------------]   9% | Elapsed:  0s | Time Remaining:  3s  Bootstrapping [=>------------------]  10% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [=>------------------]  11% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [=>------------------]  12% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [==>-----------------]  13% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [==>-----------------]  14% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [==>-----------------]  15% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [==>-----------------]  16% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [==>-----------------]  17% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [===>----------------]  18% | Elapsed:  0s | Time Remaining:  2s  Bootstrapping [===>----------------]  19% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [===>----------------]  20% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [===>----------------]  21% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [===>----------------]  22% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [====>---------------]  23% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [====>---------------]  24% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [====>---------------]  25% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [====>---------------]  26% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [====>---------------]  27% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [=====>--------------]  28% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [=====>--------------]  29% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [=====>--------------]  30% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [=====>--------------]  31% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [=====>--------------]  32% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [======>-------------]  33% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [======>-------------]  34% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [======>-------------]  35% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [======>-------------]  36% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [======>-------------]  37% | Elapsed:  0s | Time Remaining:  1s  Bootstrapping [=======>------------]  38% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=======>------------]  39% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=======>------------]  40% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=======>------------]  41% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=======>------------]  42% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [========>-----------]  43% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [========>-----------]  44% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [========>-----------]  45% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [========>-----------]  46% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [========>-----------]  47% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=========>----------]  48% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=========>----------]  49% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=========>----------]  50% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=========>----------]  51% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [=========>----------]  52% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [==========>---------]  53% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [==========>---------]  54% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [==========>---------]  55% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [==========>---------]  56% | Elapsed:  1s | Time Remaining:  1s  Bootstrapping [==========>---------]  57% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [===========>--------]  58% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [===========>--------]  59% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [===========>--------]  60% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [===========>--------]  61% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [===========>--------]  62% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [============>-------]  63% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [============>-------]  64% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [============>-------]  65% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [============>-------]  66% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [============>-------]  67% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [=============>------]  68% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [=============>------]  69% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [=============>------]  70% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [=============>------]  71% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [=============>------]  72% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [==============>-----]  73% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [==============>-----]  74% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [==============>-----]  75% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [==============>-----]  76% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [==============>-----]  77% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [===============>----]  78% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [===============>----]  79% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [===============>----]  80% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [===============>----]  81% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [===============>----]  82% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [================>---]  83% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [================>---]  84% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [================>---]  85% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [================>---]  86% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [================>---]  87% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [=================>--]  88% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [=================>--]  89% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [=================>--]  90% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [=================>--]  91% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [=================>--]  92% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [==================>-]  93% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [==================>-]  94% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [==================>-]  95% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [==================>-]  96% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [==================>-]  97% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [===================>]  98% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [===================>]  99% | Elapsed:  1s | Time Remaining:  0s  Bootstrapping [====================] 100% | Elapsed:  1s | Time Remaining:  0s
#> BOOTSTRAP CONFIDENCE INTERVALS FOR MIA METHOD
#> =============================================
#> 
#> Setting:
#>   Confidence level:        0.95
#>   Interval type:           perc
#>   Number of replicates:    100
#> 
#> Results:
#>   Predictor values:        X1=0, X2=1
#>   CI for mean:             (2.0392, 2.2467)
#> 
#>   Predictor values:        X1=0, X2=0
#>   CI for mean:             (-0.2624, -0.0551)
#> 
#>   CI for difference:       (2.1676, 2.4621)
```
