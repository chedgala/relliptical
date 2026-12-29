## The `relliptical` R package

`relliptical` provides fast random number generation and first/second moment computation for members of the truncated multivariate elliptical family of distributions, including the truncated Normal, Student-t, Laplace, Power Exponential (`PE`), Pearson type VII (`PVII`), Slash, Contaminated Normal (`CN`), and custom distributions specified through their density generating function (DGF). For methodological details, see Valeriano, Galarza, and Matos (2023).

### Installation

```r
# From GitHub (development version)
# install.packages("remotes")
remotes::install_github("katherineloor/relliptical")
```

Optional packages: `Ryacas` (symbolic inversion of character `expr` DGFs; otherwise a fast C++ bracketed Brent root-finder is used automatically), and `ggplot2`, `ggExtra`, `gridExtra` (for plotting examples).

### Random Number Generation (`rtelliptical`)

```r
library(relliptical)

# Truncated bivariate Normal
set.seed(1234)
mu    <- c(0, 1)
Sigma <- matrix(c(1, 0.70, 0.70, 3), 2, 2)
lower <- c(-2, -3)
upper <- c(3, 3)
sample_n <- rtelliptical(5000, mu, Sigma, lower, upper, dist = "Normal")
colMeans(sample_n)

# Truncated multivariate Laplace
sample_l <- rtelliptical(5000, mu, Sigma, lower, upper, dist = "Laplace")

# Custom DGF via R function (uses fast C++ Brent inversion when ginvFun is omitted)
sample_k <- rtelliptical(2000, c(0, 0), matrix(c(1, -0.5, -0.5, 1), 2, 2),
                         c(-2, -2), c(3, 2),
                         gFun = function(t) t^(-1/2) * exp(-2 * t^(1/4)))
```

### Truncated Moments (`mvtelliptical`)

```r
set.seed(5678)
mu    <- c(0.1, 0.2, 0.3)
Sigma <- matrix(c(1, 0.2, 0.3, 0.2, 1, 0.4, 0.3, 0.4, 1), 3, 3, byrow = TRUE)
a     <- c(-0.8, -0.7, -Inf)
b     <- c(0.5, 0.6, Inf)

mvtelliptical(a, b, mu, Sigma, dist = "t", nu = 0.80)
mvtelliptical(a, b, mu, Sigma, dist = "Laplace")
mvtelliptical(a, b, mu, Sigma, dist = "Normal", n = 1e4)
```

### References

* Fang, K. T., Kotz, S., and Ng, K. W. (2018). *Symmetric Multivariate and Related Distributions*. Chapman and Hall/CRC.
* Galarza, C. E., Matos, L. A., Castro, L. M., and Lachos, V. H. (2022). Moments of the doubly truncated selection elliptical distributions with emphasis on the unified multivariate skew-t distribution. *Journal of Multivariate Analysis*, 189, 104944. doi:10.1016/j.jmva.2021.104944
* Ho, H. J., Lin, T. I., Chen, H. Y., and Wang, W. L. (2012). Some results on the truncated multivariate t distribution. *Journal of Statistical Planning and Inference*, 142(1), 25-40. doi:10.1016/j.jspi.2011.06.006
* Neal, R. M. (2003). Slice sampling. *Annals of Statistics*, 31(3), 705-741.
* Robert, C. P., and Casella, G. (2010). *Introducing Monte Carlo Methods with R*. Springer.
* Valeriano, K. A. L., Galarza, C. E., and Matos, L. A. (2023). Moments and random number generation for the truncated elliptical family of distributions. *Statistics and Computing*, 33(1), 32. doi:10.1007/s11222-022-10200-4
