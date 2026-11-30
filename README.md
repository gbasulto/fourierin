
<!-- README.md is generated from README.Rmd. Please edit that file -->

# fourierin

<!-- badges: start -->

[![CRAN
status](https://www.r-pkg.org/badges/version/fourierin)](https://cran.r-project.org/package=fourierin)
<!-- badges: end -->

**fourierin** computes numerical Fourier integrals of functions of one
or two variables in R. It evaluates a transform at many points at once,
using the Fast Fourier Transform (FFT) to accelerate calculations on
regular grids.

Use it to recover a probability density from its characteristic
function, compute a characteristic function from a density, or evaluate
Fourier transforms with your choice of sign and normalization.

The package accepts real or complex functions and precomputed function
values. Integration is over a finite interval or rectangle; functions
with infinite support can be approximated by choosing suitable finite
bounds.

## Installation

Install the released version from
[CRAN](https://cran.r-project.org/package=fourierin):

``` r
install.packages("fourierin")
```

Or install the development version from GitHub:

``` r
install.packages("remotes") # Only needed once
remotes::install_github("gbasulto/fourierin")
```

Installing from source, including from GitHub, requires a C++ toolchain
compatible with your R installation, such as [Rtools on
Windows](https://cran.r-project.org/bin/windows/Rtools/).

## Quick start: recover a density

The characteristic function of a standard normal distribution is
`exp(-t^2 / 2)`. Recover its density by Fourier inversion:

``` r
library(fourierin)

phi <- function(t) exp(-t^2 / 2)

out <- fourierin(
  f = phi,
  lower_int = -8, upper_int = 8,
  lower_eval = -4, upper_eval = 4,
  const_adj = -1, freq_adj = -1,
  resolution = 512
)

# Compare the real part with R's standard normal density.
signif(max(abs(Re(out$values) - dnorm(out$w))), 3)
#> [1] 3.58e-05
```

Here `out$w` contains the evaluation points, and `out$values` contains
the complex transform values. Use `Re()` to extract the density
estimate; `Im()` extracts the imaginary part. See the numerical
limitations below when interpreting the imaginary part of a
one-dimensional FFT result.

<img src="man/figures/README-normal-density-1.png" alt="The density recovered by fourierin closely follows the standard normal density across the evaluation grid." width="100%" />

The integration bounds truncate the characteristic function to
`[-8, 8]`. The evaluation bounds request density estimates on `[-4, 4)`,
using 512 equally spaced points. The upper evaluation bound is excluded.

## Fourier transform conventions

For dimension $d = 1$ or $2$, the package approximates

$$I(\boldsymbol{w}) =
\left[\frac{|s|}{(2\pi)^{1-r}}\right]^{d/2}
\int_{[\boldsymbol{a},\boldsymbol{b}]}
f(\boldsymbol{t})\thinspace{}
e^{i s\boldsymbol{w}^{\mathsf{T}}\boldsymbol{t}}\thinspace{}
\mathrm{d}\boldsymbol{t},$$

where `lower_int` and `upper_int` specify the integration bounds,
`const_adj` is $r$, and `freq_adj` is $s$. Both adjustment arguments
must be supplied explicitly.

Common choices are:

| Calculation | `const_adj` | `freq_adj` |
|:---|---:|---:|
| Characteristic function from a density | `1` | `1` |
| Density from a characteristic function | `-1` | `-1` |
| Fourier transform with kernel $e^{-iwt}$ and no prefactor | `1` | `-1` |
| Unitary Fourier transform with kernel $e^{-iwt}$ | `0` | `-1` |

## Functions and return values

`fourierin()` selects the dimension from the length of `lower_int`. You
can also call `fourierin_1d()` or `fourierin_2d()` explicitly.

| Argument | Purpose |
|:---|:---|
| `f` | A vectorized function, or precomputed values on the integration grid. |
| `lower_int`, `upper_int` | Finite integration bounds; length two for bivariate integrals. |
| `lower_eval`, `upper_eval` | Bounds of the regular evaluation grid, with the upper bound excluded. |
| `resolution` | Number of integration samples and regular evaluation points per dimension. Inferred from `f` when values are supplied. |
| `const_adj`, `freq_adj` | Normalization and exponent convention, as defined above. |
| `eval_grid` | Optional evaluation points: a vector in 1D or a two-column matrix in 2D. |
| `use_fft` | Defaults to `TRUE`; set to `FALSE` for direct summation. |

On a regular grid, a one-dimensional call returns a list with `w` and
`values`. A two-dimensional call returns `w1`, `w2`, and a complex
matrix `values`, where `values[i, j]` corresponds to `(w1[i], w2[j])`.
With `eval_grid`, only the complex values are returned, in the supplied
point order; the result can have a matrix dimension attribute.

### Evaluate at selected points

Use `eval_grid` when you need particular points instead of a regular
grid. The number of requested points is independent of the integration
resolution.

``` r
points <- c(-2, -0.5, 0, 0.75, 2)

values <- fourierin_1d(
  f = phi,
  lower_int = -8, upper_int = 8,
  const_adj = -1, freq_adj = -1,
  resolution = 512,
  eval_grid = points,
  use_fft = FALSE
)

data.frame(x = points, estimated = Re(drop(values)), exact = dnorm(points))
#>       x  estimated      exact
#> 1 -2.00 0.05399097 0.05399097
#> 2 -0.50 0.35206533 0.35206533
#> 3  0.00 0.39894228 0.39894228
#> 4  0.75 0.30113743 0.30113743
#> 5  2.00 0.05399097 0.05399097
```

In one dimension, providing `eval_grid` automatically disables the FFT.
In two dimensions, supply a two-column matrix and explicitly set
`use_fft = FALSE`. Evaluation bounds are unnecessary when `eval_grid` is
provided. Direct summation still uses a regular integration grid.

### Two-dimensional integrals

A bivariate function receives a matrix with two columns and must return
one value per row. Here the density of two independent standard normal
variables is transformed into their joint characteristic function:

``` r
joint_density <- function(x) dnorm(x[, 1]) * dnorm(x[, 2])

out2 <- fourierin_2d(
  f = joint_density,
  lower_int = c(-8, -8), upper_int = c(8, 8),
  lower_eval = c(-3, -3), upper_eval = c(3, 3),
  const_adj = 1, freq_adj = 1,
  resolution = c(64, 64)
)

dim(out2$values)
#> [1] 64 64

# The exact characteristic function is exp(-(w1^2 + w2^2) / 2).
exact2 <- outer(out2$w1, out2$w2, function(w1, w2) exp(-(w1^2 + w2^2) / 2))
signif(max(abs(out2$values - exact2)), 3)
#> [1] 2.25e-15
```

### Supply precomputed values

You can evaluate `f` yourself and pass a vector in one dimension or a
matrix in two dimensions. Samples must lie at the **midpoints** of
equally spaced integration cells, rather than at the interval endpoints:

``` r
n <- 512
step <- 16 / n
t <- -8 + ((seq_len(n) - 0.5) * step)

sampled <- fourierin_1d(
  f = phi(t),
  lower_int = -8, upper_int = 8,
  lower_eval = -4, upper_eval = 4,
  const_adj = -1, freq_adj = -1
)
```

For a matrix, rows correspond to the first integration coordinate and
columns to the second. The vector length or matrix dimensions determine
the resolution.

## Choosing bounds and resolution

- **Integration bounds control truncation.** For functions with infinite
  support, choose bounds beyond which the omitted contribution is small.
  A finer grid cannot recover the part of an integral outside those
  bounds.
- **Resolution controls sampling.** Increase it for oscillatory
  integrands or wider evaluation ranges. Powers of two are usually
  efficient for FFTs.
- **Check convergence.** Widen the integration bounds and increase the
  resolution separately, then compare results. The package does not
  return an adaptive error estimate.

### Current numerical limitations

- The one-dimensional FFT path introduces a phase shift relative to
  direct summation. This can produce a nonzero imaginary part when the
  exact result is real. Use `use_fft = FALSE` for phase-sensitive work.
- For `abs(freq_adj) != 1`, the one-dimensional FFT path omits a scaling
  factor. Use a nonzero `freq_adj` and `use_fft = FALSE` for these
  conventions.
- When passing a function to `fourierin_2d()`, use equal resolutions in
  both dimensions. For unequal resolutions, supply a precomputed matrix
  of midpoint samples.

## Documentation and support

Browse the [package website](https://gbasulto.github.io/fourierin/) for
guides, function documentation, and release notes.

See the
[vignette](https://cran.r-project.org/web/packages/fourierin/vignettes/fourierin_details.html)
for more examples and the [reference
manual](https://cran.r-project.org/web/packages/fourierin/fourierin.pdf)
for the complete function documentation. In R:

``` r
help("fourierin")
browseVignettes("fourierin")
citation("fourierin")
```

Report bugs or suggest improvements in [GitHub
Issues](https://github.com/gbasulto/fourierin/issues). For numerical
issues, include a reproducible example, your integration bounds,
resolution, transform convention, and `sessionInfo()`. Pull requests are
welcome. To update this README, edit `README.Rmd` and run
`rmarkdown::render("README.Rmd")` to regenerate `README.md` and its
figure.

### Website development

Build the [pkgdown](https://pkgdown.r-lib.org/) website from the package
root:

``` r
install.packages(c("pkgdown", "remotes"))
remotes::install_deps(dependencies = TRUE)
pkgdown::build_site()
```

The site is written to `docs/`, which is excluded from version control.
The `pkgdown` GitHub Actions workflow builds pull requests and publishes
pushes to `master`. To enable publishing, select **GitHub Actions**
under **Settings \> Pages \> Build and deployment \> Source** in the
GitHub repository.

## Method and license

The FFT method follows G. W. Inverarity (2002), [“Fast Computation of
Multidimensional Fourier
Integrals”](https://doi.org/10.1137/S106482750138647X), *SIAM Journal on
Scientific Computing*, 24(2), 645–651. The numerical routines are
implemented in C++ using Rcpp and RcppArmadillo.

fourierin is released under the [MIT
license](https://opensource.org/license/mit/).
