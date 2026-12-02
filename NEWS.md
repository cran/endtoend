# endtoend 2.30

* `ETE()` and `stochastic_ETE()` now return exact expected values for every `p1`, `p2`, `L` and `N`. Previous versions replaced the expressions by their asymptotic (`N = Inf`) approximation whenever `p1*p2 < 0.05`, regardless of `N`, and could return wrong values (even zero) for large `N` because of floating-point cancellation. The expressions are now evaluated with numerically stable finite sums.
* `stochastic_ETE()` now averages unrounded conditional expectations (previously they were rounded to 4 decimals before averaging).
* `stochastic_ETE()` no longer writes a PDF file to the working directory by default (`plotspdf = FALSE`); set `plotspdf = TRUE` to export the plots.
* Updated plotting code to current 'ggplot2' syntax (`after_stat()`, `linewidth`).
* Input checks: `L` must be a positive integer or `Inf`; corrected error messages.
* Documentation: `L` is the maximum number of end-to-end transmission trials per packet; typos fixed.
