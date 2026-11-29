# Simulation and Analysis

Use a solved model to study its simulated distribution, check equation errors, and trace responses
to shocks. The examples continue with `ngm`, `obj`, `stv`, `simseries` and `errs` from the
[Quick Start](@ref). You can also obtain them by running the bundled model, which needs StaticArrays:

```julia
using TransitionFunctionIteration
include(joinpath(pkgdir(TransitionFunctionIteration), "examples", "ngm.jl"))
```

[`solve_and_simulate`](@ref) runs the solution and the analysis in one call and returns
`(; obj, stv, simseries, errs, stats, errstats, irf)`, where `stats` holds the moments by sample.
Its keywords `simulate_kwargs`, `describe_kwargs` and `irf_kwargs` pass the options below to each
step, for example:

```julia
result = solve_and_simulate(ngm; irf_kwargs = (; path_vars = (:C, :K)))
```

To keep results for a later session, see [Saving and Loading Results](@ref).

```@setup sim
using TransitionFunctionIteration
include(joinpath(pkgdir(TransitionFunctionIteration), "examples", "ngm.jl"))
using Plots
```

## Stochastic simulation

```julia
simseries, errs = simulate(obj, stv)
```

`simseries` contains the state variables and the `simvars` returned by your model. `errs` records the
equation and transition errors at the same states; see [Checking solution accuracy](@ref). Each
variable is a matrix with one row per period and one column per simulation run:

```@example sim
size(simseries.C)
```

`simseries`, `errs`, moment tables and impulse responses are also Tables.jl tables, so packages that
accept such tables take them directly.

Keyword arguments of `simulate`:

| Argument | Default | Description |
|---|---|---|
| `sz` | `10_000 => 12` | Periods per run `=>` number of runs |
| `burn` | `500` | Burn-in periods discarded |
| `seed` | `100` | RNG seed |
| `exog_start` | steady-state index | Exogenous state in the first period |
| `endog_start` | `stv.endog` | Endogenous state in the first period |
| `context_periods` | `dynamic_depth(model)` | Extra history for variables computed from several periods; excluded from output |
| `report_bounds` | `true` | Report the simulated range of each state against its grid |

If added variables need lags, `context_periods` supplies that history after the burn-in and before
the reported sample. Set it to at least the longest lag to avoid initial `NaN` values; see
`augment_simulation` in [Implementing a Model](@ref).

With `report_bounds = true`, `simulate` logs whether each endogenous state stays inside its grid.
Run the same check later with [`check_bounds`](@ref)`(simseries, obj)`.

## Computing moments

Call `describe` to summarize the simulated distribution. Its `moments` and `stderrs` each contain
one table per sample; `uncond` is the unconditional sample:

```@example sim
out = describe(simseries)
out.moments.uncond((:C, :K, :Y), (:mean, :std, :ac))
```

The statistics are `:mean`, `:std`, `:minimum`, `:maximum`, `:ac` (first-order autocorrelation),
the percentiles `:p5`, `:p25`, `:p50`, `:p75`, `:p95`, and `:cor_<state>_lag0`, the correlation
with each endogenous state. `correlation_vars` chooses the variables and lags of these
correlations, as a vector of names (lag 0) or of `name => lag` pairs; `:cor_K_lag1` is the
correlation of a variable with `K` one period earlier. `additional_stats` adds statistics as a
NamedTuple of functions, each applied to one variable's series, for example
`additional_stats = (; maxabs = x -> maximum(abs, x))`.

Each statistic is computed within each simulation run and then averaged across runs. `moments` holds
these averages and `stderrs` their standard errors, computed from the variation across runs. So
`:maximum` is the average of the runs' maxima, not the largest value in the whole simulation, and
likewise for `:minimum` and the percentiles. To compute statistics over a single long sample,
simulate one run, for example `simulate(obj, stv; sz = 100_000 => 1)`; its `stderrs` are zero.

### Conditional moments

To summarize particular states of the economy, define samples with `filters`. Each function
selects periods to include, and `uncond` is always reported as well. Here `low_K` keeps periods when
capital is more than 3% below its deterministic steady state:

```@example sim
out = describe(simseries; filters = (; low_K = x -> x.K < 0.97 * stv.endog.K))
out.moments.low_K((:C, :K, :Y), (:mean, :std))
```

Conditional samples are also computed run by run, so choose conditions that occur many times in every
run, or simulate fewer, longer runs:

- A statistic is `NaN` if any run selects too few periods for it. For example, `:std` and `:ac` need
  more than a single period.
- `:ac` and lagged correlations pair each selected period with the previous *selected* one, which
  need not be the period before it.

With `dropnan = true`, every observation that contains a `NaN` is left out of all samples.

### Reading a `MomentArray`

Rows are variables and columns statistics, both looked up by name:

```@example sim
stats = out.moments.uncond
stats(:C, :mean)                      # a number
```

```@example sim
stats((:C, :K), :mean)                # a NamedTuple of means
```

```@example sim
stats(:C, (:mean, :std))              # a NamedTuple of statistics of C
```

```@example sim
stats((:C, :K), (:mean, :std))        # a MomentArray of the selected rows and columns
```

`stats(Val((:C, :K)), Val((:mean, :std)))` makes the same selection with the names fixed at compile
time, which is faster inside a function. To tabulate moments across economies, see
[Moments and Comparing Economies](@ref).

## Checking solution accuracy

```@example sim
errstats = calc_error_stats(errs)
```

Each row is an equilibrium condition or state transition. The columns report the mean and
percentiles `:p50`, `:p75`, `:p90`, `:p95`, `:p99` and `:p100` (the maximum) of its absolute error.
These measure how well the interpolated solution satisfies the model along the simulated paths.

Equation errors are in the units of your residuals. You can rescale them by implementing
[`normalize_fx_errors`](@ref TransitionFunctionIteration.normalize_fx_errors) for your model.
Transition errors are in the units of the states. If errors are large, check the solver's
convergence and refine the grid where the simulation goes. The simulation-error plot below helps
locate those states. Choose other percentiles with the `percentiles` keyword.

## Impulse response functions

Use `simulate_irf` to compare paths under different shocks from the same starting state. It
simulates many paths for each shock and reports their mean, standard deviation and any additional
statistics you request:

```@example sim
irf = simulate_irf(obj, simseries; path_vars = (:C, :K, :Y))
propertynames(irf.means)
```

The second argument is the starting endogenous state: a `NamedTuple`, or a `SimulationPanel`, whose
mean is then used. Keyword arguments:

| Argument | Default | Description |
|---|---|---|
| `T` | `20` | Length of each path, including the starting period |
| `N` | `5_000` | Number of simulated paths per shock |
| `seed` | `100` | RNG seed |
| `shocks` | one per other exogenous state, plus `uncond` | NamedTuple of forced exogenous paths, e.g. `(uncond = Int[], up = 5, up2 = [5, 5])` |
| `exog_start` | steady-state index | Exogenous state in the starting period |
| `hold_periods` | `dynamic_depth(model)` | Periods the exogenous state is held at `exog_start` before the starting period, to fill the variables of `augment_simulation`; not output |
| `path_vars` | `()` | Variables whose individual paths are kept in `irf.paths`, needed for fan charts |
| `other_stats` | `(;)` | NamedTuple of functions for statistics besides the mean and standard deviation, each applied to one period's values across paths |

A shock specifies an exogenous state index or a vector of indices. The `uncond` path draws states
normally, without a forced shock. Your own `shocks` replace the default ones, so include
`uncond = Int[]`, listed first, if you need a reference path.

Read paths by shock name and variable. Each has `T` elements, including the starting period; the
forced shock begins in the second period:

```@example sim
irf.means.shock_5.C       # mean path of C when the exogenous state moves to 5 in period 2
```

```@example sim
irf.stdevs.shock_5.K      # standard deviation of K across paths
```

The response to a shock is the shock path compared with `uncond`, the no-shock path from the same
starting point. [`ImpulseMoment`](@ref) reads points of a response, and the plot recipes below draw
it.

A statistic named in `other_stats` is read from `irf.other_stats`, and the individual paths of the
`path_vars` from `irf.paths`, as matrices with one row per period and one column per path:

```@example sim
irf_more = simulate_irf(obj, simseries; path_vars = (:C,),
                        other_stats = (; highest = maximum))
irf_more.other_stats.highest.shock_5.C[2], size(irf_more.paths.shock_5.C)
```

## Provenance

A simulation and an IRF carry a `provenance` record that identifies how they were produced:

- the [`solution_id`](@ref) of the solution, computed from its grid and function values;
- the version of TransitionFunctionIteration.jl;
- the settings of the run: for a simulation the seed, burn-in and starting states, for an IRF the
  seed, number of paths and shocks.

```@example sim
simseries.provenance
```

```@example sim
irf.provenance.solution == solution_id(obj)
```

## Plotting

The plot recipes need Plots.jl. Install it once, then load it:

```julia
using Pkg
Pkg.add("Plots")
using Plots
```

### Simulated states

```@example sim
plot(simseries; maxpoints = 5_000)
```

This is a matrix of panels of the endogenous states, with a histogram of each state on the diagonal
and scatter plots of pairs of states off the diagonal (the NGM has one state, `K`). Keyword
arguments:

| keyword      | default                | meaning |
|:-------------|:-----------------------|:--------|
| `varnames`   | all endogenous states  | variables to plot, in the order of rows and columns |
| `exst`       | all                    | keep only periods in this exogenous state |
| `maxpoints`  | `nothing` (all points) | randomly subsample scatter panels to at most this many points; histograms always use all data |
| `stategrid`  | `nothing`              | an `AbstractStateSpaceGrid`, such as `obj.ssg`; draws thin grey lines at its nodes |

For long simulations set `maxpoints`: interactive backends such as `plotly()` slow down with many
points.

### Simulation errors

```@example sim
plot(errs, simseries; maxpoints = 2_000, stategrid = obj.ssg)
```

There is one row of panels per exogenous state and one column per error. With one endogenous state,
each panel plots the error against that state. With two, each panel plots the two states against
each other, colored by the absolute error. Keyword arguments:

| keyword       | default                         | meaning |
|:--------------|:--------------------------------|:--------|
| `errnames`    | all errors                      | tuple of error names to plot (the columns) |
| `exogstates`  | all values in `simseries.exst`  | exogenous states to plot (the rows) |
| `endogstates` | the first two endogenous states | one or two endogenous state names for the axes |
| `stategrid`   | `nothing`                       | an `AbstractStateSpaceGrid`; draws thin grey lines at its nodes |
| `maxpoints`   | `nothing` (all points)          | randomly subsample each panel to at most this many points |

### Policy and value functions

```@example sim
plot(obj.Vfct, :C, (; exst = 3))
```

This plots one output of an interpolant against the state variables not fixed by the third
argument: a line for one free state, a filled contour for two. For a vector-valued output pass
`(:C, i)` to plot element `i`. The keyword `transform` applies a function to the values.

`Pfct` stores the policy in the solver's unconstrained space: a variable with
`PositiveBounded()` is stored as its logarithm. Plot such a policy with `transform = exp`:

```@example sim
plot(obj.Pfct, :C, (; exst = 3); transform = exp)
```

### [Impulse responses](@id plot-irfs)

Choose the variables, labels and units for an impulse-response plot with `ReportedVariable`.
Group them in an `IRFPage` to create a panel for each variable. A vector gives one row of panels;
a matrix determines their row and column positions:

```@example sim
using TransitionFunctionIteration.Transformations: RatioPct

page = IRFPage([ReportedVariable(:C; label = "Consumption", transformation = RatioPct()),
                ReportedVariable(:K; label = "Capital",     transformation = RatioPct()),
                ReportedVariable(:Y; label = "Output",      transformation = RatioPct())])
plot(irf, page, :shock_5; sd = 2, size = (900, 300))
```

The third argument is a shock in `irf.means`. Each panel plots the variable's mean path under that
shock against the periods `0:T-1`, with the starting period as 0. The transformation compares it
with a basis path, by default the first path in `irf.means` (`uncond` here); the `basis` keyword
chooses another. Here `RatioPct()` gives the percentage response relative to the no-shock
path, `100 (x / basis - 1)`, and `sd = 2` shades two standard deviations of the paths around the
mean.

Choose the transformation for what the plot should show:

| To plot | Transformation | Formula |
|:--|:--|:--|
| the level of the path | `Level()` (the default) | `x` |
| the response in the units of the variable | `DiffLevel()` | `x - basis` |
| the percentage response | `RatioPct()` | `100 (x / basis - 1)` |
| the response of a rate in percentage points | `DiffPct()` | `100 (x - basis)` |

`Pct()` only multiplies the level by 100, for example to show a rate in percent; it is not a
response. The transformations are in the `Transformations` submodule, which exports no names, so
import the ones you use, as above, or write `Transformations.RatioPct()`.

A fan chart shows the distribution of the individual paths. It needs the paths of every variable on
the page, which `simulate_irf` keeps only for the variables in `path_vars`, as in the call above:

```@example sim
plot(irf, page, :shock_5; fan = true, tail_pct = 5, pers = 0:10, size = (900, 300))
```

To plot one variable, pass its name or a `ReportedVariable` instead of a page. A bare name plots the
level of the mean path:

```@example sim
plot(irf, :C, :shock_5)
```

Keyword arguments, for a page and a single variable:

| keyword     | default                  | meaning |
|:------------|:-------------------------|:--------|
| `pers`      | `0:T-1`                  | periods to plot, counting the starting period as 0 |
| `basis`     | first key of `irf.means` | the path, a key of `irf.means`, used as the basis of the transformation (`:uncond` in this example) |
| `init`      | `nothing`                | a variable whose first value is the `init` of `DiffInitLevel` and `DiffInitPct`; by default the first value of the plotted variable |
| `trend`     | `nothing`                | a variable passed to the transformation as `trend`, for transformations of your own; the built-in ones ignore it |
| `sd`        | `false`                  | `true` or a multiplier `m`: shade `m` standard deviations around the mean |
| `fan`       | `false`                  | `true` or a number of bands: a fan chart of the paths in `irf.paths` instead of the `sd` ribbon |
| `n_bands`   | `10`                     | number of bands when `fan = true` |
| `tail_pct`  | `1.0`                    | percentile where the outermost band begins; bands are symmetric, so the default spans the 1st to the 99th percentile |
| `fan_alpha` | `0.8`                    | opacity at the center of the fan |
| `legendon`  | `false`                  | page only: which panel shows the legend (`false` none, `true` the first, or a panel number) |

Each panel is titled with the variable's `label`, and its y-axis is labeled by the transformation.
