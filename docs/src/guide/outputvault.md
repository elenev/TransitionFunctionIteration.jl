# Saving and Loading Results

Save a solved economy with its simulations, moments and impulse responses, reload it in a later
session, and compare saved runs. Saving is optional and needs additional packages:
[OutputVault.jl](https://www.vadimelenev.com/OutputVault.jl/stable/), which stores each economy in
its own folder (a *run*) together with the git commit of your code and any uncommitted changes, and
[Parquet2.jl](https://gitlab.com/ExpandingMan/Parquet2.jl), which writes the result tables. Parquet
is currently the only supported table format. Solving, simulating and analyzing a model work without
these packages.

## [Setup](@id saving-setup)

Install the two packages once:

```julia
using Pkg
Pkg.add(["OutputVault", "Parquet2"])
```

In each session that saves, loads or compares runs, load them and choose the output folder and the
table format:

```julia
using TransitionFunctionIteration, OutputVault, Parquet2
set_config!(Config(output_root = "results",
                   table_format = OutputVault.Formats.ParquetFormat()))
```

- `output_root` is the folder that holds the runs. A relative path such as `"results"` is relative
  to Julia's working directory, so use an absolute path if you work from different folders. If the
  folder is inside your git repository, add it to `.gitignore`; otherwise the saved files count as
  uncommitted changes.
- `table_format` is required. Set it and load Parquet2 before you call [`save_result`](@ref).

The examples on this page continue with the model `ngm` from the [Quick Start](@ref) and save to a
temporary folder.

```@setup vault
using TransitionFunctionIteration
include(joinpath(pkgdir(TransitionFunctionIteration), "examples", "ngm.jl"))
using OutputVault, Parquet2
set_config!(Config(output_root = mktempdir(),
                   table_format = OutputVault.Formats.ParquetFormat()))
```

## Naming a run

A `RunHandle` names a run by its variant, experiment (`experdef`) and branch. The run is the folder
`<output_root>/<branch>/res-<experdef>-<variant>/`:

```@example vault
rf = RunHandle("base"; branch = "main", experdef = "v1")
```

- `branch` defaults to the current git branch of the active Julia project's repository. Pass it
  explicitly outside a repository or on a detached HEAD. It chooses only the folder and does not
  switch branches.
- `experdef` defaults to `"default"`.
- Names use ASCII letters, digits and `_ . + =`; a variant may also contain `-`.

Creating a handle writes nothing.

## Saving a run

Pass the output of [`solve_and_simulate`](@ref) to [`save_result`](@ref):

```@example vault
result = solve_and_simulate(ngm; execute_kwargs = (; logging = COMPLETE))
save_result(rf, result; start = :ergodic)
nothing # hide
```

`list_run` lists what was saved in the run:

```@example vault
list_run(rf)
```

!!! warning "Saving a solution replaces the run"
    A call to `save_result` that includes `obj` deletes everything saved earlier under the same run
    name. To keep both versions, use another variant or experiment name.

`start` names the starting point of the impulse responses, here `:ergodic` because the IRF of
`solve_and_simulate` starts at the simulated mean. It is only a label (`:ss` by default): the
starting state is chosen when you call [`simulate_irf`](@ref), and `save_result` does not check the
label against it.

`solve_and_simulate` continues to the simulation even if the solver did not converge, and the run
does not record the solver's status. Check `result.errstats` before you rely on a saved run (see
[Checking solution accuracy](@ref)).

### What is saved

`save_result` takes a `NamedTuple` and saves the properties with these names:

| Property | Contents | Saved under |
|:--|:--|:--|
| `obj`, `stv` | solution and steady state; save `stv` together with `obj` | `solution/` |
| (from `obj`) | scalar and Boolean parameters ([`collect_parameters`](@ref)) | `params/` |
| `simseries`, `errs` | simulated panel and errors | `simulation/` |
| `errstats` | error statistics from [`calc_error_stats`](@ref) | `errstats/` |
| `stats` | moments by sample, `describe(...).moments` | `stats/` |
| `irf` | an [`IRFResult`](@ref), or a `NamedTuple` of them | `irf/<start>/`, or `irf/<name>/` for each name in the `NamedTuple` |
| `recursions` | a `NamedTuple` of interpolants, see below | `recursions/` |

`save_result` ignores properties with other names and gives no warning. It saves nothing from a
plain tuple.

If you computed the results step by step, collect them under these names:

```julia
stats = describe(simseries).moments
save_result(rf, (; obj, stv, simseries, errs, stats, errstats, irf); start = :ergodic)
```

With `run_simulate = false` or `run_irf = false`, `solve_and_simulate` returns an ordinary tuple, so
name its members first:

```julia
obj, stv = solve_and_simulate(ngm; run_simulate = false)
save_result(rf, (; obj, stv))
```

### Uncommitted changes

Saving a solution records the commit of the active project's repository and, if there are
uncommitted changes, their diffs. The `dirty_repo_check` keyword of `save_result` says what else to
do then, or when the project is not in a repository: `:warn` (the default), `:error` to refuse to
save, or `:ignore`.

## Adding results to a run

Call `save_result` without `obj` to add to a run whose solution is already saved. For example, save
an IRF that starts at the deterministic steady state next to the one from the simulated mean:

```@example vault
irf_ss = simulate_irf(result.obj, result.stv.endog)
save_result(rf, (; irf = irf_ss); start = :ss)
nothing # hide
```

What you save replaces what is at the same place:

- `irf` replaces the IRF with the same `start` label and keeps the others.
- `stats` replaces all samples, so pass every sample you want to keep in one call.
- `errstats` is replaced, and so are `simseries` and `errs`.
- `recursions` are saved by name, so new names are added to the earlier ones.

*Recursions* are functions of the state that you compute from a solution, such as asset values or
welfare, held as [`Interpolant`](@ref)s. Here output is tabulated on the solution's grid:

```@example vault
A = points(result.obj.exogenv).A
Y = [A[p.exst] * p.K^ngm.α for p in points(result.obj.ssg)]
output = Interpolant(result.obj.ssg, (; Y))
save_result(rf, (; recursions = (; output)))
nothing # hide
```

To keep other things with a run, such as notes, see OutputVault's
[saving and loading guide](https://www.vadimelenev.com/OutputVault.jl/stable/guide/saving_loading/).

## Loading a run

In a new session, repeat the [setup](@ref saving-setup) with the same output folder, load the code that defines
your model, and create a handle with the same names. [`load_result`](@ref) then returns everything
in the run:

```@example vault
loaded = load_result(rf; model = ngm)
keys(loaded)
```

The names match those of `solve_and_simulate`, with `params` and `recursions` added. The one
difference is `irf`, which holds one `IRFResult` for each `start` label:

```@example vault
keys(loaded.irf)
```

To load one part, name it:

| Call | Returns | Needs `model` |
|:--|:--|:--|
| `load_result(rf, :solution; model)` | `(; obj, stv)` | yes |
| `load_result(rf, :params)` | a [`MomentArray`](@ref) of parameters | no |
| `load_result(rf, :simulation)` | `(; simseries, errs)`, those that were saved | no |
| `load_result(rf, :errstats)` | a `MomentArray` | no |
| `load_result(rf, :stats)` | moments by sample, in alphabetical order | no |
| `load_result(rf, :irf)` | `IRFResult`s by `start` label | no |
| `load_result(rf, :recursions)` | interpolants by name | no |

To load several parts at once, give their names in a tuple:

```@example vault
(; simseries, irf) = load_result(rf, (:simulation, :irf))
keys(irf)
```

You get one `NamedTuple` with the parts in the order you name them. As with `load_result(rf)`, the
solution and the simulation appear as `obj`, `stv`, `simseries` and `errs`. You need `model` only if
you name `:solution`.

### The `model` argument

A saved solution stores the model's parameters, not the model itself. Supply the model to restore it:

- A model instance, `model = ngm`, is attached to the loaded solution. If its parameters differ from
  the saved ones, you get a warning.
- A model type, `model = NeoclassicalGrowthModel`, rebuilds the model from the saved parameters
  with its keyword constructor. Use it when you do not know a run's parameter values:

```@example vault
load_result(rf, :solution; model = NeoclassicalGrowthModel).obj.model
```

Each run also holds a copy of the solution and steady state as Julia objects. `native = true` reads
that copy and needs no `model`, but it needs the same model definitions and compatible versions of
Julia and the packages as when you saved:

```julia
load_result(rf; native = true)
```

### Using loaded results

Loaded results work like freshly computed ones. You can simulate again, compute new moments and
impulse responses, plot them, or start a new solve from the loaded solution:

```@example vault
describe(loaded.simseries; filters = (; low_K = x -> x.K < 0.97 * loaded.stv.endog.K)).moments.low_K(
    (:C, :K), (:mean, :std))
```

```@example vault
obj_new, stv_new = main_setup(update_model(ngm; σ = 0.025), loaded.obj)   # warm start
main_execute!(obj_new; logging = COMPLETE).status
```

Each simulation and IRF records the [`solution_id`](@ref) of the solution that produced it (see
[Provenance](@ref)):

```@example vault
loaded.simseries.provenance.solution == solution_id(loaded.obj)
```

## Comparing saved runs

Save each economy as its own run. Here a second variant has more volatile productivity:

```@example vault
ngm_hi = update_model(ngm; σ = 0.03)
hi = solve_and_simulate(ngm_hi; execute_kwargs = (; logging = COMPLETE))
rf_hi = RunHandle("high_vol"; branch = "main", experdef = "v1")
save_result(rf_hi, hi; start = :ergodic)
nothing # hide
```

[`compare_economies`](@ref) also compares saved runs. It reads the numbers it needs from disk. You do
not have to load the solutions or your model code. The moments and keywords are those of
[Moments and Comparing Economies](@ref). This example compares every run of the experiment:

```@example vault
using TransitionFunctionIteration.Transformations: RatioPct

moments = (mean_K = SimulationMoment(:K),
           resp_C = ImpulseMoment(:C, :shock_5, 3; transformation = RatioPct()),
           beta = ParameterMoment(:β))

compare_economies(moments, RunPattern(branch = "main", experdef = "v1");
                  base = :base, start = :ergodic, parameters = :distinct)
```

Each argument after `moments` is a `NamedTuple` or a `RunPattern`. Their columns appear in the order
given.

- A `NamedTuple` sets the column names. Its entries can be `RunHandle`s,
  [`EconomyResult`](@ref)s or [data](@ref "Data beside the model").
- A `RunPattern` selects runs. Use the wildcards `*` and `?` in `branch`, `experdef` and `variant`.
  `*` does not cross a `/` in a branch name; use `**` for that, as in `RunPattern(branch = "**")`.
  Each column is named after the run's variant. Selected runs must therefore have different variants.
  They are sorted by branch, experiment and variant.

`find_runs(pattern)` lists the runs that a pattern selects.

This table shows data and a benchmark run, followed by the runs that match a pattern:

```@example vault
data = (mean_K = 3.4, resp_C = 2.0)
compare_economies(moments, (; data, benchmark = rf),
                  RunPattern(branch = "main", experdef = "v1", variant = "high*");
                  start = :ergodic, parameters = :distinct)
```

You can add results that you have not saved:

```@example vault
other = solve_and_simulate(update_model(ngm; ρ = 0.8); execute_kwargs = (; logging = COMPLETE))
low_persistence = EconomyResult(; stats = other.stats, irf = other.irf,
                                  params = collect_parameters(other.obj))

compare_economies(moments, (; data, benchmark = rf, low_persistence);
                  start = :ergodic, parameters = :distinct)
```

`low_persistence` is not saved, so `start` does not apply to it. Its impulse responses start at the
simulated mean, like those saved here as `:ergodic`.

A cell shows `missing` if the run does not have that number. If a run has none of the requested
numbers, it gets no column and you see a warning.

By default, the base is the first column that is not data. Set `base` if that column is not your
benchmark. Check this when a `RunPattern` comes first, because a pattern sorts its runs.

## Reading the files outside Julia

A run folder contains Parquet tables, which Python, R, MATLAB or DuckDB can read, and `.jld2`
files, which are HDF5 files.

| File | Columns |
|:--|:--|
| `params/params.parquet` | `parameter`, `value` |
| `stats/<sample>.parquet` | `variable`, one column per statistic |
| `errstats/errstats.parquet` | `equation`, one column per statistic |
| `simulation/simseries.parquet`, `errs.parquet` | `__run`, `__period`, one column per variable |
| `irf/<start>/stats.parquet` | `__shock`, `__stat`, `__period`, one column per variable |
| `irf/<start>/paths.parquet` | `__shock`, `__run`, `__period`, one column per variable in `path_vars` |

`solution/obj.jld2` stores plain numbers, strings and arrays in these groups:

- `meta`: the model's parameters (`meta/model`), the solution id and versions;
- `grid`: one vector per state axis, with their order in `grid/__axes`;
- `exogenv`: the exogenous states and their transition matrix;
- `Pfct`, `Vfct`, `Tfct` and, if present, `Ffct`: one array per variable over the grid axes.
  `Tfct` arrays have an extra axis for next period's exogenous state.

`Pfct` holds the policies in the solver's unconstrained space: for example, a `PositiveBounded()`
variable is stored as its logarithm, and the bounds are in `Pfct/__bounds`. Row-major readers such
as h5py show the axes in reverse order. `solution/stv.jld2` has the groups `meta`, `guess`, `endog`,
`exog` and `values`. `native.jld2` holds Julia objects and is meant for Julia.

## Models with nested or derived fields

By default, the saved parameters are the model's reals, strings, symbols and numeric arrays of up to
1000 elements, including those in nested structs and NamedTuples (up to four levels). Functions,
interpolants and larger arrays are left out. Loading with a model type calls
`MyModel(; parameters...)`, in which nested structs arrive as NamedTuples.

If your model holds nested structs or derived objects, either load with a model instance, or define
which parameters to save and how to rebuild the model from them:

```julia
import TransitionFunctionIteration: to_portable, from_portable

to_portable(mdl::MyModel) = (; α = mdl.α, β = mdl.β)
from_portable(::Type{MyModel}, parameters::NamedTuple) = MyModel(; parameters...)
```

The parameter table `params`, which `compare_economies` reads, holds only the model's scalar real
and Boolean properties; add a method of [`collect_parameters`](@ref) to choose others.
