## Saved results

# Saving and loading results. The methods come with the package extension
# TransitionFunctionIterationOutputVaultExt, loaded with `using OutputVault`.

"""
    save_result(rf, result; start = :ss, dirty_repo_check = :warn) -> String

Save results in the OutputVault run `rf` and return the run's folder. `result` is the output of
[`solve_and_simulate`](@ref), or a NamedTuple with some of its properties.

Requires `using OutputVault, Parquet2` and a table format; see [Setup](@ref saving-setup). Parquet
is the only supported format. If the setup is incomplete, an error is raised and nothing is written.

If `result` has `obj`, it replaces everything saved earlier in the run. Without `obj`, the run must
already exist.

Each property is saved in its own place:

- `obj`, `stv`: `solution`, and the model's parameters in `params/params`
- `simseries`, `errs`: `simulation/simseries`, `simulation/errs`
- `errstats`: `errstats/errstats`
- `stats`: `stats/<sample>`
- `irf`, an [`IRFResult`](@ref): `irf/<start>/stats` and `irf/<start>/paths`. `irf` can also be a
  `NamedTuple` of `IRFResult`s. Each is then saved under its name, such as `irf/ss/`, and `start`
  is not used.
- `recursions`, a NamedTuple of interpolants: `recursions/<name>`

Keywords:

- `start`: a label for the impulse responses, such as `:ss` or `:ergodic`.
- `dirty_repo_check`: what to do when saving a solution with uncommitted changes, or outside a git
  repository. Choose `:warn`, `:error` or `:ignore`.
"""
function save_result end

"""
    load_result(rf, item::Symbol; model = nothing, native = false)
    load_result(rf, items::Tuple; model = nothing, native = false) -> NamedTuple
    load_result(rf; model = nothing, native = false) -> NamedTuple

Load results from the OutputVault run `rf`:

- `load_result(rf, item)` loads one part, such as `:stats`.
- `load_result(rf, items)` loads the parts named in the tuple `items`, such as `(:simulation, :irf)`.
- `load_result(rf)` loads every part in the run.

Requires `using OutputVault, Parquet2`.

The parts are:

- `:solution`: `(; obj, stv)`
- `:params`, `:errstats`: `MomentArray`s
- `:simulation`: `(; simseries, errs)`, or the one that was saved
- `:stats`: moments by sample
- `:irf`: a NamedTuple of `IRFResult`s, one for each `start` label
- `:recursions`: a NamedTuple of `Interpolant`s

`load_result(rf, items)` and `load_result(rf)` return one NamedTuple. It holds `obj`, `stv`,
`simseries` and `errs` directly, next to the other parts. With `items`, the parts come in the order
you name them.

Loading a solution needs `model`:

- A model is attached to the solution. You get a warning if its parameters differ from the saved
  ones.
- A model type is rebuilt from the saved parameters with [`from_portable`](@ref).

With `native = true`, no `model` is needed. Your model code and package versions must then match
those used for saving.

To load other files in the run, use OutputVault's `load_result_item`.
"""
function load_result end

# moves the IRF files of runs saved with OutputVault 0.3 to their current paths
function migrate_irf! end
