# Saving API

`save_result`, `load_result` and `compare_economies` for saved runs need two more packages:

```julia
using TransitionFunctionIteration, OutputVault, Parquet2
```

See [Saving and Loading Results](@ref) for setup and examples. `to_portable` and `from_portable`
need neither package.

## Save and load

```@autodocs
Modules = [TransitionFunctionIteration]
Pages = ["saving.jl"]
Private = false
```

## Comparison

[`compare_economies`](@ref) also compares saved runs. Pass them as `RunHandle`s in a `NamedTuple`, or
select them with a `RunPattern`. A pattern names each column after the run's variant. Selected runs
must therefore have different variants.

The function reads the numbers it needs from disk. You can compare runs without loading their
solutions or your model code.

`start` chooses the saved impulse responses by their label. The default is `:ss`.

If a run has none of the requested numbers, it gets no column and you see a warning. See
[Comparing saved runs](@ref) for examples.

## Plain data

```@autodocs
Modules = [TransitionFunctionIteration]
Pages = ["portable.jl"]
Private = false
```
