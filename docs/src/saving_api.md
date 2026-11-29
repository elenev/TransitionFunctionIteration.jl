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

```@autodocs
Modules = [Base.get_extension(TransitionFunctionIteration, :TransitionFunctionIterationOutputVaultExt)]
```

## Plain data

```@autodocs
Modules = [TransitionFunctionIteration]
Pages = ["portable.jl"]
Private = false
```
