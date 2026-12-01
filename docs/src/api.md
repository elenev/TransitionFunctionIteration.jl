# API Reference

## Workflow

```@autodocs
Modules = [TransitionFunctionIteration]
Pages = ["TransitionFunctionIteration.jl"]
Private = false
```

## Setup and solution

```@autodocs
Modules = [TransitionFunctionIteration]
Pages = ["setup.jl", "execution.jl", "logging.jl"]
Private = false
```

## Model interface

Implement these functions to supply your model's equations, grids and steady state; see
[Implementing a Model](@ref). Further optional functions are listed under setup, solution and
simulation.

```@autodocs
Modules = [TransitionFunctionIteration]
Pages = ["stubs.jl"]
Private = false
```

## Types

```@autodocs
Modules = [TransitionFunctionIteration]
Pages = ["abstract_types.jl", "solution_types.jl"]
Private = false
```

## State space, interpolation and exogenous process

```@autodocs
Modules = [TransitionFunctionIteration]
Pages = ["named_interpolations.jl", "exog.jl"]
Private = false
```

```@docs
TransitionFunctionIteration.Statistics.mean(::TransitionFunctionIteration.AbstractExogenv)
TransitionFunctionIteration.Statistics.var(::TransitionFunctionIteration.AbstractExogenv)
TransitionFunctionIteration.Statistics.std(::TransitionFunctionIteration.AbstractExogenv)
TransitionFunctionIteration.Statistics.median(::TransitionFunctionIteration.AbstractExogenv)
```

## Simulation and impulse responses

```@autodocs
Modules = [TransitionFunctionIteration]
Pages = ["simulation.jl", "irf.jl", "irfplotting.jl"]
Private = false
```

## Moments and tables

```@autodocs
Modules = [TransitionFunctionIteration]
Pages = ["moments.jl", "statistics_types.jl", "tables.jl", "provenance.jl"]
Private = false
```

## Transformations

```@autodocs
Modules = [TransitionFunctionIteration.Transformations]
Pages = ["transformations.jl"]
Private = false
```

## Economics utilities

```@autodocs
Modules = [TransitionFunctionIteration]
Pages = ["economics.jl"]
Private = false
```

## Template

```@autodocs
Modules = [TransitionFunctionIteration]
Pages = ["template.jl"]
Private = false
```
