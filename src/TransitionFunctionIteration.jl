module TransitionFunctionIteration

using Interpolations, NonlinearSolve, ForwardDiff, StaticArrays, StructArrays
using RecipesBase
using Logging, LinearAlgebra, Random, Statistics, StatsBase, PrettyTables
using Tables: Tables
using MappedArrays: mappedarray
import DataAPI, JSON, SHA
import DataAPI: describe    # shared table-summary interface

# Types
export AbstractModel, AbstractModelSolution, AbstractExogenv, AbstractStateSpaceGrid, AbstractInterpolant, AbstractSteadyState
export StateSpaceGrid, Interpolant, Exogenv, ModelSolution, SteadyState, NextPeriod
export EvaluationMode, SolveMode, IterateMode, SimulateMode
export SteadyStateMode, AnalyticalSteadyStateMode, SystemSteadyStateMode, FixedPointSteadyStateMode
export points, dims, npt, nof, elsize, varnames, unigrids, singletons
export coefficients, knots, statespacegrid, name_values, named_coefficients

# Interface stub: model packages extend this
export calc_eqm, compute_next_period_values, steadystate, define_endog_grids, forecasts_from_policy

# Logging
export ExecutionLogger, TerminalLogger, CSVLogger
export COMPLETE, ITERATION, ITERATIONFAILED, FAILEDPOINT

# Exogenous environment tools
export ExogenvAR1, ergodic_distro, ssidx, exnpt, nex, transition_matrix, conditional_distro

# Solver
export main_setup, main_execute!, make_point, compute_expectations, TFIMethod, STPFIMethod, fisher_burmeister

# Simulation
export simulate, simulate_markov_chain, sample_shocks, calc_error_stats, check_bounds, describe, linearize, augment_simulation, dynamic_depth, augment_errors
export AbstractMoment, SimulationMoment, ImpulseMoment, ParameterMoment, CalculatedMoment, @CalculatedMoment, EconomyResult, getmoment, compare_economies, collect_parameters
export SimulationPanel, SimulationErrorPanel, endog_states, states

# Tables and provenance
export Provenance, SimulationSettings, IRFSettings, solution_id, irf_paths

# IRFs
export IRFResult, Transformations, ReportedVariable, IRFPage, simulate_irf

# MomentArray
export MomentArray, @MomentArray, row_names, col_names, row_key, stack_moments

# Main interface
export solve_and_simulate, generate_template, update_model

# Saved results (methods with OutputVault)
export save_result, load_result

# Public names that are not exported
public bounds, vals_from_policy, initial_guess_from_stv, steadystate_system, normalize_next_period_values,
    normalize_fx_errors, SolutionMethod
public Bounded, Unbounded, LowerBounded, UpperBounded, IntervalBounded, PositiveBounded, NegativeBounded
public crra, crra_strict, logutility, powerutility, powerutility_strict, ces, ces_prime, cobb_douglas,
    cobb_douglas_prime, epstein_zin_ce, epstein_zin_jensen_correction
public growth_rate, return_on_cum_price, return_on_ex_price, apply_function_to_variables
public to_portable, from_portable, migrate_irf!

include("abstract_types.jl")
include("named_interpolations.jl")
include("solution_types.jl")

include("transformations.jl")
include("statistics_types.jl")

include("stubs.jl")

include("exog.jl")
include("utils.jl")
include("logging.jl")
include("plotting.jl")

include("setup.jl")
include("execution.jl")
include("simulation.jl")
include("economics.jl")
include("template.jl")

include("irf.jl")
include("moments.jl")
include("irfplotting.jl")
include("provenance.jl")
include("tables.jl")
include("portable.jl")


"""
    solve_and_simulate(model; setup_kwargs=(;), execute_kwargs=(;), simulate_kwargs=(;),
                       describe_kwargs=(;), irf_kwargs=(;), run_simulate=true, run_irf=true)

Convenience wrapper: calls `main_setup`, `main_execute!`, `simulate`, and `simulate_irf`
in sequence. Returns a NamedTuple `(; obj, stv, simseries, errs, stats, errstats, irf)`.

Each `*_kwargs` NamedTuple is passed to its corresponding stage; `describe_kwargs` controls
samples and statistics. With `run_simulate=false`, returns the ordinary tuple `(obj, stv)`.
With simulation enabled and `run_irf=false`, returns `(obj, stv, simseries, errs)`; statistics are
computed but not included in that return. Name the tuple's members to pass them to [`save_result`](@ref).
The default IRF starts at the simulated mean. Inspect simulated errors to judge solution accuracy;
the wrapper continues to simulation regardless of the solver's returned status.
"""
function solve_and_simulate(model::AbstractModel;
    setup_kwargs=(;), execute_kwargs=(;), simulate_kwargs=(;), irf_kwargs=(;),
    describe_kwargs=(;),
    run_simulate=true, run_irf=true)

    # Setup
    @info "Setting up the model..."
    obj, stv = main_setup(model; setup_kwargs...)

    # Execute
    @info "Solving..."
    main_execute!(obj; execute_kwargs...)

    if !run_simulate
        return obj, stv
    end

    # Simulate
    @info "Simulating to produce ergodic moments..."
    simseries, errs = simulate(obj, stv; simulate_kwargs...)

    stats = describe(simseries; describe_kwargs...).moments
    errstats = calc_error_stats(errs)

    if !run_irf
        return obj, stv, simseries, errs
    end

    # IRF
    @info "Running IRFs..."
    irf = simulate_irf(obj, simseries; irf_kwargs...)

    return (; obj, stv, simseries, errs, stats, errstats, irf)
end

## Saved results

# Saving and loading results. The methods come with the package extension
# TransitionFunctionIterationOutputVaultExt, loaded with `using OutputVault`.

"""
    save_result(rf, result; start = :ss, dirty_repo_check = :warn) -> String

Save the output of [`solve_and_simulate`](@ref) (or a NamedTuple with some of its properties) in
the OutputVault run `rf`.

With `obj`, the run starts over: `save_solution(rf, (; obj, stv))`, then the parameters at
`params/params` ([`collect_parameters`](@ref)). Without `obj` the run must exist, and only the
other properties are saved. Each property present is saved at:

- `simseries`, `errs`: `simulation/simseries`, `simulation/errs`
- `errstats`: `errstats/errstats`
- `stats`: `stats/<sample>`
- `irf`: `irf/<start>/stats` and `irf/<start>/paths`
- `recursions` (interpolants, e.g. `claims`, `welfare`): `recursions/<name>`

Returns the run's folder. If the new solution cannot be moved into place (on Windows, open files can
block it), `save_solution` warns and nothing else is saved; the staging folder holding the solution
is returned and the old run is left as it was. Needs `using OutputVault`.
"""
function save_result end

"""
    load_result(rf, item::Symbol; model = nothing, native = false)
    load_result(rf; model = nothing, native = false) -> NamedTuple

Load a saved item of the OutputVault run `rf` as TFI's types:

- `:solution`: `(; obj, stv)`
- `:params`, `:errstats`: `MomentArray`s
- `:simulation`: `(; simseries, errs)`
- `:stats`: moments by sample
- `:irf`: a NamedTuple of `IRFResult`s by starting point
- `:recursions`: a NamedTuple of `Interpolant`s

Without `item`, all recognized TFI items present in the run, in one NamedTuple.
The solution and simulation are flattened into `obj`, `stv`, `simseries` and `errs`; `params` is also
included when present. Unlike `solve_and_simulate`'s single `IRFResult`, the loaded `irf` is keyed
by starting-point label. Custom items at other paths are read with OutputVault's `load_result_item`.

The portable solution files store the model's parameters ([`to_portable`](@ref)), not the model: `model` is a model (its
parameters are compared with the stored ones, and differences are a warning) or a model type (the
model is rebuilt with [`from_portable`](@ref)). `native = true` reads the solution's native
copy instead, which needs no model but the code that saved it. Needs `using OutputVault`.
"""
function load_result end

"""
    migrate_irf!(rf)
    migrate_irf!(pattern; move = false)

Move the IRF files of runs saved with OutputVault 0.3 (`irf/irf` and `irf/irf_paths`) to the
current paths `irf/ss/stats` and `irf/ss/paths`, so that queries find them. For a `RunPattern`,
every run found is listed with what would move, and the files move only with `move = true`.
Load OutputVault first, then call `TransitionFunctionIteration.migrate_irf!`.
"""
function migrate_irf! end

end
