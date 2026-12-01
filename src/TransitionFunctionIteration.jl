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
    cobb_douglas_prime, epstein_zin_ce
public growth_rate, return_on_cum_price, return_on_ex_price, apply_function_to_variables
public to_portable, from_portable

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
computed but not included in that return.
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

include("saving.jl")

end
