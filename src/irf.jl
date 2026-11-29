# Impulse Responses

"""
    IRFResult

Container for impulse-response function results returned by `simulate_irf`.

- `means`: `NamedTuple` of `StructArray`s (one per shock) of per-period mean paths
- `stdevs`: same structure, per-period standard deviations across simulation draws
- `other_stats`: additional user-requested statistics (see `other_stats` kwarg of `simulate_irf`)
- `paths`: per-draw raw simulation paths (non-empty only when `path_vars` is set)
- `provenance`: the IRF's `Provenance{IRFSettings}`, or `nothing`

Access individual shock paths with `irf.means.shock_name.varname`.

An `IRFResult` is also a table of its statistics, with the columns `__shock`, `__stat` and
`__period`, then one column per variable. [`irf_paths`](@ref)`(irf)` is the table of its simulated
draws.

`IRFResult(stats)` and `IRFResult(stats, paths)` construct a result from such tables. `stats` must
include the statistics `mean` and `std`. Without `paths`, the result has no draws.
"""
struct IRFResult{M,D,S,P}
    means::M
    stdevs::D
    other_stats::S
    paths::P
    provenance::Union{Nothing,Provenance{IRFSettings}}
end
IRFResult(means, stdevs, other_stats, paths) = IRFResult(means, stdevs, other_stats, paths, nothing)

shock_names(irf::IRFResult) = propertynames(irf.means)

# `IRFResult(x)` and `IRFResult(x, paths)` accept either `simulate_irf`'s per-shock results or
# tables (restored in tables.jl); the trait on the first argument picks the method.
abstract type TableStyle end
struct IsTable <: TableStyle end
struct NotTable <: TableStyle end
TableStyle(::Type{T}) where {T} = Tables.istable(T) ? IsTable() : NotTable()

IRFResult(x) = IRFResult(TableStyle(typeof(x)), x)
IRFResult(x, paths) = IRFResult(TableStyle(typeof(x)), x, paths)

# per-shock (lines, paths) tuples from simulate_irf_shock
function IRFResult(::NotTable, result; provenance = nothing)
    lines = map(s -> s[1], result)
    paths = map(s -> s[2], result)
    return IRFResult(NotTable(), lines, paths; provenance)
end

# lines: shock => statistic => StructArray, renested as statistic => shock => StructArray
function IRFResult(::NotTable, lines, paths; provenance = nothing)
    outer_keys = propertynames(lines)
    inner_keys = propertynames(first(lines))
    renested_lines = NamedTuple{inner_keys}(
        NamedTuple{outer_keys}(
            lines[outer_key][inner_key] for outer_key in outer_keys
        ) for inner_key in inner_keys
    )
    other_keys = Base.structdiff(renested_lines, (; mean = nothing, std = nothing))
    other_lines = NamedTuple{keys(other_keys)}(renested_lines)
    return IRFResult(renested_lines.mean, renested_lines.std, other_lines, paths, provenance)
end


"""
    simulate_irf(obj, endogstart; shocks=(;), T=20, N=5_000, seed=100,
                 hold_periods=dynamic_depth(obj.model), ...)

Simulate impulse response functions (IRFs) from a solved model `obj`.

- `endogstart`: initial endogenous state, either a `NamedTuple` of values or a `SimulationPanel`
  (in which case the ergodic mean is used)
- `shocks`: `NamedTuple` of forced exogenous paths after the starting period, each an exogenous
  state index or a vector of indices, e.g. `(hike = 5, hike2 = [5, 5])`; empty (the default) means
  one shock per other exogenous state plus the unconditional baseline `uncond = Int64[]`
- `T`: IRF horizon (periods)
- `hold_periods`: periods the exogenous state is held at `exog_start` before the IRF, starting
  from `endogstart` with no shock. The endogenous state after them is the IRF's initial state
  and the held periods supply the history of the variables of `augment_simulation`, so period 1
  of the IRF has no `NaN` if `hold_periods` is at least `dynamic_depth(obj.model)` (the default).
  The held periods are not part of the output.
- `N`: number of Monte Carlo draws for expectation/fan charts
- `seed`: random seed for reproducibility
- `other_stats`: NamedTuple of extra statistics, such as `(; highest = maximum)`. Each function
  receives one period's values across all paths. Read the results from `irf.other_stats`.

Returns an `IRFResult` with mean and standard-deviation paths for each shock, and its
`Provenance{IRFSettings}`.
"""
function simulate_irf(obj::ModelSolution, endogstart;
    exog_start = obj.exogenv.ssidx,
    shocks = (;), 
    T=20, 
    N=5_000,
    seed = 100,
    path_vars = (),
    other_stats = (;),
    hold_periods = dynamic_depth(obj.model),)

    stats = merge( (; mean, std), other_stats)

    if endogstart isa SimulationPanel
        endogstart = (; (k => mean(getproperty(endogstart, k)) 
            for k in endog_states(endogstart))...)
    end

    if isempty(shocks)
        other_exst = setdiff(1:exnpt(obj.exogenv), exog_start)
        shocks = (; (Symbol("shock_$i") => i for i in other_exst)...)
        shocks = merge( (uncond = Int64[],), shocks)
    end

    # Generate random numbers (the first period is the starting state)
    sz = (T - 1) => N
    rands = sample_shocks(sz, seed, 0)

    # Simulate IRF for each shock
    _simulate_irf_shock(shockvec) = simulate_irf_shock(obj, exog_start, 
        endogstart, shockvec, rands, stats, path_vars, hold_periods)

    result = map(_simulate_irf_shock, shocks)
    provenance = Provenance(solution_id(obj), tfi_version(),
                            IRFSettings(; seed, N, hold_periods, shocks = repr(shocks), endog_start = repr(endogstart)))
    return IRFResult(NotTable(), result; provenance)
end

function simulate_irf_shock(obj::ModelSolution, 
        start_exog::Integer, 
        start_endog::NamedTuple,
        shock::Union{Integer,AbstractVector{<:Integer}}, 
        rands::AbstractMatrix{<:AbstractFloat}, 
        stat_fcns::NamedTuple, 
        path_vars::NTuple{NP, Symbol} where NP,
        hold_periods::Integer)

    # Simulate exogenus states
    shock = shock isa Integer ? [shock] : shock
    T_fixed = length(shock)
    N = size(rands, 2)
    last_fixed_exog = isempty(shock) ? start_exog : shock[end]
    exog, _ = simulate_markov_chain(obj.exogenv, last_fixed_exog, rands[T_fixed+1:end, :])
    #@debug "exog" exog
    # Held periods at the starting state, then the forced and the random periods
    held = fill(start_exog, 1 + hold_periods, N)
    exog = vcat(held, repeat(shock, 1, N), exog[2:end,:])

    # Simulate model
    sim, _ = simulate(obj, exog; endog_start=start_endog, report_bounds=false, context_periods=hold_periods)

    # Summarize
    _f(fcn, var) = map(float ∘ fcn, eachrow(var))   # integer and Boolean statistics as floats
    _summarize_stat(fcn)= StructArray(map(s -> _f(fcn, s), components(sim.data)))
    lines = map(fcn -> _summarize_stat(fcn), stat_fcns)

    if !isempty(path_vars)
        paths = StructArray(
            NamedTuple{path_vars}(components(sim.data))
        )
    else
        paths = (;)
    end
    
    return lines, paths
end