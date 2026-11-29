"""
    sample_shocks(sz::Pair, seed, burn) -> Matrix{Float64}

Draw a `(first(sz) + burn) × last(sz)` matrix of uniform [0,1) random numbers
using `MersenneTwister(seed)`. `sz` should be `N_periods => N_runs`.
"""
function sample_shocks(sz, seed, burn)
    rng = MersenneTwister(seed)
    return rand(rng, first(sz)+burn, last(sz))
end

"""
    simulate_markov_chain(exogenv, start, shocks) -> Matrix{Integer}

Simulate exogenous state paths from `start` for `size(shocks, 1)` periods.

- `start`: integer (broadcast to all runs) or `Vector{Integer}` (per-run)
- `shocks`: `N_periods × N_runs` matrix of uniform [0,1) draws
- Returns: `(N_periods+1) × N_runs` matrix of 1-indexed state integers
"""
function simulate_markov_chain(exogenv::AbstractExogenv, start::Integer, shocks::AbstractMatrix)
    startvec = fill(start, size(shocks,2))
    return simulate_markov_chain(exogenv, startvec, shocks)
end

function simulate_markov_chain(exogenv::AbstractExogenv, sz, start = ssidx(exogenv), seed=100, burn=0)
    shocks = sample_shocks(sz, seed, burn)
    return simulate_markov_chain(exogenv, start, shocks)
end

function simulate_markov_chain(exogenv::AbstractExogenv, start::AbstractVector{T} where T<:Integer, shocks::AbstractMatrix)
    N_periods, N_runs = size(shocks)
    states = zeros(Int64, N_periods+1, N_runs)
    cumprobs = zeros(N_runs, exnpt(exogenv))
    states[1,:] .= start
    for t in axes(shocks,1)
        this_states = view(states,t,:)
        this_shocks = view(shocks,t,:)
        cumprobs .= cumsum(exogenv.mtrans[this_states,:], dims=2)
        states[t+1,:] .= dropdims(sum(this_shocks .> cumprobs, dims=2), dims=2) .+ 1
    end
    return states, points(exogenv, states)
end


_fx_to_nt(fx::NamedTuple) = fx
function _fx_to_nt(fx::AbstractVector)
    names = ntuple(i -> Symbol("fx$i"), length(fx))
    return NamedTuple{names}(Tuple(fx))
end

# Next period's exogenous state index; falls back to ssidx at the end of the path.
get_next_exst(t, ssidx, exog_run) = t < length(exog_run) ? exog_run[t+1] : ssidx

# Merge scalar fx errors with transition errors selected for the realized next exog state.
merge_error(fx_nt, transerr, next_exst) = merge(fx_nt, map(v -> v[next_exst], transerr))

"""
    normalize_fx_errors(mdl, fx_nt, simvars) -> NamedTuple

Rescale the equation errors that [`simulate`](@ref) reports, for example by dividing a residual by
a price. This makes errors easier to compare across equations. It does not affect the solution.

Define a method for your model type. The default returns `fx_nt` unchanged.

- `fx_nt`: the residuals of `calc_eqm` at one simulated state, as a NamedTuple. If `calc_eqm`
  returns a vector, the names are `fx1`, `fx2` and so on.
- `simvars`: the state, the exogenous variables and the `simvars` of `calc_eqm` at that state.

Return a NamedTuple of scalar errors.
"""
function normalize_fx_errors(::AbstractModel, fx_nt, simvars)
    return fx_nt
end

"""
    augment_simulation(run, model) -> NamedTuple or nothing

Compute extra variables for one simulation run after `simulate()` finishes.

`run` is a `Vector` of T NamedTuples (one period per element). Return a `NamedTuple` of vectors,
one per new variable. A vector of length T - d is a variable that needs d periods of history
(d = 0: a variable of each period; d = 1: a variable of consecutive periods, such as a
one-period return). It is aligned with the last T - d periods of `run`, and the first d
periods are `NaN`.

`run` covers `context_periods` periods followed by the output periods (see `simulate`); the
context periods are dropped after augmentation. Declare the largest d of any returned variable
in `dynamic_depth(model)` so that the default `context_periods` leaves no `NaN` in the output.

The default returns `nothing` (no augmentation).
"""
augment_simulation(::StructVector, ::AbstractModel) = nothing

"""
    dynamic_depth(model) -> Int

The largest number of periods of history d (the vector length is T - d) of any variable returned
by `augment_simulation(run, model)`. It is the default of `simulate`'s `context_periods` and
`simulate_irf`'s `hold_periods`. The default is 0.
"""
dynamic_depth(::AbstractModel) = 0

"""
    apply_function_to_variables(f, oldnames, sim, newnames = oldnames) -> NamedTuple

Call `f(x, sim)` for each variable `x` of `sim` listed in `oldnames`. Return the results in a
NamedTuple.

`newnames` is a tuple of Symbols, or a function that turns an old name into a new one. `sim` is a
`StructVector`, such as the run passed to [`augment_simulation`](@ref).

Unlike `map` over the names, the result stays type-stable when the variables have different types.

```julia
apply_function_to_variables((x, sim) -> growth_rate(x), (:Y, :C), run, v -> Symbol(v, :_gr))
```
"""
@inline apply_function_to_variables(f, oldnames, sim) = apply_function_to_variables(f, oldnames, sim, oldnames)

@inline function apply_function_to_variables(f, oldnames::NTuple, sim, newnames = oldnames)
    apply_function_to_variables(f, Val(oldnames), sim, newnames)
end

@inline function apply_function_to_variables(f, oldnames::Val{OLD}, sim, flabel::Function) where OLD
    newnames = map(flabel, OLD)
    apply_function_to_variables(f, oldnames, sim, Val(newnames))
end

@inline function apply_function_to_variables(f, oldnames::Val, sim, newnames::NTuple)
    apply_function_to_variables(f, oldnames, sim, Val(newnames))
end

@generated function apply_function_to_variables(f, ::Val{OLD}, sim, ::Val{NEW}) where {OLD, NEW}
    # Create expressions like: f(components(sim).K, sim)
    calls = [:(f(getproperty(StructArrays.components(sim), $(QuoteNode(s))), sim)) for s in OLD]
    
    return quote
        outputs = ($(calls...),)
        return NamedTuple{NEW}(outputs)
    end
end

# Output rows of `simseries` with the variables of `augment_simulation` added. Each augmented
# variable is right-aligned to the T rows, with NaN in its first rows; the first `context_periods`
# rows are then dropped from all variables.
function _update_simseries_with_augmented(simseries, obj, context_periods)
    N_periods, N_runs = size(simseries)
    output_rows = (context_periods + 1):N_periods

    # Initialize iterator over runs 
    first_run, runs_iterator = Iterators.peel(eachcol(simseries))

    # Probe
    first_aug = augment_simulation(first_run, obj.model)

    # If augment_simulation returns nothing, skip augmentation
    first_aug === nothing && return simseries[output_rows, :]

    # Preallocate matrices
    F = promote_type(fieldtypes(eltype(simseries))...)
    A = similar(first(components(simseries)), F, N_periods, N_runs)
    fill!(A,NaN)

    augmat_nt = map(_ -> copy(A), first_aug)

    # Define fill function
    function fill_aug!(augmat_nt, simvector, r)
        # Compute augmented variables for this run
        augvector = augment_simulation(simvector, obj.model)
        # Right-align each variable
        foreach(augmat_nt, augvector) do mat, v
            view(mat, (N_periods - length(v) + 1):N_periods, r) .= v
        end
    end

    fill_aug!(augmat_nt, first_run, 1)  # Fill first run's augmented variables

    # Loop over runs 
    for (i, simvector) in enumerate(runs_iterator)
        r = i + 1
        fill_aug!(augmat_nt, simvector, r)
    end

    # Convert to StructArray
    augseries = StructArray(augmat_nt)

    # Merge
    return merge_structarrays(simseries[output_rows, :], augseries[output_rows, :])
end

# Compute simulated results for one period
function calc_eqm_from_state(state, obj, mode=SimulateMode())
    #@debug "Calculating equilibrium for state: $state"
   # Get exogenous state info
    exog = points(obj.exogenv)[state.exst]
    prnext = conditional_distro(obj.exogenv, state.exst)
    fullstate = merge(state, exog)

    # Policies at the state; forecasting values implied by them (see forecasts_from_policy)
    policies = map( to_constrained, obj.Pfct(state), obj.Pfct_bounds)
    forecasts = forecasts_from_policy(fullstate, policies, obj.model)

    # Compute next period's transitions and expectations
    trans = obj.Tfct(state)
    next = forecast_next(trans, obj, forecasts)

    np = compute_expectations(next, prnext, obj.model, mode)

    # Compute equilibrium residuals, next period's transitions and simulated variables
    #@debug "Simulated policys at state $state: " policies
    return calc_eqm(fullstate, policies, obj.model, np, mode), trans
end

"""
    augment_errors(obj, state, out, trans) -> (scalar_nt, vector_nt)

Add model-specific accuracy measures to the errors that `simulate` reports. Define a method for
your model, with `obj::ModelSolution{<:MyModel}`, to add errors. The default adds none.

`simulate` calls it at each simulated state, after evaluating the equilibrium conditions:

- `obj`: the `ModelSolution`, whose `Pfct`, `Vfct` and `Tfct` you can interpolate here.
- `state`: the current state, a NamedTuple of `exst` and the endogenous states.
- `out`: the result of `calc_eqm` at `state` in `SimulateMode`, `(; fx, trans, simvars)`.
- `trans`: the interpolated transitions `obj.Tfct(state)`, one value per next-period exogenous
  state.

Return a pair of NamedTuples:

- `scalar_nt`: scalar errors, added to the equation errors. A name that matches an equation error
  replaces that error. [`normalize_fx_errors`](@ref) does not rescale these errors, so scale them
  here if needed.
- `vector_nt`: vectors with one entry per next-period exogenous state, added to the transition
  errors. `simulate` keeps the entry for the realized next state.

[`calc_error_stats`](@ref) then summarizes them with the other errors. See
[Extra error diagnostics](@ref) for an example.
"""
augment_errors(obj, state, out, trans) = (;), (;)

function calc_result(state, obj)
    # Get exogenous state info
    exog = points(obj.exogenv)[state.exst]

    # Calculate equilibrium
    out, trans = calc_eqm_from_state(state, obj)

    # Expand transitions and compute errors
    out_trans = expand_transitions(out.trans, obj.exogenv)
    #out_trans = obj.Tfct(state)
    simvars = merge(state, exog, out.simvars)
    fx_nt = normalize_fx_errors(obj.model, _fx_to_nt(out.fx), simvars)   # default: unchanged
    transerr = map(-, out_trans, trans)   # NamedTuple of SVectors, one per exog state

    # Model-specific extra diagnostics (default: none, zero extra cost -- see augment_errors)
    scalar_nt, vector_nt = augment_errors(obj, state, out, trans)
    fx_nt = merge(fx_nt, scalar_nt)
    transerr = merge(transerr, vector_nt)

    return StructArray(trans), simvars, fx_nt, transerr
end

"""
    simulate(obj, stv=nothing; sz=10_000=>12, seed=100, burn=500,
             exog_start=ssidx(obj.exogenv), endog_start=stv.endog,
             context_periods=dynamic_depth(obj.model), report_bounds=true)
    simulate(obj, exog_states::AbstractMatrix{<:Integer}; endog_start, burn=0,
             context_periods=dynamic_depth(obj.model), report_bounds=true)

Simulate the solved model along stochastic paths.

The first form draws the exogenous path from `seed`: `sz = N_periods => N_runs` output periods
and runs, starting from exogenous state `exog_start`. The second form takes the exogenous path
as given: a matrix of exogenous state indices with `burn + context_periods + N_periods` rows
(burn-in, context periods, output periods) and one column per run, whose first row is the
starting state.

Returns `(simseries, errs)`, both `N_periods × N_runs`:
- `simseries`: `SimulationPanel` of state and output variables
- `errs`: `SimulationErrorPanel` of equation and transition errors. Equation errors are the
  residuals of `calc_eqm`. [`normalize_fx_errors`](@ref) can rescale them, and
  [`augment_errors`](@ref) can add more.

Both carry the same `Provenance{SimulationSettings}`. The first `burn` periods are simulated but
not used for anything. The next `context_periods` are the history that variables of
`augment_simulation` need (see `dynamic_depth`): they are augmented and then dropped from the
output. A variable that needs more history than `context_periods` has `NaN` in its first output
periods; with `context_periods = 0` nothing is dropped.
"""
function simulate(obj::ModelSolution, stv=nothing;
                  context_periods=dynamic_depth(obj.model),
                  sz::Pair=10_000=>12,
                  seed=100,
                  burn=500,
                  exog_start=ssidx(obj.exogenv),
                  endog_start=stv.endog,
                  report_bounds=true)
    # the chain has one more period than there are shocks
    shock_sz = (first(sz) + context_periods - 1) => last(sz)
    exog_states, _ = simulate_markov_chain(obj.exogenv, exog_start, sample_shocks(shock_sz, seed, burn))
    provenance = Provenance(solution_id(obj), tfi_version(),
                            SimulationSettings(; seed, burn, context_periods, exog_start = repr(exog_start),
                                               endog_start = repr(endog_start)))
    _simulate(obj, exog_states, endog_start, burn, context_periods, report_bounds, provenance)
end

function simulate(obj::ModelSolution, exog_states::AbstractMatrix{<:Integer};
                  endog_start, burn=0, context_periods=dynamic_depth(obj.model), report_bounds=true)
    provenance = Provenance(solution_id(obj), tfi_version(),
                            SimulationSettings(; seed = nothing, burn, context_periods, exog_start = nothing,
                                               endog_start = repr(endog_start)))
    _simulate(obj, exog_states, endog_start, burn, context_periods, report_bounds, provenance)
end

# the simulation itself, given the exogenous path (burn-in, context periods and output periods ×
# runs)
function _simulate(obj::ModelSolution, exog_states, endog_start, burn, context_periods, report_bounds, provenance)
    context_periods >= 0 || throw(ArgumentError("context_periods must be nonnegative, got $context_periods"))

    exog_start = first(exog_states)
    start = make_point(exog_start, endog_start)

    # Add another period so that transition errors can be computed
    exog_states = vcat(exog_states, fill(ssidx(obj.exogenv), 1, size(exog_states, 2)))
    N_periods, N_runs = size(exog_states)

    # Infer element types from a trial run (also triggers compilation)
    _, _tmp_simvar, _tmp_fxerr, _tmp_transerr = calc_result(start, obj)
    _tmp_errs = merge_error(_tmp_fxerr, _tmp_transerr, exog_start)
    sim_raw = Matrix{typeof(_tmp_simvar)}(undef, N_periods, N_runs)
    err_raw = Matrix{typeof(_tmp_errs)}(undef,   N_periods, N_runs)

    # Expand endog_start
    endog_start = StructArray(expand_transitions(endog_start, obj.exogenv))

    # Simulate each run and period
    function simulate_run!(r)
        exog_run = view(exog_states, :, r)
        trans = endog_start
        for t in axes(exog_states, 1)
            exog_idx = exog_states[t, r]
            state = make_point(exog_idx, trans[exog_idx])
            trans, sim_raw[t,r], fx_nt, transerr = calc_result(state, obj)
            err_raw[t,r] = merge_error(fx_nt, transerr, get_next_exst(t, ssidx(obj.exogenv), exog_run))
        end
    end
    threaded_foreach(simulate_run!, axes(exog_states, 2); use_threads = Threads.nthreads() > 1)

    # Remove burn-in (the rows left are the context periods and the output periods)
    t_range = (burn+1):(N_periods-1)
    simseries = StructArray(view(sim_raw, t_range, :))

    # Check bounds
    report_bounds && check_bounds(simseries, obj)

    # Augment, then drop the context periods
    simseries = SimulationPanel(_update_simseries_with_augmented(simseries, obj, context_periods),
                                propertynames(endog_start); provenance)

    # Errors for the same periods
    errs = SimulationErrorPanel(StructArray(@view err_raw[t_range[context_periods+1:end], :]); provenance)

    return simseries, errs
end

"""
    calc_error_stats(errs; percentiles=[50,75,90,95,99,100]) -> MomentArray

Summarize absolute equation and transition errors from a simulation.

Returns a `MomentArray` with error names as rows and stat names (`:mean`, `:p50`, …)
as columns. Read an entry with `out(:euler, :mean)` or `getmoment(out, :euler, :mean)`.
"""
function calc_error_stats(errs::SimulationErrorPanel; percentiles=[50, 75, 90, 95, 99, 100])

    ntprct = (; (Symbol("p$p") => x -> quantile(x, p/100) for p in percentiles)...)
    statfcns = merge((mean = mean,), ntprct)

    row_names = propertynames(errs)
    col_names = keys(statfcns)

    errvecs = map(c -> vec(abs.(c)), components(errs.data))
    data = [f(v) for v in errvecs, f in values(statfcns)]

    return MomentArray(data, row_names, col_names; rowkey = :equation)

end

"""
    check_bounds(simseries, obj)

Log whether simulated endogenous variables remain within their grid bounds.
Prints `@info` if within bounds or `@warn` if any variable exceeds the grid.
"""
function check_bounds(simseries, obj)
    endog_vars = varnames(obj.ssg)[2:end]
    for var in endog_vars
        grid = unigrids(obj.ssg)[var]
        mingrid, maxgrid = extrema(grid)
        minsim, maxsim = extrema(getproperty(simseries, var))
        all_good = (minsim >= mingrid) && (maxsim <= maxgrid)
        if all_good
            @info "Variable $var within bounds: [$mingrid, $maxgrid], simulated: [$minsim, $maxsim]"
        else
            @warn "Variable $var out of bounds! Grid: [$mingrid, $maxgrid], simulated: [$minsim, $maxsim]"
        end
    end
end


const default_percentiles = SVector(5, 25, 50, 75, 95);


# first-order autocorrelation; NaN with fewer than two values
ac1(x) = length(x) > 1 ? cor(view(x, 2:length(x)), view(x, 1:length(x)-1)) : NaN


# A multivariate stat function (v, sim) -> scalar that accesses sim field S by name.
# S is a type parameter so getproperty(sim, S) is type-stable; f receives the concrete column.
struct MultivariateStatFun{S, F}
    f::F
end
MultivariateStatFun{S}(f::F) where {S, F} = MultivariateStatFun{S, F}(f)
(msf::MultivariateStatFun{S})(v, sim) where {S} = msf.f(v, getproperty(sim, S))

const default_stats = StatisticsSet(
    (:mean, :std, :minimum, :maximum, :ac, :p5, :p25, :p50, :p75, :p95),
    (mean, std, minimum, maximum, ac1, map(p -> (x -> quantile(x, p/100)), default_percentiles)...)
    )


@inline function _describe_variable!(outrow, v, simvector, unistat_functions, multistat_functions)
    if isempty(v)
        outrow .= NaN
        return
    end
    
    N_uni = length(unistat_functions)
    N_multi = length(multistat_functions)
    N_total = N_uni + N_multi
    outrow[1:N_uni]         .= values(unistat_functions(v))
    outrow[N_uni+1:N_total] .= values(multistat_functions(v, simvector))
end

function _describe_run!(out, simvector, unistat_functions, multistat_functions)
    foreach(eachrow(out), components(simvector)) do outrow, v
       _describe_variable!(outrow, v, simvector, unistat_functions, multistat_functions)
    end
end

# @generated function _describe_run!(out, simvector::StructArray{T,N,C}, unistat_functions, multistat_functions) where {T,N,C}
#     calls = [:(
#         _describe_variable!(view(out, $i, :), getproperty(simvector, $(QuoteNode(name))), simvector, unistat_functions, multistat_functions)
#     ) for (i, name) in enumerate(fieldnames(C))]
#     return quote $(calls...); nothing end
# end

function _preallocate_stats(simvector, stat_functions, cor_functions)
    varnames = propertynames(simvector)
    F = promote_type(fieldtypes(eltype(simvector))...)
    N_stat = length(stat_functions)
    N_cor = length(cor_functions)
    N_total = N_stat + N_cor
    N_var = length(varnames)
    return Matrix{F}(undef, N_var, N_total)
end

function _describe_sample(simseries, stat_functions, cor_functions, mask)
    N_runs = size(simseries, 2)
    (first_run, first_mask), runs_iterator =
        Iterators.peel(zip(
            eachcol(simseries),
            eachcol(mask))
        )

    run_stats    = _preallocate_stats(view(first_run, first_mask), stat_functions, cor_functions)
    _describe_run!(run_stats, view(first_run, first_mask), stat_functions, cor_functions)
    mean_stats   = copy(run_stats)
    delta        = similar(run_stats)
    stderr_stats = zeros(eltype(run_stats), size(run_stats)...)

    for (n, (simvector, maskvector)) in enumerate(runs_iterator)
        filtered_simvector = simvector[maskvector] #view(simvector, maskvector)
        _describe_run!(run_stats, filtered_simvector, stat_functions, cor_functions)
        delta         .= run_stats .- mean_stats
        mean_stats   .+= delta ./ (n + 1)
        stderr_stats .+= delta .* (run_stats .- mean_stats)
    end
    # return run_stats
    N_runs > 1 && (stderr_stats .= sqrt.(stderr_stats ./ (N_runs - 1)) ./ sqrt(N_runs))
    #return mean_stats, stderr_stats 
    all_stats = merge(stat_functions, cor_functions)
    return MomentArray(mean_stats,   simseries, all_stats; rowkey = :variable),
           MomentArray(stderr_stats, simseries, all_stats; rowkey = :variable)

end

function _build_correlation_functions(correlation_vars)
    # If correlation lag isn't specified, default is contemporaneous
    if correlation_vars isa Vector{Symbol}
        correlation_vars = [var => 0 for var in correlation_vars]
    end

    # (Auto)correlation function; col = getproperty(sim, s) resolved by MultivariateStatFun
    function _cor(v, col, n)
        if length(v) <= n
            return NaN
        end
        n == 0 && return cor(v, col)
        return cor(view(v, n+1:length(v)), view(col, 1:length(col)-n))
    end

    # Create a map of correlation functions
    _corname(s, n) = Symbol("cor_$(s)_lag$(n)")
    cor_names = Tuple(_corname(s, n) for (s, n) in correlation_vars)
    cor_fcns  = Tuple(MultivariateStatFun{s}((v, col) -> _cor(v, col, n)) for (s, n) in correlation_vars)
    return StatisticsSet(cor_names, cor_fcns)
end

"""
    describe(simseries; filters=(uncond=Returns(true),), ...) -> (; moments, stderrs)

Compute per-variable summary statistics for the simulation panel.

`filters` is a NamedTuple of callables, each taking one time-period element of the panel
(a NamedTuple of variable values) and returning a `Bool`. Statistics are computed on the
subsample of periods where the filter returns `true`. The default `Returns(true)` passes
every period (unconditional moments). A statistic is `NaN` if any run has too few selected periods
to compute it.

Returns `(; moments, stderrs)` where `moments` and `stderrs` are NamedTuples of `MomentArray`s,
keyed by filter names. For the default `filters=(uncond=Returns(true),)`, access the
unconditional moments via `out.moments.uncond`.
"""
function describe(simseries::SimulationPanel,
    stat_functions = default_stats;
    filters = (;),
    additional_stats = (;),
    correlation_vars = collect(endog_states(simseries)),
    dropnan = false,
    )

    simseries = simseries.data

    # Merge user-specified filters  with defaults
    default_filters = (uncond = Returns(true),)
    filters = merge(default_filters, filters)

    # Add dropnan filter to all filters if requested
    if dropnan
        filters = map(fcn -> (x -> !unrolled_any(isnan, x) && fcn(x) ), filters)
    end

    # Merge user-specified stats with defaults
    stat_functions = merge(stat_functions, StatisticsSet(additional_stats))

    # Build correlation functions
    cor_functions = _build_correlation_functions(correlation_vars)

    # Iterate over samples
    samples = map(filters) do filter_fcn
        mask = filter_fcn.(simseries)
        #Main.@infiltrate        
        return _describe_sample(simseries, stat_functions, cor_functions, mask)
    end

    #Re-nest 
    moments = map(s -> s[1], samples)
    stderrs = map(s -> s[2], samples)
    
    return (; moments, stderrs)
end


## Linear approximation from solved model 

@inline _add_primes(names) = map(n -> Symbol("$(n)′"), names)

function _rename_exogenous_points(exogenv, stvexog, demean)
    nextnames = _add_primes(varnames(exogenv))
    expoints = map(demean, components(points(exogenv)), stvexog)
    return StructArray(NamedTuple{nextnames}(values(expoints)))
end

function _regress(states, values, valnames; constant = true)
    states = states isa StructArray ? states : StructArray(states)
    if constant
        states = StructArray(merge((constant = ones(size(states, 1)),), components(states)))
    end
    statesmat = hcat(components(states)...)  # npt x nvar
    #return statesmat
    coefs = statesmat \ values  # nof x nvar
    coefs = SMatrix{size(coefs)...}(coefs)  # Convert to static for easier handling
    return MomentArray(coefs', valnames, components(states); rowkey = :variable)
end

function linearize(obj::ModelSolution, stv::SteadyState; loglin=true)

    _demean_logs(x,xss) = @. log(x) - log(xss)
    _demean_levels(x,xss) = @. x - xss
    demean = loglin ? _demean_logs : _demean_levels

    function assemble_state(pt)
        exst = pt.exst
        exog = points(obj.exogenv)[exst]
        endog = NamedTuple{filter(n -> n ≠ :exst, keys(pt))}(pt)
        
        exog = map(demean, exog, stv.exog)
        endog = map(demean, endog, stv.endog)
        return merge( exog, endog)
    end

    # Get state variables
    states = vec( StructArray(map(assemble_state, points(obj.ssg))) )

    # Get v functions
    vfct = vec( obj.Vfct(points(obj.ssg)) )  # npt x nof
    vfct = map(demean, components(vfct), stv.values)  # Demean v functions
    vfct = stack(vfct) # npt x nof
    vcoefs = _regress(states, vfct, varnames(obj.Vfct))
    #return vcoefs

    # add future exogenous states
    nextexog = _rename_exogenous_points(obj.exogenv, stv.exog, demean)
    merged_states = StructArray(merge(o,n) for o in states, n in nextexog)
    merged_states = vec(merged_states)

    # Get transition functions
    tfct = vec( obj.Tfct(points(obj.ssg)) )  # npt x nvar
    tfct = map((x,xss) -> demean(stack(x, dims=1), xss), components(tfct), stv.endog)  # Demean v functions
    tfct = stack(map(vec, tfct))
    # tfct = stack(vec(coefficients(obj.Tfct)),dims=1) # npt x nsten x exnpt
    tcoefs = _regress(merged_states, tfct, _add_primes(varnames(obj.Tfct)))


    return vcoefs, tcoefs
end


"""
    linearize(obj::ModelSolution, stv::SteadyState; loglin=true) -> (MomentArray, MomentArray)
    linearize(simseries, stv::SteadyState; loglin=true)         -> (MomentArray, MomentArray)

Fit linear approximations of the value and transition functions around the steady state `stv`.

Each is a least-squares regression. The first form uses all grid points of the solution `obj`. The
second form uses the periods of a simulation.

`vcoefs` has one row for each `Vfct` variable. Its columns are `constant` and the current states.
`tcoefs` has one row for each next-period endogenous state, such as `K′`. It also has a column for
each next-period exogenous variable, such as `A′`.

Variables are log deviations from the steady state. Set `loglin = false` for level deviations.
"""
linearize(simseries::SimulationPanel, stv::SteadyState; kwargs...) =
    linearize(simseries.data, stv; kwargs...)

function linearize(simseries::StructArray{T,2} where T, stv::SteadyState; loglin=true)
    _demean_logs(x,xss) = @. log(x) - log(xss)
    _demean_levels(x,xss) = @. x - xss
    demean = loglin ? _demean_logs : _demean_levels

    statevars = merge(stv.exog, stv.endog)
    stvvars = merge(statevars, stv.values)
    vars = map(demean, NamedTuple{keys(stvvars)}(components(simseries)), stvvars)
    states =  NamedTuple{keys(statevars)}(vars)
    vals = NamedTuple{keys(stv.values)}(vars)
    vals = map(vec, vals)

    vcoefs = _regress(map(vec, states), stack(vals), keys(stv.values))

    next_exog_names = _add_primes(keys(stv.exog))
    next_endog_names = _add_primes(keys(stv.endog))
    nextnames = (next_exog_names..., next_endog_names...)

    nextstates = map(x -> x[2:end,:], states)
    nextstates = NamedTuple{nextnames}(values(nextstates))
    prevstates = map(x -> x[1:end-1,:], states)
    merged_states = merge(prevstates, nextstates)

    x_names = (keys(statevars)..., next_exog_names...)
    X = map(vec, NamedTuple{x_names}(merged_states))
    Y = map(vec, NamedTuple{next_endog_names}(merged_states)) 

    tcoefs = _regress(X, stack(Y), next_endog_names)

    return vcoefs, tcoefs
end

## Moment comparison across economies

"""
    compare_economies(moments, group, more...; base = 1, compare_transform = true,
                      parameters = nothing, start = :ss) -> MomentArray

Compare moments across model economies and data. `group` and the optional `more` are the sets of
columns to show, such as your data and your model economies. Each set is a NamedTuple or a
`RunPattern`. A `RunPattern` selects saved runs (see [Comparing saved runs](@ref)). The table has one
row for each moment.

- `moments`: a NamedTuple of [`AbstractMoment`](@ref)s. A variable name such as `:C` is treated as
  `SimulationMoment(:C)`.
- `group`, `more...`: columns appear in the order given. Their names must differ. An entry of a
  NamedTuple can be:
  - an [`EconomyResult`](@ref), or `describe(...).moments` for simulation moments;
  - a saved run (see [Comparing saved runs](@ref));
  - data: a NamedTuple of numbers or `missing`, named like the moments, such as `(mean_C = 2.5,)`.
- `base`: the column that the economies are compared with. Give a column name, or a position counting
  only the economies. The default is the first economy.
- `compare_transform`: if `true`, each economy other than the base shows the moment's
  `compare_transformation` of its value, with the base's value as the basis. If `false`, each economy
  shows its own value.
- `parameters`: model parameters to show above the moments. Use `:distinct` for those that differ
  across economies, or list their names. By default, none are shown.
- `start`: the label of the impulse responses to read from saved runs (see
  [Comparing saved runs](@ref)).

Data appear as you typed them. A moment with no data value shows as `missing`. Data entries that
match no moment are ignored.

A cell is `missing` if the economy does not have a number that the moment needs. With a comparison
such as `DiffLevel`, it is also `missing` if the base does not have it.

[`stack_moments`](@ref) puts the table in long form.

# Examples

```julia
data = (mean_C = 2.5,)
compare_economies((; mean_C = :C), (; data), (; baseline, high_vol))
```
"""
function compare_economies(moments::NamedTuple, group, more...; base::Union{Integer, Symbol} = 1,
                           compare_transform::Bool = true, parameters = nothing, start = :ss)
    moments = _as_moments(moments)
    given = _columns((group, more...))
    base = _comparison_base(given, base)
    economies = _read_runs(_economies(given), moments, start, parameters)
    columns = _columns_read(given, economies)
    if !haskey(columns, base)
        _base_without_moments(base)
    end
    table = MomentArray([_cell(columns, name, moments[name], c, base, compare_transform) for name in keys(moments), c in keys(columns)],
                        moments, columns; rowkey = :moment)
    if !isempty(moments) && all(ismissing, view(table.data, :, col_index(table, base)))
        _base_without_moments(base)
    end
    if !isnothing(parameters)
        table = [_parameter_table(columns, economies, parameters); table]
    end
    return table
end

## The columns of a comparison: economies and data

# the columns of all the groups, in order, each name once
function _columns(groups)
    named = map(_named_columns, groups)
    names = collect(Symbol, Iterators.flatten(map(keys, named)))
    if !allunique(names)
        throw(ArgumentError("column names repeat across the groups: $(join(names, ", "))"))
    end
    return merge(named...)
end

# a group as a NamedTuple of columns; the OutputVault extension adds RunPatterns
_named_columns(group::NamedTuple) = group
_named_columns(group) =
    throw(ArgumentError("columns are given in NamedTuples or RunPatterns, not as a $(nameof(typeof(group)))"))

# data: values keyed by the moments' names, shown as given; as the base, others are compared with them
const MomentData = NamedTuple{<:Any, <:Tuple{Vararg{Union{Real, Missing}}}}
_is_data(column) = column isa MomentData
_data_value(data, name::Symbol) = float(get(data, name, missing))

# the columns that are not data
function _economies(columns)
    names = Tuple(k for k in keys(columns) if !_is_data(columns[k]))
    return NamedTuple{names}(columns)
end

# the base's name: any column by its name; a position counts the economies as given
function _comparison_base(columns, base)
    if base isa Symbol && haskey(columns, base)
        return base
    end
    return _base_name(_economies(columns), base)
end

# saved runs become economies once their numbers are read, which the OutputVault extension does
_is_saved(economy) = false
function _read_saved end
function _read_runs(economies, moments, start, parameters)
    if !any(_is_saved, values(economies))
        return economies
    end
    return _read_saved(economies, moments, start, parameters)
end

# the columns with the economies as read; a saved run that was left out has no column
function _columns_read(columns, economies)
    names = Tuple(k for k in keys(columns) if _is_data(columns[k]) || haskey(economies, k))
    return NamedTuple{names}(map(k -> get(economies, k, columns[k]), names))
end

# a cell: data as given; an economy's moment, compared with the base's, or `missing` if a number it
# needs is lacking (a KeyError, or a BoundsError for a period outside an IRF)
function _cell(columns, name, m, c, base, compare_transform)
    if _is_data(columns[c])
        return _data_value(columns[c], name)
    end
    try
        value = getmoment(columns[c], m)
        if !compare_transform || c == base
            return value
        end
        return _compared(m, value, () -> _base_value(columns[base], name, m))
    catch err
        if !(err isa KeyError || err isa BoundsError)
            rethrow()
        end
        return missing
    end
end

# the base's value of the moment called `name`: data state it, an economy gives it
function _base_value(column, name, m)
    if !_is_data(column)
        return getmoment(column, m)
    end
    value = _data_value(column, name)
    if ismissing(value)
        throw(KeyError(name))
    end
    return value
end

# the parameters as rows, with the moments' row key; data columns hold none
function _parameter_table(columns, economies, parameters)
    names = _parameter_list(economies, parameters)
    value(p, c) = haskey(economies, c) ? _parameter_value(economies[c], p) : missing
    data = [value(p, c) for p in names, c in keys(columns)]
    return MomentArray(data, names, keys(columns); rowkey = :moment)
end

function _parameter_list(economies, parameters)
    if parameters === :distinct
        # compared across the economies that have parameters
        holders = filter(e -> !isempty(_parameter_names(e)), collect(Any, values(economies)))
        names = sort!(unique(Iterators.flatmap(_parameter_names, holders)))
        return Tuple(p for p in names if !allequal(_parameter_value(e, p) for e in holders))
    end
    if parameters isa Symbol
        throw(ArgumentError("parameters must be nothing, :distinct or a collection of parameter names, not :$parameters"))
    end
    return Tuple(Symbol(p) for p in parameters)
end
