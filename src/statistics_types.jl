using .Transformations

## Statistics Function Sets 
struct StatisticsSet{NAMES, FUNCS<:Tuple}
    funcs::FUNCS
end

# Outer constructor
function StatisticsSet(names::NTuple{N, Symbol}, funcs::Tuple) where N
    return StatisticsSet{names, typeof(funcs)}(funcs)
end
function StatisticsSet(nt::NamedTuple{NAMES, FUNCS}) where {NAMES, FUNCS<:Tuple}
    return StatisticsSet{NAMES, FUNCS}(values(nt))
end

StatisticsSet(ss::StatisticsSet) = ss  # Identity for already-constructed sets

# The "Call" method
function (statset::StatisticsSet{NAMES})(args...) where NAMES
    nested = fmap(statset.funcs, args...)
    flattened = (Iterators.flatten(nested)...,)
    return NamedTuple{NAMES}(flattened)
end

# Length methods
Base.length(::Type{<:StatisticsSet{NAMES}}) where NAMES = length(NAMES)
Base.length(statset::StatisticsSet) = length(typeof(statset))
Base.merge(s1::StatisticsSet{NAMES1}, s2::StatisticsSet{NAMES2}) where {NAMES1, NAMES2} = 
    StatisticsSet( (NAMES1..., NAMES2...), (s1.funcs..., s2.funcs...) )
varnames(::StatisticsSet{NAMES}) where NAMES = NAMES

## Simulation Stats

"""
    DEFAULT_ROWKEY

Name of the column that holds the row names when a `MomentArray` is a table (a `MomentArray` that
does not say otherwise).
"""
const DEFAULT_ROWKEY = :__row

# the checks of the labels against the data, shared by the constructors
@inline function _check_labels(ROWS, COLS, ROWKEY, data)
    allunique(ROWS) || throw(ArgumentError("Row names must be unique: $ROWS"))
    allunique(COLS) || throw(ArgumentError("Column names must be unique: $COLS"))
    ROWKEY isa Symbol || throw(ArgumentError("the row key must be a Symbol, not $ROWKEY"))
    ROWKEY in COLS && throw(ArgumentError("the row key $ROWKEY is also a column name"))
    size(data, 1) == length(ROWS) || throw(DimensionMismatch(
        "data has $(size(data,1)) rows but $(length(ROWS)) row names"))
    size(data, 2) == length(COLS) || throw(DimensionMismatch(
        "data has $(size(data,2)) columns but $(length(COLS)) column names"))
    nothing
end

"""
    MomentArray(data, rows, cols; rowkey = :__row)

A labeled matrix of simulation moments. `rows` and `cols` are tuples of unique
symbols baked into the type, enabling compile-time lookup via `getmoment`.

`rowkey` names the column of row names when the array is a table (Tables.jl), and is part of the
type like the names: `describe` calls the rows `variable`, `calc_error_stats` `equation`,
`compare_economies` `moment`. It must differ from the column names.
"""
struct MomentArray{ROWS, COLS, T, M <: AbstractMatrix{T}, ROWKEY} <: AbstractMatrix{T}
    data::M

    function MomentArray{ROWS, COLS, T, M, ROWKEY}(data::M) where {ROWS, COLS, T, M<:AbstractMatrix{T}, ROWKEY}
        _check_labels(ROWS, COLS, ROWKEY, data)
        new{ROWS, COLS, T, M, ROWKEY}(data)
    end

    # a static matrix as well as a general one (the more specific method keeps the restore
    # constructors of tables.jl, which take any table, unambiguous)
    function MomentArray{ROWS, COLS, T, M, ROWKEY}(data::M) where {ROWS, COLS, T, M<:StaticMatrix{<:Any, <:Any, T}, ROWKEY}
        _check_labels(ROWS, COLS, ROWKEY, data)
        new{ROWS, COLS, T, M, ROWKEY}(data)
    end
end

@inline MomentArray{ROWS, COLS}(data::M; rowkey::Symbol = DEFAULT_ROWKEY) where {ROWS, COLS, M<:AbstractMatrix} =
    MomentArray{ROWS, COLS, eltype(M), M, rowkey}(data)

# Convenience constructors for types whose names are statically known
const _HasVarnames = Union{StructArray, NamedTuple, StatisticsSet, Tuple{Vararg{Symbol}}, Val{N} where N}
_varnames(x::StructArray)               = propertynames(x)
_varnames(::NamedTuple{N})    where N   = N
_varnames(::StatisticsSet{N}) where N   = N
_varnames(::Val{N})           where N   = N
_varnames(names::Tuple{Vararg{Symbol}}) = names
@inline MomentArray(data, rows::_HasVarnames, cols::_HasVarnames; rowkey::Symbol = DEFAULT_ROWKEY) =
    MomentArray{_varnames(rows), _varnames(cols)}(data; rowkey)

"""
    @MomentArray data rows cols

Create a [`MomentArray`](@ref) from the matrix `data`. `rows` and `cols` are tuples of Symbols that
name its rows and columns.

```julia
@MomentArray [1.0 0.2; 3.0 0.5] (:C, :K) (:mean, :std)
```
"""
macro MomentArray(data, rows, cols)
    return :( MomentArray{$(esc(rows)), $(esc(cols))}($(esc(data))) )
end

# Names are free: extracted directly from type parameters
"Return the row names (variable names) of a `MomentArray` as a tuple of Symbols."
@inline row_names(::MomentArray{ROWS}) where {ROWS} = ROWS
"Return the column names (statistic names) of a `MomentArray` as a tuple of Symbols."
@inline col_names(::MomentArray{ROWS, COLS}) where {ROWS, COLS} = COLS
"Return the name of the column of row names when a `MomentArray` is a table."
@inline row_key(::MomentArray{ROWS, COLS, T, M, ROWKEY}) where {ROWS, COLS, T, M, ROWKEY} = ROWKEY

# --- AbstractArray Interface ---
Base.size(m::MomentArray) = size(m.data)
Base.IndexStyle(::Type{<:MomentArray}) = IndexCartesian()

# Primary scalar access (required by IndexCartesian)
@inline Base.getindex(A::MomentArray, i::Int, j::Int) = A.data[i, j]
@inline Base.setindex!(A::MomentArray, v, i::Int, j::Int) = setindex!(A.data, v, i, j)


# function Base.similar(A::MomentArray{ROWS, COLS}, ::Type{T}, dims::Dims) where {ROWS, COLS, T}
#     return MomentArray{ROWS, COLS}(similar(A.data, T, dims))
# end

Base.BroadcastStyle(::Type{<:MomentArray}) = Broadcast.ArrayStyle{MomentArray}()

find_ma(bc::Broadcast.Broadcasted) = find_ma(bc.args)
find_ma(args::Tuple) = find_ma(args[1], Base.tail(args))
find_ma(x) = x
find_ma(::Tuple{}) = nothing
find_ma(a::MomentArray, rest) = a
find_ma(::Any, rest) = find_ma(rest)

# Broadcasting runs on the wrapped matrices, so the result has their type (an SMatrix stays an
# SMatrix, without allocating), and is rewrapped with the names of the first MomentArray.
Base.copy(bc::Broadcast.Broadcasted{Broadcast.ArrayStyle{MomentArray}}) =
    _rewrap_ma(find_ma(bc), Broadcast.materialize(_unwrap_ma(bc)))

# names from the type, so that the result type is inferred
_rewrap_ma(::MomentArray{ROWS,COLS,T,M,ROWKEY}, data) where {ROWS,COLS,T,M,ROWKEY} =
    MomentArray{ROWS,COLS,eltype(data),typeof(data),ROWKEY}(data)

_unwrap_ma(bc::Broadcast.Broadcasted) = Broadcast.broadcasted(bc.f, map(_unwrap_ma, bc.args)...)
_unwrap_ma(m::MomentArray) = m.data
_unwrap_ma(x) = x

# the row key shared by the arrays, or the default if they differ (the rows are of different kinds)
_common_rowkey(arrs) = allequal(map(row_key, arrs)) ? row_key(first(arrs)) : DEFAULT_ROWKEY

function Base.vcat(arrs::MomentArray...)
    data = vcat(map(a -> a.data, arrs)...)
    cols = col_names(arrs[1])
    rows = Tuple(Iterators.flatten(map(row_names, arrs)))
    return MomentArray(data, rows, cols; rowkey = _common_rowkey(arrs))
end

function Base.hcat(arrs::MomentArray...)
    data = hcat(map(a -> a.data, arrs)...)
    rows = row_names(arrs[1])
    cols = Tuple(Iterators.flatten(map(col_names, arrs)))
    return MomentArray(data, rows, cols; rowkey = row_key(arrs[1]))
end


# --- REPL Printing ---
function Base.show(io::IO, ::MIME"text/plain", m::MomentArray)
    println(io, "MomentArray ($(size(m, 1)) × $(size(m, 2))):")
    pretty_table(io, m.data; column_labels = collect(col_names(m)), row_labels = collect(row_names(m)))
end

function Base.show(io::IO, m::MomentArray)
    print(io, "MomentArray{$(eltype(m))}($(size(m,1)) × $(size(m,2)))")
end

# --- Named Access ---
# findfirst over a type-parameter tuple is constant-folded when the symbol is known at compile time
@inline function row_index(::MomentArray{ROWS}, var::Symbol) where {ROWS}
    idx = findfirst(==(var), ROWS)
    idx === nothing && throw(KeyError(var))
    return idx
end

@inline function col_index(::MomentArray{ROWS, COLS}, stat::Symbol) where {ROWS, COLS}
    idx = findfirst(==(stat), COLS)
    idx === nothing && throw(KeyError(stat))
    return idx
end

_expand_colon(needle, haystack) = needle isa Colon ? haystack : needle

# Scalar / Scalar -> Number
@inline getmoment(m::MomentArray, var::Symbol, stat::Symbol) =
    m.data[row_index(m, var), col_index(m, stat)]

# Collection / Scalar -> mapped collection
function getmoment(m::MomentArray, vars::Union{Tuple, AbstractVector, Colon}, stat::Symbol)
    vars = _expand_colon(vars, row_names(m))
    return NamedTuple{vars}(map(v -> getmoment(m, v, stat), vars))
end

# Scalar / Collection -> NamedTuple
function getmoment(m::MomentArray, var::Symbol, stats::Union{Tuple, AbstractVector, Colon})
    stats = _expand_colon(stats, col_names(m))
    #keys_tup = Tuple(stats)
    return NamedTuple{stats}(map(s -> getmoment(m, var, s), stats))
end

# Collection / Collection -> MomentArray (Val-wrapped so requested names are compile-time)
@inline function getmoment(m::MomentArray, ::Val{VARS}, ::Val{STATS}) where {VARS, STATS}
    row_inds = SVector(map(v -> row_index(m, v), VARS))
    col_inds = SVector(map(s -> col_index(m, s), STATS))
    return MomentArray(view(m.data, row_inds, col_inds), VARS, STATS; rowkey = row_key(m))
end

@inline function getmoment(m::MomentArray, vars::Union{Tuple, AbstractVector, Colon}, stats::Union{Tuple, AbstractVector, Colon})
    vars = _expand_colon(vars, row_names(m))
    stats = _expand_colon(stats, col_names(m))
    return getmoment(m, Val(vars), Val(stats))
end

(m::MomentArray)(vars,stats) = getmoment(m, vars, stats)


## Provenance
"""
    Provenance{S}

What is needed to reproduce a simulation or an IRF from the solution that produced it:

- `solution`: `solution_id` of the solution
- `tfi_version`: TFI version that produced the result
- `settings`: a `SimulationSettings` (from `simulate`) or an `IRFSettings` (from `simulate_irf`)
"""
struct Provenance{S}
    solution::String
    tfi_version::String
    settings::S
end

"""
    SimulationSettings

Settings of a `simulate` call that the simulated data do not record:

- `seed`: seed of the random draws, or `nothing` if the exogenous path was supplied
- `burn`: burn-in periods dropped from the output
- `context_periods`: periods simulated after the burn-in and dropped after augmentation (see `simulate`)
- `exog_start`: starting exogenous state, or `nothing` if the exogenous path was supplied
- `endog_start`: starting endogenous states

The starting states are stored as their `repr`.
"""
@kwdef struct SimulationSettings
    seed::Union{Int,Nothing}
    burn::Int
    context_periods::Int
    exog_start::Union{String,Nothing}
    endog_start::String
end

"""
    IRFSettings

Settings of a `simulate_irf` call that the IRF statistics do not record:

- `seed`: seed of the random draws
- `N`: number of draws per shock
- `hold_periods`: periods the exogenous state is held at its start before the IRF (see `simulate_irf`)
- `shocks`: the forced exogenous paths, e.g. `(uncond = Int64[], shock_2 = [2])`
- `endog_start`: starting endogenous states (the means, if a panel was passed)

`shocks` and `endog_start` are stored as their `repr`. The number of periods and the starting
exogenous state are in the statistics themselves (line length, period-1 `exst`).
"""
@kwdef struct IRFSettings
    seed::Int
    N::Int
    hold_periods::Int
    shocks::String
    endog_start::String
end

## Equation Errors
"""
    SimulationErrorPanel(data::StructArray; provenance = nothing)
    SimulationErrorPanel(table)

Thin wrapper around a 2-D `StructArray` (periods × runs) of equation residuals produced by
`simulate`. Each named field is one residual series (e.g., `:euler`). Passed to
`calc_error_stats` for summary statistics. `provenance` is the simulation's
`Provenance{SimulationSettings}`, or `nothing`.

The second form constructs a panel from a table with one row for each run and period. The columns
`__run` and `__period` identify the row, and each of the other columns holds one error series.
"""
struct SimulationErrorPanel{T, N, A<:StructArray{T, N}} <: AbstractArray{T,N}
    data::A
    provenance::Union{Nothing,Provenance{SimulationSettings}}
end
SimulationErrorPanel(data::StructArray; provenance = nothing) =
    SimulationErrorPanel{eltype(data), ndims(data), typeof(data)}(data, provenance)

# --- AbstractMatrix Interface ---
Base.size(sp::SimulationErrorPanel) = size(sp.data)
Base.getindex(sp::SimulationErrorPanel, I::Int...) = getindex(sp.data, I...)
Base.getindex(sp::SimulationErrorPanel, I...) = SimulationErrorPanel(sp.data[I...]; sp.provenance)
Base.view(sp::SimulationErrorPanel, I...) = SimulationErrorPanel(view(sp.data, I...); sp.provenance)
Base.IndexStyle(::Type{<:SimulationErrorPanel}) = IndexLinear()

# --- Property Access Delegation ---
Base.propertynames(sp::SimulationErrorPanel) = propertynames(getfield(sp, :data))
Base.getproperty(sp::SimulationErrorPanel, s::Symbol) =
    (s === :data || s === :provenance) ? getfield(sp, s) : getproperty(getfield(sp, :data), s)

# --- REPL Visualization ---
function Base.summary(io::IO, sp::SimulationErrorPanel{T,N}) where {T,N}
    print(io, join(size(sp), "x"), " SimulationErrorPanel{$T,$N} with fields: (", join(propertynames(sp), ", "), ")")
end


### Simulated output
"""
    SimulationPanel(data::StructArray, endog_names; provenance = nothing)
    SimulationPanel(table)
    SimulationPanel(table, endog_names)

Thin wrapper around a 2-D `StructArray` (periods × runs) of simulated variables. The
`NAMES` type parameter records which fields are endogenous states (used by `linearize` and
`endog_states`). All fields are accessible via `panel.varname`. `provenance` is the
simulation's `Provenance{SimulationSettings}`, or `nothing`.

The other two forms construct a panel from a table with one row for each run and period. The columns
`__run` and `__period` identify the row, and each of the other columns holds one variable.

`endog_names` lists the endogenous states, such as `(:K,)`. It can be omitted for a table saved from
a `SimulationPanel`, which records them.
"""
struct SimulationPanel{T, N, NAMES, A<:StructArray{T, N}} <: AbstractArray{T,N}
    data::A
    provenance::Union{Nothing,Provenance{SimulationSettings}}
end
SimulationPanel(data::StructArray, endog_names; provenance = nothing) =
    SimulationPanel{eltype(data), ndims(data), Tuple(endog_names), typeof(data)}(data, provenance)

# --- AbstractMatrix Interface ---
Base.size(sp::SimulationPanel) = size(sp.data)
Base.getindex(sp::SimulationPanel, I::Int...) = getindex(sp.data, I...)
# Slice indexing: delegate to StructArray (returns StructArray) then rewrap
Base.getindex(sp::SimulationPanel{T,N,NAMES}, I...) where {T,N,NAMES} =
    SimulationPanel(sp.data[I...], NAMES; sp.provenance)
Base.view(sp::SimulationPanel{T,N,NAMES}, I...) where {T,N,NAMES} =
    SimulationPanel(view(sp.data, I...), NAMES; sp.provenance)
Base.IndexStyle(::Type{<:SimulationPanel}) = IndexLinear()

# --- Property Access Delegation ---
Base.propertynames(sp::SimulationPanel) = propertynames(getfield(sp, :data))
Base.getproperty(sp::SimulationPanel, s::Symbol) =
    (s === :data || s === :provenance) ? getfield(sp, s) : getproperty(getfield(sp, :data), s)

# --- REPL Visualization ---
function Base.summary(io::IO, sp::SimulationPanel{T,N}) where {T,N}
    print(io, join(size(sp), "x"), " SimulationPanel{$T,$N} with fields: (", join(propertynames(sp), ", "), ")")
end

"Return the tuple of endogenous state variable names encoded in the `SimulationPanel` type."
endog_states(::SimulationPanel{T, N, NAMES, A}) where {T, N, NAMES, A} = NAMES
"Return `(:exst, endog_states(sp)...)` -- all state variable names including the exogenous index."
states(sp::SimulationPanel) = (:exst, endog_states(sp)...)


const SamplesTuple{SAMPLES} = NamedTuple{SAMPLES, <:Tuple{Vararg{MomentArray}}}

@inline _get_vars(::MomentArray{V, S}) where {V, S} = V
@inline _get_stats(::MomentArray{V, S}) where {V, S} = S