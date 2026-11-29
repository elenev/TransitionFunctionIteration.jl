# Moments: specifications of one number per economy and how to read them from results.
#
# Maintainer notes
# - A moment is a lazy specification (`AbstractMoment`); it holds no data. `getmoment(source, moment)`
#   reads it from a source of results, and dispatch on the pair (source, moment) picks the right
#   property: `SimulationMoment`s read the `describe` statistics, `ImpulseMoment`s the IRFs and
#   `ParameterMoment`s the model parameters.
# - `extract_moment_values(source, moment)` is the single reading function: the value before the
#   moment's transformation, the basis the transformation uses (`nothing`: its default) and, for an
#   impulse moment, the transformation's initial value. Every `getmoment` method, and so
#   `compare_economies`, is built on it, so a new source needs only an `extract_moment_values`
#   method for each leaf moment (`SimulationMoment`, `ImpulseMoment`, `ParameterMoment`); a
#   `CalculatedMoment` reads its inputs from the same source and needs nothing more.
# - Sources in this package: `SamplesTuple` (describe output) for simulation moments, `IRFResult` for
#   impulse moments, `EconomyResult` (all three kinds) and `MomentRows` (all three kinds, the numbers
#   of a saved run). A NamedTuple of sources, keyed by economy, is what the comparisons across
#   economies read. Saved runs are read only through `MomentRows`, so results in memory and saved
#   results go through the same code.
# - `@CalculatedMoment` writes a `CalculatedMoment` as an expression: every function call is
#   replaced by `lifted(f, args...)`, which is the plain call unless an argument is a moment, so any
#   function of numbers works on moments with no list of supported functions.

"""
    AbstractMoment

A specification of one number per economy: a statistic of a simulated variable
([`SimulationMoment`](@ref)), a point on an impulse response ([`ImpulseMoment`](@ref)), a model
parameter ([`ParameterMoment`](@ref)) or a function of other moments ([`CalculatedMoment`](@ref)).
Read it with [`getmoment`](@ref), tabulate it with [`compare_economies`](@ref).
"""
abstract type AbstractMoment end

"""
    transformation(moment)

The transformation applied when `moment` is reported. Defaults to the field of the same name.
"""
transformation(m::AbstractMoment) = m.transformation

"""
    compare_transformation(moment)

The transformation that compares a non-base economy with the base: applied to the economy's
reported value (its [`transformation`](@ref) applied) with the base economy's reported value as the
basis. Defaults to the field of the same name.
"""
compare_transformation(m::AbstractMoment) = m.compare_transformation

"""
    SimulationMoment(; var, sample=:uncond, stat=:mean, transformation=Transformations.Level(),
                       compare_transformation=Transformations.Level())

A statistic of a simulated variable, as in a `compare_economies` table.

- `var`: variable name (Symbol) in the `MomentArray`
- `sample`: filter name used in `describe()` (default `:uncond`)
- `stat`: statistic name (default `:mean`)
- `transformation`: applied to the statistic when it is reported (e.g. levels or percentages)
- `compare_transformation`: applied to a non-base economy's reported statistic with the base
  economy's as the basis (e.g. `DiffPct`)
"""
@kwdef struct SimulationMoment{T<:Transformations.AbstractTransformation, CT<:Transformations.AbstractTransformation} <: AbstractMoment
    var::Symbol
    sample::Symbol = :uncond
    stat::Symbol   = :mean
    transformation::T = Transformations.Level()
    compare_transformation::CT = Transformations.Level()
end
SimulationMoment(var::Symbol; kwargs...) = SimulationMoment(; var, kwargs...)

"""
    ImpulseMoment(; var, shock, period, stat=:mean, basis=:uncond, transformation=Transformations.Level(),
                    compare_transformation=Transformations.Level())

A point on an impulse response: `stat` of `var` under `shock` in `period`. Period 1 is the starting
period.

Some transformations need a basis. It is the same variable, statistic and period under the `basis`
shock, by default `:uncond`. For example, `DiffLevel` gives the response and `RatioPct` the
percentage response. Transformations such as `Level` need no basis. See
[`Transformations.requires_basis`](@ref).

`DiffInitLevel` and `DiffInitPct` measure the change from period 1 of `shock`.

`compare_transformation` compares the reported values of two economies, as for a
[`SimulationMoment`](@ref).
"""
@kwdef struct ImpulseMoment{T<:Transformations.AbstractTransformation, CT<:Transformations.AbstractTransformation} <: AbstractMoment
    var::Symbol
    shock::Symbol
    period::Int
    stat::Symbol = :mean
    basis::Symbol = :uncond
    transformation::T = Transformations.Level()
    compare_transformation::CT = Transformations.Level()
end
ImpulseMoment(var::Symbol, shock::Symbol, period::Integer; kwargs...) = ImpulseMoment(; var, shock, period, kwargs...)

"""
    ParameterMoment(; name, transformation=Transformations.Level(), compare_transformation=Transformations.Level())

A model parameter, as saved by [`collect_parameters`](@ref) (the `params` of an [`EconomyResult`](@ref)).
Its value is read with the `transformation` and no basis.
"""
@kwdef struct ParameterMoment{T<:Transformations.AbstractTransformation, CT<:Transformations.AbstractTransformation} <: AbstractMoment
    name::Symbol
    transformation::T = Transformations.Level()
    compare_transformation::CT = Transformations.Level()
end
ParameterMoment(name::Symbol; kwargs...) = ParameterMoment(; name, kwargs...)

"""
    CalculatedMoment(f, inputs; transformation=Transformations.Level(),
                     compare_transformation=Transformations.Level())

A moment computed from other moments, such as a ratio of two means.

`inputs` is a NamedTuple of moments. `f` receives a NamedTuple with the same names. It holds the
value of each input in one economy.

```julia
CalculatedMoment(m -> m.C / m.Y, (C = SimulationMoment(:C), Y = SimulationMoment(:Y)))
```

Each input uses its own `transformation`. The inputs' `compare_transformation`s are not used. The
keywords `transformation` and `compare_transformation` apply to the result of `f`.

[`@CalculatedMoment`](@ref) is a shorter way to write the same thing.
"""
struct CalculatedMoment{F, M<:NamedTuple, T<:Transformations.AbstractTransformation, CT<:Transformations.AbstractTransformation} <: AbstractMoment
    f::F
    inputs::M
    transformation::T
    compare_transformation::CT
end
function CalculatedMoment(f, inputs::NamedTuple; transformation = Transformations.Level(), compare_transformation = Transformations.Level())
    all(m -> m isa AbstractMoment, values(inputs)) || throw(ArgumentError("the inputs of a CalculatedMoment must all be moments"))
    return CalculatedMoment(f, inputs, transformation, compare_transformation)
end

## Calculated moments as expressions

# a call `f(args...; kwargs...)` with moments among the arguments, evaluated when the moment is read:
# `template` is the argument list with a `Slot{k}` where the kth moment's value goes
struct Slot{K} end
struct Applied{F, A<:Tuple, K<:NamedTuple}
    f::F
    template::A
    kwargs::K
end
_fill(::Slot{K}, inputs) where {K} = inputs[K]
_fill(x, inputs) = x
(a::Applied)(inputs::NamedTuple) = a.f(map(x -> _fill(x, inputs), a.template)...; a.kwargs...)

"""
    lifted(f, args...; kwargs...)

`f(args...; kwargs...)` if no argument is a moment, otherwise the [`CalculatedMoment`](@ref) of the
moment arguments (`kwargs` are carried along as constants). What [`@CalculatedMoment`](@ref) turns
every call into.
"""
function lifted(f, args...; kwargs...)
    is_moment = map(a -> a isa AbstractMoment, args)
    any(is_moment) || return f(args...; kwargs...)
    positions = [i for i in eachindex(args) if is_moment[i]]
    template = ntuple(i -> is_moment[i] ? Slot{count(j -> is_moment[j], 1:i)}() : args[i], length(args))
    inputs = NamedTuple{ntuple(k -> Symbol(:m, k), length(positions))}(ntuple(k -> args[positions[k]], length(positions)))
    return CalculatedMoment(Applied(f, template, NamedTuple(kwargs)), inputs)
end

# a bare name in an expression with named moments: a variable in scope, else a named moment
function named_moment(names, key::Symbol)
    haskey(names, key) || throw(ArgumentError("$key is neither a variable in scope nor one of the named moments"))
    return names[key]
end

# the expression with every call f(args...) turned into lifted(f, args...) and, if `names` is a
# variable name, every bare name x into `@isdefined(x) ? x : named_moment(names, :x)`
function lift_calls(ex, names)
    lifted_ref, named_ref = GlobalRef(@__MODULE__, :lifted), GlobalRef(@__MODULE__, :named_moment)
    lift(x) = lift_calls(x, names)
    if ex isa Symbol
        isnothing(names) && return ex
        return :(@isdefined($ex) ? $ex : $named_ref($names, $(QuoteNode(ex))))
    elseif !(ex isa Expr)
        return ex
    elseif ex.head === :call
        f, args = ex.args[1], ex.args[2:end]
        is_parameters(a) = a isa Expr && a.head === :parameters      # keywords after `;` come first in a call
        return Expr(:call, lifted_ref, map(lift, filter(is_parameters, args))..., f, map(lift, filter(!is_parameters, args))...)
    elseif ex.head === :parameters
        return Expr(:parameters, map(lift, ex.args)...)
    elseif ex.head === :kw
        return Expr(:kw, ex.args[1], lift(ex.args[2]))
    elseif ex.head === :.                   # a field access: only the object is an expression
        return Expr(:., lift(ex.args[1]), ex.args[2])
    elseif ex.head in (:->, :quote, :macrocall, :function, :(=))
        return ex
    else
        return Expr(ex.head, map(lift, ex.args)...)
    end
end

"""
    @CalculatedMoment expression
    @CalculatedMoment moments expression

Write a [`CalculatedMoment`](@ref) as an ordinary expression.

```julia
mean_C = SimulationMoment(:C)
mean_Y = SimulationMoment(:Y)
ratio  = @CalculatedMoment mean_C / mean_Y
```

You can use any function of numbers, including operators. Values that are not moments are constants.

With a first argument `moments`, a NamedTuple or Dict, names can refer to its entries. A variable
with the same name takes precedence.

```julia
@CalculatedMoment moments mean_C / mean_Y
```

Moments can only be positional arguments of function calls. They do not work with `if`, `&&`,
broadcasting, anonymous functions or keyword arguments.
"""
macro CalculatedMoment(ex)
    return esc(lift_calls(ex, nothing))
end
macro CalculatedMoment(names, ex)
    key = gensym(:names)
    return esc(Expr(:let, Expr(:block, Expr(:(=), key, names)), lift_calls(ex, key)))
end

## Model parameters

"""
    collect_parameters(obj_or_model) -> MomentArray

The model's parameters as a table, one row per parameter and one column `value`, as the `params` of
an [`EconomyResult`](@ref) expects them. The default takes
every scalar real or Boolean property of the model (a Boolean is 0 or 1), so a model that forwards the
properties of its parts is covered; a project can add a method for its model type to choose differently.
"""
function collect_parameters(mdl::AbstractModel)
    names = Tuple(p for p in propertynames(mdl) if getproperty(mdl, p) isa Real)
    values = Float64[getproperty(mdl, p) for p in names]
    return MomentArray(reshape(values, :, 1), names, (:value,); rowkey = :parameter)
end
collect_parameters(obj::ModelSolution) = collect_parameters(obj.model)

## Results of one economy

"""
    EconomyResult(; stats=nothing, irf=nothing, params=nothing)

The results of one economy that moments are read from, each optional: `stats` is
`describe(...).moments` (a `SamplesTuple`), `irf` an [`IRFResult`](@ref) and `params` the model's
parameters, as [`collect_parameters`](@ref) returns them. A moment that needs a part the result lacks
is a `KeyError` that names it.
"""
@kwdef struct EconomyResult{S, I, P}
    stats::S  = nothing
    irf::I    = nothing
    params::P = nothing
end

## Reading a moment: value, basis and initial value

"""
    extract_moment_values(source, moment) -> (value, basis) or (value, basis, init)

The moment's value in `source` before its transformation, and the basis the transformation uses
(`nothing` for the transformation's default). An [`ImpulseMoment`](@ref) has a third element, the
transformation's `init`: the same variable, statistic and shock in the starting period.
"""
function extract_moment_values end

extract_moment_values(source, m::AbstractMoment) =
    throw(ArgumentError("a $(nameof(typeof(m))) cannot be read from a $(nameof(typeof(source)))"))

function extract_moment_values(s::SamplesTuple{SAMPLES}, m::SimulationMoment) where {SAMPLES}
    m.sample ∈ SAMPLES || throw(KeyError("Sample name $(m.sample) not found in describe() output"))
    m_array = s[m.sample]
    m.var  ∈ _get_vars(m_array)  || throw(KeyError("Variable name $(m.var) not found in moments for sample $(m.sample)"))
    m.stat ∈ _get_stats(m_array) || throw(KeyError("Statistic name $(m.stat) not found in moments for sample $(m.sample)"))
    return getmoment(m_array, m.var, m.stat), nothing
end

# the line of a statistic ("mean", "std" or an other_stats name) of one shock, as a StructArray over periods
function _irf_line(irf::IRFResult, stat::Symbol, shock::Symbol)
    lines = merge((mean = irf.means, std = irf.stdevs), irf.other_stats)
    stat ∈ keys(lines) || throw(KeyError("IRF statistic $stat not found; available: $(keys(lines))"))
    shocks = getproperty(lines, stat)
    shock ∈ keys(shocks) || throw(KeyError("IRF shock $shock not found; available: $(keys(shocks))"))
    return getproperty(shocks, shock)
end

function extract_moment_values(irf::IRFResult, m::ImpulseMoment)
    path(shock, period = m.period) = begin
        line = _irf_line(irf, m.stat, shock)
        m.var ∈ propertynames(line) || throw(KeyError("Variable name $(m.var) not found in the IRF"))
        1 <= period <= length(line) || throw(BoundsError(line, period))
        getproperty(line, m.var)[period]
    end
    basis = Transformations.requires_basis(transformation(m)) ? path(m.basis) : nothing
    return path(m.shock), basis, path(m.shock, 1)
end

function _parameter(params::MomentArray, name::Symbol)
    name ∈ _get_vars(params) || throw(KeyError("Parameter name $name not found in the parameters"))
    return getmoment(params, name, :value)
end
function _parameter(params::NamedTuple, name::Symbol)
    haskey(params, name) || throw(KeyError("Parameter name $name not found in the parameters"))
    return params[name]
end

function extract_moment_values(r::EconomyResult, m::SimulationMoment)
    isnothing(r.stats) && throw(KeyError("moment on variable $(m.var) needs simulation statistics, but this EconomyResult has none"))
    return extract_moment_values(r.stats, m)
end
function extract_moment_values(r::EconomyResult, m::ImpulseMoment)
    isnothing(r.irf) && throw(KeyError("moment on shock $(m.shock) needs an IRF, but this EconomyResult has none"))
    return extract_moment_values(r.irf, m)
end
function extract_moment_values(r::EconomyResult, m::ParameterMoment)
    isnothing(r.params) && throw(KeyError("moment on parameter $(m.name) needs the parameters, but this EconomyResult has none"))
    return _parameter(r.params, m.name), nothing
end

# a calculated moment reads its inputs from the same source; this also nests
function extract_moment_values(source, m::CalculatedMoment)
    # `map` over the plain tuple: when moments nest, the compiler loses track of types inside
    # Julia's `map` over a NamedTuple
    inputs = map(c -> getmoment(source, c), values(m.inputs))
    return m.f(NamedTuple{keys(m.inputs)}(inputs)), nothing
end

_transform(t, value, ::Nothing) = t(value)
_transform(t, value, basis) = t(value; basis)
_transform(t, value, ::Nothing, init) = t(value; init)
_transform(t, value, basis, init) = t(value; basis, init)

"""
    getmoment(source, moment::AbstractMoment)
    getmoment(economies, moment, economy, base=1)

Return the value of `moment`, with its `transformation` applied.

`source` can be an [`EconomyResult`](@ref) for any moment. It can also be `describe(...).moments`
for a [`SimulationMoment`](@ref), or an [`IRFResult`](@ref) for an [`ImpulseMoment`](@ref).

The second form reads one cell of a [`compare_economies`](@ref) table. `economies` is a NamedTuple
of sources. `economy` is the name of one of them.

For the base economy, you get the moment's value. For another economy, the moment's
`compare_transformation` compares its value with the value of the base economy. By default, this
changes nothing.

Give `base` as a name or a position. It is the first economy by default. An `ArgumentError` is
thrown if there is no such economy.
"""
getmoment(source, m::AbstractMoment) = _transform(transformation(m), extract_moment_values(source, m)...)

## Moments across economies

# the name of the base economy, given by name or position; it must be one of the economies
function _base_name(economies::NamedTuple, base::Symbol)
    if !haskey(economies, base)
        _unknown_base(economies, base)
    end
    return base
end
function _base_name(economies::NamedTuple, base::Integer)
    if !(base in 1:length(economies))
        _unknown_base(economies, base)
    end
    return keys(economies)[base]
end
@noinline function _unknown_base(economies, base)
    names = isempty(economies) ? "there are none" : join(keys(economies), ", ")
    throw(ArgumentError("base = $(repr(base)) is not one of the economies ($names)"))
end

@noinline function _base_without_moments(base)
    throw(ArgumentError("the base economy $base has none of the moments"))
end

function getmoment(economies::NamedTuple, m::AbstractMoment, economy::Symbol, base::Union{Symbol, Integer} = 1)
    base = _base_name(economies, base)
    economy ∈ keys(economies) || throw(KeyError("Economy name $economy not found in economies"))
    value = getmoment(economies[economy], m)
    if economy == base
        return value
    end
    return _compared(m, value, () -> getmoment(economies[base], m))
end

# `value` compared with the base's, which is read only for a comparison that uses it
function _compared(m::AbstractMoment, value, base_value)
    compare = compare_transformation(m)
    if !Transformations.requires_basis(compare)
        return compare(value)
    end
    return compare(value; basis = base_value())
end

## The numbers of a saved run
#
# A number is identified by a row (shape, group, variable, stat, period) of Symbols and an Int:
# `shape` names the saved table it comes from, :stats (group: the sample, period 0), :irf (group:
# the shock) or :params (group Symbol(""), stat :value, period 0). `_moment_rows` is the only place
# where moments meet that layout: the OutputVault extension queries the rows the moments need and
# collects each run's into a `MomentRows`, and `extract_moment_values` reads them back.

# the rows a moment needs, in the order they are read: its value; for an impulse moment also the
# basis, if its transformation needs one, and the value in the starting period
_moment_rows(m::SimulationMoment) = [(; shape = :stats, group = m.sample, variable = m.var, stat = m.stat, period = 0)]
function _moment_rows(m::ImpulseMoment)
    rows = [(; shape = :irf, group = m.shock, variable = m.var, stat = m.stat, period = m.period)]
    if Transformations.requires_basis(transformation(m))
        push!(rows, (; shape = :irf, group = m.basis, variable = m.var, stat = m.stat, period = m.period))
    end
    push!(rows, (; shape = :irf, group = m.shock, variable = m.var, stat = m.stat, period = 1))   # init
    return rows
end
_moment_rows(m::ParameterMoment) = [(; shape = :params, group = Symbol(""), variable = m.name, stat = :value, period = 0)]
_moment_rows(m::CalculatedMoment) = collect(Iterators.flatmap(_moment_rows, values(m.inputs)))

# a NamedTuple of moments, bare names read as SimulationMoments
_as_moments(moments::NamedTuple) = map(v -> v isa AbstractMoment ? v : SimulationMoment(v), moments)

"""
    MomentRows{K}

The numbers of one saved run, keyed by row: the source that [`compare_economies`](@ref) reads a
saved run from. Built by the OutputVault extension; not constructed by users.
"""
struct MomentRows{K}
    values::Dict{K, Float64}
end

function extract_moment_values(d::MomentRows, m::Union{SimulationMoment, ParameterMoment})
    return only(_row_values(d, m)), nothing
end

function extract_moment_values(d::MomentRows, m::ImpulseMoment)
    values = _row_values(d, m)
    basis = Transformations.requires_basis(transformation(m)) ? values[2] : nothing
    return first(values), basis, last(values)
end

# the saved numbers of the moment's rows
function _row_values(d::MomentRows, m::AbstractMoment)
    return map(_moment_rows(m)) do r
        if !haskey(d.values, r)
            throw(KeyError("the saved run has no $(r.shape) number $(r.group), $(r.variable), $(r.stat), period $(r.period)"))
        end
        d.values[r]
    end
end

## Parameters of an economy

# the names of the parameters a source holds
_parameter_names(r::EconomyResult) = _parameter_names(r.params)
_parameter_names(p::MomentArray) = row_names(p)
_parameter_names(p::NamedTuple) = keys(p)
_parameter_names(::SamplesTuple) = ()          # a describe output holds no parameters
_parameter_names(d::MomentRows) = Tuple(r.variable for r in keys(d.values) if r.shape === :params)
_parameter_names(source) = ()

# a parameter's value in a source, `missing` if the source lacks it
function _parameter_value(source, name::Symbol)
    if !(name in _parameter_names(source))
        return missing
    end
    return first(extract_moment_values(source, ParameterMoment(name)))
end
