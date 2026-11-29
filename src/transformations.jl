"""
Transformations of moments and impulse responses, such as annualized values or percentage responses.
Pass them to the `transformation` and `compare_transformation` keywords of moments, or to
`ReportedVariable`. The module exports no names, so import the ones you use:
`using TransitionFunctionIteration.Transformations: RatioPct`.
"""
module Transformations

public AbstractTransformation, requires_basis
public Level, AnnLevel, AnnInvLevel, AnnQuadLevel, Pct, AnnPct, AnnInvPct, AnnQuadPct
public DiffLevel, DiffAnnLevel, DiffAnnInvLevel, DiffAnnQuadLevel, DiffPct, DiffAnnPct, DiffAnnInvPct,
    DiffAnnQuadPct, RatioPct, RatioAnnPct, DiffInitLevel, DiffInitPct

## Structs

"""
Supertype of transformations. Call a transformation `t` as `t(x; basis, init)`. `basis` is the
reference value. Its default is 1 for ratio types and 0 otherwise. `init` is the starting value, by
default `x[1]`.

To define your own, create a subtype with a method
`(t::MyTransformation)(x, basis, trend, basistrend, init)`. See [`requires_basis`](@ref).
"""
abstract type AbstractTransformation end

"""
    requires_basis(transformation) -> Bool

Whether reading an impulse moment needs a separate baseline path. Defaults to `true` for
custom transformations; overload with `false` when the transformation ignores `basis`.
This controls data retrieval, not the default numeric basis of a transformation call.
"""
requires_basis(::AbstractTransformation) = true

Base.broadcastable(t::Type{<:AbstractTransformation}) = Ref(t)

# Levels
"`x`, unchanged."
struct Level        <: AbstractTransformation end
"`4x`: a quarterly flow at an annual rate."
struct AnnLevel     <: AbstractTransformation end
"`x / 4`."
struct AnnInvLevel  <: AbstractTransformation end
"`2x`: a quarterly standard deviation at an annual rate."
struct AnnQuadLevel <: AbstractTransformation end

# Percentages
"`100x`."
struct Pct          <: AbstractTransformation end
"`400x`: a quarterly flow at an annual rate, times 100."
struct AnnPct       <: AbstractTransformation end
"`25x`: `x / 4`, times 100."
struct AnnInvPct    <: AbstractTransformation end
"`200x`: a quarterly standard deviation at an annual rate, times 100."
struct AnnQuadPct   <: AbstractTransformation end

# Differences from (e.g. unconditional) baseline
"`x - basis`."
struct DiffLevel        <: AbstractTransformation end
"`4 (x - basis)`."
struct DiffAnnLevel     <: AbstractTransformation end
"`(x - basis) / 4`."
struct DiffAnnInvLevel  <: AbstractTransformation end
"`2 (x - basis)`."
struct DiffAnnQuadLevel <: AbstractTransformation end

"`100 (x - basis)`."
struct DiffPct          <: AbstractTransformation end
"`400 (x - basis)`."
struct DiffAnnPct       <: AbstractTransformation end
"`25 (x - basis)`."
struct DiffAnnInvPct    <: AbstractTransformation end
"`200 (x - basis)`."
struct DiffAnnQuadPct   <: AbstractTransformation end

# Ratio differences from (e.g. unconditional) baseline
"`100 (x / basis - 1)`."
struct RatioPct       <: AbstractTransformation end
"`100 (x / basis - 1)`, labeled as annual in plots."
struct RatioAnnPct    <: AbstractTransformation end

# Differences from initial level
"`x - init`."
struct DiffInitLevel        <: AbstractTransformation end
"`100 (x - init) / init`."
struct DiffInitPct          <: AbstractTransformation end

requires_basis(::Union{Level,AnnLevel,AnnInvLevel,AnnQuadLevel,
                      Pct,AnnPct,AnnInvPct,AnnQuadPct,DiffInitLevel,DiffInitPct}) = false

## Functions

const ANN = 4
const PCT = 100

is_ratio(::Type{<:Union{RatioPct, RatioAnnPct}}) = true
is_ratio(::Type{<:AbstractTransformation}) = false

function (t::AbstractTransformation)(x;
    basis      = is_ratio(typeof(t)) ? one.(x) : zero(x),
    trend      = zero(x),
    basistrend = zero(x),
    init       = x[1])
    return t(x, basis, trend, basistrend, init)
end

(t::Level)(x, basis, trend, basistrend, init) = x
(t::AnnLevel)(x, basis, trend, basistrend, init) = x * ANN
(t::AnnInvLevel)(x, basis, trend, basistrend, init) = x / ANN
(t::AnnQuadLevel)(x, basis, trend, basistrend, init) = x * sqrt(ANN)
(t::Pct)(x, basis, trend, basistrend, init) = x * PCT
(t::AnnPct)(x, basis, trend, basistrend, init) = x * ANN * PCT
(t::AnnInvPct)(x, basis, trend, basistrend, init) = x / ANN * PCT
(t::AnnQuadPct)(x, basis, trend, basistrend, init) = x * sqrt(ANN) * PCT
(t::DiffLevel)(x, basis, trend, basistrend, init) = x - basis
(t::DiffAnnLevel)(x, basis, trend, basistrend, init) = (x - basis) * ANN
(t::DiffAnnInvLevel)(x, basis, trend, basistrend, init) = (x - basis) / ANN
(t::DiffAnnQuadLevel)(x, basis, trend, basistrend, init) = (x - basis) * sqrt(ANN)
(t::DiffPct)(x, basis, trend, basistrend, init) = (x - basis) * PCT
(t::DiffAnnPct)(x, basis, trend, basistrend, init) = (x - basis) * ANN * PCT
(t::DiffAnnInvPct)(x, basis, trend, basistrend, init) = (x - basis) / ANN * PCT
(t::DiffAnnQuadPct)(x, basis, trend, basistrend, init) = (x - basis)  * sqrt(ANN) * PCT
(t::RatioPct)(x, basis, trend, basistrend, init) = (x ./ basis .- 1) .* PCT
(t::RatioAnnPct)(x, basis, trend, basistrend, init) = (x ./ basis .- 1) .* PCT
(t::DiffInitLevel)(x, basis, trend, basistrend, init) = x .- init
(t::DiffInitPct)(x, basis, trend, basistrend, init) = (x .- init) ./ init .* PCT

const ANNLABEL = "Annual"
const PCTLABEL = "%"
const DIFFLABEL = " Diff. from BGP"
const INITLABEL = "Diff. from Initial"

label(::Type{<:AbstractTransformation}) = ""
label(::Type{<:Level}) = ""
label(::Type{<:AnnLevel}) = ANNLABEL
label(::Type{<:AnnInvLevel}) = ANNLABEL
label(::Type{<:AnnQuadLevel}) = ANNLABEL
label(::Type{<:Pct}) = PCTLABEL
label(::Type{<:AnnPct}) = "$ANNLABEL $PCTLABEL"
label(::Type{<:AnnInvPct}) = "$ANNLABEL $PCTLABEL"
label(::Type{<:AnnQuadPct}) = "$ANNLABEL $PCTLABEL"
label(::Type{<:DiffLevel}) = DIFFLABEL
label(::Type{<:DiffAnnLevel}) = "$DIFFLABEL, $ANNLABEL"
label(::Type{<:DiffAnnInvLevel}) = "$DIFFLABEL, $ANNLABEL"
label(::Type{<:DiffAnnQuadLevel}) = "$DIFFLABEL, $ANNLABEL"
label(::Type{<:DiffPct}) = "$DIFFLABEL ($PCTLABEL)"
label(::Type{<:DiffAnnPct}) = "$DIFFLABEL, $ANNLABEL ($PCTLABEL)"
label(::Type{<:DiffAnnInvPct}) = "$DIFFLABEL, $ANNLABEL ($PCTLABEL)"
label(::Type{<:DiffAnnQuadPct}) = "$DIFFLABEL, $ANNLABEL ($PCTLABEL)"
label(::Type{<:RatioPct}) = "$DIFFLABEL ($PCTLABEL)"
label(::Type{<:RatioAnnPct}) = "$DIFFLABEL, $ANNLABEL ($PCTLABEL)"
label(::Type{<:DiffInitLevel}) = "$INITLABEL"
label(::Type{<:DiffInitPct}) = "$INITLABEL ($PCTLABEL)"


end
