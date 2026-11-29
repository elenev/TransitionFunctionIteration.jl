# Helpful economic functions used in many models 


## Fisher-Burmeister complementarity function

"""
    fisher_burmeister(a, b) -> Real

Fischer-Burmeister complementarity function: `a + b - sqrt(a² + b²)`.
Returns 0 iff `a ≥ 0`, `b ≥ 0`, and `a * b = 0` (complementarity conditions).
Used for inequality constraints in `calc_eqm`.
"""
function fisher_burmeister(a::Real, b::Real)
    return a + b - sqrt(a^2 + b^2)
end

## Utility
@inline _crra(c::Real, γ::Real) = γ == 1.0 ? _logutility(c) : _crra_strict(c, γ)
@inline _powerutility(c::Real, γ::Real) = γ == 1.0 ? _logutility(c) : _powerutility_strict(c, γ)
@inline _crra_prime(c::Real, γ::Real) = c^(-γ)
@inline _logutility(c::Real) = log(c)
@inline _logutility_prime(c::Real) = 1/c
@inline _crra_strict(c::Real, γ::Real) = (c^(1-γ) - 1)/(1-γ)
@inline _powerutility_strict(c::Real, γ::Real) = c^(1-γ)/(1-γ)

"CRRA utility function with risk aversion parameter `γ`."
const crra = (u = _crra, u′ = _crra_prime)

"Log utility function."
const logutility = (u = _logutility, u′ = _logutility_prime)

"CRRA utility function with risk aversion parameter `γ ≠ 1`."
const crra_strict = (u = _crra_strict, u′ = _crra_prime)

"Power utility function (CRRA without `-1` adjustment) with risk aversion parameter `γ`."
const powerutility = (u = _powerutility, u′ = _crra_prime)

"Power utility function (CRRA without `-1` adjustment) with risk aversion parameter `γ`."
const powerutility_strict = (u = _powerutility_strict, u′ = _crra_prime)

## CES
"CES aggregator over vector `x` with weights vector `w` and elasticity of substitution `ε`."
function ces(x::AbstractArray{<:Real}, w::AbstractArray{<:Real}, ε::Real)
    if ε ≈ 1.0
        return cobb_douglas(x, w)
    else
        return ces_strict(x, w, ε)
    end
end

function ces_strict(x::AbstractArray{<:Real}, w::AbstractArray{<:Real}, ε::Real) 
    a = (ε - 1) / ε
    
    # Initialize accumulator with the correct type to maintain type stability
    s = zero(promote_type(eltype(x), eltype(w))) 
    
    @inbounds @simd for i in eachindex(w, x)
        s += w[i] * x[i]^a
    end
    
    return s^(1/a)
end

@inline function ces_strict(x::SVector{<:Real}, w::SVector{<:Real}, ε::Real) 
    a = (ε - 1) / ε
    return sum(w .* x.^a)^(1/a)
end

"CES aggregator over two inputs `x₁`, `x₂` with weight `w` on `x₁` and `1-w` on `x₂` and elasticity of substitution `ε`."
@inline function ces(x₁::Real, x₂::Real, w::Real, ε::Real)
    ε ≈ 1.0 ? cobb_douglas(x₁, x₂, w) : ces_strict(x₁, x₂, w, ε)
end
@inline function ces_strict(x₁::Real, x₂::Real, w::Real, ε::Real)
    a = (ε - 1) / ε
    return (w * x₁^a + (1 - w) * x₂^a)^(1 / a)
end

"Marginal product of input `i` in a CES function with inputs `x`, weights `w`, and elasticity of substitution `ε`."
@inline function ces_prime(x::AbstractArray{<:Real}, w::AbstractArray{<:Real}, ε::Real, i::Integer)
    Y = ces(x, w, ε)
    return ces_prime(x, w, ε, Y, i)
end

"Marginal product of input `i` in a CES function with inputs `x`, weights `w`, elasticity of substitution `ε`, and aggregate Y given."
@inline function ces_prime(x::AbstractArray{<:Real}, w::AbstractArray{<:Real}, ε::Real, Y::Real, i::Integer)
    return ces_prime(x[i], w[i], ε, Y) 
end

"Marginal product in a CES function of input `xᵢ` with weight `wᵢ`, elasticity of substitution `ε`, and aggregate Y given."
@inline function ces_prime(xi::Real, w::Real, ε::Real, Y::Real)
    return w * (Y / xi)^(1/ε) 
end
        

## Cobb-Douglas
"Cobb-Douglas aggregator over vector `x` with exponents vector `w`."
function cobb_douglas(x::AbstractArray{<:Real}, w::AbstractArray{<:Real}) 
    # Initialize accumulator with the correct type to maintain type stability
    p = one(promote_type(eltype(x), eltype(w))) 
    
    @inbounds @simd for i in eachindex(w, x)
        p *= x[i]^w[i]
    end
    
    return p
end

@inline function cobb_douglas(x::SVector{<:Real}, w::SVector{<:Real}) 
    return prod(x.^w)
end

"Cobb-Douglas aggregator over two inputs `x₁`, `x₂` with exponents `w` and `1-w`."
@inline cobb_douglas(x₁::Real, x₂::Real, w::Real) = x₁^w * x₂^(1 - w)

"Marginal product of input `i` in a Cobb-Douglas function with inputs `x` and exponents `w`."
@inline function cobb_douglas_prime(x::AbstractArray{<:Real}, w::AbstractArray{<:Real}, i::Integer)
    Y = cobb_douglas(x, w)
    return cobb_douglas_prime(x, w, Y, i)
end

"Marginal product of input `i` in a Cobb-Douglas function with inputs `x` and exponents `w` with aggregate Y given."
@inline function cobb_douglas_prime(x::AbstractArray{<:Real}, w::AbstractArray{<:Real}, Y::Real, i::Integer)
    return cobb_douglas_prime(x[i], w[i], Y)
end

"Marginal product in a Cobb-Douglas function of inputs `xᵢ` and exponent `wᵢ` with aggregate Y given."
@inline function cobb_douglas_prime(xi::Real, wi::Real, Y::Real)
    return wi * Y / xi
end

"Marginal product in a Cobb-Douglas function of inputs `xᵢ, x₂` and exponent `wᵢ`."
@inline function cobb_douglas_prime(x₁::Real, x₂::Real, w::Real, Y::Real, i::Integer)
    if i == 1
        return w * Y / x₁
    elseif i == 2
        return (1-w) * Y / x₂
    else
        throw(ArgumentError("Input index i must be 1 or 2 for two-input Cobb-Douglas. Got i=$i"))
    end
end

"Marginal product in a Cobb-Douglas function of inputs `xᵢ, x₂` and exponent `wᵢ` with aggregate Y given."
@inline function cobb_douglas_prime(x₁::Real, x₂::Real, w::Real,  i::Integer)
    Y = cobb_douglas(x₁, x₂, w)
    return cobb_douglas_prime(x₁, x₂, w, Y, i)
end

"Marginal products of inputs in a Cobb-Douglas function with inputs `x` and exponents `w` with aggregate Y given."
@inline function cobb_douglas_prime(x::AbstractArray{<:Real}, w::AbstractArray{<:Real}, Y::Real)
    return cobb_douglas_prime.(x, w, Y)
end

"Marginal products of inputs in a Cobb-Douglas function with inputs `x` and exponents `w`."
@inline function cobb_douglas_prime(x::AbstractArray{<:Real}, w::AbstractArray{<:Real})
    Y = cobb_douglas(x, w)
    return cobb_douglas_prime(x, w, Y::Real)
end

"Epstein-Zin Certainty Equivalent"
@inline function epstein_zin_ce(x::AbstractVector{<:Real}, p::AbstractVector{<:Real}, γ::Real)
    E(f,x) = _mean(f, x, p)
    return epstein_zin_ce(x, E, γ)
end

@inline function epstein_zin_ce(x::AbstractVector{<:Real}, E::Function, γ::Real)
    if γ ≈ 1.0
        return exp(E(log,x))
    else
        return E(xi -> xi^(1-γ), x)^(1/(1-γ))
    end
end

@inline epstein_zin_ce(x::Real, p, γ::Real) = x


# Asset returns
"""
    return_on_ex_price(p, p′, d′ = 0.0, G = 1.0)
    return_on_ex_price(p, d = zeros(size(p)), G = ones(size(p)))

Net return on an asset with ex-dividend price `p`: `(p′ + d′) / p * G - 1`.

With series of length `T`, return the `T - 1` values `(p[t+1] + d[t+1]) / p[t] * G[t+1] - 1`.

`G` is the gross trend growth factor of detrended prices and dividends.
"""
@inline return_on_ex_price(p::Real, p′::Real, d′::Real = 0.0, G=1.0) = 
    (p′ + d′) / p        * G - 1
@inline return_on_ex_price(p::AbstractVector{<:Real}, d::AbstractVector{<:Real} = zeros(size(p)), G::AbstractVector{<:Real}=ones(size(p))) = 
    return_on_ex_price.(p[1:end-1], p[2:end], d[2:end], G[2:end])

"""
    return_on_cum_price(p, p′, d = 0.0, G = 1.0)
    return_on_cum_price(p, d = zeros(size(p)), G = ones(size(p)))

Net return on an asset whose price `p` includes the current dividend `d`: `p′ / (p - d) * G - 1`.

With series of length `T`, return the `T - 1` values `p[t+1] / (p[t] - d[t]) * G[t+1] - 1`.

`G` is the gross trend growth factor of detrended prices.
"""
@inline return_on_cum_price(p::Real,  p′::Real, d::Real = 0.0, G=1.0) = 
    p′        / (p-d)    * G - 1
@inline return_on_cum_price(p::AbstractVector{<:Real}, d::AbstractVector{<:Real} = zeros(size(p)), G::AbstractVector{<:Real}=ones(size(p))) = 
    return_on_cum_price.(p[1:end-1], p[2:end], d[1:end-1], G[2:end])

# Growth rates
"""
    growth_rate(x, x′, G = 1.0)
    growth_rate(x, G = ones(size(x)))

Net growth rate `x′ / x * G - 1`.

With a series of length `T`, return the `T - 1` values `x[t+1] / x[t] * G[t+1] - 1`.

`G` is the gross trend growth factor of a detrended variable.
"""
@inline growth_rate(x::Real, x′::Real, G=1.0) = return_on_ex_price(x, x′, 0.0, G)
@inline growth_rate(x::AbstractVector{<:Real}, G::AbstractVector{<:Real}=ones(size(x))) = growth_rate.(x[1:end-1], x[2:end], G[2:end])


# Approximate Jensen term in the Epstein-Zin value function
# This is useful to "correct" the deterministic steady state value function for the presence of uncertainty,
# making it a better initial guess for the stochastic model.
@inline function epstein_zin_jensen_correction(; β=0.99,γ=1.0,ψ=1.0,μ=0.0,σ=0.01,ρ=0.9)
    # No adjustment for γ = 1.0
    if γ ≈ 1.0
        return 0.0
    end

    # Solve V = a + b (ΔC - E[ΔC]) using Method Undetermined Coefficients

    # Multiplier preferences
    if ψ ≈ 1.0
        b  = (β*ρ) / (1 - β*ρ)
        a0 = β/(1 - β) * μ
        a  = β/(1 - β) * (μ + 0.5*(1-γ)*(1+b)^2*σ^2)
        return a - a0
    end
    
    # Define the residual function for the nonlinear system
    function objfun(x,p)
        a, b = x 
        (; β, γ, ψ, μ, σ, ρ) = p
        K = exp( (1-1/ψ) * (a + μ + 0.5*(1-γ)*(1+b)^2*σ^2))
        e1 = a - 1/(1-1/ψ)*log(1-β + β*K)
        e2 = b - ρ / ((1-β)/(β*K) + 1 - ρ)
        #Main.@infiltrate
        return SVector(e1, e2)
    end

    # General EZ case
    x0 = SVector(0.0, 0.0)
    p = (; β, γ, ψ, μ, σ, ρ)
    #Main.@infiltrate
    problem = NonlinearProblem{false}(objfun, x0, p)
    alg = SimpleTrustRegion()
    sol = solve(problem, alg)

    if !SciMLBase.successful_retcode(sol)
        @warn "Failed to solve for Epstein-Zin Jensen correction. Returning zero correction. Error: $(sol.retcode)"
        return 0.0
    end

    # Deterministic coefficient a
    a0 =  1/(1-1/ψ) * log((1-β) / (1 - β * exp((1-1/ψ) * μ)))

    # Return the uncertainty correction
    return sol.u[1] - a0
end