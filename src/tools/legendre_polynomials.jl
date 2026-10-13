"""
    legendre_polynomials(l::Int64,x::Float64)

Calculate the Legendre polynomials Pl(x).

# Input Argument(s)
- `l::Int64`: Legendre order.
- `x::Float64`: evaluation points.

# Output Argument(s)
- `Pl::Vector{Float64}`: Legendre polynomials.

# Reference(s)
- Weisstein (2023), Legendre Polynomial [MathWorld - A Wolfram Web Resource].

"""
function legendre_polynomials(l::Int64,x::Float64)

    # Verification of input paramters
    if l < 0 error("Legendre order is greater or equal to zero.") end
    if abs(x) > 1 error("Invalid evaluation point.") end

    # Calculations of Legendre polynomials using Bonnet's recursion formula
    if l == 0
        return 1.0
    elseif l == 1
        return x
    else
        p0 = 1.0
        p1 = x
        for n in 2:l
            p2 = ((2n-1)*x*p1 - (n-1)*p0)/n
            p0,p1 = p1,p2
        end
        return p1
    end
end

"""
    legendre_polynomials_up_to_L(L::Int64,x::Float64)

Calculate the Legendre polynomials up to order L.

# Input Argument(s)
- `L::Int64`: maximum Legendre order.
- `x::Float64`: direction cosine.

# Output Argument(s)
- `Pl::Vector{Float64}`: Legendre polynomials up to L, evaluated at μ and ϕ.

"""
function legendre_polynomials_up_to_L(L::Int64,x::Float64)
    return legendre_polynomials_up_to_L!(zeros(L+1),L,x)
end

"""
    legendre_polynomials_up_to_L!(Pl::Vector{Float64},L::Int64,x::Float64)

Calculate the Legendre polynomials up to order L in place, for loops that would otherwise
allocate a new vector at every evaluation.

# Input Argument(s)
- `Pl::Vector{Float64}`: storage of length at least L+1, overwritten.
- `L::Int64`: maximum Legendre order.
- `x::Float64`: direction cosine.

# Output Argument(s)
- `Pl::Vector{Float64}`: Legendre polynomials up to L, evaluated at μ and ϕ.

"""
function legendre_polynomials_up_to_L!(Pl::Vector{Float64},L::Int64,x::Float64)
    if L < 0 error("Legendre order is greater or equal to zero.") end
    if ~(-1 ≤ x ≤ 1) error("Invalid x value (should be between -1 and 1).") end

    # Endpoint cases
    if x == 1
        for l in 0:L
            Pl[l+1] = 1
        end
    elseif x == -1
        for l in 0:L
            Pl[l+1] = (-1)^l
        end

    # General formula
    else
        Pl[1] = 1
        if L ≥ 1 Pl[2] = x end
        for l in 2:L
            Pl[l+1] = ((2*l-1)*x*Pl[l] - (l-1)*Pl[l-1])/l
        end
    end
    return Pl
end

"""
    half_range_legendre_polynomials_up_to_L(L::Int64,x::Float64)

Calculate the half-range Legendre polynomials up to order L.

# Input Argument(s)
- `L::Int64`: maximum Legendre order.
- `x::Float64`: direction cosine.

# Output Argument(s)
- `Pl::Vector{Float64}`: half-range Legendre polynomials up to L, evaluated at μ and ϕ.

"""
function half_range_legendre_polynomials_up_to_L(L::Int64,x::Float64)
    return sqrt.(2*(0:L).+1) .* legendre_polynomials_up_to_L(L,2*x-1)
end

"""
    int_P_l(l::Int, a::Float64, b::Float64)

Calculate the exact integral of the Legendre polynomial `P_l(x)` over `[a,b]`.

# Input Argument(s)
- `l::Int` : Legendre order.
- `a::Float64` : lower integration bound.
- `b::Float64` : upper integration bound.

# Output Argument(s)
- `I::Float64` : integral of `P_l(x)` from `a` to `b`.
"""
function int_P_l(l::Int, a::Float64, b::Float64)
    if l < 0
        error("Legendre order is greater or equal to zero.")
    elseif l == 0
        return b - a
    elseif l == 1
        return 0.5 * (b^2 - a^2)
    else
        return (legendre_polynomials(l + 1, b) - legendre_polynomials(l - 1, b) -
                legendre_polynomials(l + 1, a) + legendre_polynomials(l - 1, a)) / (2.0 * l + 1.0)
    end
end
