"""
    ProductMeanEnergy

Yield and mean laboratory kinetic energy of one product of one MF=6 reaction section, as
needed for the energy balance of a nuclear reaction.

# Field(s)
- `ZAP::Int` : ENDF product identifier (0 photon, 1 neutron, 1000Z + A otherwise).
- `LAW::Int` : ENDF distribution law of the product.
- `yield_E::Vector{Float64}` : incident energies of the yield table [eV].
- `yield_y::Vector{Float64}` : yield, the mean number of the product per reaction.
- `yield_NBT::Vector{Int}` : interpolation-region boundaries of the yield.
- `yield_INT::Vector{Int}` : interpolation laws of the yield (1 histogram, 2 linear).
- `E::Vector{Float64}` : incident energies of the mean-energy table [eV].
- `Em::Vector{Float64}` : mean laboratory kinetic energy of the product [eV], used, linear
  in the incident energy, for the laws without a continuum (LAW=2, 3, 4, 6).
- `known::Bool` : false when the file gives no distribution for the product (LAW=0) or one
  that is not decoded (LAW=5), its energy being then unknown.
- `unit_base::Bool` : true for a continuum (LAW=1 and 7), whose energy between two
  incident energies follows the unit-base interpolation of its spectra, as in the
  equivalent-proton feed (`interpolate_spectrum`), from the fields below.
- `NBT_E::Vector{Int}`, `INT_E::Vector{Int}` : interpolation law between incident energies.
- `E_min::Vector{Float64}`, `span::Vector{Float64}` : lower end and width of the continuum
  at each incident energy [eV].
- `n0::Vector{Float64}` : integral of the continuum, ∫f dE′.
- `mx::Vector{Float64}` : its first moment on the unit base, ∫x g dx, x = (E′ − E_min)/span.
- `lines::Vector{Float64}` : energy of the discrete lines per product, Σ E_k p_k [eV].
- `cross::Vector{Float64}` : centre-of-mass anisotropy term 2√E_s ⟨√E′ μ⟩ [eV].
- `E_s_factor::Float64` : E_s/E, the share of the incident energy the motion of the centre of
  mass gives the product, zero in the laboratory.
"""
struct ProductMeanEnergy
    ZAP        :: Int
    LAW        :: Int
    yield_E    :: Vector{Float64}
    yield_y    :: Vector{Float64}
    yield_NBT  :: Vector{Int}
    yield_INT  :: Vector{Int}
    E          :: Vector{Float64}
    Em         :: Vector{Float64}
    known      :: Bool
    unit_base  :: Bool
    NBT_E      :: Vector{Int}
    INT_E      :: Vector{Int}
    E_min      :: Vector{Float64}
    span       :: Vector{Float64}
    n0         :: Vector{Float64}
    mx         :: Vector{Float64}
    lines      :: Vector{Float64}
    cross      :: Vector{Float64}
    E_s_factor :: Float64
end

"""
    product_mass_number(ZAP::Int)

Gives the mass number of an ENDF product, zero for the photon.

# Input Argument(s)
- `ZAP::Int` : ENDF product identifier.

# Output Argument(s)
- `A::Int` : mass number.
"""
product_mass_number(ZAP::Int) = ZAP == 0 ? 0 : ZAP == 1 ? 1 : ZAP % 1000

"""
    is_cm_product(LCT::Int, ZAP::Int)

Tells whether a product of an MF=6 section is given in the centre of mass: every product
for LCT=2, those of mass number up to 4 for LCT=3 and 4 (the light particles in the centre
of mass, the heavier recoils in the laboratory), none for LCT=1.

# Input Argument(s)
- `LCT::Int` : reference frame of the section.
- `ZAP::Int` : ENDF product identifier.

# Output Argument(s)
- `is_cm::Bool` : true when the product is given in the centre of mass.

# Reference(s)
- ENDF-6 Formats Manual, MF=6, LCT flag.
"""
function is_cm_product(LCT::Int, ZAP::Int)
    LCT == 2 && return true
    LCT >= 3 && return product_mass_number(ZAP) <= 4
    return false
end

"""
    product_yield(p::ProductMeanEnergy, E::Float64)

Gives the yield of a product at an incident energy, following the interpolation law of its
table (histogram or linear), zero below its first energy and held constant above its last.

# Input Argument(s)
- `p::ProductMeanEnergy` : product.
- `E::Float64` : incident energy [eV].

# Output Argument(s)
- `y::Float64` : yield.
"""
function product_yield(p::ProductMeanEnergy, E::Float64)
    (isempty(p.yield_E) || E < p.yield_E[1]) && return 0.0
    return interp_TAB1(E, p.yield_E, p.yield_y, p.yield_NBT, p.yield_INT)
end

"""
    product_mean_energy_at(p::ProductMeanEnergy, E::Float64)

Gives the laboratory kinetic energy one product carries at an incident energy.

For a continuum (LAW=1 and 7) it is the energy of the spectrum the equivalent-proton feed
interpolates there (`interpolate_spectrum`), so that the energy counted in the balance is
the one the feed carries away: between two tabulated incident energies the spectra are
combined on a unit base, x = (E′ − E_min)/span, with the weight t of the law between them,
and the energy is ∫E′f dE′ = E_min(t)·n(t) + span(t)·[(1−t)mx_lo + t·mx_hi], with E_min,
span and the integral n linear in t. A histogram law keeps the lower spectrum; below the
first and above the last incident energy the nearest spectrum is kept. A product given in
the centre of mass adds E_s·n, the energy the motion of the centre of mass gives it, and
the anisotropy term; the discrete lines add their energy. For the other laws the mean
energy is linear between the tabulated incident energies and held constant outside.

# Input Argument(s)
- `p::ProductMeanEnergy` : product.
- `E::Float64` : incident energy [eV].

# Output Argument(s)
- `Em::Float64` : laboratory kinetic energy per product [eV], zero when unknown.
"""
function product_mean_energy_at(p::ProductMeanEnergy, E::Float64)
    (!p.known || isempty(p.E)) && return 0.0
    if !p.unit_base
        length(p.E) == 1 && return p.Em[1]
        return interp_linear(p.E, p.Em, E)
    end
    node(k) = (n=p.n0[k], spec=p.E_min[k] * p.n0[k] + p.span[k] * p.mx[k])
    N = length(p.E)
    k = clamp(searchsortedlast(p.E, E), 1, N)
    if k == N || E <= p.E[1]
        c = node(k); t = 0.0
    else
        law = select_interpolation(p.NBT_E, p.INT_E, k)
        t = law == 1 ? 0.0 :
            law == 3 || law == 5 ? (log(E) - log(p.E[k])) / (log(p.E[k+1]) - log(p.E[k])) :
                                   (E - p.E[k]) / (p.E[k+1] - p.E[k])
        t = clamp(t, 0.0, 1.0)
        if p.n0[k] <= 0.0 && p.n0[k+1] > 0.0          # no continuum below: the upper one
            c = node(k+1)
        elseif p.n0[k+1] <= 0.0 || p.span[k] <= 0.0 || p.span[k+1] <= 0.0 || t == 0.0
            c = node(k)
        elseif t == 1.0
            c = node(k+1)
        else
            n = (1 - t) * p.n0[k] + t * p.n0[k+1]
            spec = ((1 - t) * p.E_min[k] + t * p.E_min[k+1]) * n +
                   ((1 - t) * p.span[k] + t * p.span[k+1]) * ((1 - t) * p.mx[k] + t * p.mx[k+1])
            c = (n=n, spec=spec)
        end
    end
    lines = N == 1 ? p.lines[1] : interp_linear(p.E, p.lines, E)
    cross = N == 1 ? p.cross[1] : interp_linear(p.E, p.cross, E)
    return c.spec + p.E_s_factor * E * c.n + cross + lines
end

"""
    spectrum_moments(x::Vector{Float64}, g::Vector{Float64}, law::Int, h)

Integrates a tabulated spectrum over its abscissa: ∫g, ∫x g and ∫√x h, g being constant
over each interval for a histogram (`law` 1) and linear otherwise, and h a function of the
interval j and of the position t ∈ [0,1] in it (four Gauss-Legendre nodes per interval).

# Input Argument(s)
- `x::Vector{Float64}` : abscissa, increasing.
- `g::Vector{Float64}` : tabulated values.
- `law::Int` : interpolation law (1 histogram, otherwise linear).
- `h` : `(j, t) -> value`, or `nothing` to skip the third moment.

# Output Argument(s)
- `(n0, m1, cr)::Tuple{Float64,Float64,Float64}` : the three integrals.
"""
function spectrum_moments(x::Vector{Float64}, g::Vector{Float64}, law::Int, h)
    n0 = m1 = cr = 0.0
    u_gl, w_gl = quadrature(4, "gauss-legendre")
    for j in 1:length(x)-1
        x1, x2 = x[j], x[j+1]
        d = x2 - x1
        d > 0 || continue
        if law == 1
            n0 += g[j] * d
            m1 += g[j] * d * (x1 + x2) / 2
        else
            n0 += d * (g[j] + g[j+1]) / 2
            m1 += d * (x1 * (2g[j] + g[j+1]) + x2 * (g[j] + 2g[j+1])) / 6
        end
        isnothing(h) && continue
        for (u, w) in zip(u_gl, w_gl)
            t = (u + 1) / 2
            cr += w * d / 2 * sqrt(max(x1 + t * d, 0.0)) * h(j, t)
        end
    end
    return n0, m1, cr
end

"""
    tabulated_mean_cosine(v::Vector{Float64})

Gives the mean cosine of an angular distribution tabulated as pairs (μ, p), linear in μ.

# Input Argument(s)
- `v::Vector{Float64}` : μ₁, p₁, μ₂, p₂, ...

# Output Argument(s)
- `μ̄::Float64` : mean cosine.
"""
function tabulated_mean_cosine(v::Vector{Float64})
    μ = v[1:2:end]; p = v[2:2:end]
    n0 = m1 = 0.0
    for j in 1:length(μ)-1
        h = μ[j+1] - μ[j]
        n0 += h * (p[j] + p[j+1]) / 2
        m1 += h * (μ[j] * (2p[j] + p[j+1]) + μ[j+1] * (p[j] + 2p[j+1])) / 6
    end
    return n0 > 0 ? m1 / n0 : 0.0
end

"""
    two_body_lab_energy(E::Float64, μ::Float64, AWI::Float64, AWR::Float64, AWP::Float64,
    AW_other::Float64, Q::Float64)

Gives the laboratory energy of the product of a two-body reaction emitted at a cosine μ in
the centre of mass, in the non-relativistic kinematics.

# Input Argument(s)
- `E::Float64` : incident energy [eV].
- `μ::Float64` : emission cosine in the centre of mass.
- `AWI::Float64`, `AWR::Float64`, `AWP::Float64`, `AW_other::Float64` : masses of the
  projectile, target, product and partner, in neutron masses.
- `Q::Float64` : Q-value of the reaction [eV].

# Output Argument(s)
- `E_lab::Float64` : laboratory energy of the product [eV].
"""
function two_body_lab_energy(E::Float64, μ::Float64, AWI::Float64, AWR::Float64,
        AWP::Float64, AW_other::Float64, Q::Float64)
    E_avail = max(E * AWR / (AWI + AWR) + Q, 0.0)
    E_b = E_avail * AW_other / (AWP + AW_other)
    E_s = E * AWI * AWP / (AWI + AWR)^2
    return E_s + E_b + 2 * sqrt(E_s * E_b) * μ
end

"""
    mf6_product_mean_energies(products, ZA::Float64, AWR::Float64, QI::Float64;
    AWI::Float64=0.99862, ZAP_in::Int=1001, light_cross_term::Bool=false)

Gives every product of an MF=6 section (as returned by `read_mf6_mt`) with its yield and
its mean laboratory kinetic energy at each tabulated incident energy:
- LAW=1: the mean of the continuum and of the discrete lines. A product given in the centre
  of mass moves with it, E_lab = ⟨E′⟩ + E_s + 2√E_s ⟨√E′ μ⟩, E_s = E A_in A_b/(A_in + A_T)²
  the energy the motion of the centre of mass gives it, with the mass numbers the
  equivalent-proton feed uses. The last term vanishes for an emission isotropic in the
  centre of mass; for a Kalbach-Mann product it is kept for the neutrons, and for the light
  charged products only when `light_cross_term` asks for it, the equivalent-proton feed
  then following the Kalbach-Mann angular distribution too, so that the energy it carries
  away is the one counted here. Photons are not shifted.
- LAW=2 and 3: two-body kinematics with the Q-value `QI` and the mean cosine of the
  distribution; LAW=4: the recoil of the LAW=2 or 3 product of the same section.
- LAW=6: the mean of the phase-space distribution, ⟨E′⟩ = E′_max/(NPSX − 1), shifted to
  the laboratory.
- LAW=7: ∫∫E′f dμ dE′, already in the laboratory.
- LAW=0 and 5: unknown.

# Input Argument(s)
- `products` : products of the section, from `read_mf6_mt`.
- `ZA::Float64` : ENDF identifier of the target.
- `AWR::Float64` : target mass in neutron masses.
- `QI::Float64` : Q-value of the reaction [eV] (MF=3 QI), for the two-body laws.
- `AWI::Float64` : projectile mass in neutron masses (proton by default).
- `ZAP_in::Int` : ENDF identifier of the projectile.
- `light_cross_term::Bool` : whether the Kalbach-Mann anisotropy of the light charged
  products enters their mean laboratory energy.

# Output Argument(s)
- `out::Vector{ProductMeanEnergy}` : products of the section.

# Reference(s)
- ENDF-6 Formats Manual, MF=6 laws 1 to 7.
- Kalbach (1988), Phys. Rev. C 37, 2350.
- MacFarlane et al. (2021), The NJOY Nuclear Data Processing System, HEATR.
"""
function mf6_product_mean_energies(products, ZA::Float64, AWR::Float64, QI::Float64;
        AWI::Float64=0.99862, ZAP_in::Int=1001, light_cross_term::Bool=false)
    Z_T, A_T = round(Int, ZA) ÷ 1000, round(Int, ZA) % 1000
    A_in = product_mass_number(ZAP_in)
    out = ProductMeanEnergy[]
    partner = nothing          # the LAW=2 or 3 product, for a LAW=4 recoil
    for prod in products
        ZAP = round(Int, prod.ZAP)
        A_b = product_mass_number(ZAP)
        cm = is_cm_product(prod.LCT, ZAP)
        E_s(E) = ZAP == 0 ? 0.0 : E * A_in * A_b / (A_in + A_T)^2
        lab(E, n0, m1, cr) = n0 <= 0 ? 0.0 :
            cm ? m1 / n0 + E_s(E) + 2 * sqrt(E_s(E)) * cr / n0 : m1 / n0
        E_tab = Float64[]; Em = Float64[]; known = true
        ub = false; NBT_E = Int[]; INT_E = Int[]
        E_min = Float64[]; span = Float64[]; n0v = Float64[]; mxv = Float64[]
        linesv = Float64[]; crossv = Float64[]
        E_s_factor = cm && ZAP != 0 ? A_in * A_b / (A_in + A_T)^2 : 0.0
        # Unit-base node of one continuum (x, f) linear or histogram (law)
        function push_node!(x, f, law, ln, cr)
            if length(x) >= 2 && x[end] > x[1]
                n0, m1, _ = spectrum_moments(x, f, law, nothing)
                sp = x[end] - x[1]
                push!(E_min, x[1]); push!(span, sp); push!(n0v, n0); push!(mxv, (m1 - x[1] * n0) / sp)
            else
                push!(E_min, 0.0); push!(span, 0.0); push!(n0v, 0.0); push!(mxv, 0.0)
            end
            push!(linesv, ln); push!(crossv, cr)
        end
        if prod.LAW == 1
            kalbach = prod.law1_LANG == 2 && cm && ZAP != 0 &&
                      (ZAP == 1 || light_cross_term) && haskey(_KALBACH_PARTICLES, ZAP)
            kc = kalbach ? kalbach_slope_constants(Z_T, A_T, ZAP_in, ZAP) : nothing
            for (k, E) in enumerate(prod.law1_E_in)
                x = prod.law1_E_out[k]; f = prod.law1_f[k]; r = prod.law1_r[k]
                h = nothing
                if kalbach && length(r) == length(x)
                    LEP = prod.law1_LEP
                    lin(v, j, t) = LEP == 1 ? v[j] : v[j] + t * (v[j+1] - v[j])
                    h = (j, t) -> begin
                        Ep = lin(x, j, t)
                        lin(f, j, t) * kalbach_angular_moment(1,
                            kalbach_slope(E / 1e6, Ep / 1e6, kc), lin(r, j, t))
                    end
                end
                n0, m1, cr = length(x) >= 2 ? spectrum_moments(x, f, prod.law1_LEP, h) :
                                               (0.0, 0.0, 0.0)
                lE = prod.law1_lines_E[k]; lp = prod.law1_lines_p[k]
                ln = sum((El * pl for (El, pl) in zip(lE, lp)); init=0.0)
                push!(E_tab, E); push!(Em, lab(E, n0 + sum(lp; init=0.0), m1 + ln, cr))
                push_node!(x, f, prod.law1_LEP, ln, cm ? 2 * sqrt(E_s(E)) * cr : 0.0)
            end
            ub = true; NBT_E = collect(Int, prod.law1_NBT_Ei); INT_E = collect(Int, prod.law1_INT_Ei)
        elseif prod.LAW == 2 || prod.LAW == 3
            μE = copy(prod.Eint); μm = zeros(length(μE))
            if prod.LAW == 2
                μE = copy(prod.law2_E_in); μm = zeros(length(μE))
                for (k, B) in enumerate(prod.law2_B)
                    # LANG = 0: Legendre coefficients a₁, a₂, ..., a₁ being the mean cosine;
                    # otherwise pairs (μ, p).
                    μm[k] = isempty(B) ? 0.0 :
                            prod.law2_LANG[k] == 0 ? B[1] : tabulated_mean_cosine(B)
                end
            end
            AW_other = AWI + AWR - prod.AWP
            partner = (E=μE, μ=μm, AWP=prod.AWP)
            E_tab = μE
            Em = [two_body_lab_energy(E, μ, AWI, AWR, prod.AWP, AW_other, QI) for (E, μ) in zip(μE, μm)]
        elseif prod.LAW == 4
            if isnothing(partner)
                known = false
            else
                E_tab = partner.E
                Em = [two_body_lab_energy(E, -μ, AWI, AWR, prod.AWP, partner.AWP, QI)
                      for (E, μ) in zip(partner.E, partner.μ)]
            end
        elseif prod.LAW == 6
            APSX = prod.law6_APSX; NPSX = prod.law6_NPSX
            E_tab = copy(prod.Eint)
            Em = [max(E * AWR / (AWI + AWR) + QI, 0.0) * (APSX - prod.AWP) / APSX / (NPSX - 1) +
                  E_s(E) for E in E_tab]
        elseif prod.LAW == 7
            # The spectrum integrated over the laboratory cosines, as the feed uses it
            integrated, _, _ = law7_tables(prod)
            for (k, E) in enumerate(integrated.E_in)
                x, f = integrated.E_out[k], integrated.f[k]
                n0, m1, _ = length(x) >= 2 ? spectrum_moments(x, f, 2, nothing) : (0.0, 0.0, 0.0)
                push!(E_tab, E); push!(Em, n0 > 0 ? m1 / n0 : 0.0)
                push_node!(x, f, 2, 0.0, 0.0)
            end
            ub = true; NBT_E = collect(Int, integrated.NBT_Ei); INT_E = collect(Int, integrated.INT_Ei)
            E_s_factor = 0.0
        else
            known = false
        end
        push!(out, ProductMeanEnergy(ZAP, prod.LAW, prod.Eint, prod.yi,
                                     collect(Int, prod.yi_NBT), collect(Int, prod.yi_INT),
                                     E_tab, Em, known && !isempty(Em), ub, NBT_E, INT_E,
                                     E_min, span, n0v, mxv, linesv, crossv, E_s_factor))
    end
    return out
end
