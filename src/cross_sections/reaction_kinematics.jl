# Kinematics of the projectile and of the reaction products, between the centre of mass
# and the laboratory. The elastic functions below follow either the ENDF non-relativistic
# convention ("standard") or full relativistic two-body kinematics; those of the reaction
# products, at the end, follow the ENDF non-relativistic convention, in which the
# evaluations give their centre-of-mass distributions.

"""
    momentum_cm(E::Float64, m::Float64, M::Float64;
    kinematics::String="standard")

Gives the projectile center-of-mass momentum using either the ENDF
nonrelativistic convention (`"standard"`) or relativistic two-body kinematics
(`"relativistic"`). `E`, `m`, and `M` must use compatible energy units; the
returned momentum is in the same energy/c units.
"""
function momentum_cm(E::Float64, m::Float64, M::Float64;
                     kinematics::String="standard")::Float64
    kinematics_lc = lowercase(kinematics)
    if kinematics_lc == "standard"
        return (M / (m + M)) * sqrt(2.0 * m * E)
    elseif kinematics_lc == "relativistic"
        E1_total = m + E
        s = m^2 + M^2 + 2.0 * M * E1_total
        p2 = (s - (m + M)^2) * (s - (m - M)^2) / (4.0 * s)
        return sqrt(max(p2, 0.0))
    end
    error("Unknown momentum_cm kinematics $(kinematics) (should be standard or relativistic).")
end

"""
    momentum_lab(E::Float64, m::Float64; kinematics::String="standard")

Gives the initial projectile momentum in the laboratory frame using either
nonrelativistic (`"standard"`) or relativistic kinematics. `E` and `m` must use
compatible energy units; the returned momentum is in the same energy/c units.
"""
function momentum_lab(E::Float64, m::Float64; kinematics::String="standard")::Float64
    kinematics_lc = lowercase(kinematics)
    if kinematics_lc == "standard"
        return sqrt(2.0 * m * E)
    elseif kinematics_lc == "relativistic"
        return sqrt(max((E + m)^2 - m^2, 0.0))
    end
    error("Unknown momentum_lab kinematics $(kinematics) (should be standard or relativistic).")
end

"""
Relativistic scattered projectile energy for elastic scattering.
Assumes mu = cos(theta_cm) and target at rest.

Used as the forward map for mu inversion in
`mu_cm_from_Eout_relativistic` when computing mu bounds.
"""
function scattered_energy_relativistic(E_in_mev::Float64, mu::Float64,
                                       m_mev::Float64, M_mev::Float64)::Float64

    E1 = E_in_mev + m_mev
    p1 = sqrt(max(E1^2 - m_mev^2, 0.0))
    s = m_mev^2 + M_mev^2 + 2.0 * M_mev * E1
    sqrt_s = sqrt(s)

    E1_star = (s + m_mev^2 - M_mev^2) / (2.0 * sqrt_s)
    p_star = sqrt(max(E1_star^2 - m_mev^2, 0.0))

    beta_cm = p1 / (E1 + M_mev)
    gamma_cm = 1.0 / sqrt(1.0 - beta_cm^2)

    E1_prime = gamma_cm * (E1_star + beta_cm * p_star * mu)
    return max(E1_prime - m_mev, 0.0)
end

"""
Invert mu_cm from scattered energy using bisection on [mu_lo, 1].
Assumes scattered energy is monotonic in mu_cm.

Used to convert Ef bounds into mu_cm bounds for elastic scattering
integration.
"""
function mu_cm_from_Eout_relativistic(E_in_mev::Float64, E_out_mev::Float64,
                                      m_mev::Float64, M_mev::Float64)

    energy_at_mu(mu_val::Float64) = scattered_energy_relativistic(E_in_mev, mu_val, m_mev, M_mev)
    E_lo = energy_at_mu(-1.0)
    E_hi = energy_at_mu(1.0)

    target = E_out_mev
    if target <= E_lo
        return -1.0
    elseif target >= E_hi
        return 1.0
    end

    lo = -1.0
    hi = 1.0
    for _ in 1:80
        mid = 0.5 * (lo + hi)
        E_mid = energy_at_mu(mid)
        if abs(E_mid - target) <= 1.0e-12 || (hi - lo) < 1.0e-12
            return mid
        end
        if E_mid < target
            lo = mid
        else
            hi = mid
        end
    end
    return 0.5 * (lo + hi)
end

"""
Lab-frame mu (cos(theta_lab)) from CM mu for elastic scattering of projectile.
"""
function mu_lab_from_mu_cm(mu_cm::Float64, E_in_mev::Float64,
                           m_mev::Float64, M_mev::Float64)
    E1 = E_in_mev + m_mev
    p1 = sqrt(max(E1^2 - m_mev^2, 0.0))
    s = m_mev^2 + M_mev^2 + 2.0 * M_mev * E1
    sqrt_s = sqrt(s)
    E1_star = (s + m_mev^2 - M_mev^2) / (2.0 * sqrt_s)
    p_star = sqrt(max(E1_star^2 - m_mev^2, 0.0))
    beta_cm = p1 / (E1 + M_mev)
    gamma_cm = 1.0 / sqrt(1.0 - beta_cm^2)

    p_par = gamma_cm * (p_star * mu_cm + beta_cm * E1_star)
    p_perp = p_star * sqrt(max(1.0 - mu_cm^2, 0.0))
    p_lab = sqrt(p_par^2 + p_perp^2)
    return p_lab > 0.0 ? p_par / p_lab : 1.0
end

"""
    cm_recoil_energy(E_in::Float64, A_projectile::Int, A_target::Int, A_product::Int)

Gives the energy a product of mass number `A_product` gains from the motion of the centre
of mass, when a projectile of mass number `A_projectile` and energy `E_in` strikes a target
of mass number `A_target`. It is the energy the product would have in the laboratory were
it emitted at rest in the centre of mass.

# Input Argument(s)
- `E_in::Float64` : incident energy in the laboratory.
- `A_projectile::Int` : mass number of the projectile.
- `A_target::Int` : mass number of the target.
- `A_product::Int` : mass number of the emitted particle.

# Output Argument(s)
- `E_shift::Float64` : recoil energy, in the unit of `E_in`.

# Reference(s)
- MacFarlane et al. (2021), The NJOY Nuclear Data Processing System, centre-of-mass to
  laboratory transformation of continuum distributions.
"""
function cm_recoil_energy(E_in::Float64, A_projectile::Int, A_target::Int, A_product::Int)
    return E_in * A_projectile * A_product / (A_projectile + A_target)^2
end

"""
    cm_to_lab(E_cm::Float64, mu_cm::Float64, E_shift::Float64)

Carries an emitted particle from the centre of mass to the laboratory, by composing its
velocity there with the velocity of the centre of mass itself.

The composition is the non-relativistic one, which the small speed of the centre of mass
justifies: a 100 MeV proton drives it at β = 0.036 on carbon and 0.002 on lead.

# Input Argument(s)
- `E_cm::Float64` : emission energy in the centre of mass.
- `mu_cm::Float64` : cosine of the emission angle in the centre of mass.
- `E_shift::Float64` : recoil energy of the centre of mass, from `cm_recoil_energy`.

# Output Argument(s)
- `E_lab::Float64` : emission energy in the laboratory, in the unit of `E_cm`.
- `mu_lab::Float64` : cosine of the emission angle in the laboratory.

# Reference(s)
- MacFarlane et al. (2021), The NJOY Nuclear Data Processing System.
"""
function cm_to_lab(E_cm::Float64, mu_cm::Float64, E_shift::Float64)
    E_cm = max(E_cm, 0.0)
    E_lab = E_cm + E_shift + 2 * sqrt(E_cm * max(E_shift, 0.0)) * mu_cm
    E_lab <= 0.0 && return 0.0, 1.0
    mu_lab = (sqrt(E_cm) * mu_cm + sqrt(max(E_shift, 0.0))) / sqrt(E_lab)
    return E_lab, clamp(mu_lab, -1.0, 1.0)
end

"""
    lab_to_cm_energy(E_lab::Float64, mu_cm::Float64, E_shift::Float64,
    E_cm_lo::Float64, E_cm_hi::Float64)

Inverts `cm_to_lab` in the energy, at a fixed centre-of-mass angle and inside a bracket
where the transformation is monotone.

The laboratory energy does not grow with the centre-of-mass one at every angle: its
derivative, 1 + mu sqrt(E_shift/E_cm), turns negative below E_cm = mu^2 E_shift for a
backward emission, a slow product being carried forward all the same by the motion of the
centre of mass. The transformation is a quadratic in sqrt(E_cm) and has two roots there,
of which the one lying inside the bracket is returned.

# Input Argument(s)
- `E_lab::Float64` : emission energy in the laboratory.
- `mu_cm::Float64` : cosine of the emission angle in the centre of mass.
- `E_shift::Float64` : recoil energy of the centre of mass.
- `E_cm_lo::Float64` : lower end of the bracket, in the centre of mass.
- `E_cm_hi::Float64` : upper end of the bracket.

# Output Argument(s)
- `E_cm::Float64` : emission energy in the centre of mass, inside the bracket.
"""
function lab_to_cm_energy(E_lab::Float64, mu_cm::Float64, E_shift::Float64,
        E_cm_lo::Float64, E_cm_hi::Float64)
    b = sqrt(max(E_shift, 0.0)) * mu_cm
    disc = b^2 - E_shift + E_lab
    disc <= 0.0 && return clamp(E_lab, E_cm_lo, E_cm_hi)
    root = sqrt(disc)
    best = E_cm_lo
    dbest = Inf
    for s in (-b + root, -b - root)
        s < 0.0 && continue
        E = s^2
        d = E < E_cm_lo ? E_cm_lo - E : (E > E_cm_hi ? E - E_cm_hi : 0.0)
        if d < dbest
            dbest = d
            best = clamp(E, E_cm_lo, E_cm_hi)
        end
    end
    return best
end

"""
    cm_turning_energy(mu_cm::Float64, E_shift::Float64)

Gives the centre-of-mass energy at which the laboratory energy of a product stops falling
and starts rising, `mu^2 E_shift` for a backward emission and zero otherwise. Splitting a
spectrum interval there leaves the transformation monotone on either side.

# Input Argument(s)
- `mu_cm::Float64` : cosine of the emission angle in the centre of mass.
- `E_shift::Float64` : recoil energy of the centre of mass.

# Output Argument(s)
- `E_turn::Float64` : turning energy, zero when the transformation is monotone throughout.
"""
function cm_turning_energy(mu_cm::Float64, E_shift::Float64)
    mu_cm >= 0.0 && return 0.0
    return mu_cm^2 * E_shift
end
