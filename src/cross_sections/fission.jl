"""
    PROKOFIEV_Q

Coefficients Q_i1, Q_i2, Q_i3 of ln P_i = Q_i1 + Q_i2 x + Q_i3 x² for the parameters P1 to P3
of the Prokofiev (p,f) systematics, x = Z_C²/A_C ≤ 33.60 (Ho+p to Bi+p).

# Reference(s)
- Prokofiev (2001), Compilation and systematics of proton-induced fission cross-section
  data, NIM A 463, 557, Eqs. (4)-(7), as quoted by Baznat, Gudima & Mashnik,
  arXiv:nucl-th/0307014, Table 2.
"""
const PROKOFIEV_Q = [119.0 -7.852 0.1332;      # P1
                     9.979 -0.1847 0.0;        # P2
                    -27.40 0.6792 0.0]         # P3
const PROKOFIEV_Q4 = (-1.140, 0.0352)          # P4 = Q41 + Q42 x, for x > 32.32
const PROKOFIEV_C = [(-27.74, 0.9906), (25.83, -0.6567), (-45.80, 1.227), (-10.95, 0.2320)]

"""
    PROKOFIEV_BRIDGE

The two bracketing targets of the bridged (p,f) systematics, Bi-209 and Th-232, with the
fissility x = Z_C²/A_C of their compound nuclei (33.60 and 35.54, the ends of the published
domains), the thresholds of their curves [MeV] and the common upper end of the unit base
[MeV]. The Bi-209 curve starts at 35 MeV, where its Gaussian begins; the Th-232 curve at
12.1 MeV, where its Eq. (4) vanishes (P2), so that the bridge rises from zero.
"""
const PROKOFIEV_BRIDGE = (x_lo=33.60, x_hi=35.54, Z_lo=83, A_lo=209, Z_hi=90, A_hi=232,
                          E_thr_lo=35.0, E_thr_hi=12.1, E_max=1000.0)

"""
    myers_swiatecki_shell(Z::Int, N::Int)

Gives the ground-state shell correction of a spherical nucleus in the Myers-Swiatecki mass
formula, with C = 5.8 MeV and c = 0.325.

# Input Argument(s)
- `Z::Int` : number of protons.
- `N::Int` : number of neutrons.

# Output Argument(s)
- `δW::Float64` : shell correction [MeV].

# Reference(s)
- Myers & Swiatecki (1966), Nuclear masses and deformations, Nucl. Phys. 81, 1.
"""
function myers_swiatecki_shell(Z::Int, N::Int)
    magic = (0, 2, 8, 14, 28, 50, 82, 126, 184, 258)
    function F(n)
        i = findfirst(>=(n), magic)
        (i === nothing || magic[i] == n) && return 0.0
        M1, M0 = magic[i], magic[i-1]
        q = (M1^(5/3) - M0^(5/3)) / (M1 - M0)
        return 0.6 * (q * (n - M0) - (n^(5/3) - M0^(5/3)))
    end
    A = Z + N
    return 5.8 * ((F(N) + F(Z)) / (A / 2)^(2/3) - 0.325 * A^(1/3))
end

"""
    fission_barrier(Z::Int, A::Int)

Gives the fission barrier of a nucleus, the liquid-drop barrier less the ground-state
shell correction, B_f = B_LD − δW_gs. The liquid-drop barrier is the Cohen-Swiatecki
approximation, B_LD = 0.38(3/4 − x)E_s for x ≤ 2/3 and 0.83(1 − x)³E_s above, with the
fissility x = (Z²/A)/[50.883(1 − 1.7826I²)] and the surface energy
E_s = 17.9439(1 − 1.7826I²)A^(2/3) MeV, I = (N − Z)/A. The shell correction is that of
`myers_swiatecki_shell`, spherical, so that it is positive and the barrier too low for the
deformed actinides (2.6 MeV for Pa-233); it is used here only to order the nuclei between
Bi+p and Th+p.

# Input Argument(s)
- `Z::Int` : number of protons.
- `A::Int` : mass number.

# Output Argument(s)
- `B_f::Float64` : fission barrier [MeV].

# Reference(s)
- Cohen & Swiatecki (1963), The deformation energy of a charged drop, Ann. Phys. 22, 406.
- Myers & Swiatecki (1966), Nuclear masses and deformations, Nucl. Phys. 81, 1.
"""
function fission_barrier(Z::Int, A::Int)
    I = (A - 2Z) / A
    k = 1 - 1.7826 * I^2
    E_s = 17.9439 * k * A^(2/3)
    x = (Z^2 / A) / (50.883 * k)
    B_LD = x <= 2/3 ? 0.38 * (0.75 - x) * E_s : 0.83 * (1 - x)^3 * E_s
    return B_LD - myers_swiatecki_shell(Z, A - Z)
end

"""
    prokofiev_actinide(x::Float64, E::Float64)

Evaluates the Prokofiev (p,f) systematics of the actinides (x ≥ 35.54), Eq. (4) with
P1 = 2572{1 − exp[−2.069(x − 34.99)]}, P2 = 12.1, P3 = 0.111 and P4 = 0.067, down to its
threshold P2.

# Input Argument(s)
- `x::Float64` : fissility parameter Z_C²/A_C of the compound nucleus.
- `E::Float64` : proton energy [MeV].

# Output Argument(s)
- `σ::Float64` : (p,f) cross-section [mb], zero below 12.1 MeV.

# Reference(s)
- Prokofiev (2001), NIM A 463, 557.
"""
function prokofiev_actinide(x::Float64, E::Float64)
    E <= 12.1 && return 0.0
    P1 = 2572 * (1 - exp(-2.069 * (x - 34.99)))
    return max(P1 * (1 - exp(-0.111 * (E - 12.1))) * (1 - 0.067 * log(E)), 0.0)
end

"""
    prokofiev_eq4(x::Float64, E::Float64)

Evaluates Eq. (4) of the Prokofiev systematics, σ = P1{1 − exp[−P3(E − P2)]}(1 − P4 ln E),
with the parameters of the domain x falls in: quadratic in x up to Bi+p (x ≤ 33.60, P4 = 0
up to x = 32.32), linear in x between Bi+p and Th+p.

# Input Argument(s)
- `x::Float64` : fissility parameter Z_C²/A_C of the compound nucleus.
- `E::Float64` : proton energy [MeV].

# Output Argument(s)
- `σ::Float64` : (p,f) cross-section [mb], zero below the threshold P2.

# Reference(s)
- Prokofiev (2001), NIM A 463, 557.
- Prokofiev, Mashnik & Wilson (2002), LA-UR-02-5837, arXiv:nucl-th/0210071.
"""
function prokofiev_eq4(x::Float64, E::Float64)
    if x <= PROKOFIEV_BRIDGE.x_lo
        P1, P2, P3 = (exp(PROKOFIEV_Q[i, 1] + PROKOFIEV_Q[i, 2] * x + PROKOFIEV_Q[i, 3] * x^2) for i in 1:3)
        P4 = x <= 32.32 ? 0.0 : PROKOFIEV_Q4[1] + PROKOFIEV_Q4[2] * x
    else
        P1, P2, P3, P4 = (exp(c[1] + c[2] * x) for c in PROKOFIEV_C)
    end
    return max(P1 * (1 - exp(-P3 * (E - P2))) * (1 - P4 * log(E)), 0.0)
end

"""
    prokofiev_pf_tabulated(Z::Int, A::Int, E::Float64)

Gives the (p,f) cross-section of the Prokofiev systematics in the domains the papers cover:
- x ≤ 33.60 (Ho+p to Bi+p): Eq. (4) above 70 MeV, extrapolated down to its threshold P2
  below x = 32.32; for Au+p to Bi+p (32.32 ≤ x ≤ 33.60) a Gaussian between 35 and 70 MeV,
  σ0 exp[−(E − 76.3)²/2w²], w = −33.667 + 1.5699x + 0.30069 δW_gs, continuous at 70 MeV;
- x ≥ 35.54 (Th+p and above): P2 = 12.1, P3 = 0.111, P4 = 0.067,
  P1 = 2572{1 − exp[−2.069(x − 34.99)]}, above 20 MeV;
- 33.60 < x < 35.54: Eq. (4) with log-linear parameters above 70 MeV, zero below.

# Input Argument(s)
- `Z::Int` : atomic number of the target.
- `A::Int` : mass number of the target.
- `E::Float64` : proton energy [MeV].

# Output Argument(s)
- `σ::Float64` : (p,f) cross-section [mb], `NaN` for actinides below 20 MeV.

# Reference(s)
- Prokofiev (2001), NIM A 463, 557.
- Prokofiev, Mashnik & Wilson (2002), LA-UR-02-5837, arXiv:nucl-th/0210071.
"""
function prokofiev_pf_tabulated(Z::Int, A::Int, E::Float64)
    Zc, Ac = Z + 1, A + 1
    x = Zc^2 / Ac
    if x >= PROKOFIEV_BRIDGE.x_hi
        E < 20 && return NaN
        return prokofiev_actinide(x, E)
    end
    E >= 70 && return prokofiev_eq4(x, E)
    if 32.32 <= x <= PROKOFIEV_BRIDGE.x_lo
        E < 35 && return 0.0
        w = -33.667 + 1.5699 * x + 0.30069 * myers_swiatecki_shell(Zc, Ac - Zc)
        return prokofiev_eq4(x, 70.0) * exp(-((E - 76.3)^2 - (70 - 76.3)^2) / (2 * w^2))
    end
    return x < 32.32 ? prokofiev_eq4(x, E) : 0.0
end

"""
    prokofiev_pf_bridge(Z::Int, A::Int, E::Float64)

Gives the (p,f) cross-section of a target between Bi and Th (84 ≤ Z ≤ 89), where the
papers give no curve below 70 MeV, by interpolating between the curves of the two
bracketing targets, Bi-209 and Th-232, on a unit base, as two outgoing spectra are
interpolated between two incident energies:
- each curve is mapped onto u = (E − E_thr)/(E_max − E_thr) ∈ [0,1], from its own
  threshold (35 MeV for Bi-209, 12.1 MeV for Th-232) to a common upper end;
- the two are combined at constant u, logarithmically, σ = σ_Bi^(1−t)·σ_Th^t, the
  cross-section rising by orders of magnitude between them (linear in σ the bridge
  overshoots the published curve at 100 MeV by up to 50 %);
- the result is mapped back from the interpolated threshold (1−t)·35 + t·12.1 MeV, and is
  not rescaled by the span, a cross-section not being a density.

The weight is the position of the fission barrier of the compound nucleus between those of
Po-210 and Pa-233, t = (B_Po210 − B_f)/(B_Po210 − B_Pa233) (`fission_barrier`), rather
than its fissility Z_C²/A_C: the shell correction makes the curves rise with Z from Po to Ac
(threshold 31.5 MeV for Po-209, 29.4 for At-210, 21.3 for Rn-222, 16.7 for Ra-226), where
the fissility puts the neutron-rich Rn-222 below Po-209 and the neutron-poor Rn-211 among
the actinides. At the ends the result is the bracketing curve itself.

# Input Argument(s)
- `Z::Int` : atomic number of the target.
- `A::Int` : mass number of the target.
- `E::Float64` : proton energy [MeV].

# Output Argument(s)
- `σ::Float64` : (p,f) cross-section [mb], zero below the interpolated threshold.

# Reference(s)
- Prokofiev (2001), NIM A 463, 557.
- MacFarlane et al. (2021), The NJOY Nuclear Data Processing System, unit-base
  interpolation.
"""
function prokofiev_pf_bridge(Z::Int, A::Int, E::Float64)
    b = PROKOFIEV_BRIDGE
    B_lo = fission_barrier(b.Z_lo + 1, b.A_lo + 1)
    B_hi = fission_barrier(b.Z_hi + 1, b.A_hi + 1)
    t = clamp((B_lo - fission_barrier(Z + 1, A + 1)) / (B_lo - B_hi), 0.0, 1.0)
    E_thr = (1 - t) * b.E_thr_lo + t * b.E_thr_hi
    E < E_thr && return 0.0
    u = (min(E, b.E_max) - E_thr) / (b.E_max - E_thr)
    σ_lo = prokofiev_pf_tabulated(b.Z_lo, b.A_lo, b.E_thr_lo + u * (b.E_max - b.E_thr_lo))
    σ_hi = prokofiev_actinide(b.x_hi, b.E_thr_hi + u * (b.E_max - b.E_thr_hi))
    return σ_lo^(1 - t) * σ_hi^t
end

"""
    prokofiev_pf(Z::Int, A::Int, E::Float64; bridge::Bool=true)

Gives the proton-induced fission cross-section of a target from the Prokofiev systematics:
the published curves (`prokofiev_pf_tabulated`), and for the targets between Bi and Th
(84 ≤ Z ≤ 89), whose curves are only defined above 70 MeV, the unit-base bridge between
the two bracketing curves (`prokofiev_pf_bridge`), unless `bridge` is false.

# Input Argument(s)
- `Z::Int` : atomic number of the target.
- `A::Int` : mass number of the target.
- `E::Float64` : proton energy [MeV].
- `bridge::Bool` : whether the targets between Bi and Th are bridged.

# Output Argument(s)
- `σ::Float64` : (p,f) cross-section [mb]; `NaN` for actinides below 20 MeV.

# Reference(s)
- Prokofiev (2001), NIM A 463, 557.
- Prokofiev, Mashnik & Wilson (2002), LA-UR-02-5837, arXiv:nucl-th/0210071.
"""
function prokofiev_pf(Z::Int, A::Int, E::Float64; bridge::Bool=true)
    if bridge && PROKOFIEV_BRIDGE.Z_lo < Z < PROKOFIEV_BRIDGE.Z_hi
        return prokofiev_pf_bridge(Z, A, E)
    end
    return prokofiev_pf_tabulated(Z, A, E)
end

"""
    viola_tke(Z_C::Int, A_C::Int)

Gives the mean total kinetic energy of the fission fragments of a nucleus, from the Viola
systematics, TKE = 0.1189 Z²/A^(1/3) + 7.3 MeV.

# Input Argument(s)
- `Z_C::Int` : atomic number of the fissioning nucleus.
- `A_C::Int` : mass number of the fissioning nucleus.

# Output Argument(s)
- `TKE::Float64` : total kinetic energy of the fragments [MeV].

# Reference(s)
- Viola, Kwiatkowski & Walker (1985), Systematics of fission fragment total kinetic energy
  release, Phys. Rev. C 31, 1550.
"""
function viola_tke(Z_C::Int, A_C::Int)
    return 0.1189 * Z_C^2 / A_C^(1/3) + 7.3
end

"""
    liquid_drop_mass_excess(Z::Real, A::Real)

Gives the mass excess of a nucleus from the Weizsäcker liquid-drop formula, with the pairing
term for integer nucleon numbers, used for the nuclides the AME2020 table does not list.

# Input Argument(s)
- `Z::Real` : atomic number.
- `A::Real` : mass number.

# Output Argument(s)
- `Δ::Float64` : mass excess [MeV].
"""
function liquid_drop_mass_excess(Z::Real, A::Real)
    B = 15.75 * A - 17.8 * A^(2/3) - 0.711 * Z * (Z - 1) / A^(1/3) - 23.7 * (A - 2Z)^2 / A
    if isinteger(Z) && isinteger(A)
        N = A - Z
        B += iseven(Z) && iseven(N) ? 11.18 / sqrt(A) : isodd(Z) && isodd(N) ? -11.18 / sqrt(A) : 0.0
    end
    return Z * 7.288971 + (A - Z) * 8.071317 - B
end

"""
    mass_excess_mev(Z::Int, A::Int)

Gives the mass excess of a nuclide from the AME2020 table of `reaction_product_mass_dict`,
or from the liquid-drop formula when the table does not list it.

# Input Argument(s)
- `Z::Int` : atomic number (0 for the neutron).
- `A::Int` : mass number.

# Output Argument(s)
- `Δ::Float64` : mass excess [MeV].
"""
function mass_excess_mev(Z::Int, A::Int)
    haskey(reaction_product_mass_dict, (Z, A)) &&
        return (reaction_product_mass_dict[(Z, A)] - A) * AMU_MEV
    return liquid_drop_mass_excess(Z, A)
end

"""
    fission_available_energy(Z::Int, A::Int, E::Float64; Z_in::Int=1, A_in::Int=1)

Gives the energy a fission event of the compound nucleus makes available to its products,
the kinetic energy of the fragments and the energy of the neutrons and photons they emit,
for a symmetric split: the centre-of-mass energy of the projectile plus the Q-value of
projectile + target → F1 + F2, with F1 = (⌊Z_C/2⌋, ⌊A_C/2⌋) and F2 the rest. The masses
are those of AME2020, or the liquid-drop formula where it gives none.

# Input Argument(s)
- `Z::Int` : atomic number of the target.
- `A::Int` : mass number of the target.
- `E::Float64` : projectile energy [MeV].
- `Z_in::Int` : atomic number of the projectile.
- `A_in::Int` : mass number of the projectile.

# Output Argument(s)
- `E_avail::Float64` : energy available to the fission products [MeV].
"""
function fission_available_energy(Z::Int, A::Int, E::Float64; Z_in::Int=1, A_in::Int=1)
    Z_C, A_C = Z + Z_in, A + A_in
    Z1, A1 = Z_C ÷ 2, A_C ÷ 2
    Z2, A2 = Z_C - Z1, A_C - A1
    Q = mass_excess_mev(Z_in, A_in) + mass_excess_mev(Z, A) - mass_excess_mev(Z1, A1) -
        mass_excess_mev(Z2, A2)
    return E * A / (A + A_in) + Q
end
