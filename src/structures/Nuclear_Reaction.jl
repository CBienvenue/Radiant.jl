"""
    IsotopeNuclearReactionDB

Stores the ENDF MF=3 total cross-section curve for one target isotope and one reaction
(MT number).

# Field(s)
- `E::Vector{Float64}` : incident energy grid [eV].
- `S::Vector{Float64}` : tabulated cross-section [barn].
- `NBT::Vector{Int}` : interpolation-region breakpoints.
- `INT::Vector{Int}` : interpolation laws.
- `Q::Vector{Float64}` : Q-value of the reaction at each energy of `E`, averaged over its
  channels with their cross-sections as weights [eV]. Kept for diagnostics.
- `K::Vector{Float64}` : energy one reaction gives its products and leaves in the medium at
  each energy of `E`, by the deposition mode and the fission model, averaged over the
  channels [eV] (see `deposited_energy_table`).
- `E_ν::Vector{Float64}` : part of `K` carried by the neutrons and photons [eV].
"""
struct IsotopeNuclearReactionDB
    E::Vector{Float64}
    S::Vector{Float64}
    NBT::Vector{Int}
    INT::Vector{Int}
    Q::Vector{Float64}
    K::Vector{Float64}
    E_ν::Vector{Float64}
end

"""
    KalbachMannTable

Stores the Kalbach-Mann (ENDF LAW=1 LANG=2) energy distribution for one charged-particle
production channel at one target isotope.

# Field(s)
- `E_in::Vector{Float64}` : incident-energy grid [eV].
- `NBT_Ei::Vector{Int}` : interpolation-region breakpoints for the E_in direction.
- `INT_Ei::Vector{Int}` : interpolation laws for the E_in direction.
- `E_out::Vector{Vector{Float64}}` : outgoing-energy grid per incident energy [eV].
- `f::Vector{Vector{Float64}}` : probability-density spectrum per incident energy [eV⁻¹],
  normalized so that ∫f dE_out = 1.
- `r::Vector{Vector{Float64}}` : Kalbach precompound fraction per incident energy
  (dimensionless, 0 ≤ r ≤ 1).
- `LEP::Int` : ENDF interpolation law of the outgoing energy, 1 for a histogram spectrum
  and 2 for a linear-linear one. It sets the quadrature weights with which the spectrum is
  integrated over each outgoing energy bin.
"""
struct KalbachMannTable
    E_in    :: Vector{Float64}
    NBT_Ei  :: Vector{Int}
    INT_Ei  :: Vector{Int}
    E_out   :: Vector{Vector{Float64}}
    f       :: Vector{Vector{Float64}}
    r       :: Vector{Vector{Float64}}
    LEP     :: Int
end

"""
    IsotopeProductionChannelDB

Stores the cross-section and energy-distribution data for one charged-particle production
channel (one MT reaction, one product ZAP) at one target isotope.

# Field(s)
- `mt::Int` : ENDF reaction MT number.
- `ZAP::Int` : ENDF product identifier (1001=p, 1002=d, 1003=t, 2003=He3, 2004=α).
- `AWP::Float64` : product atomic-mass ratio (product mass / neutron mass).
- `E_xs::Vector{Float64}` : MF=3 incident-energy grid [eV].
- `S_xs::Vector{Float64}` : MF=3 total cross-section [barn].
- `NBT_xs::Vector{Int}` : interpolation breakpoints for MF=3.
- `INT_xs::Vector{Int}` : interpolation laws for MF=3.
- `yield_E::Vector{Float64}` : MF=6 yield TAB1 incident-energy grid [eV].
- `yield_y::Vector{Float64}` : MF=6 yield (number of this product per reaction).
- `yield_NBT::Vector{Int}` : interpolation-region boundaries of the yield.
- `yield_INT::Vector{Int}` : interpolation laws of the yield (JENDL gives histograms, 1).
- `kalbach::Union{KalbachMannTable,Nothing}` : outgoing-energy distribution integrated over
  the angles, with the Kalbach-Mann precompound fraction for LAW=1 LANG=2, or `nothing`
  when the product has no usable distribution.
- `frame::Symbol` : `:cm` when the distribution is given in the centre of mass, `:lab` in
  the laboratory (LAW=7, and LAW=1 with LCT=1).
- `mu_nodes::Vector{Float64}` : laboratory cosines of a LAW=7 distribution, empty otherwise.
- `mu_tables::Vector{KalbachMannTable}` : for each of these cosines, the distribution in
  the outgoing energy f(μ,E′) at every incident energy, of integral the angular density.
"""
struct IsotopeProductionChannelDB
    mt        :: Int
    ZAP       :: Int
    AWP       :: Float64
    E_xs      :: Vector{Float64}
    S_xs      :: Vector{Float64}
    NBT_xs    :: Vector{Int}
    INT_xs    :: Vector{Int}
    yield_E   :: Vector{Float64}
    yield_y   :: Vector{Float64}
    yield_NBT :: Vector{Int}
    yield_INT :: Vector{Int}
    kalbach   :: Union{KalbachMannTable, Nothing}
    frame     :: Symbol
    mu_nodes  :: Vector{Float64}
    mu_tables :: Vector{KalbachMannTable}
end

"""
    NuclearReactionENDFDB

Stores the nuclear-reaction ENDF database for one incoming particle type.

# Field(s)
- `mt::Int` : ENDF reaction number (MT) this database was built for.
- `isotopes::Dict{Tuple{Int,Int},IsotopeNuclearReactionDB}` : isotope data indexed by
  `(Z, A)`.
"""
struct NuclearReactionENDFDB
    mt::Int
    isotopes::Dict{Tuple{Int,Int},IsotopeNuclearReactionDB}
end

"""
    DEFAULT_FISSION

Default fission model of `Nuclear_Reaction`: no fission treatment (`budget = "none"`), and,
when one is asked for, the Viola fragment energy, MT=18 keeping its own Q-value, the
estimate from Ta (Z = 73) on, capped by the Prokofiev systematics up to Bi (Z = 83).
"""
const DEFAULT_FISSION = (budget="none", energy="Viola", is_mt18_energy_ow=false, Z_min=73,
                         is_systematics_cap=true, Z_systematics_max=83)

"""
    FISSION_BUDGETS

Sources of the fission cross-section accepted by `set_fission`.
"""
const FISSION_BUDGETS = ("none", "mt18", "gap", "mt5_deficit", "auto")

"""
    Nuclear_Reaction

Structure for multigroup nuclear-reaction cross-sections read from ENDF MF=3 (total XS)
and optionally MF=6 (product energy distributions).

Two interaction modes are supported via `interaction_types`:
- `"A"` (absorption): reads MF=3/MT=`mt` → contributes to Σt and Σa. Represents
  complete removal of the incoming proton by all non-elastic processes. The energy it
  leaves is set by the deposition mode (`set_deposition_mode`) and the fission model
  (`set_fission`), less the energy of the neutrons and photons when they escape; see
  `nuclear_reaction_deposited_energy`.
- `"P"` (equivalent-proton production): reads MF=3 per charged-particle channel and
  MF=6 Kalbach-Mann distributions → contributes to Σsl and Σsₑ. Secondary charged
  particles (p, d, t, He3, α) from the reactions selected by `production_mts` are converted
  to equivalent protons (Salvat & Quesada 2020, §4.2): each product at kinetic energy
  E_b is replaced by a proton at energy E_eq such that their CSDA ranges match, with
  an energy-conservation weight w = E_b/E_eq. This correctly reduces the local energy
  deposition Σe = Σtₑ − Σsₑ by the energy carried away by secondary particles.

# Optional field(s) - with default values
- `interaction_types::Dict{Tuple{Type,Type},Vector{String}}` : default
  `Dict((Proton,Proton) => ["A"])` for absorption only; use `["A","P"]` to also generate
  equivalent-proton production cross-sections.
- `library::String = "TENDL2023"` : nuclear-reaction ENDF library name.
- `data_path::String = "../../data"` : root directory for the ENDF data.
- `mt::Int64 = 3` : ENDF MT number for MF=3 total XS (default: 3 = all non-elastic).
- `production_mts::Vector{Int} = Int[]` : MT numbers searched for charged-particle
  products. Empty, the default, lets each evaluation decide: the non-elastic reactions it
  tabulates in both MF=3 and MF=6, reduced by the ENDF sum rules so that no reaction is
  counted twice. A non-empty list overrides that choice.
- `angular_distribution::String = "true-angular"` : how the equivalent protons are
  emitted: `"true-angular"`, the default, the Kalbach-Mann distribution of the product
  carried to the laboratory; `"isotropic_CM"`, isotropic in the centre of mass carried to
  the laboratory, energies and angles; or `"isotropic_lab"`, isotropic in the centre of
  mass with the laboratory energies kept and only the Legendre moment of order zero
  filled.
- `is_neutral_escape::Bool = false` : whether the neutrons and photons emitted by the
  reactions are taken to leave the control volume. They are transported by nothing, so
  their energy is deposited where the reaction happened by default; set to `true`, that
  energy is removed from the local deposition instead.
- `deposition_mode::String = "products"` : how the energy a reaction leaves is computed,
  `"products"`, `"Q"` or `"Q0"` (see `set_deposition_mode`).
- `fission::NamedTuple = DEFAULT_FISSION` : fission model (see `set_fission`).

# Reference(s)
- Salvat & Quesada (2020), NIMB 475, 49–62.
"""
mutable struct Nuclear_Reaction <: Interaction

    # Variable(s)
    name::String
    incoming_particle::Vector{Type}
    interaction_particles::Vector{Type}
    interaction_types::Dict{Tuple{Type,Type},Vector{String}}
    is_CSD::Bool
    is_AFP::Bool
    is_AFP_decomposition::Bool
    is_elastic::Bool
    is_subshells_dependant::Bool
    scattering_model::String
    library::String
    data_path::String
    mt::Int64
    endf_db::Dict{Type,NuclearReactionENDFDB}
    production_mts::Vector{Int}
    is_neutral_escape::Bool
    angular_distribution::String
    production_db::Dict{Type,Dict{Tuple{Int,Int},Vector{IsotopeProductionChannelDB}}}
    production_eq_cache::Dict{UInt64,Tuple{Vector{Float64},Vector{Float64},Vector{Float64}}}
    production_range_cache::Dict{UInt64,Tuple{Vector{Float64},Vector{Float64}}}
    deposition_mode::String
    fission::NamedTuple

    # Constructor(s)
    function Nuclear_Reaction()
        this = new()
        this.name = "Nuclear_Reaction"
        this.interaction_types = Dict((Proton,Proton) => ["A"])
        this.incoming_particle = unique([t[1] for t in collect(keys(this.interaction_types))])
        this.interaction_particles = unique([t[2] for t in collect(keys(this.interaction_types))])
        this.is_CSD = false
        this.is_AFP = false
        this.is_AFP_decomposition = false
        this.is_elastic = false
        this.is_subshells_dependant = false
        this.scattering_model = "BTE"
        this.set_library("TENDL2023")
        this.set_data_path("../../data")
        this.set_mt(3)
        this.set_endf_db(Dict{Type,NuclearReactionENDFDB}())
        this.set_production_mts(Int[])
        this.set_is_neutral_escape(false)
        this.set_angular_distribution("true-angular")
        this.production_db = Dict{Type,Dict{Tuple{Int,Int},Vector{IsotopeProductionChannelDB}}}()
        this.production_eq_cache = Dict{UInt64,Tuple{Vector{Float64},Vector{Float64},Vector{Float64}}}()
        this.production_range_cache = Dict{UInt64,Tuple{Vector{Float64},Vector{Float64}}}()
        this.deposition_mode = "products"
        this.fission = DEFAULT_FISSION
        return this
    end
end

# Method(s)
"""
    set_interaction_types(this::Nuclear_Reaction,interaction_types::Dict{Tuple{DataType,DataType},Vector{String}})

Define the interaction types for nuclear-reaction processes.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.
- `interaction_types::Dict{Tuple{DataType,DataType},Vector{String}}` : interaction process
  dictionary of the form `(incident particle, outgoing particle) => [type, ...]`:
    - `(Proton,Proton) => ["A"]` : absorption-only — contributes Σt/Σa from MF=3/MT=`mt`.
    - `(Proton,Proton) => ["A","P"]` : absorption + equivalent-proton production — also
      reads per-channel MF=6 Kalbach-Mann data and contributes to Σsl/Σsₑ via the
      Salvat & Quesada (2020) CSDA range-matching method.

# Output Argument(s)
N/A

# Examples
```jldoctest
julia> nr = Nuclear_Reaction()
julia> nr.set_interaction_types( Dict((Proton,Proton) => ["A"]) )         # absorption only
julia> nr.set_interaction_types( Dict((Proton,Proton) => ["A","P"]) )     # + production
```
"""
function set_interaction_types(this::Nuclear_Reaction,interaction_types)
    this.interaction_types = interaction_types
end

"""
    set_library(this::Nuclear_Reaction,library::String)

Define the nuclear-reaction database library name (e.g., TENDL2023).

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.
- `library::String` : library name.

# Output Argument(s)
N/A
"""
function set_library(this::Nuclear_Reaction,library::String)
    this.library = library
end

"""
    get_library(this::Nuclear_Reaction)

Get the nuclear-reaction database library name.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.

# Output Argument(s)
- `library::String` : library name.
"""
function get_library(this::Nuclear_Reaction)
    return this.library
end

"""
    set_data_path(this::Nuclear_Reaction,data_path::String)

Define the root directory containing the nuclear-reaction ENDF data files. Relative
paths are resolved from the location of `Nuclear_Reaction.jl`.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.
- `data_path::String` : data root path. The default `../../data` resolves to the
  package data directory.

# Output Argument(s)
N/A
"""
function set_data_path(this::Nuclear_Reaction,data_path::String)
    path = isabspath(data_path) ? normpath(data_path) : normpath(joinpath(@__DIR__, data_path))
    this.data_path = path
    this.endf_db = Dict{Type,NuclearReactionENDFDB}()
end

"""
    get_data_path(this::Nuclear_Reaction)

Get the root directory containing the nuclear-reaction ENDF data files.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.

# Output Argument(s)
- `data_path::String` : data root path.
"""
function get_data_path(this::Nuclear_Reaction)
    return this.data_path
end

"""
    set_mt(this::Nuclear_Reaction,mt::Int64)

Define the ENDF reaction number (MT) to read from MF=3.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.
- `mt::Int64` : ENDF MT number (e.g. 3 for non-elastic total).

# Output Argument(s)
N/A
"""
function set_mt(this::Nuclear_Reaction,mt::Int64)
    this.mt = mt
    this.endf_db = Dict{Type,NuclearReactionENDFDB}()
end

"""
    get_mt(this::Nuclear_Reaction)

Get the ENDF reaction number (MT) read from MF=3.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.

# Output Argument(s)
- `mt::Int64` : ENDF MT number.
"""
function get_mt(this::Nuclear_Reaction)
    return this.mt
end

"""
    set_endf_db(this::Nuclear_Reaction,endf_db::Dict{Type,NuclearReactionENDFDB})

Set the nuclear-reaction ENDF database.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.
- `endf_db::Dict{Type,NuclearReactionENDFDB}` : per-particle ENDF database.

# Output Argument(s)
N/A
"""
function set_endf_db(this::Nuclear_Reaction,endf_db::Dict{Type,NuclearReactionENDFDB})
    this.endf_db = endf_db
end

"""
    get_endf_db(this::Nuclear_Reaction)

Get the nuclear-reaction ENDF database.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.

# Output Argument(s)
- `endf_db::Dict{Type,NuclearReactionENDFDB}` : per-particle ENDF database.
"""
function get_endf_db(this::Nuclear_Reaction)
    return this.endf_db
end

"""
    set_production_mts(this::Nuclear_Reaction, mts::Vector{Int})

Set the list of ENDF MT reaction numbers for which charged-particle production data are
read from MF=6. Reactions absent from the ENDF file for a given isotope are silently
skipped.

An empty list, the default, leaves the choice to each evaluation: the non-elastic reactions
it tabulates in both MF=3 and MF=6, reduced by the ENDF sum rules so that a reaction
already contained in a coarser one is not counted twice. That is the recommended setting,
since a fixed list cannot know whether an evaluation gives its production explicitly, as
MT=103 or MT=107, or lumped into MT=5.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.
- `mts::Vector{Int}` : list of MT numbers to include, or `Int[]` to decide per evaluation.

# Output Argument(s)
N/A
"""
function set_production_mts(this::Nuclear_Reaction, mts::Vector{Int})
    this.production_mts = mts
end

"""
    get_production_mts(this::Nuclear_Reaction)

Get the list of ENDF MT reaction numbers used for charged-particle production.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.

# Output Argument(s)
- `mts::Vector{Int}` : list of MT numbers, empty when they are chosen per evaluation.
"""
function get_production_mts(this::Nuclear_Reaction)
    return this.production_mts
end

"""
    initialize(this::Nuclear_Reaction, particles, isotopes::Vector{Tuple{Int,Int}};
    energy_boundaries::Union{Nothing,Vector{Vector{Float64}}}=nothing)

Initializes the nuclear-reaction ENDF databases required by the incoming particles, and
the charged-particle production databases when an equivalent-proton production type `"P"`
is requested. Already initialized particle databases are reused. When the energy group
structure is provided, the tabulated energy range of each isotope is compared with the highest energy
of the corresponding particle and a warning is issued for the evaluations that stop below
it.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.
- `particles` : particle objects used in the simulation.
- `isotopes::Vector{Tuple{Int,Int}}` : target isotope pairs `(Z, A)` required by the materials.
- `energy_boundaries::Union{Nothing,Vector{Vector{Float64}}}` : energy group boundaries of
  each particle [MeV], in the same order as `particles`.

# Output Argument(s)
N/A
"""
function initialize(this::Nuclear_Reaction, particles, isotopes::Vector{Tuple{Int,Int}};
    energy_boundaries::Union{Nothing,Vector{Vector{Float64}}}=nothing)
    endf_db = this.get_endf_db()
    needs_production = any(v -> "P" ∈ v, values(this.interaction_types))
    for (n, particle) in enumerate(particles)
        ptype = get_type(particle)
        if ptype ∈ this.get_in_particles()
            if !haskey(endf_db, ptype)
                endf_db[ptype] = nuclear_reaction_endf(
                    this.get_library(), isotopes, particle, this.get_mt();
                    data_root=this.get_data_path(),
                    deposition_mode=this.get_deposition_mode(),
                    fission=this.get_fission(),
                    light_cross_term=this.get_angular_distribution() == "true-angular")
            end
            if needs_production && !haskey(this.production_db, ptype)
                this.production_db[ptype] = nuclear_production_endf(
                    this.get_library(), isotopes, particle, this.get_production_mts();
                    data_root=this.get_data_path())
            end
            if !isnothing(energy_boundaries)
                warn_energy_range(endf_db[ptype], maximum(energy_boundaries[n]),
                    this.get_library(), particle)
            end
        end
    end
    this.set_endf_db(endf_db)
    return nothing
end

"""
    in_distribution(this::Nuclear_Reaction)

Describe the energy discretization method for the incoming particle in the nuclear
reaction interaction.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.

# Output Argument(s)
- `is_dirac::Bool` : boolean describing if a Dirac distribution is used.
- `N::Int64` : number of quadrature points.
- `quadrature::String` : type of quadrature.
"""
function in_distribution(this::Nuclear_Reaction)
    is_dirac = false
    N = 8
    quadrature = "gauss-legendre"
    return is_dirac, N, quadrature
end

"""
    out_distribution(this::Nuclear_Reaction)

Describe the energy discretization method for the outgoing equivalent proton in the
nuclear-reaction production interaction.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.

# Output Argument(s)
- `is_dirac::Bool` : boolean describing if a Dirac distribution is used.
- `N::Int64` : number of quadrature points.
- `quadrature::String` : type of quadrature.
"""
function out_distribution(this::Nuclear_Reaction)
    is_dirac = false
    N = 8
    quadrature = "gauss-legendre"
    return is_dirac, N, quadrature
end

"""
    tcs(this::Nuclear_Reaction,Ei::Float64,particle::Particle,Z::Int64;
    A::Union{Nothing,Vector{Int64}}=nothing,
    atpercentA::Union{Nothing,Vector{Float64}}=nothing)

Gives the total cross-section for the nuclear-reaction interaction.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.
- `Ei::Float64` : incoming particle energy.
- `particle::Particle` : incoming particle.
- `Z::Int64` : atomic number.
- `A::Union{Nothing,Vector{Int64}}` : isotope mass numbers for this element.
- `atpercentA::Union{Nothing,Vector{Float64}}` : isotope atomic fractions.

# Output Argument(s)
- `σt::Float64` : total cross-section.
"""
function tcs(this::Nuclear_Reaction,Ei::Float64,particle::Particle,Z::Int64;
    A::Union{Nothing,Vector{Int64}}=nothing,
    atpercentA::Union{Nothing,Vector{Float64}}=nothing)

    if isnothing(A) || isnothing(atpercentA)
        pairs = isotopic_composition(Z)
        A = [p[1] for p in pairs]
        atpercentA = [p[2] for p in pairs]
    end

    ptype = get_type(particle)
    db = this.get_endf_db()[ptype]
    E_eV = Ei * M_E_C2_MEV * 1.0e6 # mₑc² -> MeV -> eV (ENDF native unit)

    σt = 0.0
    for (Ai, atai) in zip(A, atpercentA)
        iso = db.isotopes[(Z,Ai)]
        σt += atai * interp_TAB1(E_eV, iso.E, iso.S, iso.NBT, iso.INT)
    end

    return σt * BARN_TO_CM2
end

"""
    set_is_neutral_escape(this::Nuclear_Reaction, is_neutral_escape::Bool)

Set whether the neutrons and photons emitted by the nuclear reactions leave the control
volume.

No interaction type transports them. By default their energy is deposited where the
reaction happened, which overestimates the local dose by whatever they carry out of it: at
100 MeV the neutrons alone take between 5% and 19% of the energy the reaction removes,
more on the heavy elements than on the light ones. Set to `true`, that energy is removed
from the energy-deposition cross-section, which amounts to assuming they escape without
interacting.

The option acts in the absorption type `"A"`, through the energy the reaction leaves
(`nuclear_reaction_deposited_energy`), so it works with or without the production type
`"P"`. The energy of the fission neutrons and photons, max(Q_sym − TKE, 0) for the Viola model of
`set_fission`, is removed with it.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.
- `is_neutral_escape::Bool` : true to remove the energy of the neutrons and photons from
  the local deposition, false to deposit it.

# Output Argument(s)
N/A

# Examples
```jldoctest
julia> nr = Nuclear_Reaction()
julia> nr.set_interaction_types( Dict((Proton,Proton) => ["A","P"]) )
julia> nr.set_is_neutral_escape(true)   # neutrons and photons leave the volume
```
"""
function set_is_neutral_escape(this::Nuclear_Reaction, is_neutral_escape::Bool)
    this.is_neutral_escape = is_neutral_escape
end

"""
    get_is_neutral_escape(this::Nuclear_Reaction)

Get whether the energy of the neutrons and photons is removed from the local deposition.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.

# Output Argument(s)
- `is_neutral_escape::Bool` : true when their energy leaves the control volume.
"""
function get_is_neutral_escape(this::Nuclear_Reaction)
    return this.is_neutral_escape
end

"""
    set_angular_distribution(this::Nuclear_Reaction, angular_distribution::String)

Set how the equivalent protons are emitted.

- `"isotropic_lab"` : the emission is isotropic in the centre of mass, where the
  evaluations give the light products, and its energies are carried to the laboratory,
  where a centre-of-mass energy E spreads evenly between (√E − √E_s)² and (√E + √E_s)²,
  E_s being the energy the motion of the centre of mass gives the product; the mean grows
  by E_s. The laboratory angles are then discarded and only the Legendre moment of order
  zero is filled. That spread is integrated exactly, without a quadrature over the
  cosine. A first approximation only, but the fastest to build.
- `"isotropic_CM"` : as `"isotropic_lab"`, but the laboratory angles are kept, so the
  emission comes out peaked forward by the motion of the centre of mass and every Legendre
  moment is filled. It differs from `"true-angular"` only in the flat angular density.
- `"true-angular"` : the Kalbach-Mann distribution of the product is followed. Its slope
  comes from the Kalbach systematics, the evaluations tabulating the precompound fraction
  alone, and the emission is carried from the centre of mass, where the distribution is
  given, to the laboratory, where the transport happens. The energies move with the angles:
  a product emitted backward comes out slower and one emitted forward faster, and the
  forward-peaked Kalbach-Mann distribution sends more of them forward. The default.

The transformation matters most on the light elements, the centre of mass moving faster the
lighter the target: a 10 MeV alpha emitted sideways in the centre of mass leaves at 26
degrees from the beam on carbon and at 2 degrees on lead.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.
- `angular_distribution::String` : `"isotropic_lab"`, `"isotropic_CM"` or
  `"true-angular"`.

# Output Argument(s)
N/A

# Examples
```jldoctest
julia> nr = Nuclear_Reaction()
julia> nr.set_interaction_types( Dict((Proton,Proton) => ["A","P"]) )
julia> nr.set_angular_distribution("true-angular")
```

# Reference(s)
- Kalbach (1988), Phys. Rev. C 37, 2350.
"""
function set_angular_distribution(this::Nuclear_Reaction, angular_distribution::String)
    if angular_distribution ∉ ("isotropic_lab", "isotropic_CM", "true-angular")
        error("Unknown angular distribution: $(angular_distribution). It should be " *
              "isotropic_lab, isotropic_CM or true-angular.")
    end
    this.angular_distribution = angular_distribution
    # The mean laboratory energy of the light products in the energy balance follows it
    this.endf_db = Dict{Type,NuclearReactionENDFDB}()
end

"""
    get_angular_distribution(this::Nuclear_Reaction)

Get how the equivalent protons are emitted.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.

# Output Argument(s)
- `angular_distribution::String` : `"isotropic_lab"`, `"isotropic_CM"` or
  `"true-angular"`.
"""
function get_angular_distribution(this::Nuclear_Reaction)
    return this.angular_distribution
end

"""
    set_deposition_mode(this::Nuclear_Reaction, deposition_mode::String)

Set how the energy a nuclear reaction leaves where it happens is computed. Each channel
gives its products an energy K:
- `"products"` (default): the exclusive channels E + QM, their Q-value being exact; the
  lumped reaction MT=5 the sum of the mean laboratory energies of its listed products,
  y_b⟨E_b⟩ from their MF=6 distributions, its Q-value depending on an incomplete or
  defective product list. Once the equivalent protons and the escaping neutrals are taken
  out, MT=5 leaves its heavy residuals (A > 4), plus its neutrons and photons when they do
  not escape. A product the file gives no distribution for (LAW=0) leaves nothing.
- `"Q"`: E + Q, the Q-value of each channel, MT=5 included, its Q-value coming from the
  yields of its products and the AME2020 mass excesses (unlisted products count as Δ = 0).
- `"Q0"`: E, every Q-value set to zero.

With `"A"` alone K is deposited in full, less the neutrons and photons when they escape;
with `"A"` and `"P"` the equivalent protons then carry the energy of the light charged
products away.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.
- `deposition_mode::String` : `"products"`, `"Q"` or `"Q0"`.

# Output Argument(s)
N/A

# Examples
```jldoctest
julia> nr = Nuclear_Reaction()
julia> nr.set_deposition_mode("products")
```
"""
function set_deposition_mode(this::Nuclear_Reaction, deposition_mode::String)
    if deposition_mode ∉ ("products", "Q", "Q0")
        error("Unknown deposition mode: $(deposition_mode). It should be products, Q or Q0.")
    end
    this.deposition_mode = deposition_mode
    this.endf_db = Dict{Type,NuclearReactionENDFDB}()
end

"""
    get_deposition_mode(this::Nuclear_Reaction)

Get how the energy a nuclear reaction leaves is computed.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.

# Output Argument(s)
- `deposition_mode::String` : `"products"`, `"Q"` or `"Q0"`.
"""
function get_deposition_mode(this::Nuclear_Reaction)
    return this.deposition_mode
end

"""
    set_fission(this::Nuclear_Reaction, budget::String="none"; kwargs...)

Set the fission model, as one named tuple whose fields left out keep their default
(`DEFAULT_FISSION`).

- `budget`, where the fission cross-section comes from:
  - `"none"` (default): no fission treatment. MT=18, when a file has it, stays in the
    cross-section, the proton being removed either way, and its energy is computed as that
    of MT=5, its QM being nominal: in `"products"` the energies of its listed products (no
    fragments in any library, so no fission energy), in `"Q"` E + QM, in `"Q0"` E.
  - `"mt18"`: fission only where the file has MT=18.
  - `"auto"`: per isotope, MT=18 when the file has it, and nothing else; otherwise the
    unassigned gap σ₃ − Σ partials where it is positive, plus the MT=5 events without
    products, σ₅·min(−ΔA₅/(A+1), 1 − Σy_res). TENDL-2019 needs both (U-238 at 100 MeV:
    0.96 + 0.54 b), TENDL-2023 has the gap below the MT=5 threshold and the deficit above.
  - `"gap"`, `"mt5_deficit"`: `"auto"` with only one of the two estimates.
- `energy`: what a fission event leaves, `"Viola"` (default) or a number Q_F [MeV]. Viola:
  the fragments' kinetic energy TKE = 0.1189 Z_C²/A_C^(1/3) + 7.3 MeV, and Q_sym − TKE for
  the fission neutrons and photons, Q_sym being the Q-value of a symmetric split (AME2020
  masses), so that the event leaves Q_sym when the neutrals stay and TKE when they escape.
  Where Q_sym < TKE (Ta to Po), the nucleus must keep TKE − Q_sym of its excitation to
  split: the event leaves TKE, and no fission neutrons or photons.
  A number: the event leaves Q_F, whatever the escape. In both cases the incident energy
  is not given to the event, only the centre-of-mass motion E·A_in/A_C its fragments
  carry: the compound nucleus sheds E before the split, and that emission is listed with
  the MT=5 products (TENDL; JENDL, MF=1 MT=451).
- `is_mt18_energy_ow` (default false): whether `energy` also replaces the QM of the MT=18
  events. If false, MT=18 leaves QM₁₈ + E·A_in/A_C, without the incident energy either,
  less what its listed products carry away.
- `Z_min` (default 73): the estimates apply from this target atomic number on.
- `is_systematics_cap` (default true): whether the estimated fission cross-section is
  limited by the Prokofiev systematics (`prokofiev_pf`), the gap first, then the events
  without products. It only lowers the library's budget, σ_f = min(budget, σ_sys), and
  never raises it.
- `Z_systematics_max` (default 83): the largest target atomic number capped; above it the
  estimate is the whole budget. Raising it to 89 caps Po to Ac with the bridged systematics.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.
- `budget::String` : `"none"`, `"mt18"`, `"gap"`, `"mt5_deficit"` or `"auto"`.
- `kwargs...` : `energy`, `is_mt18_energy_ow`, `Z_min`, `is_systematics_cap`,
  `Z_systematics_max`.

# Output Argument(s)
N/A

# Examples
```jldoctest
julia> nr = Nuclear_Reaction()
julia> nr.set_fission("auto")                          # Viola, cap up to Bi
julia> nr.set_fission("auto"; energy=200.0, Z_systematics_max=89)
```

# Reference(s)
- Prokofiev (2001), NIM A 463, 557.
- Viola, Kwiatkowski & Walker (1985), Phys. Rev. C 31, 1550.
"""
function set_fission(this::Nuclear_Reaction, budget::String="none"; kwargs...)
    budget ∈ FISSION_BUDGETS ||
        error("Unknown fission budget: $(budget). It should be one of $(join(FISSION_BUDGETS, ", ")).")
    for k in keys(kwargs)
        (k ∈ keys(DEFAULT_FISSION) && k != :budget) ||
            error("Unknown fission keyword: $(k). It should be one of energy, " *
                  "is_mt18_energy_ow, Z_min, is_systematics_cap, Z_systematics_max.")
    end
    f = merge(DEFAULT_FISSION, (budget=budget,), NamedTuple(kwargs))
    f = merge(f, (energy = f.energy isa Real ? Float64(f.energy) : String(f.energy),))
    (f.energy == "Viola" || (f.energy isa Float64 && f.energy >= 0.0)) ||
        error("The fission energy should be \"Viola\" or a number of MeV ≥ 0, got $(f.energy).")
    f.Z_min <= f.Z_systematics_max + 1 ||
        error("Z_min ($(f.Z_min)) should not exceed Z_systematics_max + 1 ($(f.Z_systematics_max + 1)).")
    this.fission = f
    this.endf_db = Dict{Type,NuclearReactionENDFDB}()
end

"""
    get_fission(this::Nuclear_Reaction)

Get the fission model.

# Input Argument(s)
- `this::Nuclear_Reaction` : nuclear reaction structure.

# Output Argument(s)
- `fission::NamedTuple` : `(budget, energy, is_mt18_energy_ow, Z_min, is_systematics_cap,
  Z_systematics_max)`.
"""
function get_fission(this::Nuclear_Reaction)
    return this.fission
end
