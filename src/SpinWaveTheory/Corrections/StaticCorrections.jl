# Static, frequency-independent 1/s corrections, each a contraction in the
# vacuum `swt.vacuum`: those of the Hamiltonian and of the observables, which
# `StaticExpansion` collects, and the energy and ordered moments that they and
# the zero-point fluctuations determine. Conventions are collected in
# Corrections.jl, and the modified vacuums built from the mean field are in
# ModifiedVacuum.jl.

# The static part of the one-loop expansion about the vacuum of `swt`. Each term
# is one contraction or one displacement of a word, by the order rule of
# Vacuum.jl:
#
#   g       the contractions of the vacuum
#   terms3  H₃, empty if the cubic vertex is negligible, e.g. for collinear
#           order in mode :dipole, so that everything it generates is exactly
#           zero
#   terms4  H₄
#   w       the Nambu-packed displacement of the tadpole
#   terms2  the static correction to H₂: the mean field of H₄ and the
#           sub-leading words, as in `mean_field_correction`, and H₃ with one
#           leg displaced
#   E4      ⟨H₄⟩ per site
#   δc      the corrections to the amplitude of each observable to create one
#           magnon, as the coefficients of its one-boson words, which
#           `accum_observable_vectors!` takes with a trailing axis of one part
#   δpair   the corrections to its pair words; see
#           `observable_pair_corrections`
#
# Integration over the Brillouin zone is by adaptive cubature to the relative
# tolerance `tol`, or on a uniform `grid` if specified.
struct StaticExpansion
    g      :: Contractions
    terms3 :: Vector{BosonMonomial{3}}
    terms4 :: Vector{BosonMonomial{4}}
    w      :: Vector{ComplexF64}
    terms2 :: Vector{BosonMonomial{2}}
    E4     :: Float64
    δc     :: Matrix{ComplexF64}
    δpair  :: Matrix{Vector{BosonMonomial{2}}}
end

function StaticExpansion(swt::SpinWaveTheory; tol=0.01, grid=nothing)
    check_corrections_supported(swt)
    g = contractions(swt, static_quadrature(swt, grid; tol))
    L = nbands(swt)
    terms3 = cubic_monomials(swt)
    cubic_vertex_vanishes(swt, terms3) && (terms3 = BosonMonomial{3}[])
    terms4 = quartic_monomials(swt)

    # The tadpole. The shift of the structure by zero-point fluctuations is
    # realized as a uniform displacement of the bosons, b_{i,𝐫} → b_{i,𝐫} + v_i,
    # rather than as a rotation of the dipoles. The two agree at first order,
    # since ⟨S⁺_i⟩ = σ_i v_i tilts the moment, but only the displacement keeps
    # every calculation at the classical minimum: away from it H₁ no longer
    # vanishes and H₂ is not positive definite near 𝐪 = 0, so `bogoliubov!`
    # fails there.
    #
    # The linear term ℓ is one contraction of H₃, the tadpole itself, plus the
    # sub-leading one-boson words. These are proportional to the classical
    # energy gradient, so they vanish at a classical minimum but not about the
    # relaxed frames of a self-consistent vacuum. In mode :dipole those of an
    # onsite anisotropy vanish identically, because `rcs_factors` leaves the
    # classical energy exact. See `hamiltonian_monomials`.
    ℓ = nambu_vector([wick_reduce(terms3, g, nothing, Val{1}()); lswt_correction_monomials(swt, Val{1}())], L, g.noise)

    # Packing v into the Nambu vector w, with w[i] = v_i and w[L+i] = conj(v_i),
    # the displacement of H₂ = Σ_𝐪 (1/2) x†_𝐪 H_𝐪 x_𝐪, that of LSWT rather
    # than of the vacuum, contributes
    #
    #     (√N/2) (w† H₀ x₀ + x₀† H₀ w) = √N Σ_a (H₀ w)[ā] x₀[a],
    #
    # where the two halves coincide by the para-symmetry H₀[ā,b̄] =
    # conj(H₀[a,b]). Since Σ_𝐫 O_a(𝐫) = √N x₀[a], cancellation of the total
    # linear term requires (H₀ w)[ā] = -ℓ[a] for every a.
    #
    # H₀ is singular whenever the structure has a continuous degeneracy: a
    # Goldstone mode is a direction along which the structure may be rotated
    # freely, and by symmetry ℓ has no component along it. The pseudo-inverse
    # selects the minimum-norm solution, which is the one that leaves that
    # freedom unused. Its cutoff must also discard `swt.regularization`, which
    # would otherwise turn the Goldstone direction into a huge displacement.
    H = zeros(ComplexF64, 2L, 2L)
    hamiltonian_matrix!(H, swt_with_vacuum(swt), zero(Vec3))
    w = -pinv(H; rtol=1e-6) * [ℓ[nambu_conj(a, L)] for a in 1:2L]
    @assert norm(w[L+1:2L] - conj(w[1:L])) < g.noise * max(norm(w), 1)

    terms2 = [mean_field_correction(swt, terms4, g); wick_reduce(terms3, nothing, w, Val{2}())]
    # Real only for exact contractions; see `quadrature_noise`
    E4 = wick_expectation(terms4, g, nothing; nfactors=2)
    @assert abs(imag(E4)) < g.noise * max(abs(E4), 1)
    E4 = real(E4) / nsites(uncontracted_system(swt.sys))
    return StaticExpansion(g, terms3, terms4, w, terms2, E4, observable_corrections(swt, w, g), observable_pair_corrections(swt, g))
end

# The one-loop correction to the amplitude for a magnon to be created by each
# observable, in contractions `g` and Nambu-packed displacement `w`. Two effects
# contribute at this order: one contraction of the cubic word, and the tilt of
# the ordered structure, as one displaced leg of the longitudinal word. Every
# contracted pair acts on the same site as the surviving operator, so no
# wavevector dependence survives.
function observable_corrections(swt::SpinWaveTheory, w, g::Contractions)
    L = nbands(swt)
    δc = zeros(ComplexF64, 2L, num_observables(swt.measure))
    for μ in axes(δc, 2)
        δc[:, μ] = nambu_vector([wick_reduce(observable_monomials(swt, μ, Val{3}()), g, w, Val{1}());
                                 wick_reduce(observable_monomials(swt, μ, Val{2}()), g, w, Val{1}())], L, g.noise)
    end
    return δc
end

"""
    corrected_energy_per_site(swt::SpinWaveTheory; tol=0.01, grid=nothing)

Energy per site of the magnetic structure, including the leading quantum
correction.

About the harmonic vacuum, the correction is the zero-point energy of the
magnons, ``(1/2) Σ_n ∫d³q ω(𝐪, n)`` over the first magnetic Brillouin zone,
less the constant that the Holstein-Primakoff normal ordering leaves behind,
together with the constant that an onsite coupling generates as a quantum
operator. The last of these vanishes identically in `:dipole` mode, where the
renormalized Stevens coefficients already make the classical energy exact.

If `swt` is constructed to have another vacuum, the correction is ``⟨H_2⟩`` in
that vacuum. Since the harmonic vacuum minimizes ``⟨H_2⟩``, the result differs
from the harmonic one only at second order in the correction.

Not included are the energy shifts of the tadpole and of the mean field of the
four-boson term, which appear at higher order in perturbation theory.

Integration over the Brillouin zone is by adaptive cubature to the relative
tolerance `tol`, or on a uniform `grid` if specified.
"""
function corrected_energy_per_site(swt::SpinWaveTheory; tol=0.01, grid=nothing)
    check_corrections_supported(swt)
    # The sub-leading constant is the correction that an onsite coupling makes
    # to the classical energy as a quantum operator; see
    # `lswt_correction_monomials`.
    E0 = sum(t -> t.c, lswt_correction_monomials(swt, Val{0}()); init=0.0im)
    Nsites = nsites(uncontracted_system(swt.sys))
    return swt.classical_energy + quadratic_energy(swt, static_quadrature(swt, grid; tol)) + real(E0) / Nsites
end

"""
    variational_energy_per_site(swt::SpinWaveTheory; tol=0.01, grid=nothing)

Expectation value of the Hamiltonian per site, through its four-boson term, in
the Gaussian state of `swt`. It is the result of
[`corrected_energy_per_site`](@ref) plus ``⟨H_4⟩`` and the expectation of the
sub-leading two-boson words of an onsite anisotropy. It is typically used with
[`to_self_consistent_vacuum`](@ref), whose vacuum makes it stationary.

Integration over the Brillouin zone is by adaptive cubature to the relative
tolerance `tol`, or on a uniform `grid` if specified. A self-consistent
vacuum requires `grid = swt.vacuum.grid`.
"""
function variational_energy_per_site(swt::SpinWaveTheory; tol=0.01, grid=nothing)
    check_corrections_supported(swt)
    g = contractions(swt, static_quadrature(swt, grid; tol))
    return first(variational_energy(swt.sys, swt.vacuum.frames, g))
end

# ⟨H₂⟩ per site in the vacuum of `swt`, for the bare quadratic Hamiltonian of
# LSWT, averaged over the magnetic Brillouin zone. With correlations ⟨x x†⟩ =
# UU† from `vacuum_modes!`, it is the zone average of (tr(H UU†) - tr A)/2, with
# A the (1,1)-block of H. About the harmonic vacuum the first trace is the sum of
# the magnon energies, so that this is the zero-point energy less the
# normal-ordering constant. The trace of A is q-dependent wherever a bond joins
# a site to its own periodic image, e.g. a ferromagnet, so it cannot be taken at
# q = 0. Unlike the zero-point energy, this holds for an indefinite vacuum too.
function quadratic_energy(swt::SpinWaveTheory, grid)
    # Normalize per physical site
    Nsites = nsites(uncontracted_system(swt.sys))
    L = nbands(swt)
    (H, Hb) = (zeros(ComplexF64, 2L, 2L), zeros(ComplexF64, 2L, 2L))
    ws = BogoliubovWorkspace(L)
    E₀ = spectral_scale(swt)
    return E₀ * bz_average(grid) do q_supercell
        U = vacuum_modes!(ws, H, swt, q_supercell)
        Hb .= 0
        accum_table!(Hb, swt.bare_table, q_supercell)
        isnothing(swt.ewald) || accum_ewald!(Hb, swt.ewald, q_supercell)
        trA = real(tr(view(Hb, 1:L, 1:L)))
        return (real(dot(U, Hb * U)) - trA) / (2Nsites * E₀)
    end
end

"""
    boson_density(swt::SpinWaveTheory; tol=0.01, grid=nothing)

Zero-point density of Holstein-Primakoff bosons, ``n_i = Σ_α ⟨b^†_{iα}
b_{iα}⟩``, summed over the flavors ``α`` carried by each site of the magnetic
cell. This is the small parameter that controls the loop expansion: every
correction is a power of ``n``, so ``n ≪ 1`` is the statement that the expansion
is converging, and ``n`` of order one means it is not.

Use this as the health check for a spin-wave calculation. In `:dipole` mode
there is one boson per site, and ``n_i`` is also the shortening of the classical
dipole: ``⟨S^z_i⟩ = s - n_i``. In `:SUN` mode there are ``N-1`` bosons per site
and the two readings part company, because the depletion of a general
``N``-level state is not a reduction of a dipole length; ``n`` remains the
controlled parameter, and is well defined even where the ordered state carries
no dipole at all, as for a quadrupolar state. Use
[`corrected_magnetic_moments`](@ref) for the ordered moment itself, which is
available in either mode.

Integration over the Brillouin zone is by adaptive cubature to the relative
tolerance `tol`, or on a uniform `grid` if specified.
"""
function boson_density(swt::SpinWaveTheory; tol=0.01, grid=nothing)
    L = nbands(swt)
    nf = nflavors(swt)
    H = zeros(ComplexF64, 2L, 2L)
    ws = BogoliubovWorkspace(L)
    # Bosons are laid out as (flavor, atom) with flavor fastest, so each site
    # owns a contiguous run of `nf` flavors. With ⟨x x†⟩ = UU†, the density of
    # boson a is ⟨b†_a b_a⟩ = (UU†)[L+a, L+a].
    return bz_average(static_quadrature(swt, grid; tol)) do q_supercell
        U = vacuum_modes!(ws, H, swt, q_supercell)
        [sum(abs2, view(U, L .+ (i-1)*nf .+ (1:nf), :)) for i in 1:div(L, nf)]
    end
end

"""
    corrected_magnetic_moments(swt::SpinWaveTheory; tol=0.01, grid=nothing)

Magnetic moments ``μ = -g 𝐒`` in units of the Bohr magneton, corrected at
one-loop order, for each site of the magnetic cell. Compare to the classical
[`magnetic_moments`](@ref), which this reduces to when the correction is
switched off.

Zero-point fluctuations act on the ordered structure in two independent ways at
this order, and both are applied here: the moment is depleted by the bosons of
[`boson_density`](@ref), and the structure is tilted by the zero-point pressure
of the tadpole, whose canonical example is the change in canting angle of an
antiferromagnet in an applied field. Summing these moments over the magnetic
cell gives the uniform magnetization, so a sweep over [`set_field!`](@ref)
yields a corrected ``M`` vs. ``H`` curve. Because an anisotropic ``g`` need not
commute with the tilt, ``μ`` and ``𝐒`` are corrected by different amounts; use
`boson_density` for a statement about the boson count itself.

Both effects are read off the same expansion of ``𝐒`` in the local frame, the
tilt from its one-boson word and the depletion from its two-boson word, and the
two are summed. The result is thermodynamically consistent in either mode, ``Σ_i
μ_i = -∂E/∂𝐁`` against the corrected energy of
[`corrected_energy_per_site`](@ref).

The tilt vanishes for a collinear structure in `:dipole` mode, and requires the
cubic vertex, which is available for a narrower class of models than the
depletion is. Where it is unavailable the moments are returned depleted but
untilted, which is still correct at this order for any structure the tilt would
not move.

Integration over the Brillouin zone is by adaptive cubature to the relative
tolerance `tol`, or on a uniform `grid` if specified.
"""
function corrected_magnetic_moments(swt::SpinWaveTheory; tol=0.01, grid=nothing)
    # The moments would be needed per bare atom (not per entangled site)
    is_entangled(swt.sys) && error("Corrected magnetic moments unsupported for entangled systems")
    (; sys) = swt
    Na = nsites(sys)

    # The tilt needs the cubic vertex, unavailable with Ewald interactions;
    # without it the depletion below is still the whole correction for any
    # structure the tilt would not move.
    if isnothing(sys.ewald)
        (; g, w) = StaticExpansion(swt; tol, grid)
    else
        (g, w) = (contractions(swt, static_quadrature(swt, grid; tol)), zeros(ComplexF64, 2nbands(swt)))
    end

    # ⟨𝐒⟩ to O(1/s): the classical dipole, its tilt by one displaced leg, and
    # its depletion by one contraction. Every word acts on a single site, so
    # there is no wavevector dependence to keep.
    # Shaped like `magnetic_moments`, i.e. indexed by `Site`. Each component is
    # real, the spin operators being Hermitian.
    μs = map(1:Na) do i
        S = Vec3(ntuple(3) do α
            sum(K -> real(wick_expectation(spin_monomials(swt, α, i, K), g, w)), (Val{0}(), Val{1}(), Val{2}()))
        end)
        return -sys.gs[i] * S
    end
    return reshape(μs, size(sys.dipoles))
end

# The static correction `terms2` together with the counterterm of the vacuum,
# which subtracts its correction, compiled for evaluation at many wavevectors
static_table(swt::SpinWaveTheory, terms2) =
    QuadraticTable([terms2; [BosonMonomial(-c, as, ns) for (; c, as, ns) in swt.vacuum.correction]], nbands(swt))

# Nambu matrix of the compiled static correction `table` in the quasi-particle
# basis `T` of the vacuum at `q_supercell`
function static_self_energy_matrix(table::QuadraticTable, q_supercell, T)
    δH = zeros(ComplexF64, size(T))
    accum_table!(δH, table, q_supercell)
    return T' * δH * T
end
