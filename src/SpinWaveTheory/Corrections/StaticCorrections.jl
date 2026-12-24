# Static, frequency-independent 1/s corrections, each a contraction in the
# vacuum `swt.vacuum`: the mean field of H₄, the tadpole, the corrections to the
# observables, and the energy and ordered moments that they and the zero-point
# fluctuations determine. Conventions are collected in Corrections.jl.

"""
    hartree_fock_correction(swt::SpinWaveTheory; tol=0.01, grid=nothing)

Decouples the four-boson term of the Holstein-Primakoff expansion into a
mean-field correction to the quadratic (LSWT) Hamiltonian, with mean fields
taken in the Gaussian state of `swt`, by default the LSWT ground state. The
correction is one order smaller than the LSWT Hamiltonian. Returns `(; terms2,
δE)`, where `terms2` is a correction to the quadratic Hamiltonian, e.g. for
[`static_self_energy`](@ref), and `δE` is a correction to the energy per site.
[`to_one_step_vacuum`](@ref) builds the vacuum of the corrected Hamiltonian,
together with the [`anisotropy_correction`](@ref).

The LSWT Hamiltonian need not be positive definite. If its frequencies are real,
as for a structure that quantum fluctuations select from a classically
degenerate family (order by disorder), the mean fields are taken in the Gaussian
state of its positive-norm modes, and the corrected Hamiltonian may then be
stable where LSWT is not.

Integration over the Brillouin zone is by adaptive cubature to the relative
tolerance `tol`, or on a uniform `grid` if specified.
"""
function hartree_fock_correction(swt::SpinWaveTheory; tol=0.01, grid=nothing)
    check_corrections_supported(swt)
    grid = static_quadrature(swt, grid; tol)
    terms4 = quartic_monomials(swt)
    (; terms2, δE) = mean_field(terms4, contractions(swt, terms4, grid))
    return (; terms2, δE = δE / nsites(uncontracted_system(swt.sys)))
end

"""
    to_one_step_vacuum(swt::SpinWaveTheory; tol=0.01, grid=nothing)

A copy of `swt` about the vacuum of its quadratic Hamiltonian corrected by one
mean-field step: the Hartree-Fock decoupling of the four-boson term plus the
anisotropy correction. This Gaussian vacuum can be used directly by `dispersion`
and `intensities`, and as a reference state for [`corrected_intensities`](@ref).

Two common use cases: (1) If the harmonic vacuum is energetically unstable (some
Bogoliubov modes have negative energy, but all frequencies are real) then the
one-step vacuum may stabilize spin wave calculations. (2) If linear spin wave
theory has soft modes unprotected by symmetry, e.g. order by disorder or the
up-up-down plateau of the triangular antiferromagnet, then the one-step vacuum
introduces quantum fluctuations that can gap these modes.

The vacuum correction becomes dangerous when a Goldstone mode coexists with
cubic vertices, e.g. in a canted antiferromagnet. There the mode is gapless only
because the mean field and the cubic vertices cancel. A corrected vacuum
includes the mean field but not the cubic vertices, so the cancellation fails.
At a zero mode, the leftover shift opens a gap that grows as its square root,
far larger than the shift itself, and too large for a one-loop correction to
remove.

Integration over the Brillouin zone is by adaptive cubature to the relative
tolerance `tol`, or on a uniform `grid` if specified.

Consider instead [`to_self_consistent_vacuum`](@ref) if linear spin wave theory
is dynamically unstable (poles with complex frequencies).
"""
function to_one_step_vacuum(swt::SpinWaveTheory; tol=0.01, grid=nothing)
    correction = [hartree_fock_correction(swt; tol, grid).terms2; anisotropy_correction(swt).terms2]
    return swt_with_vacuum(swt; correction, info=(; method=:hartree_fock))
end

# Mean-field decoupling of the quartic monomials with contractions `g`. One
# contraction leaves the quadratic form, two the constant. Since ⟨terms2⟩ =
# 2⟨H₄⟩, the constant is subtracted once, which is what makes the mean-field
# form reproduce ⟨H₄⟩ itself.
function mean_field(terms4, g::Contractions)
    terms2 = wick_reduce(terms4, g, nothing, Val{2}())
    δE = -wick_expectation(terms4, g, nothing; nfactors=2)
    # Real only for exact mean fields; see `quadrature_noise`
    @assert abs(imag(δE)) < g.noise * max(abs(δE), 1)
    return (; terms2, δE = real(δE))
end

"""
    GoldstonePin(q)

A constraint for [`to_self_consistent_vacuum`](@ref), passed as
`constraints=(GoldstonePin(q),)`, that keeps the Goldstone mode at wavevector
`q` (RLU) exactly gapless. At each iterate a uniform onsite term
``μ Σ_i b^†_i b_i`` is added, with ``μ`` chosen so that the quadratic
Hamiltonian has a zero mode at `q`, like the Lagrange multiplier of modified
spin-wave theory. The resulting state is not stationary in
[`variational_energy_per_site`](@ref), and since [`corrected_intensities`](@ref)
subtracts every correction of the state as a counterterm, it removes the pin
again. The pinned spectrum itself is that of [`intensities`](@ref).
"""
struct GoldstonePin
    q :: Vec3
end

GoldstonePin(q::AbstractVector) = GoldstonePin(Vec3(q))

# Uniform onsite term c Σ_a b†_a b_a
uniform_shift(c, L) = [BosonMonomial(complex(c), (L+a, a), (zero(Vec3), zero(Vec3))) for a in 1:L]

# Terms that the constraint `pin` adds to the correction `terms2` of the
# harmonic `swt`, and the multiplier that fixes them. A uniform shift moves
# every eigenvalue of the Hamiltonian matrix equally, so one evaluation at `q`
# solves for it exactly. The zero mode is left at `swt.regularization`, like any
# Goldstone mode of LSWT.
function constraint_terms(pin::GoldstonePin, swt, terms2)
    L = nbands(swt)
    H = zeros(ComplexF64, 2L, 2L)
    q_supercell = to_supercell_rlu(swt.sys, pin.q)
    hamiltonian_matrix!(H, swt_with_vacuum(swt; correction=terms2), q_supercell)
    μ = swt.regularization - eigmin(Hermitian(H))
    return (uniform_shift(μ, L), (; μ))
end

"""
    to_self_consistent_vacuum(swt::SpinWaveTheory; grid, guess=swt, relax_spins=false,
                              scf_tol=1e-8, maxiters=200, memory=5)

A copy of `swt` about the vacuum that reproduces its own mean field, i.e.
self-consistent Hartree-Fock-Bogoliubov. It is a fixed point of
[`to_one_step_vacuum`](@ref), and typically a local minimum of
[`variational_energy_per_site`](@ref). This vacuum can be used directly by
`dispersion` and `intensities`, and as a reference state for
[`corrected_intensities`](@ref).

The self-consistent vacuum addresses many of the same needs as
[`to_one_step_vacuum`](@ref) by providing a partial correction to linear spin
wave theory. Additionally, it can sometimes yield meaningful results when the
harmonic vacuum is dynamically unstable, i.e., has poles with complex
frequencies. Like the one-step vacuum, it is unsuited to a Goldstone mode that
coexists with cubic vertices.

The `relax_spins=true` option is available only in `:dipole` mode. It relaxes
the spin directions and the vacuum simultaneously.

Integration over the Brillouin zone requires a uniform `grid`, best chosen with
`auto_loop_grid(swt, Δε)`. For static properties, `Δε` about a tenth of the
bandwidth is often sufficient. If dynamics is the target, `Δε` should be
comparable to the desired energy regulator `η`. Subsequent one-loop calculations
must use `grid = swt.vacuum.grid` for consistency.

The iteration starts from the vacuum of `guess`, which may not be positive
definite. If the spin directions of `guess` differ from `swt`, then
`relax_spins=true` becomes required. Anderson mixing over the last `memory`
iterates accelerates convergence to `scf_tol` within `maxiters` iterations, and
`vacuum.info` reports the outcome. An `InstabilityError` is thrown if the fixed
point is not positive definite.

Consider instead [`to_one_step_vacuum`](@ref) if a first-order correction about
a dynamically stable harmonic vacuum suffices. It needs no iteration and no
fixed `grid`.
"""
function to_self_consistent_vacuum(swt::SpinWaveTheory; grid, guess=swt, relax_spins=false, constraints=(),
                                   scf_tol=1e-8, maxiters=200, memory=5)
    grid isa NTuple{3, Integer} || error("Self-consistency needs grid dimensions `grid = (n1, n2, n3)`.")
    grid = Int.(grid)
    if guess !== swt
        # The correction is written in the local labels of the frames of
        # `guess`, so it can only be carried over together with them.
        (frames, frames′) = (guess.vacuum.frames, swt.vacuum.frames)
        size(frames) == size(frames′) && all(size.(frames) .== size.(frames′)) ||
            error("Guess must have the same sites and mode as `swt`")
        relax_spins || all(frames .≈ frames′) ||
            error("Guess has different spin directions; use `relax_spins=true` to adopt them")
        swt = swt_with_vacuum(swt; frames=relax_spins ? frames : frames′, correction=guess.vacuum.correction)
    end
    opts = (; constraints, scf_tol, maxiters, memory)
    relax_spins || return to_self_consistent_vacuum_aux(swt, grid; opts...)

    # Alternate between the vacuum at fixed frames and the frames at fixed
    # contractions, until the frames stop moving.
    swt.sys.mode == :dipole || error("Relaxing spins requires mode :dipole")
    for iter in 1:maxiters
        sc = to_self_consistent_vacuum_aux(swt, grid; opts...)
        (; correction, info) = sc.vacuum
        frames = relax_frames(sc, grid)
        δ = maximum(norm(R[:, 3] - R′[:, 3]) for (R, R′) in zip(sc.vacuum.frames, frames))
        info′ = (; info..., relax_iter=iter)
        δ < 10scf_tol && return swt_with_vacuum(sc; correction, grid, info=info′)
        # In the continued labels, the correction is a good guess for the next
        # solve
        swt = swt_with_vacuum(sc; frames, correction)
    end
    error("Spin relaxation not converged in $maxiters iterations")
end

# Helper function that iterates the vacuum to self-consistency with the frames
# of `swt` held fixed.
function to_self_consistent_vacuum_aux(swt::SpinWaveTheory, grid::NTuple{3, Int}; constraints, scf_tol, maxiters, memory)
    # The fixed point of g ↦ contractions in the vacuum of H₂ plus the mean
    # field of g. The iteration is accelerated by Anderson mixing over the last
    # `memory` iterates, with real coefficients, so each iterate is an affine
    # combination of correlations of Gaussian states and its mean field stays
    # Hermitian. Where an iterate has no vacuum, a uniform shift s b†b restores
    # one, starting from the most negative eigenvalue on the grid. The shift
    # must vanish at the fixed point.
    check_corrections_supported(swt)
    L = nbands(swt)
    terms4 = quartic_monomials(swt)
    aniso = anisotropy_correction(swt).terms2
    probe = grid_points(grid)
    shifted(terms2, s) = swt_with_vacuum(swt; correction=[terms2; uniform_shift(s, L)])

    # The mean field of `g`, the anisotropy correction, and the terms of each
    # constraint, with their multipliers
    function correction(g)
        terms2 = [mean_field(terms4, g).terms2; aniso]
        info = (;)
        for c in constraints
            (extra, i) = constraint_terms(c, swt, terms2)
            terms2 = [terms2; extra]
            info = Base.merge(info, i)
        end
        return (terms2, info)
    end

    H = zeros(ComplexF64, 2L, 2L)
    function stabilized(terms2)
        s = 0.0
        while true
            try
                return (contractions(shifted(terms2, s), terms4, grid), s)
            catch err
                err isa InstabilityError || rethrow()
                sw = shifted(terms2, s)
                λ = minimum(probe) do q
                    hamiltonian_matrix!(H, sw, q)
                    eigmin(Hermitian(H))
                end
                s += max(-1.1λ, 1e-3)
            end
        end
    end

    (g, _) = stabilized(swt.vacuum.correction)
    (xs, rs) = (Vector{ComplexF64}[], Vector{ComplexF64}[])
    realify(v) = [real(v); imag(v)]
    for iter in 1:maxiters
        (terms2, info) = correction(g)
        (g′, s) = stabilized(terms2)
        r = g′.values - g.values
        if norm(r) < scf_tol
            iszero(s) || throw(InstabilityError("Quantum fluctuations do not stabilize the structure: the \
                                                 self-consistent mean field leaves the quadratic Hamiltonian indefinite."))
            info′ = (; method=:self_consistent, iter, info...)
            return swt_with_vacuum(swt; correction=terms2, grid, info=info′)
        end
        push!(xs, g.values)
        push!(rs, r)
        length(xs) > memory + 1 && (popfirst!(xs); popfirst!(rs))
        x = g.values + r
        if length(xs) > 1
            ΔX = stack(diff(xs))
            ΔR = stack(diff(rs))
            γ = stack(realify, eachcol(ΔR)) \ realify(r)
            x -= (ΔX + ΔR) * γ
        end
        g = Contractions(g, x)
    end
    error("Self-consistent mean field not converged in $maxiters iterations")
end

# The energy of a Gaussian state about a structure,
#
#     F(frames, g) = E_cl + (⟨H₂⟩ + ⟨H₄⟩) / N,
#
# with contractions g, is the functional that self-consistency makes stationary
# in g at fixed frames. Making it stationary in the frames as well, at fixed g,
# completes the variational principle: the joint stationary point is the one
# whose derivatives in any coupling, e.g. the field, are partial derivatives of
# F at fixed state and structure. Relaxing to the stationary point of
# E_cl + ⟨H₂⟩ alone, which is the condition that H₁ cancel one contraction of
# H₃, would be the first-order tadpole of `tadpole_correction` iterated, and
# breaks that by the frame dependence of ⟨H₄⟩, about 1% in the magnetization of
# a canted antiferromagnet at s = 1/2. That dependence is the two-fold
# contraction of a five-boson term, which the truncated expansion has no other
# place for.
#
# Here the frames themselves relax, since a displacement (as in the tadpole
# below) describes a rotation only at first order. Each step rotates every
# frame by a small angle about its own transverse axes, which continues the
# frames smoothly, so that the correction, written in local labels, remains a
# good guess for the next solve.
#
# A rotation of every frame by a symmetry of the Hamiltonian, e.g. about the
# field, leaves F invariant only together with the state. At fixed contractions
# the anomalous ones carry a phase in each local frame, which pins the azimuth,
# so the relaxation cannot drift along the symmetry, and a converged state
# rotated by it is again converged, with the same spectrum.

# F of the comment above at `frames`, with contractions `g` of the labels of
# `frame_labels`
function frame_energy(swt::SpinWaveTheory, frames, g)
    sw = swt_with_vacuum(swt; frames)
    (; terms2, δE) = anisotropy_correction(sw)
    E = wick_expectation(sw.monomials.quadratic, g, nothing) + wick_expectation(terms2, g, nothing) +
        wick_expectation(quartic_monomials(sw), g, nothing; nfactors=2)
    return sw.classical_energy + δE + real(E) / nsites(uncontracted_system(sw.sys))
end

# Every Nambu combination of the slot pairs of H₂ and H₄, as unit monomials. A
# coefficient that vanishes in one frame need not vanish in another, e.g. the
# anomalous terms of a collinear structure, so the labels must not depend on
# which happen to be nonzero.
function frame_labels(swt::SpinWaveTheory)
    L = nbands(swt)
    ret = BosonMonomial{2}[]
    for (; as, ns) in Iterators.flatten((swt.monomials.quadratic, anisotropy_correction(swt).terms2, quartic_monomials(swt)))
        for p in eachindex(as), q in p+1:lastindex(as)
            (i, j) = (mod1(as[p], L), mod1(as[q], L))
            for a in (i, L+i), b in (j, L+j)
                push!(ret, BosonMonomial(1.0+0im, (a, b), (ns[p], ns[q])))
            end
        end
    end
    return ret
end

# The local frames of `swt` rotated by angles θ[2i-1], θ[2i] about the two
# transverse axes of frame i
function rotate_frames(frames, θ)
    return map(eachindex(frames)) do i
        ω = frames[i] * Vec3(θ[2i-1], θ[2i], 0)
        iszero(ω) ? frames[i] : axis_angle_to_matrix(ω / norm(ω), norm(ω)) * frames[i]
    end
end

# Frames at which F is stationary for the contractions of the state of `sc`,
# found by Newton's method from the frames of `sc`, with derivatives by finite
# differences of step `h`. The F of a frozen state is smooth in the frames, and
# its Hessian is computed once. The pseudo-inverse only guards against a
# direction in which F is flat.
function relax_frames(sc::SpinWaveTheory, grid; h=1e-4, maxiters=20, tol=1e-12)
    g = contractions(sc, frame_labels(sc), grid)
    (; frames) = sc.vacuum
    n = 2length(frames)
    e(k) = h * (1:n .== k)
    F(θ) = frame_energy(sc, rotate_frames(frames, θ), g)
    ∇F(θ) = [(F(θ + e(k)) - F(θ - e(k))) / 2h for k in 1:n]
    ∇²F = Symmetric([(F(e(k) + e(l)) - F(e(k) - e(l)) - F(e(l) - e(k)) + F(-e(k) - e(l))) / 4h^2 for k in 1:n, l in 1:n])
    H⁺ = pinv(∇²F; rtol=1e-6)
    θ = zeros(n)
    for _ in 1:maxiters
        r = ∇F(θ)
        norm(r) < tol && break
        θ -= H⁺ * r
    end
    return rotate_frames(frames, θ)
end

# Tadpole correction. The shift of the structure by zero-point fluctuations is
# realized as a uniform displacement of the bosons, b_{i,𝐫} → b_{i,𝐫} + v_i,
# rather than as a rotation of the dipoles. The two agree at first order, since
# ⟨S⁺_i⟩ = σ_i v_i tilts the moment, but only the displacement keeps every
# calculation at the classical minimum: away from it H₁ no longer vanishes and
# H₂ is not positive definite near 𝐪 = 0, so `bogoliubov!` fails there.
#
# Substituting b → b + v produces a term linear in the bosons from H₂, and
# contracting two of the three legs of H₃ produces another (the tadpole itself).
# Requiring the total to vanish fixes v, of order s^(-1/2). The accompanying
# correction to H₂ is H₃ with one leg replaced by v, smaller than H₂ by 1/s.

"""
    tadpole_correction(swt::SpinWaveTheory; tol=0.01, grid=nothing)

Computes the shift of the ordered magnetic structure caused by zero-point
fluctuations, which appears at one-loop order. An example is the change in
canting angle of an antiferromagnet in an applied field. Returns `(; terms2, δE,
v)`, where `terms2` is a correction to the quadratic Hamiltonian, e.g. for
[`static_self_energy`](@ref), `δE` is a correction to the energy per site, and
`v` is the boson displacement that realizes the shift, which
[`observable_corrections`](@ref) and [`corrected_magnetic_moments`](@ref) need.
The latter reads the shifted structure off `v`, together with the zero-point
depletion, and converts to ``μ = -g 𝐒``.

The displaced structure is the one that minimizes the energy reported by
[`corrected_energy_per_site`](@ref), i.e. the classical energy together with the
zero-point energy of the magnons, and `δE` is the resulting gain. The correction
is of the same size as the mean-field correction of
[`hartree_fock_correction`](@ref), so for a noncollinear structure the two
should be applied together. Restoring an exact Goldstone mode requires, in
addition, the self-energy generated by the cubic vertex, which enters at the
same order. For the structure relaxed self-consistently, see
[`to_self_consistent_vacuum`](@ref) with `relax_spins=true`.

Integration over the Brillouin zone is by adaptive cubature to the relative
tolerance `tol`, or on a uniform `grid` if specified.
"""
function tadpole_correction(swt::SpinWaveTheory; tol=0.01, grid=nothing)
    check_corrections_supported(swt)
    grid = static_quadrature(swt, grid; tol)
    terms3 = cubic_monomials(swt)
    (; terms2, δE, w) = tadpole(swt, terms3, contractions(swt, terms3, grid))
    return (; terms2, δE = δE / nsites(uncontracted_system(swt.sys)), v = w[1:nbands(swt)])
end

# The tadpole about the vacuum with contractions `g`: the Nambu-packed
# displacement `w`, the correction `terms2` it makes to the quadratic
# Hamiltonian, and the energy gain `δE` of the magnetic cell.
function tadpole(swt::SpinWaveTheory, terms3, g::Contractions)
    L = nbands(swt)
    (; noise) = g

    # The linear term at the classical minimum: one contraction of H₃, the
    # tadpole itself, plus the sub-leading one-boson words. These are
    # proportional to the classical energy gradient, so like the contractions
    # they vanish at a classical minimum but not once tadpole relaxation has
    # moved the structure off one. In mode :dipole those of an onsite
    # anisotropy vanish identically, because `rcs_factors` leaves the classical
    # energy exact. See `hamiltonian_monomials`.
    ℓ = nambu_vector([wick_reduce(terms3, g, nothing, Val{1}()); lswt_correction_monomials(swt, Val{1}())], L, noise)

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
    @assert norm(w[L+1:2L] - conj(w[1:L])) < noise * max(norm(w), 1)

    # Correction to H₂, from each cubic monomial with one leg displaced
    terms2 = wick_reduce(terms3, nothing, w, Val{2}())

    # Half the linear response, the usual energy gain of a displaced harmonic
    # system, since at the stationary point w† H₀ w = -Σ_a ℓ[a] w[a].
    δE = sum(ℓ .* w) / 2
    @assert abs(imag(δE)) < noise * max(abs(δE), 1)

    return (; terms2, δE = real(δE), w)
end

"""
    observable_corrections(swt::SpinWaveTheory; v=nothing, tol=0.01, grid=nothing)

One-loop correction to the amplitude for a magnon to be created by each
observable. Two effects contribute at this order: the cubic term of the
Holstein-Primakoff expansion of the transverse spin components, and the tilt of
the ordered structure by zero-point fluctuations. The latter requires the boson
displacement `v` of [`tadpole_correction`](@ref), and is omitted if `v` is
`nothing`. Returns the coefficients `δc[a, μ]` of the one-boson operators,
labeled as in [`accum_observable_corrections!`](@ref), which is what applies
them.

Integration over the Brillouin zone is by adaptive cubature to the relative
tolerance `tol`, or on a uniform `grid` if specified.
"""
function observable_corrections(swt::SpinWaveTheory; v=nothing, tol=0.01, grid=nothing)
    check_corrections_supported(swt)
    grid = static_quadrature(swt, grid; tol)
    w = isnothing(v) ? nothing : [v; conj(v)]
    g = contractions(swt, all_observable_monomials(swt, Val{3}()), grid)
    return observable_corrections(swt, w, g)
end

# The same with contractions `g` and the Nambu-packed displacement `w`. One
# contraction of the cubic word, and the tilt as one displaced leg of the
# longitudinal word. Every contracted pair acts on the same site as the
# surviving operator, so only onsite correlations are needed and no wavevector
# dependence survives.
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

If `swt` is constructed to have another vacuum, the quadratic part is evaluated
in that vacuum, less its correction as a counterterm, which is ``⟨H_2⟩`` in that
vacuum. Since the harmonic vacuum minimizes ``⟨H_2⟩``, the result differs from
the harmonic one only at second order in the correction.

Not included are the energy shifts of the tadpole and of the mean field of the
four-boson term, which appear at higher order in perturbation theory.

Integration over the Brillouin zone is by adaptive cubature to the relative
tolerance `tol`, or on a uniform `grid` if specified.
"""
function corrected_energy_per_site(swt::SpinWaveTheory; tol=0.01, grid=nothing)
    check_corrections_supported(swt)
    grid = static_quadrature(swt, grid; tol)
    # ⟨H₂⟩ in the vacuum of `swt` is the zero-point energy of its quadratic
    # Hamiltonian, which includes the vacuum's correction, less ⟨correction⟩ as
    # a counterterm. Being stationary about the harmonic vacuum, it differs from
    # the harmonic result only at second order in the correction.
    (; correction) = swt.vacuum
    δE = isempty(correction) ? 0.0 : real(wick_expectation(correction, contractions(swt, correction, grid), nothing))
    # The anisotropy constant vanishes in :SUN mode, where an onsite coupling
    # enters the boson Hamiltonian exactly and there is nothing to add.
    return swt.classical_energy + zero_point_energy(swt, grid) + anisotropy_correction(swt).δE -
           δE / nsites(uncontracted_system(swt.sys))
end

"""
    variational_energy_per_site(swt::SpinWaveTheory; tol=0.01, grid=nothing)

Expectation value of the Hamiltonian per site, through its four-boson term, in
the Gaussian state of `swt`. It is the result of
[`corrected_energy_per_site`](@ref) plus ``⟨H_4⟩`` and the expectation of the
anisotropy correction to the quadratic Hamiltonian. It is typically used with
[`to_self_consistent_vacuum`](@ref), whose vacuum makes it stationary.

Integration over the Brillouin zone is by adaptive cubature to the relative
tolerance `tol`, or on a uniform `grid` if specified. A self-consistent
vacuum requires `grid = swt.vacuum.grid`.
"""
function variational_energy_per_site(swt::SpinWaveTheory; tol=0.01, grid=nothing)
    terms4 = quartic_monomials(swt)
    aniso = anisotropy_correction(swt).terms2
    # ⟨H₄⟩ is minus the constant of its mean field. The anisotropy correction
    # to H₂ enters at the same order, and with it the energy is stationary in
    # the self-consistent vacuum, whose mean field includes it.
    g = contractions(swt, Iterators.flatten((terms4, aniso)), static_quadrature(swt, grid; tol))
    E = -mean_field(terms4, g).δE + real(wick_expectation(aniso, g, nothing))
    return corrected_energy_per_site(swt; tol, grid) + E / nsites(uncontracted_system(swt.sys))
end

# Zero-point energy per site of the vacuum, averaged over the magnetic Brillouin
# zone, less the normal-ordering constant: the zone average of the trace of the
# (1,1)-block of its quadratic Hamiltonian. This trace is q-dependent wherever a
# bond joins a site to its own periodic image, e.g. a ferromagnet, so it cannot
# be taken at q = 0.
function zero_point_energy(swt::SpinWaveTheory, grid)
    # Normalize per physical site
    Nsites = nsites(uncontracted_system(swt.sys))
    L = nbands(swt)
    H = zeros(ComplexF64, 2L, 2L)
    ws = BogoliubovWorkspace(L)
    E₀ = spectral_scale(swt)
    return E₀ * bz_average(grid) do q_supercell
        hamiltonian_matrix!(H, swt, q_supercell)
        trA = real(tr(view(H, 1:L, 1:L)))
        ωs = bogoliubov!(ws, H)
        return (sum(view(ωs, 1:L)) - trA) / (2Nsites * E₀)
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
    grid = static_quadrature(swt, grid; tol)
    L = nbands(swt)
    nf = nflavors(swt)
    # Bosons are laid out as (flavor, atom) with flavor fastest, so each site
    # owns a contiguous run of `nf` flavors.
    o = zero(Vec3)
    ns = [BosonMonomial(1.0+0im, (L+a, a), (o, o)) for a in 1:L]
    g = contractions(swt, ns, grid)
    return [real(wick_expectation(ns[(i-1)*nf .+ (1:nf)], g, nothing)) for i in 1:div(L, nf)]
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
    quad = static_quadrature(swt, grid; tol)
    (; sys) = swt
    L = nbands(swt)
    Na = nsites(sys)

    # The tilt needs the cubic vertex, unavailable with Ewald interactions;
    # without it the depletion below is still the whole correction for any
    # structure the tilt would not move.
    v = isnothing(sys.ewald) ? tadpole_correction(swt; tol, grid).v : zeros(ComplexF64, L)
    w = [v; conj(v)]

    # ⟨𝐒⟩ to O(1/s): the classical dipole, its tilt by one displaced leg, and
    # its depletion by one contraction. Every word acts on a single site, so
    # there is no wavevector dependence to keep.
    g = contractions(swt, (t for α in 1:3, i in 1:Na for t in spin_monomials(swt, α, i, Val{2}())), quad)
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

"""
    static_self_energy(swt::SpinWaveTheory, qpts, terms2)

Band-resolved energy shift caused by a correction `terms2` to the quadratic
Hamiltonian, evaluated in the quasi-particles of the Gaussian state of `swt` and
including its counterterm, as returned by [`hartree_fock_correction`](@ref) or
[`tadpole_correction`](@ref). Corrections from multiple sources should be
concatenated. The result has the same shape as [`dispersion`](@ref), to which it
is to be added.

Whereas the `dispersion` of [`to_one_step_vacuum`](@ref) rediagonalizes the
corrected Hamiltonian, this function evaluates the correction to first order
only. The two differ at second order. Only the first-order shift combines
consistently with [`cubic_self_energy`](@ref), which is likewise a first-order
energy shift, and with cubic vertices only it keeps a Goldstone mode gapless;
see [`to_one_step_vacuum`](@ref). The cancellation is exact when `terms2` and
[`cubic_self_energy`](@ref) use the same integration `grid`.
"""
function static_self_energy(swt::SpinWaveTheory, qpts, terms2)
    L = nbands(swt)
    qpts = convert(AbstractQPoints, qpts)
    H = zeros(ComplexF64, 2L, 2L)
    ws = BogoliubovWorkspace(L)
    table = static_table(swt, terms2)
    ret = stack(qpts.qs) do q
        q_supercell = to_supercell_rlu(swt.sys, q)
        excitations_supercell!(ws, H, swt, q_supercell)
        # Writing the quadratic form as (1/2) y† Σ y in the quasi-particle
        # basis, the coefficient of α†_n α_n is the n-th diagonal element.
        real.(diag(static_self_energy_matrix(table, q_supercell, ws.T)))[1:L]
    end
    return reshape(ret, L, size(qpts.qs)...)
end

"""
    dressed_poles_static(swt::SpinWaveTheory, qpts; tol=0.01, grid=nothing)

Magnon energies at strict one-loop order, for a structure without cubic
vertices, e.g. collinear order in `:dipole` mode. When it applies, this function
is equivalent to the ``η → 0`` limit of [`dressed_poles_on_shell`](@ref), but
can be much faster. Returns `(; disp, widths)` with widths that are identically
zero.

Bands do not mix, except within exactly degenerate subspaces, where the shifts
are the eigenvalues of the self-energy, as degenerate perturbation theory
requires. Near an accidental crossing of bands that couple, the result is
unreliable. For an improved result, consider `dispersion` of
[`to_one_step_vacuum`](@ref), which rediagonalizes the corrected Hamiltonian.

Integration over the Brillouin zone is by adaptive cubature to the relative
tolerance `tol`, or on a uniform `grid` if specified. In a fit, a fixed `grid`
keeps the result smooth in the model parameters, whereas adaptive cubature can
jump at the scale of `tol` as its subdivision of the zone changes.
"""
function dressed_poles_static(swt::SpinWaveTheory, qpts; tol=0.01, grid=nothing)
    check_corrections_supported(swt)
    cubic_vertex_vanishes(swt, cubic_monomials(swt)) ||
        error("Cubic vertices are present; use `dressed_poles_on_shell` instead")
    qpts = convert(AbstractQPoints, qpts)
    L = nbands(swt)
    terms2 = [hartree_fock_correction(swt; tol, grid).terms2; anisotropy_correction(swt).terms2]
    table = static_table(swt, terms2)
    ws = BogoliubovWorkspace(L)
    H = zeros(ComplexF64, 2L, 2L)
    disp = stack(qpts.qs) do q
        k = to_supercell_rlu(swt.sys, q)
        ε = excitations_supercell!(ws, H, swt, k)
        M = Diagonal(abs.(ε)) + static_self_energy_matrix(table, k, ws.T)
        U = degenerate_rotation(ε, M)
        real(diag(U' * M * U))[1:L]
    end
    shape = (L, size(qpts.qs)...)
    return (; disp=reshape(disp, shape), widths=zeros(shape))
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
