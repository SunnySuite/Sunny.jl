# Modified vacuums: Gaussian states about which the bosons are expanded in place
# of the harmonic vacuum of LSWT. The one-step vacuum corrects the quadratic
# Hamiltonian by one mean-field step, and the self-consistent vacuum is the
# stationary point of the variational energy in the state and the structure
# together. Each is a `SpinWaveTheory` built by `swt_with_vacuum`.

"""
    to_hf_vacuum(swt::SpinWaveTheory; tol=0.01, grid=nothing)

A modified `swt` where the vacuum of its quadratic Hamiltonian is corrected by
one mean-field step: the Hartree-Fock decoupling of the four-boson term plus the
anisotropy correction. This Gaussian vacuum can be used directly by `dispersion`
and `intensities`, and as a reference state for [`corrected_intensities`](@ref).

Two common use cases: (1) If the harmonic vacuum is energetically unstable (some
Bogoliubov modes have negative energy, but all frequencies are real) then the
one-step vacuum may stabilize spin wave calculations. (2) If linear spin wave
theory has soft modes unprotected by symmetry, e.g. order by disorder or the
up-up-down plateau of the triangular antiferromagnet, then the one-step vacuum
introduces quantum fluctuations that can gap these modes.

Cubic vertices, present e.g. for noncollinear order, contribute at the same
order as the mean field. The `dispersion` of a modified vacuum then includes
only part of the correction, whereas [`corrected_intensities`](@ref) includes
the cubic vertices about any vacuum. This is most serious when cubic vertices
coexist with a Goldstone mode, e.g. in a canted antiferromagnet or a spiral. The
mode is gapless only by a cancellation between the mean field and the cubic
vertices, so a modified vacuum gaps it. For such structures, prefer the harmonic
vacuum, unless a modified vacuum is needed for stability.

Integration over the Brillouin zone is by adaptive cubature to the relative
tolerance `tol`, or on a uniform `grid` if specified.

If linear spin wave theory has complex frequencies, there is no harmonic vacuum
to correct. Consider instead [`to_sc_hf_vacuum`](@ref).
"""
function to_hf_vacuum(swt::SpinWaveTheory; tol=0.01, grid=nothing)
    check_corrections_supported(swt)
    g = contractions(swt; tol, grid)
    return swt_with_vacuum(swt; correction=mean_field_correction(swt, quartic_monomials(swt), g), info=(; method=:hartree_fock))
end

# The static correction to H₂ in the vacuum with contractions `g`: the mean
# field of H₄ = `terms4`, i.e. its decoupling by one contraction, together with
# the sub-leading two-boson words, which enter at the same order. The one-step
# vacuum is that of H₂ plus this correction, and the self-consistent vacuum is
# its fixed point.
mean_field_correction(swt::SpinWaveTheory, terms4, g::Contractions) =
    [wick_reduce(terms4, g, nothing, Val{2}()); lswt_correction_monomials(swt, Val{2}())]

"""
    to_sc_hf_vacuum(swt::SpinWaveTheory; dE=nothing, grid=nothing, guess=swt,
                    scf_tol=1e-8, maxiters=200, memory=5)

A modified `swt` where the vacuum and the spin directions are solved according
to self-consistent Hartree-Fock-Bogoliubov theory. This produces a stationary
point of [`sc_hf_energy_per_site`](@ref). The vacuum can be used directly by
`dispersion` and `intensities`, and as a reference state for
[`corrected_intensities`](@ref).

Compared to [`to_hf_vacuum`](@ref), there are two main benefits. First,
self-consistency can stabilize structures for which linear spin wave theory has
no vacuum at all, as signaled by complex frequencies. Second, the vacuum is
derived from the single energy functional [`sc_hf_energy_per_site`](@ref), with
lower values preferred.

The caveats of the one-step vacuum about cubic vertices apply here too. In
particular, a Goldstone mode that coexists with cubic vertices acquires a
spurious gap. Gapped phases, e.g. of an anisotropic magnet in a field, are not
affected in this way. Self-consistency also brings more moving parts. The
iterations may fail to converge, or may converge to an unintended structure.

Integration over the Brillouin zone is by summation over a uniform grid, which
subsequent calculations must share by passing `grid = swt.vacuum.grid`. Either
pass explicit dimensions `grid = (n1, n2, n3)`, or an energy resolution `dE`,
the typical change of two-magnon energies between neighboring grid points. The
latter selects [`auto_loop_grid`](@ref) applied to a self-consistent spectrum,
as calculated from a preliminary self-consistent solve on a coarse grid. For
later one-loop calculations, such as [`corrected_intensities`](@ref) with
regulator `η`, a reasonable choice is `dE = η`. If only static properties are
needed, a tenth of the magnon bandwidth is a reasonable starting point.

The iteration starts from the vacuum and spin directions of `guess`, e.g. a
previous result `sc` at a nearby field, which need not be stable. In such a
sweep, `grid = sc.vacuum.grid` keeps every result on one grid. Anderson mixing
is applied over the last `memory` iterates. Iterations stop upon convergence to
`scf_tol`, up to `maxiters` iterations. An `InstabilityError` is thrown if
quantum fluctuations do not stabilize the structure.
"""
function to_sc_hf_vacuum(swt::SpinWaveTheory; dE=nothing, grid=nothing, guess=swt, scf_tol=1e-8, maxiters=200,
                         memory=5)
    guess.sys.mode == swt.sys.mode && nbands(guess) == nbands(swt) ||
        error("Guess must have the same sites and mode as `swt`")
    isnothing(dE) == isnothing(grid) && error("Specify exactly one of `dE` and `grid`")
    solve(grid, seed) = self_consistent_vacuum(swt, seed, grid; relax=true, scf_tol, maxiters, memory)
    if !isnothing(grid)
        grid isa NTuple{3, Integer} || error("Expected `grid` of form (n1, n2, n3), got $grid")
        return solve(Int.(grid), guess.vacuum)
    end

    # Otherwise the grid is chosen from the spectrum of the result itself, which
    # exists even where the harmonic vacuum does not. A first solve, with 8
    # points along each dispersing axis, gives that spectrum and seeds the solve
    # on the grid that `auto_loop_grid` derives from it.
    sc = solve(ntuple(d -> is_dispersing(swt, d) ? 8 : 1, 3), guess.vacuum)
    return solve(auto_loop_grid(sc; dE), sc.vacuum)
end

# The stationary point of F, defined below, in the contractions g and, if
# `relax`, in the frames, starting from the vacuum `seed`, whose correction is
# written in the local labels of its own frames. Each iteration makes one pass
# over the grid, for every contraction. From g it takes a Newton step of the
# frames at fixed g, and then the mean field of g in the rotated frames, whose
# vacuum gives the next contractions. In local labels the frames continue
# smoothly, so g remains meaningful across a step. The contractions are
# accelerated by Anderson mixing over the last `memory` iterates, with real
# coefficients, so each iterate is an affine combination of correlations of
# Gaussian states and its mean field stays Hermitian.
#
# Where an iterate has no vacuum, a uniform shift s Σ_a b†_a b_a restores one,
# starting from the most negative eigenvalue on the grid. An iterate with real
# frequencies has a vacuum, that of its positive-norm modes, even if some have
# negative energy. The fixed point must be positive definite.
function self_consistent_vacuum(swt::SpinWaveTheory, seed::GaussianVacuum, grid::NTuple{3, Int}; relax, scf_tol, maxiters, memory)
    check_corrections_supported(swt)
    (; sys) = swt
    L = nbands(swt)
    keys = contraction_keys(swt)
    probe = grid_points(grid)
    H = zeros(ComplexF64, 2L, 2L)
    eigmin_on_grid(sw) = minimum(probe) do q
        hamiltonian_matrix!(H, sw, q)
        eigmin(Hermitian(H))
    end
    function stabilized(base, terms2)
        s = 0.0
        while true
            shift = [BosonMonomial(complex(s), (L+a, a), (zero(Vec3), zero(Vec3))) for a in 1:L]
            shifted = swt_with_vacuum(base; correction=[terms2; shift])
            try
                return (contractions(shifted, grid; keys), s)
            catch err
                err isa InstabilityError || rethrow()
                s += max(-1.1eigmin_on_grid(shifted), 1e-3)
            end
        end
    end

    # The harmonic theory about the current frames, and the indices into g of
    # the contractions that its mean field reads. Anderson mixing acts on these
    # alone: the others, read only by the frame step, take their new values
    # unmixed.
    base = swt_with_vacuum(swt; frames=seed.frames)
    terms4 = quartic_monomials(base)
    (g, _) = stabilized(base, seed.correction)
    (; index) = g
    active_indices(terms4) = sort!(unique(index[k] for k in contraction_keys(terms4, L)))
    active = active_indices(terms4)
    (xs, rs) = (Vector{ComplexF64}[], Vector{ComplexF64}[])
    realify(v) = [real(v); imag(v)]
    for iter in 1:maxiters
        # A Newton step of the frames, taken only if it exceeds the tolerance.
        # The pseudo-inverse guards against a direction in which F is flat.
        θ = 0.0
        if relax
            (; frames) = base.vacuum
            (_, ∇F, ∇²F) = variational_energy(sys, frames, g)
            δθ = -pinv(∇²F; rtol=1e-6) * ∇F
            θ = norm(δθ)
            if θ ≥ scf_tol
                base = swt_with_vacuum(base; frames=rotate_frames(frames, δθ))
                terms4 = quartic_monomials(base)
                # Mixing requires a fixed set of components
                active′ = active_indices(terms4)
                active′ == active || (empty!(xs); empty!(rs); active = active′)
            end
        end
        terms2 = mean_field_correction(base, terms4, g)
        (g′, s) = stabilized(base, terms2)
        r = g′.values[active] - g.values[active]
        if norm(r) < scf_tol && θ < scf_tol
            sc = swt_with_vacuum(base; correction=terms2, grid, info=(; method=:self_consistent, iter))
            iszero(s) && eigmin_on_grid(sc) > 0 || throw(InstabilityError("Quantum fluctuations do not stabilize the \
                structure: the self-consistent mean field leaves the quadratic Hamiltonian indefinite."))
            return sc
        end
        push!(xs, g.values[active])
        push!(rs, r)
        length(xs) > memory + 1 && (popfirst!(xs); popfirst!(rs))
        x = copy(g′.values)
        if length(xs) > 1
            ΔX = stack(diff(xs))
            ΔR = stack(diff(rs))
            γ = stack(realify, eachcol(ΔR)) \ realify(r)
            x[active] -= (ΔX + ΔR) * γ
        end
        g = Contractions(g, x)
    end
    error("Self-consistent mean field not converged in $maxiters iterations")
end

# The energy of a Gaussian state with contractions g about the structure of
# `frames`, per site,
#
#     F(frames, g) = E_cl + ⟨H₂ + H₄⟩ / N,
#
# with the Hamiltonian truncated as `hamiltonian_monomials` truncates it, is the
# functional that self-consistency makes stationary in g at fixed frames. Making
# it stationary in the frames as well, at fixed g, completes the variational
# principle: the joint stationary point is the one whose derivatives in any
# coupling, e.g. the field, are partial derivatives of F at fixed state and
# structure. Relaxing to the stationary point of E_cl + ⟨H₂⟩ alone, which is the
# condition that H₁ cancel one contraction of H₃, would be the first-order
# tadpole of `StaticExpansion` iterated, and breaks that by the frame
# dependence of ⟨H₄⟩, about 1% in the magnetization of a canted antiferromagnet
# at s = 1/2. That dependence is the two-fold contraction of a five-boson term,
# which the truncated expansion has no other place for.
#
# Here the frames themselves relax, since a displacement (as in the tadpole)
# describes a rotation only at first order. Each step rotates every frame by a
# small angle about its own transverse axes, which continues the frames
# smoothly, so that the contractions, written in local labels, remain
# meaningful across the step.
#
# A rotation of every frame by a symmetry of the Hamiltonian, e.g. about the
# field, leaves F invariant only together with the state. At fixed contractions
# the anomalous ones carry a phase in each local frame, which pins the azimuth,
# so the relaxation cannot drift along the symmetry, and a converged state
# rotated by it is again converged, with the same spectrum.
#
# At fixed g, F depends on the frames only through the coefficients of the
# couplings of `foreach_coupling`, and linearly. Pairing each with the
# expectation values in the frozen state of its basis, truncated as the
# Hamiltonian is,
#
#     F N = Σᵢ cᵢ ⋅ ⟨Ôᵢ⟩ + Σ_(ij) Yᵢⱼ : ⟨Ôᵢ Ôⱼᵀ⟩.
#
# Rotating frame i by exp(Σₐ φₐ Gₐ) takes the coefficients c of its site to
# exp(Σₐ φₐ Dₐ) c, with the generators Dₐ of `coupling_generators`, so the
# frame derivatives of F are those of the coefficients alone.

# F per site, and its gradient and Hessian in the angles of `rotate_frames`
# about `frames`, at fixed contractions `g`. The Hessian is block sparse,
# coupling only the frames of a bond. Expectation values are shared by the
# couplings of one basis, e.g. the general and entangled couplings of a bond.
function variational_energy(sys::System, frames, g::Contractions)
    na = num_frame_angles(frames)
    ∇F = zeros(na * length(frames))
    ∇²F = zeros(length(∇F), length(∇F))
    F = Ref(0.0)
    ix(i) = na*(i-1) .+ (1:na)
    units(c, i) = [coupling_words(sys, frames, basis_unit(c, p), i, Val{4}()) for p in eachindex(c)]
    # Expectation values by site and basis size, or by bond and basis sizes
    Xi = Dict{Tuple{Int, Int}, Vector{ComplexF64}}()
    Xij = Dict{Tuple{Int, Int, Vec3, Int, Int}, Matrix{ComplexF64}}()
    Ds = Dict{Int, Vector{Matrix{ComplexF64}}}()
    D(d) = get!(() -> coupling_generators(frames, d), Ds, d)
    contract(X, Y) = real(sum(X .* Y))

    # The terms of F of one site, with `d(a, Y)` the action of generator a
    function block!(i, X, Y, d)
        for (a, ia) in enumerate(ix(i))
            ∇F[ia] += contract(X, d(a, Y))
            for (b, ib) in enumerate(ix(i))
                ∇²F[ia, ib] += contract(X, d(a, d(b, Y)))
            end
        end
    end
    function onsite!(i, c)
        X = get!(Xi, (i, length(c))) do
            truncated_expectation.(Ref(g), units(c, i))
        end
        F[] += contract(X, c)
        block!(i, X, c, (a, c) -> D(length(c))[a] * c)
    end
    # For i = j, e.g. a bond to the same sublattice of another cell, the two
    # cross terms land in the same block
    function pair!(i, j, n, Y)
        (di, dj) = size(Y)
        X = get!(Xij, (i, j, n, di, dj)) do
            (ui, uj) = (units(Y[:, 1], i), units(Y[1, :], j))
            [truncated_expectation(g, 1, ui[p], uj[q], n) for p in 1:di, q in 1:dj]
        end
        dl(a, Y) = D(di)[a] * Y
        dr(a, Y) = Y * transpose(D(dj)[a])
        F[] += contract(X, Y)
        block!(i, X, Y, dl)
        block!(j, X, Y, dr)
        for (a, ia) in enumerate(ix(i)), (b, jb) in enumerate(ix(j))
            c = contract(X, dl(a, dr(b, Y)))
            ∇²F[ia, jb] += c
            ∇²F[jb, ia] += c
        end
    end
    foreach_coupling(onsite!, pair!, sys, frames)
    N = nsites(uncontracted_system(sys))
    # The second-order terms D_a D_b are symmetrized over a and b here
    return (F[] / N, ∇F / N, (∇²F + ∇²F') / 2N)
end

# Expectation value, in contractions `g`, of a local operator or of a product
# across a bond, given as for `append_kept!`, and truncated as the Hamiltonian
# is: the leading parts of 0, 2 and 4 bosons, and the sub-leading parts of 0
# and 2. Terms of an odd number of bosons vanish in the Gaussian state.
function truncated_expectation(g::Contractions, words...)
    return sum(map((Val{0}(), Val{2}(), Val{4}())) do k
        truncated_expectation(g, k, words...)
    end)
end

function truncated_expectation(g::Contractions, ::Val{K}, words...) where K
    terms = append_kept!(BosonMonomial{K}[], (; lead=true, sub=K <= 2), words...)
    return wick_expectation(terms, g, nothing; nfactors=K÷2)
end

# Generators of the rotations exp(Σₐ φₐ Gₐ) of a local frame that move its
# ordered state, as their actions Dₐ on the coefficients, of length d, of a
# coupling of `foreach_coupling`. Rotations that leave the ordered state
# invariant only relabel the bosons, and are excluded. In the dipole modes the
# rotations are about the two transverse axes, acting on the Stevens
# coefficients of rank k through `operator_for_stevens_rotation`. That is a
# representation, so its one-parameter subgroups are exponentials, and the
# principal logarithm recovers the generator for a small angle. In mode :SUN
# they are the 2(N-1) anti-Hermitian matrices G that mix the condensate flavor N
# with each other one, acting on a matrix A as A G - G A.
const DIPOLE_COUPLING_GENERATORS = let
    Ls = (Mat3([0 0 0; 0 0 -1; 0 1 0]), Mat3([0 0 1; 0 0 0; -1 0 0]))
    t = 0.1
    map(0:6) do k
        map(L -> Matrix{ComplexF64}(real(log(operator_for_stevens_rotation(k, exp(t * L))))' / t), Ls)
    end
end

coupling_generators(::Vector{Mat3}, d) = collect(DIPOLE_COUPLING_GENERATORS[(d + 1) ÷ 2])

function coupling_generators(::Vector{Matrix{ComplexF64}}, d)
    N = isqrt(d)
    return [kron(transpose(G), I(N)) - kron(I(N), G) for G in sun_generators(N)]
end

function sun_generators(N)
    E(m, n) = (1:N .== m) * (1:N .== n)'
    return [G for m in 1:N-1 for G in (complex(E(m, N) - E(N, m)), im * (E(m, N) + E(N, m)))]
end

num_frame_angles(::Vector{Mat3}) = 2
num_frame_angles(frames::Vector{Matrix{ComplexF64}}) = 2(size(first(frames), 1) - 1)

# The local frames rotated by the angles θ, those of frame i being consecutive
function rotate_frames(frames::Vector{Mat3}, θ)
    return map(eachindex(frames)) do i
        ω = frames[i] * Vec3(θ[2i-1], θ[2i], 0)
        iszero(ω) ? frames[i] : axis_angle_to_matrix(ω / norm(ω), norm(ω)) * frames[i]
    end
end

function rotate_frames(frames::Vector{Matrix{ComplexF64}}, θ)
    na = num_frame_angles(frames)
    G = sun_generators(size(first(frames), 1))
    return map(eachindex(frames)) do i
        frames[i] * exp(sum(θ[na*(i-1) + a] * G[a] for a in 1:na))
    end
end
