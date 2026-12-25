# THE COUPLINGS. In the local frames, the Hamiltonian is a sum of couplings,
# each a coefficient array paired with a fixed basis of local operators,
#
#     H = Σᵢ cᵢ ⋅ Ôᵢ + Σ_(ij) Ôᵢᵀ Yᵢⱼ Ôⱼ.
#
# The basis Ôᵢ of a site is, in the dipole modes, the Stevens operators 𝒪_k^q of
# one rank k, the spin components being rank 1, and in mode :SUN the matrix
# units |m⟩⟨n|, ordered as `vec`. The length of a coefficient vector, or of each
# side of Yᵢⱼ, identifies the basis. `foreach_coupling` enumerates the couplings
# of each mode, and `coupling_words` expands the local operator c ⋅ Ô into
# bosons, as words of each boson number.
#
# Only the coefficients depend on the frames, and linearly. So the same list
# serves the boson expansion below and, paired with frozen expectation values
# of the basis, the variational energy whose frame derivatives relax the
# structure of a self-consistent vacuum; see `variational_energy`.

# Monomials of the term of K bosons of the Hamiltonian, about the structure
# whose local frames are `frames`, beyond LSWT if `beyond_lswt`. For K ≥ 3,
# which LSWT does not contain, that is the whole term, kept at leading order;
# for K ≤ 2 it is the sub-leading part only, the O(1/s) correction to LSWT,
# which is empty in mode :SUN. Without `beyond_lswt` the K = 2 term is the LSWT
# Hamiltonian itself, which `QuadraticTable` compiles. For `twist`, see
# `local_interactions`, and for `M`, `local_monomials`.
function hamiltonian_monomials(sys::System, frames, k::Val{K}; beyond_lswt=false, twist=nothing, M=1) where K
    keep = (; lead = !beyond_lswt || K >= 3, sub = beyond_lswt && K <= 2)
    terms = BosonMonomial{K}[]
    words(c, i) = coupling_words(sys, frames, c, i, k; M)
    onsite!(i, c) = append_kept!(terms, keep, words(c, i))
    # Row a of Y pairs basis operator a of site i with an operator of site j
    function pair!(i, j, n, Y)
        for a in axes(Y, 1)
            r = Y[a, :]
            iszero(r) || append_kept!(terms, keep, 1, words(basis_unit(r, a), i), words(r, j), n)
        end
    end
    foreach_coupling(onsite!, pair!, sys, frames; twist)

    # Merged because the cubic list is contracted once per loop wavevector, the
    # innermost loop of the whole calculation, and because the quartic list is
    # Wick decoupled term by term
    return merge_monomials(terms)
end

# The coefficients of basis operator a, shaped like `c`
basis_unit(c::SVector, a) = setindex(zero(c), 1, a)
basis_unit(c::AbstractVector, a) = setindex!(zero(c), 1, a)

# Appends the kept parts of the term of K bosons of the local operator A, or of
# the product c A B on sites whose cells are offset by n, where A and B are
# pairs (lead, sub) of words. The sub-leading part of a product is the sum of
# the products of one sub-leading factor with the leading other.
function append_kept!(terms::Vector{BosonMonomial{K}}, keep, (Al, As)) where K
    keep.lead && append!(terms, Al[K+1])
    keep.sub && append!(terms, As[K+1])
    return terms
end

function append_kept!(terms::Vector{BosonMonomial{K}}, keep, c, (Al, As), (Bl, Bs), n) where K
    keep.lead && append_products!(terms, c, Al, Bl, n)
    if keep.sub
        append_products!(terms, c, As, Bl, n)
        append_products!(terms, c, Al, Bs, n)
    end
    return terms
end
