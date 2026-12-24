# Reproduce Figs. 8, 9, and 10 of C. A. Gallegos and A. L. Chernyshev,
# _Magnon interactions in the quantum paramagnetic phase of CoNb₂O₆_, Phys. Rev.
# B (2024) (https://arxiv.org/abs/2312.03829). In the polarized phase of a
# transverse field, 1/s spin-wave theory diverges at the classical critical
# field Hc ≈ 8.8 T, and below it the harmonic vacuum does not exist. A
# self-consistent Hartree-Fock (SCHF) vacuum regularizes both, and continues
# into the regime of the neutron data at 7–9 T. The cubic vertices are then
# added at one-loop order (the paper's SCHF + Σ⁽³⁾). The spectra can also be
# compared with the data in Fig. 3 of M. Fava, R. Coldea, and S. A.
# Parameswaran, PNAS **117**, 25219 (2020) (https://arxiv.org/abs/2004.04169).

using Sunny, LinearAlgebra
using GLMakie

# One zigzag chain of the Pbcn structure of CoNb₂O₆, with Co at Wyckoff 4c.
# The subgroup P2/c (unique axis b) of Pbcn keeps one chain per cell. The other
# chain of the crystal, mirrored by a ↦ -a, scatters identically for momentum in
# the bc plane and is omitted, as are interchain couplings. The laboratory frame
# of the paper has y0 along b, the field direction, and the Ising axis z0 in the
# ac plane at γ = 29.6° from c. Couplings are in meV between effective spins
# s = 1/2. The glide symmetry of the chain alternates the sign of Jyz between
# its two bonds. The polarized state is stationary at every field, since the
# alternating Jyz cancels at each site.

units = Units(:meV, :angstrom)
latvecs = lattice_vectors(14.12, 5.701, 5.036, 90, 90, 90)
cryst = Crystal(latvecs, [[0, 0.3311, 1/4]], "P 1 2/c 1")
γ = deg2rad(29.6)
R = [cos(γ) 0 sin(γ); 0 1 0; -sin(γ) 0 cos(γ)]
to_crystal(M) = R * M * R'

# Best-fit couplings from L. Woodland et al., _Tuning the confinement potential
# between spinons in the Ising chain compound CoNb₂O₆ using longitudinal fields
# and quantitative determination of the microscopic Hamiltonian_, Phys. Rev. B
# **108**, 184416 (2023) (https://doi.org/10.1103/PhysRevB.108.184416).

Jxx = -0.57
Jyy = -0.67
Jzz = -2.48
Jyz = -0.56

g = to_crystal(diagm([3.29, 3.32, 6.90]))
sys = System(cryst, [1 => Moment(; s=1/2, g)], :dipole)
set_exchange!(sys, to_crystal([Jxx 0 0; 0 Jyy Jyz; 0 Jyz Jzz]), Bond(1, 2, [0, 0, 0]))
set_exchange!(sys, to_crystal(diagm([0.077, 0.077, 0.19])), Bond(1, 1, [0, 0, 1]))
polarize_spins!(sys, [0, -1, 0])

# Spin-wave theory at field B along b
function swt_at(sys, B)
    set_field!(sys, [0, B, 0] * units.T)
    return SpinWaveTheory(sys; measure=ssf_perp(sys))
end

# The self-consistent vacuum exists also below Hc, where the harmonic vacuum
# does not. Its loop grid, which later calculations must also use, is chosen
# from the harmonic vacuum at a high field, where it is stable. The regulator η
# broadens one-loop spectra, and the smaller η_fine resolves sharp features.
sc_vacuum(sys, B; grid) = to_self_consistent_vacuum(swt_at(sys, B); grid)
loop_grid(sys, η) = auto_loop_grid(swt_at(sys, 16.5), η)
(η, η_fine) = (0.05, 1e-3)
grid = loop_grid(sys, η)

# ## Fig. 8: magnon gap vs. field
#
# The gap at Γ in LSWT, which closes at the classical Hc, and with the cubic
# self-energy on shell at strict order 1/s about the harmonic vacuum (the
# paper's LSWT + 1/S). The latter diverges as LSWT softens. Below and through
# Hc, the SCHF + Σ⁽³⁾ gap stays finite, follows the neutron data, and
# extrapolates to zero near 3.5 T, the spurious critical field noted in the
# paper (DMRG gives 4.5 T). The loop grid near Hc must resolve the soft magnon,
# which a small η ensures. Near Hc the 1/s shift can move the physical magnon
# past its folded copy, so it is tracked by band index.

Γ = [[0, 0, 0]]
function gap_on_shell(swt; η, grid)
    n = argmin(vec(dispersion(swt, Γ)))
    return dressed_poles_on_shell(swt, Γ; η, grid).disp[n]
end
Bs = range(16.5, 3.5, 53)
gap_3 = [gap_on_shell(sc_vacuum(sys, B; grid); η, grid) for B in Bs]

Bc = 8.8305 # classical critical field, where the LSWT gap closes
B_lswt = range(Bc + 1e-4, 16.5, 50)
gap_lswt = [minimum(dispersion(swt_at(sys, B), Γ)) for B in B_lswt]
B_1s = [8.85, 8.9, 8.95, 9, 9.05, 9.1, 9.2, 9.35, 9.5, 9.75, 10, 10.5, 11, 12, 13, 14, 15, 16.5]
gap_1s = map(B_1s) do B
    swt = swt_at(sys, B)
    return gap_on_shell(swt; η=η_fine, grid=auto_loop_grid(swt, η_fine))
end
# Neutron data, as digitized from the figure
(B_exp, gap_exp, err_exp) = ([7, 8, 9], [0.45, 0.67, 0.905], [0.02, 0.16, 0.02])

fig8 = Figure(size=(600, 450))
ax = Axis(fig8[1, 1]; xlabel="B (T)", ylabel="Gap at Γ (meV)", limits=(0, 16.5, 0, 3.5))
lines!(ax, [Bc; B_lswt], [0; gap_lswt]; color=:black, label="LSWT")
lines!(ax, B_1s, gap_1s; color=:blue, label="LSWT + 1/S")
lines!(ax, Bs, gap_3; color=:red, label="SCHF + Σ⁽³⁾")
errorbars!(ax, B_exp, gap_exp, err_exp; color=:black, whiskerwidth=8)
scatter!(ax, B_exp, gap_exp; color=:mediumpurple, strokecolor=:black, strokewidth=1, label="Experiment")
axislegend(ax; position=:rb)
fig8

# ## Fig. 9: magnon spectrum at 7 T
#
# The quadratic Hamiltonian is invariant under translation by one site, so the
# bands of the two-site chain are ε(k) and its copy ε(k + Q). With no b
# component of momentum, only ε(k) carries intensity, which unfolds them. The
# cubic vertex alternates along the chain, so a magnon at k decays into pairs of
# total momentum k + Q. That two-magnon density of states is a bow-tie with zero
# width at Γ. Outside the continuum Σ⁽³⁾ pushes the magnon down; inside it
# acquires a decay rate Γ_k, with threshold singularities at k* where they meet.
# Resolving these requires a small η, and a correspondingly fine loop grid.
# The default grid for this η still leaves some jitter in Σ⁽³⁾ inside the
# continuum, which a grid about 3× finer removes.

grid9 = loop_grid(sys, η_fine)
sc7 = sc_vacuum(sys, 7; grid=grid9)

# Unfolded SCHF dispersion ε(k) for k in units of 2π/c
function unfolded_dispersion(swt, ks)
    bands = intensities_bands(swt, [[0, 0, k] for k in ks])
    ib = map(argmax, eachcol(bands.data))
    return (ib, [bands.disp[n, j] for (j, n) in enumerate(ib)])
end
N = 400
ks = 2 .* (0:N-1) ./ N
(ib, ε) = unfolded_dispersion(sc7, ks)
poles = dressed_poles_on_shell(sc7, [[0, 0, k] for k in ks]; η=η_fine, grid=grid9)
(ε3, Γ3) = map((poles.disp, poles.widths)) do X
    [X[n, j] for (j, n) in enumerate(ib)]
end

# Energies ε(p) + ε(k + Q - p) of the decay pairs, for Nf momenta p. Each k is
# rounded to the grid of p.
function pair_energies(swt, ks, Nf)
    (_, εf) = unfolded_dispersion(swt, 2 .* (0:Nf-1) ./ Nf)
    return [εf[i] + εf[mod1(round(Int, k * Nf / 2) + Nf ÷ 2 - i + 2, Nf)] for i in 1:Nf, k in ks]
end
continuum_edge(swt, ks; Nf=1000) = vec(minimum(pair_energies(swt, ks, Nf); dims=1))

# Histogram of the pair energies. The color scale of the paper corresponds to
# the density ∫dp δ(ω - ε(p) - ε(k + Q - p)) over the zone of one site, i.e.,
# 2π times the normalized density.
function pair_dos(swt, ks, Nf, energies)
    dE = step(energies)
    ρ = zeros(length(ks), length(energies))
    for (j, col) in enumerate(eachcol(pair_energies(swt, ks, Nf)))
        for x in col
            b = round(Int, (x - first(energies)) / dE) + 1
            if 1 <= b <= length(energies)
                ρ[j, b] += 2π / (Nf * dE)
            end
        end
    end
    return ρ
end
energies9 = range(0, 8, 641)
ρ = pair_dos(sc7, ks, 4000, energies9)
kstar = ks[findfirst(ε .> continuum_edge(sc7, ks))]

fig9 = Figure(size=(700, 500))
ax = Axis(fig9[1, 1]; xlabel="k (2π/c)", ylabel="Energy (meV)", limits=(0, 2, 0, 8),
          xticks=([0, kstar, 1, 2 - kstar, 2], ["Γ", "k*", "Q", "G - k*", "Γ′"]),
          title="B = 7 T")
hm = heatmap!(ax, ks, energies9, ρ; colormap=:Blues, colorrange=(0, 24))
Colorbar(fig9[1, 2], hm; ticks=[0, 10, 20], label="Two-magnon DOS at k + Q")
lines!(ax, ks, ε; color=:black, label="SCHF")
lines!(ax, ks, ε3; color=:red, label="SCHF + Σ⁽³⁾")
lines!(ax, ks, Γ3; color=:blue, linestyle=:dash, label="Γ_k")
axislegend(ax; position=:rt)
fig9

# ## Fig. 10: dynamical structure factor at 7 T
#
# The full one-loop spectrum along the path of the paper, here for the reduced
# symmetric transverse coupling λs = 0.2. This lowers the top of the band, as in
# the paper. A component of the momentum transfer along b reveals a weaker
# "shadow" of the band shifted by Q along the chain. The dashed line is the
# lower edge of the two-magnon continuum into which the magnon decays.

# The transverse couplings are Jxx = Jzz (λs + λa) and Jyy = Jzz (λs - λa). The
# best fit has λs = 1/4. Reduce it at fixed λa.
λs = 0.2
λa = (Jxx - Jyy) / 2Jzz
(Jxx′, Jyy′) = Jzz .* (λs + λa, λs - λa)
set_exchange!(sys, to_crystal([Jxx′ 0 0; 0 Jyy′ Jyz; 0 Jyz Jzz]), Bond(1, 2, [0, 0, 0]))

grid_alt = loop_grid(sys, η)
sc_alt = sc_vacuum(sys, 7; grid=grid_alt)
# The paper takes k_b = 0.3 k_c. The shadow weight grows with k_b, and the data
# show it with similar weight near Q and Q′, so k_b is fixed here at its value
# at Q, where k_c = 2π/c. In r.l.u. of b, this is k_b = 0.3 b/c.
qb = 0.3 * latvecs[2, 2] / latvecs[3, 3]
path = q_space_path(cryst, [[0, qb, 0], [0, qb, 1], [0, qb, 2], [0, qb, 3]], 600; labels=["Γ", "Q", "Γ′", "Q′"])
energies = range(0, 6, 601)
res = corrected_intensities(sc_alt, path, :one_loop; energies, η, grid=grid_alt)
fig10 = Figure(size=(650, 450))
ax = plot_intensities!(fig10[1, 1], res; colormap=:jet, colorrange=(0, 50), title="B = 7 T, λs = 0.2")
lines!(ax, continuum_edge(sc_alt, [q[3] for q in path.qs]); color=:white, linestyle=:dash, linewidth=2)
fig10
