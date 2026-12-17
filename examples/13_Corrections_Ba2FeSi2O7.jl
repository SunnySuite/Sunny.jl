# # 13. Perturbative corrections to spin wave theory
#
# This tutorial uses `Sunny.corrected_intensities` (experimental) to calculate
# the dynamical structure factor with one-loop corrections.
#
# Our context will be Ba₂FeSi₂O₇, a quasi-two-dimensional antiferromagnet with
# strong easy-plane anisotropy that places it close to a quantum phase
# transition. In addition to the usual transverse magnons, its spectrum contains
# a longitudinal mode that involves quadrupolar fluctuations of the effective
# spin-1 moments, and that is captured by the linear spin wave theory (LSWT) of
# SU(3) coherent states. With one-loop corrections, the longitudinal mode can
# decay into pairs of transverse magnons. The study follows [S.-H. Do et al.,
# _Decay and renormalization of a longitudinal mode in a quasi-two-dimensional
# antiferromagnet_, Nat. Commun. **12**, 5331
# (2021)](https://doi.org/10.1038/s41467-021-25591-7).

using Sunny, LinearAlgebra, GLMakie
load_blas_for_threading()

# The effective spin-1 model of the Fe sublattice is taken from Table 1 of Do et
# al. It includes nearest-neighbor exchange ``J_1`` within each layer with XXZ
# anisotropy, a weak interlayer exchange ``J′ = 0.1 J_1``, and an easy-plane
# single-ion anisotropy ``D (S^z)^2``. Label these couplings so that their
# strengths can be set later.

cryst = Crystal(lattice_vectors(8.3193, 8.3193, 5.3348, 90, 90, 90), [[0, 0, 0]], 65; types=["Fe"])
sys = System(cryst, [1 => Moment(; s=1, g=diagm([2.18, 2.18, 1.93]))], :SUN)
set_exchange!(sys, diagm([1, 1, 1/3]), Bond(1, 2, [0, 0, 0]), :J₁ => 0)
set_exchange!(sys, diagm([1, 1, 1/3]), Bond(1, 1, [0, 0, 1]), :J′ => 0)
set_onsite_coupling!(sys, S -> S[3]^2, 1, :D => 0)

# The chemical cell is reshaped into the two-site magnetic cell of the Néel
# order, which alternates both within and between layers.

sys = reshape_supercell(sys, [1 0 1/2; 0 1 1/2; 0 0 1])
measure = ssf_perp(sys; apply_g=false, formfactors=[1 => FormFactor("Fe2")])

# Do et al. report two parameter sets. Set ``𝒜`` was fitted to the data using
# LSWT, and set ``ℬ`` using the one-loop corrected theory. For each, find the
# ground state by energy minimization, and construct a [`SpinWaveTheory`](@ref).

set_params!(sys, [:J₁, :J′, :D], [0.245, 0.0245, 1.61])
randomize_spins!(sys)
minimize_energy!(sys)
swtA = SpinWaveTheory(sys; measure)

set_params!(sys, [:J₁, :J′, :D], [0.266, 0.0266, 1.42])
minimize_energy!(sys)
swtB = SpinWaveTheory(sys; measure)

# Calculate intensities along ``[H, 0, 1/2]``. The sample contains two magnetic
# domains related by a 90° rotation about ``z``. Use [`domain_average`](@ref) to
# average intensities over both. The model is symmetric under spin rotations
# about ``z``, so energy minimization orients the moments in an arbitrary
# in-plane direction. This direction does not affect the domain-averaged
# intensities.

rotations = [([0, 0, 1], 0), ([0, 0, 1], π/2)]
weights = [1, 1]
path = q_space_grid(cryst, [1, 0, 0], range(0, 3, 180); offset=[0, 0, 1/2])
η = 0.1
energies = 0:0.02:3.5

# For set ``𝒜``, use LSWT. For set ``ℬ``, include corrections at one-loop
# order. The parameter ``η > 0`` defines an intrinsic Lorentzian broadening and
# regularizes the self-energy in the perturbative calculation.

res1 = domain_average(cryst, path; rotations, weights) do path
    intensities(swtA, path; energies, η)
end
res2 = domain_average(cryst, path; rotations, weights) do path
    Sunny.corrected_intensities(swtB, path, :one_loop; energies, η,
                                threaded=true, verbose=true)
end

# Compare with Fig. 3b,c of Do et al. In LSWT, the longitudinal mode is a sharp
# band with a minimum near 1.3 meV at the magnetic zone center, ``H = 1``. With
# the corrections, this mode decays into a broad continuum near the zone center,
# as observed experimentally. The transverse magnons remain sharp. White pixels
# at zero energy mark where perturbation theory breaks down near the Goldstone
# modes. Note that the two fits differ by about 20% in the ratio ``D/J_1``.

colormap = cgrad([:white, RGBf(0.3, 0.4, 1), :darkblue, :black])
fig = Figure(size=(700, 800))
axis = (; ylabel="Energy (meV)")
plot_intensities!(fig[1, 1], res1; colormap, colorrange=(0, 3), title="SU(3) linear spin wave theory", axis)
plot_intensities!(fig[2, 1], res2; colormap, colorrange=(0, 3), title="LSWT + one-loop correction", axis)
fig
