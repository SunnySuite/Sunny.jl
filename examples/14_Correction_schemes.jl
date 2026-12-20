# # 14. Comparing one-loop correction schemes
#
# This tutorial compares the one-loop correction schemes of
# `Sunny.corrected_intensities` (experimental). The context is a square-lattice
# antiferromagnet in a strong field, where interactions split the magnon band.
# This study was inspired by [W. T. Fuhrman, M. Mourigal, M. E. Zhitomirsky, and
# A. L. Chernyshev, Phys. Rev. B **85**, 184405
# (2012)](https://doi.org/10.1103/PhysRevB.85.184405).

using Sunny, GLMakie, LinearAlgebra
load_blas_for_threading()

# Build a system with antiferromagnetic nearest-neighbor exchange. Select ``g =
# 1`` so that the applied field has Zeeman energy units. At 85% of the
# saturation field ``8sJ``, there is strong canting of the Néel order.

s = 1/2
J = 1
B = 0.85 * (8*s*J)

cryst = Crystal(lattice_vectors(1, 1, 10, 90, 90, 90), [[0, 0, 0]])
sys = System(cryst, [1 => Moment(; s, g=1)], :dipole)
sys = reshape_supercell(sys, [1 1 0; -1 1 0; 0 0 1])
set_exchange!(sys, J, Bond(1, 1, [1, 0, 0]))
set_field!(sys, [B, 0, 0])

randomize_spins!(sys)
minimize_energy!(sys)
plot_spins(sys; ndims=2)

# The zero-point density ``n`` of Holstein-Primakoff bosons reduces the ordered
# moment to ``s - n``. The smallness of ``n ≈ 0.036`` near the saturation field
# suggests that the perturbative expansion is well controlled.

swt = SpinWaveTheory(sys; measure=ssf_trace(sys))
Sunny.boson_density(swt)

# Calculate and plot the usual linear spin wave theory dispersion. The dashed
# lines show `Sunny.corrected_dispersion` with its on-shell (strict ``1/s``)
# correction. The relative smallness of corrections further supports the
# validity of perturbation theory. Note, however, that on-shell corrections do
# not capture the relevant physics for this model.

qpts = [[0, 1/2, 0], [0, 0, 0], [1/2, 1/2, 0], [1/2, 0, 0]]
path = q_space_path(cryst, qpts, 400; labels=["X′", "Γ", "M", "X"])
res0 = intensities_bands(swt, path)

η = 0.02 * B
disp = Sunny.corrected_dispersion(swt, path, :one_loop_on_shell; η, threaded=true, verbose=true)

fig = Figure(size=(600, 400))
ax = plot_intensities!(fig[1, 1], res0; title="LSWT with on-shell 1/s correction")
series!(ax, disp; solid_color=:blue, linestyle=:dash)
fig

# To capture the physical splitting of the magnon band, it is necessary to
# calculate `Sunny.corrected_intensities` with an off-shell resummation scheme.
# Sunny's `:one_loop` is the recommended default. It applies the Dyson equation
# to the complete self-energy at one-loop order, including anomalous terms.
#
# A historical alternative is `:one_loop_projected`, which applies the Dyson
# equation only after projecting the self energy to the particle block. This
# method appears as Eq. (34) of [Zhitomirsky and Chernyshev, Rev. Mod. Phys.
# **85**, 219 (2013)](https://doi.org/10.1103/RevModPhys.85.219).

energies = 0:(η/2):1.5B
function plot_schemes(swt; Δ=0)
    res0 = intensities_bands(swt, path)
    res1 = Sunny.corrected_intensities(swt, path, :one_loop; energies, η, threaded=true, verbose=true)
    res2 = Sunny.corrected_intensities(swt, path, :one_loop_projected; energies, η, threaded=true, verbose=true)
    fig = Figure(size=(600, 600))
    ax = plot_intensities!(fig[1, 1], res1; colormap=:magma, colorrange=(0, 0.5), title=":one_loop, Δ=$Δ")
    series!(ax, res0.disp; solid_color=:cyan, linestyle=:dash)
    ax = plot_intensities!(fig[2, 1], res2; colormap=:magma, colorrange=(0, 0.5), title=":one_loop_projected, Δ=$Δ")
    series!(ax, res0.disp; solid_color=:cyan, linestyle=:dash)
    return fig
end

plot_schemes(swt)

# Both schemes produce the physically correct magnon splitting. It is also
# apparent that perturbation theory becomes unreliable near the Goldstone modes
# (M and Γ points). The `:one_loop` scheme marks this breakdown with white
# pixels at zero energy. These markings indicate the presence of dressed magnons
# that grow rather than decay.
#
# The `:one_loop_projected` scheme ensures stability of the dressed magnons, but
# violates the Ward identities associated with continuous spin-rotation
# symmetry. In this example, the Ward violation is severe and generates spurious
# intensity around the M point over a wide energy window. The same phenomenon
# appeared in Fig. 6 of Fuhrman et al.
#
# A small anisotropy can open a gap and stabilize perturbation theory. Consider
# an Ising exchange ``Δ S^z S^z``, where ``ẑ`` is perpendicular to the applied
# ``𝐁`` field. The choice ``Δ = 0.01 J`` opens a gap of about ``0.15 J``.
# Observe that the `:one_loop` scheme no longer marks any breakdown, while the
# M-point artifacts of `:one_loop_projected` are significantly reduced.

Δ = 0.01 * J
set_exchange!(sys, diagm([J, J, J + Δ]), Bond(1, 1, [1, 0, 0]))
minimize_energy!(sys)
swt = SpinWaveTheory(sys; measure=ssf_trace(sys))
plot_schemes(swt; Δ)
