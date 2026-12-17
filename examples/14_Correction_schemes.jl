# # 14. Comparing correction schemes
#
# This tutorial compares the "one-loop" correction schemes supported by
# `Sunny.corrected_intensities` (experimental). The model is a square-lattice
# antiferromagnet in a strong field, inspired as a 2D restriction of [W. T.
# Fuhrman, M. Mourigal, M. E. Zhitomirsky, and A. L. Chernyshev, _Dynamical
# structure factor of quasi-2D antiferromagnet in high fields_, Phys. Rev. B
# **85**, 184405 (2012)](https://doi.org/10.1103/PhysRevB.85.184405).

using Sunny, GLMakie
load_blas_for_threading()

# Square lattice with antiferromagnetic nearest-neighbor exchange. Setting ``g =
# 1`` puts any applied field ``𝐁`` in Zeeman energy units.

cryst = Crystal(lattice_vectors(1, 1, 10, 90, 90, 90), [[0, 0, 0]])
s = 1/2
sys = System(cryst, [1 => Moment(; s, g=1)], :dipole)
sys = reshape_supercell(sys, [1 1 0; -1 1 0; 0 0 1])
set_exchange!(sys, 1.0, Bond(1, 1, [1, 0, 0]))

# A field cants the Néel order with saturation at ``B = 8s``. At 85% of
# saturation, magnons decay into pairs. The canted order breaks spin rotations
# about the field, leaving Goldstone modes at M and Γ.

B = 0.85 * 8s
set_field!(sys, [0, 0, B])

randomize_spins!(sys)
minimize_energy!(sys)
plot_spins(sys; ndims=2)

# The zero-point density n of Holstein-Primakoff bosons is the small parameter
# of the loop expansion, and reduces the ordered moment to ``s - n``. Near
# saturation, n ≈ 0.036 is much smaller than its zero-field value ``n ≈ 0.197``,
# so the loop expansion should be well defined.

swt = SpinWaveTheory(sys; measure=ssf_trace(sys), regularization=1e-8)
Sunny.boson_density(swt)

# Calculate and plot the usual linear spin wave theory dispersion. The dashed
# line shows how the dispersion would change with a strict ``1/s``-order
# correction.

qpts = [[1/2, 0, 0], [1/2, 1/2, 0], [0, 0, 0], [1/2, 0, 0]]
path = q_space_path(cryst, qpts, 400; labels=["X", "M", "Γ", "X"])
res0 = intensities_bands(swt, path)

η = 0.02 * B
disp = Sunny.corrected_dispersion_on_shell(swt, path; η, threaded=true, verbose=true)

fig = Figure(size=(600, 400))
ax = plot_intensities!(fig[1, 1], res0; title="LSWT with on-shell 1/s correction")
series!(ax, disp; solid_color=:blue, linestyle=:dash)
fig

# To capture the physical splitting of the magnon band, it is necessary to
# calculate the corrected intensities "off shell". For this, Sunny provides two
# schemes:
#   * `:one_loop` is the recommended default; it applies the Dyson equation to
#     the complete self-energy at ``1/s`` order, including anomalous terms.
#   * `:one_loop_projected` applies the Dyson equation to the self-energy after
#     projecting to the particle block. Its construction is reviewed in Eq. (34)
#     of [Zhitomirsky and Chernyshev, Rev. Mod. Phys. **85**, 219
#     (2013)](https://doi.org/10.1103/RevModPhys.85.219).

energies = 0:(η/2):1.5B
function plot_schemes(swt)
    res0 = intensities_bands(swt, path)
    res1 = Sunny.corrected_intensities(swt, path, :one_loop; energies, η, threaded=true, verbose=true)
    res2 = Sunny.corrected_intensities(swt, path, :one_loop_projected; energies, η, threaded=true, verbose=true)
    fig = Figure(size=(600, 600))
    ax = plot_intensities!(fig[1, 1], res1; colormap=:magma, colorrange=(0, 0.5), title=":one_loop")
    series!(ax, res0.disp; solid_color=:cyan, linestyle=:dash)
    ax = plot_intensities!(fig[2, 1], res2; colormap=:magma, colorrange=(0, 0.5), title=":one_loop_projected")
    series!(ax, res0.disp; solid_color=:cyan, linestyle=:dash)
    return fig
end

plot_schemes(swt)

# Both schemes produce the physically correct magnon splitting. These plots also
# illustrate a breakdown of perturbation theory at wavevectors near the
# Goldstone modes (M and Γ points). The two schemes respond to this breakdown
# differently. Near the M point, the `:one_loop_projected` scheme introduces
# strong spurious intensity over a wide energy window, which is rooted in a
# failure to respect the Ward identities. In contrast, `:one_loop` is the unique
# scheme that respects the Ward identities while achieving completeness at
# ``1/s`` order. However, its dressed magnon poles are complex and may become
# unstable. Such instabilities occur near the M and Γ points, and are marked
# with white pixels at zero energy.
#
# To stabilize perturbation theory, one may open a gap, e.g., by applying a
# staggered field aligned with the magnetic order. A model-independent
# equivalent is to apply a finite `regularization` when constructing the
# [`SpinWaveTheory`](@ref) object.

swt2 = SpinWaveTheory(sys; measure=ssf_trace(sys), regularization=2e-2)
plot_schemes(swt2)

# With this small gap in place, the intensities from the `:one_loop` scheme
# change only minimally, while the numerical artifacts of the
# `:one_loop_projected` scheme significantly lessen.
