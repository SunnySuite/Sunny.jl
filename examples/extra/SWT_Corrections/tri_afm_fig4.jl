# Reproduce Fig. 4 of Mourigal, Fuhrman, Chernyshev and Zhitomirsky, PRB 88,
# 094407 (2013) (https://arxiv.org/abs/1306.1231), as corrected in the erratum,
# PRB 93, 099901 (2016). Calculates the dynamical structure factor of the
# triangular-lattice Heisenberg antiferromagnet, including ``1/s`` corrections.

using Sunny, LinearAlgebra
using GLMakie
load_blas_for_threading()

# Triangular lattice with antiferromagnetic nearest-neighbor interactions.

cryst = Crystal(lattice_vectors(1, 1, 10, 90, 90, 120), [[0, 0, 0]])
(s, s_str, ωmax) = (1/2, "1/2", 3.5)
# (s, s_str, ωmax) = (3/2, "3/2", 10)
sys = System(cryst, [1 => Moment(; s, g=2)], :dipole)
set_exchange!(sys, 1.0, Bond(1, 1, [1, 0, 0]))

# The ground state is a 120° spiral in the three-site magnetic cell.

sys = reshape_supercell(sys, [2 -1 0; 1 1 0; 0 0 1])
randomize_spins!(sys)
minimize_energy!(sys)

# The path K-Γ-M-Y₁-Y of Mourigal et al.

qpts = [[2/3, -1/3, 0], [0, 0, 0], [1/2, 0, 0], [1/6, 1/6, 0], [0, 1/4, 0]]
labels = ["K", "Γ", "M", "Y₁", "Y"]
path = q_space_path(cryst, qpts, 200; labels)

# Intensities at order ``1/s``, applying the particle-sector Dyson equation as
# in Eq. (12) of Mourigal et al.

η = 0.03s
energies = 0:(η/2):ωmax
swt = SpinWaveTheory(sys; measure=ssf_trace(sys; apply_g=false))
res = Sunny.corrected_intensities(swt, path, :one_loop_projected; energies, η,
                                  threaded=true, verbose=true)

# Compare with Fig. 4 of Mourigal et al.

plot_intensities(res; colormap=:jet, colorrange=(0, s+3/2),
                 title="s = $s_str", axis=(; xlabel="", ylabel="ω / J"))
