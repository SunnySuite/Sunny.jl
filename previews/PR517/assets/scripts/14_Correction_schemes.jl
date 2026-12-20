using Sunny, GLMakie, LinearAlgebra
@assert pkgversion(Sunny) >= v"0.10.0"
load_blas_for_threading()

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

swt = SpinWaveTheory(sys; measure=ssf_trace(sys))
Sunny.boson_density(swt)

qpts = [[0, 1/2, 0], [0, 0, 0], [1/2, 1/2, 0], [1/2, 0, 0]]
path = q_space_path(cryst, qpts, 400; labels=["X′", "Γ", "M", "X"])
res0 = intensities_bands(swt, path)

η = 0.02 * B
disp = Sunny.corrected_dispersion(swt, path, :one_loop_on_shell; η, threaded=true, verbose=true)

fig = Figure(size=(600, 400))
ax = plot_intensities!(fig[1, 1], res0; title="LSWT with on-shell 1/s correction")
series!(ax, disp; solid_color=:blue, linestyle=:dash)
fig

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

Δ = 0.01 * J
set_exchange!(sys, diagm([J, J, J + Δ]), Bond(1, 1, [1, 0, 0]))
minimize_energy!(sys)
swt = SpinWaveTheory(sys; measure=ssf_trace(sys))
plot_schemes(swt; Δ)
