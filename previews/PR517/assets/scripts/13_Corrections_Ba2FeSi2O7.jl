using Sunny, LinearAlgebra, GLMakie
@assert pkgversion(Sunny) >= v"0.10.0"
load_blas_for_threading()

latvecs = lattice_vectors(8.3193, 8.3193, 5.3348, 90, 90, 90)
cryst = Crystal(latvecs, [[0, 0, 0]], 65)
sys = System(cryst, [1 => Moment(; s=1, g=diagm([2.18, 2.18, 1.93]))], :SUN)
sys = reshape_supercell(sys, [1 0 1/2; 0 1 1/2; 0 0 1])
set_exchange!(sys, diagm([1, 1, 1/3]), Bond(1, 2, [0, 0, 0]), :J₁ => 0)
set_exchange!(sys, diagm([1, 1, 1/3]), Bond(1, 1, [0, 0, 1]), :J′ => 0)
set_onsite_coupling!(sys, S -> S[3]^2, 1, :D => 0)

measure = ssf_perp(sys; formfactors=[1 => FormFactor("Fe2")])

set_params!(sys, [:J₁, :J′, :D], [0.245, 0.0245, 1.61])
randomize_spins!(sys)
minimize_energy!(sys)
swtA = SpinWaveTheory(sys; measure)

set_params!(sys, [:J₁, :J′, :D], [0.266, 0.0266, 1.42])
randomize_spins!(sys)
minimize_energy!(sys)
swtB = SpinWaveTheory(sys; measure)

rotations = [([0, 0, 1], 0), ([0, 0, 1], π/2)]
weights = [1, 1]
path = q_space_grid(cryst, [1, 0, 0], range(0, 3, 180); offset=[0, 0, 1/2])
η = 0.1
energies = 0:0.02:3.5

res1 = domain_average(cryst, path; rotations, weights) do path
    intensities(swtA, path; energies, η)
end
res2 = domain_average(cryst, path; rotations, weights) do path
    Sunny.corrected_intensities(swtB, path, :one_loop; energies, η,
                                threaded=true, verbose=true)
end

colormap = cgrad([:white, RGBf(0.3, 0.4, 1), :darkblue, :black])
fig = Figure(size=(700, 800))
axis = (; ylabel="Energy (meV)")
plot_intensities!(fig[1, 1], res1; colormap, colorrange=(0, 12),
                  title="SU(3) linear spin wave theory", axis)
plot_intensities!(fig[2, 1], res2; colormap, colorrange=(0, 12),
                  title="SU(3) LSWT + one-loop correction", axis)
fig
