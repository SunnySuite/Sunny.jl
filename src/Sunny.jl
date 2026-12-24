module Sunny

using LinearAlgebra

import ChainRulesCore as CRC
import DynamicPolynomials as DP
import FFTW
import FiniteDiff
import HCubature: hcubature
import Hungarian: hungarian
import JLD2
import LineSearches
import MappedArrays: mappedarray
import OffsetArrays: OffsetArrays, OffsetArray
import Optim
import Printf: Printf, @printf, @sprintf
import ProgressMeter
import Random: Random, randn!
import SpecialFunctions: erf, erfc
import Statistics
import StaticArrays: SVector, SMatrix, SArray, SA, setindex

# Specific to Symmetry/
import Brillouin
import CrystalInfoFramework as CIF
import MatInt
import RowEchelon: rref!
import Spglib

include("MathBasics.jl")
include("Threading.jl")
export load_blas_for_threading

include("Operators/Spin.jl")
include("Operators/Rotation.jl")
include("Operators/Stevens.jl")
include("Operators/TensorOperators.jl")
include("Operators/Symbolic.jl")
export spin_matrices, stevens_matrices, to_product_space, rotate_operator, print_stevens_expansion

include("Symmetry/SymOp.jl")
include("Symmetry/MSymOp.jl")
include("Symmetry/SpacegroupData.jl")
include("Symmetry/WyckoffData.jl")
include("Symmetry/LatticeUtils.jl")
include("Symmetry/Crystal.jl")
include("Symmetry/Bond.jl")
include("Symmetry/SymmetryAnalysis.jl")
include("Symmetry/AllowedCouplings.jl")
include("Symmetry/AllowedAnisotropy.jl")
include("Symmetry/Parsing.jl")
include("Symmetry/Printing.jl")
include("Symmetry/BZPaths.jl")
export Crystal, subcrystal, standardize, lattice_vectors, lattice_params, primitive_cell, Bond,
    reference_bonds, print_site, print_bond, print_symmetry_table, print_suggested_frame,
    print_irreducible_bz_paths

include("Units.jl")
export Units, meV_per_K

include("System/Moment.jl")
include("System/Types.jl")
include("System/System.jl")
include("System/ModelParams.jl")
include("System/PairExchange.jl")
include("System/OnsiteCoupling.jl")
include("System/Ewald.jl")
include("System/Interactions.jl")
include("System/FourierExchange.jl")
export Moment, System, Site, clone_system, eachsite, nsites, position_to_site, global_positions,
    magnetic_moments, set_coherent!, set_dipole!, polarize_spins!, copy_spins!, randomize_spins!,
    set_spin_rescaling!, set_spin_s_at!, set_spin_rescaling_for_static_sum_rule!,
    energy, energy_per_site, spin_label, set_onsite_coupling!, set_pair_coupling!,
    set_exchange!, dmvec, enable_dipole_dipole!, set_field!, to_inhomogeneous, set_field_at!,
    set_vacancy_at!, set_onsite_coupling_at!, set_exchange_at!, set_pair_coupling_at!,
    symmetry_equivalent_bonds, remove_periodicity!, modify_exchange_with_truncated_dipole_dipole!,
    get_param, set_param!, get_params, set_params!, ParamSpec

include("Reshaping.jl")
export reshape_supercell, resize_supercell, repeat_periodically, repeat_periodically_as_spiral

include("Entanglement.jl")
export entangle_system

include("Integrators.jl")
export Langevin, ImplicitMidpoint, step!, suggest_timestep

include("Minimization/MinimizeEnergy.jl")
include("Minimization/MinimizeSpiralEnergy.jl")
include("Minimization/LuttingerTisza.jl")
export minimize_energy!, minimize_spiral_energy!, spiral_energy, spiral_energy_per_site

include("MagneticOrdering.jl")
export print_wrapped_intensities, suggest_magnetic_supercell

include("MCIF.jl")
export set_dipoles_from_mcif!

include("FormFactor.jl")
export FormFactor

include("Measurements/MeasureSpec.jl")
include("Measurements/QPoints.jl")
include("Measurements/IntensitiesTypes.jl")
include("Measurements/Broadening.jl")
include("Measurements/RetardedBroadening.jl")
include("Measurements/RotationalAverages.jl")
export ssf_custom, ssf_custom_bm, ssf_perp, ssf_trace, q_space_path, q_space_grid,
    find_qs_along_path, lorentzian, gaussian, powder_average, domain_average

include("SpinWaveTheory/Bogoliubov.jl")
include("SpinWaveTheory/Bosons/Monomials.jl")
include("SpinWaveTheory/Bosons/QuadraticTable.jl")
include("SpinWaveTheory/Bosons/QuadraticEwald.jl")
include("SpinWaveTheory/Bosons/StevensWords.jl")
include("SpinWaveTheory/Bosons/Couplings.jl")
include("SpinWaveTheory/SpinWaveTheory.jl")
include("SpinWaveTheory/Bosons/ExpansionDipole.jl")
include("SpinWaveTheory/Bosons/ExpansionSUN.jl")
include("SpinWaveTheory/Bosons/ObservableWords.jl")
export SpinWaveTheory, excitations, excitations!, dispersion, intensities,
    intensities_bands, intensities_static

include("SpinWaveTheory/SpinWaveTheorySpiral.jl")
export SpinWaveTheorySpiral

include("SpinWaveTheory/Large/HamiltonianOperator.jl")
include("SpinWaveTheory/Large/Lanczos.jl")
include("SpinWaveTheory/Large/SpinWaveTheoryLarge.jl")
export SpinWaveTheoryLarge

include("SpinWaveTheory/Corrections/Corrections.jl")
include("SpinWaveTheory/Corrections/Quadrature.jl")
include("SpinWaveTheory/Corrections/ObservableCorrections.jl")
include("SpinWaveTheory/Corrections/Vacuum.jl")
include("SpinWaveTheory/Corrections/StaticCorrections.jl")
include("SpinWaveTheory/Corrections/ModifiedVacuum.jl")
include("SpinWaveTheory/Corrections/SelfEnergy.jl")
include("SpinWaveTheory/Corrections/CorrectedIntensities.jl")
export corrected_intensities, corrected_energy_per_site,
    corrected_magnetic_moments, boson_density, auto_loop_grid, dressed_poles_on_shell,
    dressed_poles_static, to_one_step_vacuum, to_self_consistent_vacuum,
    variational_energy_per_site

include("SampledCorrelations/SampledCorrelations.jl")
include("SampledCorrelations/CorrelationUtils.jl")
include("SampledCorrelations/CorrelationSampling.jl")
include("SampledCorrelations/PhaseAveraging.jl")
include("SampledCorrelations/DataRetrieval.jl")
export SampledCorrelations, SampledCorrelationsStatic, add_sample!, clone_correlations,
    merge_correlations

include("SCGA/NewtonBacktracking.jl")
include("SCGA/SCGA.jl")
export SCGA, magnetic_susceptibility_per_site

include("MonteCarlo/Samplers.jl")
include("MonteCarlo/BinnedArray.jl")
include("MonteCarlo/ParallelTempering.jl")
include("MonteCarlo/HistogramReweighting.jl")
include("MonteCarlo/WangLandau.jl")
include("MonteCarlo/ParallelWangLandau.jl")
export propose_uniform, propose_flip, propose_delta, @mix_proposals, LocalSampler

include("Binning/Binning.jl")
include("Binning/ExperimentData.jl")
export BinningParameters, load_nxs

include("Fitting.jl")
export squared_error, squared_error_fitted, squared_error_bands, make_loss_fn,
    with_hyperparams, uncertainty_matrix

include("deprecated.jl")


### Initialize package extensions

function is_pkg_loaded(pkg::Symbol)
    return any(k -> Symbol(k.name) == pkg, keys(Base.loaded_modules))
end

extension_fns = [
    # ext/PlottingExt
    :Makie => [:plot_spins!, :plot_spins, :plot_intensities!, :plot_intensities,
               :view_crystal, :view_bz],
    # ext/ExportVTKExt
    :WriteVTK => [:export_vtk],
]

for (_pkg, fns) in extension_fns
    for fn in fns
        @eval function $fn end
        @eval export $fn
    end
end

function __init__()
    # Notify user if extension function requires package import
    if isdefined(Base.Experimental, :register_error_hint)
        Base.Experimental.register_error_hint(MethodError) do io, exc, _argtypes, _kwargs
            fn = Symbol(exc.f)
            for (pkg, fns) in extension_fns
                if in(fn, fns) && !is_pkg_loaded(pkg)
                    pkgstr = (pkg == :Makie) ? "a variant of Makie" : "package $pkg"
                    printstyled(io, "\nImport $pkgstr to enable `$fn`.\n"; bold=true)
                end
            end
        end
    end
end

# Access package extensions with, e.g., Base.get_extension(Sunny, :PlottingExt)


### Precompile workloads

import PrecompileTools as PT
PT.@setup_workload begin
    PT.@compile_workload begin
        # Crystal loading
        latvecs = lattice_vectors(1, 1, 1, 90, 90, 90)
        cryst = Crystal(latvecs, [[1,1,1]/8], 227)
        repr("text/plain", cryst)
        print_symmetry_table(cryst, 0.8; io=devnull)
    end
end

end
