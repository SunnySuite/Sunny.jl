# OpenBLAS uses a global lock that kills parallel performance over many small
# calculations. This function recommends an alternative or `nothing` if one
# cannot be recommended on this platform. As of Oct 2026:
#   * AppleAccelerate.jl is recommended on Apple ARM and fixes threaded
#     scalability. There may be a slight performance penalty for single-threaded
#     workloads.
#   * MKL.jl is recommended for all x86 processors. Another candidate might be
#     AOCL.jl. Empirical tests suggests that MKL is faster than AOCL on both
#     Intel and AMD x86 processors for multi-threaded, small-matrix workloads.
#   * NVPL BLAS fixes threaded scalability Nvidia ARM. There is a registered
#     NVPL_ll package that users may load manually via libblastrampoline. Our
#     empirical tests show significant slowdown relative to OpenBLAS for
#     single-threaded workloads.
#   * A prototype package ArmPL.jl for generic ARM is available on Github but
#     not registered.
threading_blas_backend() = Sys.isapple() ? :AppleAccelerate : Sys.ARCH === :x86_64 ? :MKL : nothing

"""
    load_blas_for_threading()

Loads and configures the BLAS backend for better scaling over parallel linear
algebra operations. Doing so significantly accelerates Sunny calculations
launched with the `threaded=true` option, e.g., spin wave [`intensities`](@ref).

Julia's default backend, OpenBLAS, employs a global thread lock that can defeat
multi-threaded parallelism. This function replaces OpenBLAS with a
better-scaling alternative (currently MKL or AppleAccelerate) appropriate to the
platform. Additionally, it will call `BLAS.set_num_threads(1)` so that each BLAS
operation spawns no additional threads.
"""
function load_blas_for_threading()
    backend = threading_blas_backend()
    isnothing(backend) &&
        error("Cannot recommend an alternative to OpenBLAS for this platform: ", Sys.MACHINE)

    isnothing(Base.find_package(String(backend))) &&
        error("Backend $backend is recommended; install it in the Julia package manager")

    Base.eval(Main, :(import $backend))
    using_openblas() && error("Imported $backend, but OpenBLAS is still the BLAS backend")

    if BLAS.get_num_threads() > 1
        BLAS.set_num_threads(1)
        println("Loaded $backend and called BLAS.set_num_threads(1)")
    else
        println("Loaded $backend")
    end
    return nothing
end

# Whether OpenBLAS is the library servicing Julia's ILP64 BLAS calls
function using_openblas()
    lib = BLAS.lbt_find_backing_library("zgemm_", :ilp64)
    return !isnothing(lib) && occursin("openblas", lowercase(basename(lib.libname)))
end

# Calls `f(buf, i)` for each `i` in `indices`, where `buf = newbuf()` is a
# buffer owned by the calling task. If `threaded`, spawns one task per thread.
# These dynamically claim blocks of indices from a shared counter, which
# balances the load when indices vary in cost or cores vary in speed (e.g.,
# performance vs. efficiency cores). About 16 blocks per task keeps the load
# balanced, while amortizing the cost of claiming a block. This scheme is
# equivalent to OhMyThreads.jl's `GreedyScheduler(; chunking=true)` with buffers
# held in a `TaskLocalValue`, and performed similarly on benchmarks. Set
# `warn_blas` if `f` calls BLAS with small matrices, to flag the poor thread
# scaling of OpenBLAS. A progress bar labeled `desc` advances per block, unless
# `desc` is nothing.
function foreach_chunked(f, newbuf, indices; threaded, warn_blas=false, desc=nothing)
    if threaded && Threads.nthreads() == 1
        @warn "Option `threaded=true` has no effect here. Restart with `julia --threads=auto`." maxlog=1
    end
    if warn_blas && threaded && using_openblas()
        backend = threading_blas_backend()
        if isnothing(backend)
            @warn "OpenBLAS scales poorly with `threaded=true` (but cannot recommend alternative for $(Sys.MACHINE))" maxlog=1
        else
            @warn "OpenBLAS scales poorly with `threaded=true` (consider loading $backend)" maxlog=1
        end
    end

    n = length(indices)
    ntasks = threaded ? clamp(n, 1, Threads.nthreads()) : 1
    # A single task has no contention to amortize, and advances the progress
    # bar per index
    blocksize = threaded ? max(1, n ÷ 16ntasks) : 1
    next = Threads.Atomic{Int}(1)
    # To animate, the bar must rewrite the line with `\r`, which requires a TTY
    enabled = !isnothing(desc) && stdout isa Base.TTY
    meter = ProgressMeter.Progress(n; desc=something(desc, ""), output=stdout, enabled)
    function work()
        buf = newbuf()
        while (start = Threads.atomic_add!(next, blocksize)) <= n
            stop = min(start + blocksize - 1, n)
            for j in start:stop
                f(buf, indices[j])
            end
            ProgressMeter.next!(meter; step=stop-start+1)
        end
    end

    if threaded
        try
            @sync for _ in 1:ntasks
                Threads.@spawn work()
            end
        catch err
            # Unwrap task failure to preserve its type, e.g., `InstabilityError`
            throw(err isa CompositeException ? first(err).task.exception : err)
        end
    else
        work()
    end
end
