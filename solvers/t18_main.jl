# Main script of test T18, the large Poisson solve. It runs in a batch job on an A30 node, started by
# batch_launch.jl. The argument is the name of the case (config t18_s, t18_m or t18_l).
# Steps: the mesh program makes the levels and the loader reads them. The multigrid is built on the GPU.
# One V-cycle is timed and a manufactured Poisson problem is solved.
# The script rewrites the file result_NAME.json after every step, so a stop leaves the earlier numbers.
using Printf, Random, LinearAlgebra
const SOLVER_DIR = ENV["SOLVER_DIR"]
include(joinpath(SOLVER_DIR, "minijson.jl"))
name = ARGS[1]
res = Dict{String,Any}("name" => name, "stage" => "start", "julia" => string(VERSION))
const RESFILE = joinpath(SOLVER_DIR, "result_$(name).json")
save() = write(RESFILE, jsonval(res) * "\n")
save()

include(joinpath(SOLVER_DIR, "loader.jl"))
include(joinpath(SOLVER_DIR, "core.jl"))
include(joinpath(SOLVER_DIR, "diffusion.jl"))
include(joinpath(SOLVER_DIR, "common.jl"))
include(joinpath(SOLVER_DIR, "core_kernels_cuda.jl"))
gpu = Backend("cuda", a -> CUDA.CuArray(a), a -> Array(a), (T, dims...) -> CUDA.zeros(T, dims...), true,
              Dict{Symbol,Function}())
res["gpu_name"] = CUDA.name(CUDA.device())
res["gpu_total_gb"] = round(CUDA.total_memory() / 2^30; digits = 2)
res["host"] = strip(read(`hostname`, String))
res["cpu_threads"] = Sys.CPU_THREADS
res["host_memory_gb"] = round(Sys.total_memory() / 2^30; digits = 1)

# Return the peak resident memory of this process in GB, from /proc.
function peak_rss_gb()
    for line in eachline("/proc/self/status")
        startswith(line, "VmHWM:") && return round(parse(Int, split(line)[2]) / 2^20; digits = 2)
    end
    return -1.0
end
# Return the GPU memory in use, in GB.
function gpu_used_gb()
    GC.gc(); CUDA.reclaim()
    free = isdefined(CUDA, :free_memory) ? CUDA.free_memory() : CUDA.available_memory()
    return round((CUDA.total_memory() - free) / 2^30; digits = 2)
end

# Run one step. Record its seconds, the peak host memory and the GPU memory, or the error.
function step!(f, label)
    res["stage"] = label
    save()
    try
        res[label * "_seconds"] = @elapsed f()
        res[label * "_peak_rss_gb"] = peak_rss_gb()
        res[label * "_gpu_used_gb"] = gpu_used_gb()
        save()
        return true
    catch e
        res[label * "_error"] = first(sprint(showerror, e, catch_backtrace()), 3000)
        res["failed_at"] = label
        save()
        return false
    end
end

mesh = Ref{Any}(nothing); meshes = Ref{Any}(nothing); mg = Ref{Any}(nothing)
dir = joinpath(SOLVER_DIR, "mesh_" * name)
mkpath(dir)
stem = joinpath(dir, "m")
yf = stem * ".yaml"
cp(joinpath(SOLVER_DIR, "configs", name * ".yaml"), yf; force = true)
ok = step!(() -> run_program(joinpath(SOLVER_DIR, "programs", name * ".jl"), stem), "generate")
if ok
    res["file_gb"] = round(sum(filesize(joinpath(dir, f)) for f in readdir(dir) if endswith(f, ".h5")) / 2^30; digits = 2)
    ok = step!(() -> (meshes[] = read_levels(yf)), "load")
end
if ok
    res["levels"] = [Dict("nv" => size(m.pts, 1), "nc" => size(m.cells, 1)) for m in meshes[]]
    mk = boundary_markers(meshes[][end])
    ok = step!(() -> (mg[] = Multigrid(gpu, meshes[], mk)), "setup")
end
if ok
    L = mg[].levels[end]
    k = length(mg[].levels)
    # one V-cycle and one operator apply on the finest level
    b = newvec(L); x = newvec(L)
    kcall(gpu, vec_fill_kernel, 1.0, b, L.nd)
    ok = step!(() -> begin
        vcycle!(mg[], k, x, b; zeroinit = true); CUDA.synchronize()
        res["vcycle_seconds"] = minimum(@elapsed(begin vcycle!(mg[], k, x, b; zeroinit = true); CUDA.synchronize() end) for _ = 1:3)
        y = newvec(L)
        res["apply_seconds"] = minimum(@elapsed(begin apply!(L, b, y); CUDA.synchronize() end) for _ = 1:5)
    end, "time_vcycle")
end
if ok
    m = meshes[][end]
    uex, f, gr = mms_functions(m.dim)
    r = Ref{Any}(nothing)
    ok = step!(() -> (r[] = solve_poisson(mg[], uex, f, gr; tol = 1e-10, maxit = 60)), "solve")
    if ok
        res["iters"] = r[].iters
        res["residual_history"] = r[].hist
        res["conv_factor"] = conv_factor(r[].hist)
        ok = step!(() -> (res["l2_error"] = error_norms(mg[].levels[end], r[].uv, uex).l2), "error_norm")
    end
end
res["stage"] = ok ? "done" : "failed"
save()
println(jsonval(res))
