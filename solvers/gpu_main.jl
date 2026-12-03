# Main script of the GPU parity and timing job (tests T19 and T20). It runs on the cluster node.
# For each mesh hierarchy, it makes the mesh with the standalone mesh program.
# It then solves the manufactured problem of T05 on the CPU and on the GPU. It records the difference of the two
# solutions, the iteration counts, the Galerkin product error on the GPU and the times.
# The argument "rehearsal" runs without CUDA: the "GPU" is the CPU. It tests the file set.
using Printf, Random, LinearAlgebra
const SOLVER_DIR = ENV["SOLVER_DIR"]
include(joinpath(SOLVER_DIR, "minijson.jl"))
const REHEARSAL = !isempty(ARGS) && ARGS[1] == "rehearsal"
res = Dict{String,Any}("rehearsal" => REHEARSAL, "julia" => string(VERSION))

include(joinpath(SOLVER_DIR, "loader.jl"))
include(joinpath(SOLVER_DIR, "core.jl"))
include(joinpath(SOLVER_DIR, "diffusion.jl"))
include(joinpath(SOLVER_DIR, "common.jl"))

if REHEARSAL
    gpu = cpu_backend()
else
    include(joinpath(SOLVER_DIR, "core_kernels_cuda.jl"))
    gpu = Backend("cuda", a -> CUDA.CuArray(a), a -> Array(a), (T, dims...) -> CUDA.zeros(T, dims...), true,
                  Dict{Symbol,Function}())
    res["gpu_name"] = CUDA.name(CUDA.device())
    res["gpu_memory_gb"] = round(CUDA.totalmem(CUDA.device()) / 2^30; digits = 1)
end
cpu = cpu_backend()

# Return the best time of f over reps calls, in seconds.
function besttime(f, reps)
    best = Inf
    for _ = 1:reps
        t = time_ns(); f(); best = min(best, (time_ns() - t) / 1e9)
    end
    return best
end

cases = Dict{String,Any}()
res["cases"] = cases
for name in ["hier_triangle_circle", "hier_kuhn", "hier_tetra_sphere", "lh_channel", "lh_cylinder", "lh_tetra"]
    c = Dict{String,Any}()
    cases[name] = c
    try
        c["mesh_seconds"] = @elapsed (meshes = getmeshes(name))
        m = meshes[end]
        c["digest"] = mesh_digest(m)
        c["levels"] = length(meshes)
        c["nv_finest"] = size(m.pts, 1)
        mk = boundary_markers(m)
        uex, f, gr = mms_functions(m.dim)
        mgc = mgof(meshes, mk; be = cpu)
        mgg = mgof(meshes, mk; be = gpu)
        rc = solve_poisson(mgc, uex, f, gr)
        rg = solve_poisson(mgg, uex, f, gr)
        c["iters_cpu"] = rc.iters
        c["iters_gpu"] = rg.iters
        c["rel_diff"] = maximum(abs.(rc.uv .- rg.uv)) / maximum(abs.(rc.uv))
        c["l2_error_cpu"] = error_norms(mgc.levels[end], rc.uv, uex).l2
        c["l2_error_gpu"] = error_norms(mgg.levels[end], rg.uv, uex).l2
        c["galerkin_gpu"] = maximum(galerkin_error(mgg, k) for k in 2:length(meshes))
        c["setup_seconds_cpu"] = besttime(() -> mgof(meshes, mk; be = cpu), 2)
        c["setup_seconds_gpu"] = besttime(() -> mgof(meshes, mk; be = gpu), 2)
        c["solve_seconds_cpu"] = besttime(() -> solve_poisson(mgc, uex, f, gr), 2)
        c["solve_seconds_gpu"] = besttime(() -> solve_poisson(mgg, uex, f, gr), 3)
    catch e
        c["error"] = first(sprint(showerror, e, catch_backtrace()), 2500)
    end
end
# Patch tests T01 and T04 on the GPU: a linear solution must be exact in the nodes.
patches = Dict{String,Any}()
res["patches"] = patches
for name in ["triangle_circle", "tetra_plain", "kuhn_main", "step_tetra", "layers_channel", "layers_cylinder", "layers_tetra_sphere"]
    c = Dict{String,Any}()
    patches[name] = c
    try
        meshes = getmeshes(name)
        m = meshes[end]
        a = [0.0, 1.1, 0.0]
        a[1] = m.periodic[1] ? 0.0 : 0.6
        m.dim == 3 && (a[3] = m.periodic[3] ? 0.0 : -0.4)
        uex = linear(0.1, a)
        mk = boundary_markers(m)
        rg = solve_poisson(mgof(meshes, mk; be = gpu), uex, x -> 0.0, linear_grad(a))
        rc = solve_poisson(mgof(meshes, mk; be = cpu), uex, x -> 0.0, linear_grad(a))
        c["nodal_error_gpu"] = error_norms(mgof(meshes, mk; be = gpu).levels[end], rg.uv, uex).max
        c["nodal_error_cpu"] = error_norms(mgof(meshes, mk; be = cpu).levels[end], rc.uv, uex).max
        c["iters_gpu"] = rg.iters
        c["rel_diff"] = maximum(abs.(rc.uv .- rg.uv)) / maximum(abs.(rc.uv))
        c["nv"] = size(m.pts, 1)
        c["digest"] = mesh_digest(m)
    catch e
        c["error"] = first(sprint(showerror, e, catch_backtrace()), 2500)
    end
end
println(jsonval(res))
