# Main script of the profile job of the flow solver on the A30. It runs in a batch job, started by batch_launch.jl.
# It times the phases of a time step on the CPU and on the GPU for the 2-D step and the DFG meshes. It also times one kernel launch.
# The argument is the name of the run. The script rewrites result_NAME.json after every case.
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
include(joinpath(SOLVER_DIR, "flow.jl"))
include(joinpath(SOLVER_DIR, "common.jl"))
include(joinpath(SOLVER_DIR, "flow_cases.jl"))
include(joinpath(SOLVER_DIR, "core_kernels_cuda.jl"))
gpu = Backend("cuda", a -> CUDA.CuArray(a), a -> Array(a), (T, dims...) -> CUDA.zeros(T, dims...), true, Dict{Symbol,Function}())
cpu = cpu_backend()
res["gpu_name"] = CUDA.name(CUDA.device())
res["host"] = strip(read(`hostname`, String))
res["cpu_threads"] = Threads.nthreads()

# Wait for the device. The CPU backend has nothing to wait for.
sync(be) = be.name == "cuda" ? CUDA.synchronize() : nothing

# One time step with a timer around each phase. The code follows step! in flow.jl.
function step_timed!(F::Flow, T::Dict{String,Float64})
    Lv = F.Lv; be = F.be; n = Lv.nd; dim = Lv.dim
    t0 = time()
    lap(key) = (sync(be); t1 = time(); T[key] = get(T, key, 0.0) + (t1 - t0); t0 = t1)
    update_cells!(F)
    lap("update_cells")
    its = Int[]
    delta = [newvec(Lv) for _ in 1:3]
    rhs = newvec(Lv)
    for k in 1:dim
        momentum_residual!(F, k, rhs)
        kcall(be, vec_mul_kernel, Lv.d_mask, rhs, n, rhs)
        lap("momentum_rhs")
        push!(its, bicgstab!(F, delta[k], rhs; tol = 1e-10))
        lap("momentum_solve")
    end
    uOld = [be.host(velocity_component(F, k)) for k in 1:3]
    for k in 1:dim
        kcall(be, vec_axpy_kernel, 1.0, delta[k], velocity_component(F, k), n)
    end
    lap("velocity_copy")
    pl = F.mgP.levels[end]
    r = newvec(pl); t = newvec(pl)
    kcall(be, div_scatter_kernel, Lv.d_cells, Lv.d_vdof, Lv.d_cvn, F.ux, F.uy, F.uz, Lv.nc, Lv.nloc, Lv.dim, t)
    kcall(be, vec_axpy_kernel, -1.0 / F.dt, t, r, n)
    kcall(be, vec_zero_kernel, t, n)
    kcall(be, pstab_scatter_kernel, Lv.d_cells, Lv.d_vdof, Lv.d_cvn, Lv.d_vol, F.tau, F.p, Lv.nc, Lv.nloc, Lv.dim, t)
    kcall(be, vec_axpy_kernel, -F.pstab / F.dt, t, r, n)
    kcall(be, vec_mul_kernel, pl.d_mask, r, n, r)
    phi = newvec(pl)
    lap("pressure_rhs")
    pits = mg_pcg!(F.mgP, phi, r; tol = 1e-10, maxit = 100)[1]
    lap("pressure_solve")
    for k in 1:dim
        kcall(be, vec_zero_kernel, t, n)
        kcall(be, grad_scatter_kernel, Lv.d_cells, Lv.d_vdof, Lv.d_cvn, Lv.d_vol, phi, k, Lv.nc, Lv.nloc, Lv.dim, t)
        kcall(be, vec_mul_kernel, F.mlinv, t, n, t)
        kcall(be, vec_axpy_kernel, -F.dt, t, velocity_component(F, k), n)
    end
    kcall(be, vec_axpy_kernel, 1.0, phi, F.p, n)
    for k in 1:dim
        maximum(abs.(be.host(velocity_component(F, k)) .- uOld[k]))
    end
    lap("update")
    return its, pits
end

# Time one kernel launch (a vector update of a small vector), one dot product, and one matvec on a level.
function launch_times(be, F::Flow)
    n = F.Lv.nd
    x = F.work[1]; y = F.work[2]
    kcall(be, vec_axpy_kernel, 1.0, x, y, n); sync(be)
    nrep = 2000
    t = @elapsed begin
        for _ in 1:nrep
            kcall(be, vec_axpy_kernel, 1.0, x, y, n)
        end
        sync(be)
    end
    td = @elapsed for _ in 1:nrep
        vdot(F.Lv, x, y)
    end
    tm = @elapsed begin
        for _ in 1:nrep
            momentum_apply!(F, x, y)
        end
        sync(be)
    end
    return Dict{String,Any}("axpy_us" => 1e6 * t / nrep, "dot_with_host_copy_us" => 1e6 * td / nrep, "momentum_matvec_us" => 1e6 * tm / nrep)
end

function profile_case(label, be, meshes, makeFlow, nsteps)
    F = makeFlow(be, meshes)
    for _ in 1:3
        step!(F)
    end
    T = Dict{String,Float64}()
    its = Int[]; pits = Int[]
    tot = @elapsed for _ in 1:nsteps
        a, b = step_timed!(F, T)
        append!(its, a); push!(pits, b)
    end
    out = Dict{String,Any}("nv" => F.Lv.nd, "steps" => nsteps, "seconds_per_step" => tot / nsteps,
                           "mean_momentum_its" => sum(its) / length(its), "mean_pressure_its" => sum(pits) / length(pits))
    for (k, v) in T
        out["ms_per_step_" * k] = 1e3 * v / nsteps
    end
    out["launch"] = launch_times(be, F)
    return out
end

step2d(be, meshes) = begin
    c = T14_CASES["flow_step2d"]
    F = Flow(be, meshes; nu = c.nu, dt = c.dt, velMarkers = vcat(c.inlet, c.walls, c.obstacles), outMarkers = c.outlet)
    set_velocity!(F, c.inlet, c.inflow)
    set_velocity!(F, c.walls, x -> [0.0, 0.0, 0.0])
    F
end
dfg(be, meshes) = begin
    Um = 0.3; H = 0.41
    F = Flow(be, meshes; nu = 1e-3, dt = 0.25, velMarkers = [1, 3, 4, 10], outMarkers = [2])
    set_velocity!(F, [4], x -> [4 * Um * x[2] * (H - x[2]) / H^2, 0.0, 0.0])
    set_velocity!(F, [1, 3, 10], x -> [0.0, 0.0, 0.0])
    F
end

for (label, mesh, maker, lv) in (("step2d_level1", "flow_step2d", step2d, 2), ("step2d_level2", "flow_step2d", step2d, 3),
                                 ("dfg_level2", "flow_dfg5", dfg, 3), ("dfg_level3", "flow_dfg5", dfg, 4))
    meshes = getmeshes(mesh)[1:lv]
    for (bl, be) in (("cpu", cpu), ("gpu", gpu))
        res["stage"] = label * "_" * bl
        try
            res[label * "_" * bl] = profile_case(label, be, meshes, maker, 20)
        catch e
            res[label * "_" * bl] = Dict{String,Any}("error" => first(sprint(showerror, e, catch_backtrace()), 1500))
        end
        save()
    end
end
res["stage"] = "done"
save()
println(jsonval(res))
