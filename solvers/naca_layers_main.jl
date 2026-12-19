# Smoke run of the flow solver on a mesh with boundary layers on a polygon body (v0.0.73): a NACA 0012 airfoil at 5 degrees in a channel.
# The case is flow_naca_layers: 3 levels, layers on the airfoil and on the channel walls. The job runs on an A30 node, or on the CPU with NACAL_LOCAL=1.
# Part parity: 20 steps on both backends for each level, and the difference of the fields.
# Part steady: the march to the steady state on the GPU for each level, with the coefficients c_D and c_L of the chord.
# The script prints one JSON line.
using Printf, Random, LinearAlgebra
const SOLVER_DIR = get(ENV, "SOLVER_DIR", @__DIR__)
const LOCAL = get(ENV, "NACAL_LOCAL", "0") == "1"
include(joinpath(SOLVER_DIR, "minijson.jl"))
res = Dict{String,Any}("julia" => string(VERSION), "case" => "flow_naca_layers")
LOCAL || include(joinpath(SOLVER_DIR, "loader.jl"))
include(joinpath(SOLVER_DIR, "core.jl"))
include(joinpath(SOLVER_DIR, "diffusion.jl"))
include(joinpath(SOLVER_DIR, "flow.jl"))
include(joinpath(SOLVER_DIR, "common.jl"))
include(joinpath(SOLVER_DIR, "flow_cases.jl"))
cpu = cpu_backend()
if LOCAL
    gpu = cpu
    res["gpu_name"] = "none (local run on the CPU)"
else
    include(joinpath(SOLVER_DIR, "core_kernels_cuda.jl"))
    gpu = Backend("cuda", a -> CUDA.CuArray(a), a -> Array(a), (T, dims...) -> CUDA.zeros(T, dims...), true, Dict{Symbol,Function}())
    res["gpu_name"] = CUDA.name(CUDA.device())
end
res["host"] = strip(read(`hostname`, String))
const CHORD = 0.2
const UM = 0.3
const H = 0.41

# Return a flow on the meshes with the inflow of the DFG channel.
function make_flow(be, meshes; dt)
    F = Flow(be, meshes; nu = 1e-3, dt = dt, velMarkers = [1, 3, 4, 10], outMarkers = [2])
    set_velocity!(F, [4], x -> [4 * UM * x[2] * (H - x[2]) / H^2, 0.0, 0.0])
    set_velocity!(F, [1, 3, 10], x -> [0.0, 0.0, 0.0])
    return F
end

try
    lev = getmeshes("flow_naca_layers")
    res["levels"] = length(lev)
    res["cells"] = [size(m.cells, 1) for m in lev]
    par = Dict{String,Any}()
    for k in 0:length(lev) - 1
        meshes = lev[1:k + 1]
        Fs = [make_flow(be, meshes; dt = 0.25) for be in (cpu, gpu)]
        sts = [[step!(F) for _ = 1:20][end] for F in Fs]
        c = Dict{String,Any}()
        for (lab, f) in (("ux", F -> F.ux), ("uy", F -> F.uy), ("p", F -> F.p))
            a = Fs[1].be.host(f(Fs[1])); b = Fs[2].be.host(f(Fs[2]))
            c["rel_diff_" * lab] = maximum(abs.(a .- b)) / max(maximum(abs.(a)), 1e-300)
            c["finite_" * lab] = all(isfinite, b)
        end
        c["momentum_its_cpu"] = sts[1].momentum; c["momentum_its_gpu"] = sts[2].momentum
        par["level_$k"] = c
    end
    res["parity"] = par
    st = Dict{String,Any}()
    Ubar = 2 * UM / 3
    for k in 0:length(lev) - 1
        r = dfg_run(gpu, lev[1:k + 1]; dt = 1.0, tol = 1e-8, maxSteps = 400)
        # dfg_run gives the coefficients for the length 0.1. The coefficients of the chord are in proportion.
        st["level_$k"] = Dict{String,Any}("steps" => length(r.hist), "seconds" => r.seconds, "last_change" => r.hist[end],
                                         "cD_chord" => r.cD * 0.1 / CHORD, "cL_chord" => r.cL * 0.1 / CHORD)
    end
    res["steady"] = st
catch e
    res["error"] = first(sprint(showerror, e, catch_backtrace()), 3000)
end
println(jsonval(res))
