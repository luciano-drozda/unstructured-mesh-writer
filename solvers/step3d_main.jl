# Smoke run of the flow solver on a 3-D mesh of a box with a step, with three bodies on faces and layers (v0.0.93).
# The case is flow_wall3d_step, with 2 levels and a projected boundary. The job runs on an A30 node, or on the CPU with STEP_LOCAL=1.
# Part parity: 10 steps on both backends for each level, and the difference of the fields.
# Part march: 60 steps on the GPU on the finest level, with the largest speed, the kinetic energy and the change of the last step.
# The script prints one JSON line.
using Printf, Random, LinearAlgebra
const SOLVER_DIR = get(ENV, "SOLVER_DIR", @__DIR__)
const LOCAL = get(ENV, "STEP_LOCAL", "0") == "1"
include(joinpath(SOLVER_DIR, "minijson.jl"))
res = Dict{String,Any}("julia" => string(VERSION), "case" => "flow_wall3d_step")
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

# Return a flow on the meshes. The inflow at the marker 1 is a plug of speed 0.3. The step, the floor, the other walls and the three bodies have no slip.
function make_flow(be, meshes; dt)
    F = Flow(be, meshes; nu = 1e-2, dt = dt, velMarkers = [1, 3, 4, 5, 6, 7, 8, 100, 101, 102], outMarkers = [2])
    set_velocity!(F, [1], x -> [0.3, 0.0, 0.0])
    set_velocity!(F, [3, 4, 5, 6, 7, 8, 100, 101, 102], x -> [0.0, 0.0, 0.0])
    return F
end

try
    lev = getmeshes("flow_wall3d_step")
    res["levels"] = length(lev)
    res["cells"] = [size(m.cells, 1) for m in lev]
    par = Dict{String,Any}()
    for k in 0:length(lev) - 1
        meshes = lev[1:k + 1]
        Fs = [make_flow(be, meshes; dt = 0.25) for be in (cpu, gpu)]
        sts = [[step!(F) for _ = 1:10][end] for F in Fs]
        c = Dict{String,Any}()
        for (name, f) in (("ux", F -> F.ux), ("uy", F -> F.uy), ("uz", F -> F.uz), ("p", F -> F.p))
            a = Fs[1].be.host(f(Fs[1])); b = Fs[2].be.host(f(Fs[2]))
            c["rel_diff_" * name] = maximum(abs.(a .- b)) / max(maximum(abs.(a)), 1e-300)
            c["finite_" * name] = all(isfinite, b)
        end
        c["momentum_its_cpu"] = sts[1].momentum; c["momentum_its_gpu"] = sts[2].momentum
        c["pressure_its_cpu"] = sts[1].pressure; c["pressure_its_gpu"] = sts[2].pressure
        par["level_$k"] = c
    end
    res["parity"] = par
    F = make_flow(gpu, lev; dt = 0.25)
    t = @elapsed (st = [step!(F) for _ = 1:60][end])
    ux = F.be.host(F.ux); uy = F.be.host(F.uy); uz = F.be.host(F.uz)
    res["march"] = Dict{String,Any}("steps" => 60, "seconds" => t, "last_change" => st.change,
                                    "max_speed" => maximum(sqrt.(ux .^ 2 .+ uy .^ 2 .+ uz .^ 2)), "kinetic_energy" => kinetic_energy(F),
                                    "momentum_its" => st.momentum, "pressure_its" => st.pressure)
catch e
    res["error"] = first(sprint(showerror, e, catch_backtrace()), 3000)
end
println(jsonval(res))
