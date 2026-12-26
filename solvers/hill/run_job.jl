# Main script of the cluster jobs of the periodic hill. It runs on the node. The file job_params.jl sets PARAMS.
# Mode "check": CPU against GPU on the small mesh, then mesh, setup and short timed runs of the large mesh at
# the time steps of PARAMS["dts"].
# Mode "run": CPU against GPU on the small mesh, then the large case from its last state file until the end
# time or the wall-clock budget.
# Meshes and state files stay in $WORK/hill_ckpt, so that a later job continues the run.
# The argument "rehearsal" runs on the CPU, without CUDA.
using Printf, Random, LinearAlgebra, SparseArrays, Serialization
const SOLVER_DIR = ENV["SOLVER_DIR"]
const T0 = time()
const REHEARSAL = !isempty(ARGS) && ARGS[1] == "rehearsal"
include(joinpath(SOLVER_DIR, "minijson.jl"))
include(joinpath(SOLVER_DIR, "loader.jl"))
include(joinpath(SOLVER_DIR, "kernels.jl"))
include(joinpath(SOLVER_DIR, "amg.jl"))
include(joinpath(SOLVER_DIR, "channel.jl"))
include(joinpath(SOLVER_DIR, "hill.jl"))
include(joinpath(SOLVER_DIR, "job_params.jl"))
if !REHEARSAL
    include(joinpath(SOLVER_DIR, "channel_kernels_cuda.jl"))
end
BLAS.set_num_threads(1)

gpu_run() = REHEARSAL ? cpu_run() : Run(true, a -> CUDA.CuArray(a), a -> Array(a), Dict{Symbol,Any}())
say(s...) = (println(stderr, "[", round(Int, time() - T0), " s] ", s...); flush(stderr))

const STORE = REHEARSAL ? joinpath(tempdir(), "hill_ckpt") : joinpath(ENV["WORK"], "hill_ckpt")
mkpath(STORE)

# Make the mesh of the case name (once) and load it.
function case_mesh(name)
    h5 = joinpath(STORE, name * ".h5")
    if !isfile(h5) || get(PARAMS, "new_mesh", false)
        mod = Module(:Program)
        Base.include(mod, joinpath(SOLVER_DIR, "programs", name * ".jl"))
        redirect_stdout(stderr) do
            Base.invokelatest(mod.main, joinpath(STORE, name))
        end
    end
    m = Base.invokelatest(load_mesh, h5)
    say(name, ": ", size(m.cells, 1), " cells, largest dihedral angle ", m.quality["max_dihedral_deg"])
    return m
end

# Ten steps on the CPU and on the GPU from the same start. Relative differences of velocity and pressure.
function parity_check(name)
    m = case_mesh(name)
    out = map((cpu_run(), gpu_run())) do run
        ch = HillFlow(run, m; dt = PARAMS["dt"])
        start_hill!(ch, m)
        for _ in 1:10
            step!(ch)
        end
        (ch.run.host(ch.u1), ch.run.host(ch.p), ch.force, copy(ch.its))
    end
    (a, b) = out
    res = Dict("du" => norm(a[1] - b[1]) / norm(a[1]), "dp" => norm(a[2] - b[2]) / norm(a[2]),
               "force_cpu" => a[3], "force_gpu" => b[3], "its_cpu" => a[4], "its_gpu" => b[4])
    say(name, ": parity du ", res["du"], " dp ", res["dp"])
    res["du"] < 1e-8 || error("parity_check: CPU and GPU differ")
    return res
end

function check_mode()
    res = Dict{String,Any}("julia" => string(VERSION))
    REHEARSAL || (res["gpu_name"] = CUDA.name(CUDA.device()))
    res["parity"] = parity_check(PARAMS["small"])
    name = PARAMS["case"]
    t = time(); m = case_mesh(name); res["mesh_s"] = time() - t
    res["cells"] = size(m.cells, 1); res["max_dihedral"] = m.quality["max_dihedral_deg"]
    # Short runs at several time steps, each from the same start, to find a stable step.
    probes = Dict{String,Any}(); res["probes"] = probes
    for dt in PARAMS["dts"]
        t = time(); ch = HillFlow(gpu_run(), m; dt = dt, verbose = true); res["setup_s"] = time() - t
        res["dofs"] = ch.n; res["ubulk"] = ch.ubulk
        start_hill!(ch, m)
        rows = Vector{Vector{Float64}}()
        failed = 0
        for _ in 1:5
            step!(ch)
        end
        t = time()
        for k in 1:round(Int, PARAMS["t_probe"] / dt)
            try
                step!(ch)
            catch
                failed = k
                break
            end
            if ch.step % 50 == 0
                d = diagnostics(ch)
                push!(rows, [ch.t, ch.force, d.cfl, d.umax, ch.its[1], ch.its[2]])
                say("dt ", dt, " t ", round(ch.t; digits = 3), " cfl ", round(d.cfl; digits = 3), " umax ",
                    round(d.umax; digits = 3), " its ", ch.its)
                (d.umax < 4) || (failed = k; break)
            end
        end
        REHEARSAL || CUDA.synchronize()
        step_s = (time() - t) / max(1, ch.step - 5)
        stride = max(1, cld(length(rows), 30))
        probes[string(dt)] = Dict("failed_step" => failed, "step_s" => step_s, "rows" => rows[1:stride:end])
        say("dt ", dt, ": failed at step ", failed, " (0 = bounded), ", step_s, " s per step")
        if res["cells"] > 0 && dt == PARAMS["dts"][end]
            t = time(); hill_sampling(m); res["sampling_s"] = time() - t
        end
        ch = nothing; GC.gc(); REHEARSAL || CUDA.reclaim()
    end
    res["host_gb_peak"] = Sys.maxrss() / 2^30
    return res
end

function run_mode()
    parity = parity_check(PARAMS["small"])
    name = PARAMS["case"]
    m = case_mesh(name)
    GC.gc()
    ch = HillFlow(gpu_run(), m; dt = PARAMS["dt"], verbose = true)
    say("host memory peak after setup ", round(Sys.maxrss() / 2^30; digits = 1), " GiB")
    state = joinpath(STORE, name * "_" * PARAMS["tag"] * ".state")
    extra = (fsum = 0.0, fn = 0, history = Vector{Vector{Float64}}())
    if isfile(state)
        extra = load_state!(state, ch)
        say("state read: step ", ch.step, " t ", ch.t)
    else
        start_hill!(ch, m)
    end
    fsum, fn, history = extra
    sp = hill_sampling(m)
    say("sample lines ready")
    tstats, tend = PARAMS["t_stats"], PARAMS["t_end"]
    dt = ch.dt
    start_step = ch.step
    tloop = time()
    failed = ""           # why the run stopped early, when the flow is no longer bounded
    while ch.t < tend - dt / 2 && time() - T0 < PARAMS["wall"]
        try
            step!(ch)
        catch e
            failed = sprint(showerror, e)
            break
        end
        if ch.t > tstats
            fsum += ch.force; fn += 1
            if ch.step % PARAMS["sample_every"] == 0
                ch.run(moments_kernel, ch.u1, ch.n, ch.sums)
                ch.nsum += 1
            end
        end
        if ch.step % 200 == 0 || ch.step == 20
            d = diagnostics(ch)
            push!(history, [ch.t, ch.force, d.cfl, d.vrms, d.wrms, d.divplus, ch.its[1], ch.its[2], d.umax])
            say("step ", ch.step, " t ", round(ch.t; digits = 3), " force ", round(ch.force; digits = 5), " cfl ",
                round(d.cfl; digits = 3), " wrms ", round(d.wrms; digits = 4), " its ", ch.its,
                " s/step ", round((time() - tloop) / (ch.step - start_step); digits = 3))
            if !(d.cfl < 2.0)
                failed = "the CFL estimate is $(d.cfl)"
                break
            end
        end
        ch.step % 4000 == 0 && save_state(state, ch, (fsum = fsum, fn = fn, history = history))
    end
    # a broken state is not saved, so that the last good one stays
    isempty(failed) && save_state(state, ch, (fsum = fsum, fn = fn, history = history))
    stride = max(1, cld(length(history), 90))
    res = Dict{String,Any}("parity" => parity, "case" => name, "step" => ch.step, "t" => ch.t,
                           "done" => ch.t >= tend - dt / 2, "failed" => failed, "dt" => dt, "dofs" => ch.n, "cells" => ch.nc,
                           "nsum" => ch.nsum, "force_samples" => fn, "t_stats" => tstats,
                           "max_dihedral" => m.quality["max_dihedral_deg"], "steps_this_job" => ch.step - start_step,
                           "s_per_step" => (time() - tloop) / max(1, ch.step - start_step),
                           "history" => history[1:stride:end], "host_gb_peak" => Sys.maxrss() / 2^30)
    if ch.nsum > 0 && isempty(failed)
        res["force_mean"] = fsum / fn
        res["profiles"] = hill_profiles(sp, ch.run.host(ch.sums), ch.nsum)
    end
    return res
end

result = PARAMS["mode"] == "check" ? check_mode() : run_mode()
say("done")
println(jsonval(result))
