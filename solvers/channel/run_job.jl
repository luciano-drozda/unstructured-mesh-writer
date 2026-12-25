# Main script of the cluster jobs of the channel. It runs on the node. The file job_params.jl sets PARAMS.
# Mode "check": CPU against GPU on small meshes, then mesh, setup and a few timed steps on the large meshes.
# Mode "run": CPU against GPU on small meshes, then one case, from its last state file until the end time or
# the wall-clock budget.
# Meshes and state files stay in $WORK/channel_ckpt, so that a later job continues the run.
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
include(joinpath(SOLVER_DIR, "job_params.jl"))
if !REHEARSAL
    include(joinpath(SOLVER_DIR, "channel_kernels_cuda.jl"))
end
BLAS.set_num_threads(1)

gpu_run() = REHEARSAL ? cpu_run() : Run(true, a -> CUDA.CuArray(a), a -> Array(a), Dict{Symbol,Any}())
say(s...) = (println(stderr, "[", round(Int, time() - T0), " s] ", s...); flush(stderr))

const STORE = REHEARSAL ? joinpath(tempdir(), "channel_ckpt") : joinpath(ENV["WORK"], "channel_ckpt")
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

gather(ch) = (ch.run.host(ch.u1), ch.run.host(ch.p))

# Ten steps on the CPU and on the GPU from the same start. Relative differences of velocity and pressure.
function parity_check(names)
    parity = Dict{String,Any}()
    for name in names
        m = case_mesh(name)
        out = map((cpu_run(), gpu_run())) do run
            ch = ChannelFlow(run, m; dt = PARAMS["dt"])
            set_velocity!(ch, initial_velocity(ch.n, m, 182.088, 15.691))
            for _ in 1:10
                step!(ch)
            end
            (gather(ch)..., ch.force, copy(ch.its))
        end
        (a, b) = out
        parity[name] = Dict("du" => norm(a[1] - b[1]) / norm(a[1]), "dp" => norm(a[2] - b[2]) / norm(a[2]),
                            "force_cpu" => a[3], "force_gpu" => b[3], "its_cpu" => a[4], "its_gpu" => b[4])
        say(name, ": parity du ", parity[name]["du"], " dp ", parity[name]["dp"])
        parity[name]["du"] < 1e-8 || error("parity_check: CPU and GPU differ for $name")
    end
    return parity
end

function check_mode()
    res = Dict{String,Any}("julia" => string(VERSION))
    REHEARSAL || (res["gpu_name"] = CUDA.name(CUDA.device()))
    res["parity"] = parity_check(PARAMS["small"])
    large = Dict{String,Any}(); res["large"] = large
    for name in PARAMS["large"]
        c = Dict{String,Any}(); large[name] = c
        t = time(); m = case_mesh(name); c["mesh_s"] = time() - t
        c["cells"] = size(m.cells, 1); c["max_dihedral"] = m.quality["max_dihedral_deg"]
        t = time(); ch = ChannelFlow(gpu_run(), m; dt = PARAMS["dt"], verbose = true); c["setup_s"] = time() - t
        c["dofs"] = ch.n
        set_velocity!(ch, initial_velocity(ch.n, m, 182.088, 15.691))
        step!(ch); step!(ch)
        t = time()
        for _ in 1:50
            step!(ch)
        end
        REHEARSAL || CUDA.synchronize()
        c["step_s"] = (time() - t) / 50
        c["its"] = copy(ch.its)
        d = diagnostics(ch)
        c["cfl"] = d.cfl; c["divplus"] = d.divplus; c["force"] = ch.force; c["bulk"] = bulk(ch, ch.u1)
        t = time(); sp = channel_planes(m, 182.088); c["planes_s"] = time() - t
        ch.run(moments_kernel, ch.u1, ch.n, ch.sums)
        REHEARSAL || (c["gpu_gb_used"] = (CUDA.totalmem(CUDA.device()) - CUDA.available_memory()) / 2^30)
        say(name, ": ", c["step_s"], " s per step, its ", ch.its, " cfl ", d.cfl)
        ch = nothing; GC.gc(); REHEARSAL || CUDA.reclaim()
    end
    return res
end

function run_mode()
    parity = parity_check(PARAMS["small"])
    name = PARAMS["case"]
    m = case_mesh(name)
    ch = ChannelFlow(gpu_run(), m; dt = PARAMS["dt"], verbose = true)
    state = joinpath(STORE, name * "_" * PARAMS["tag"] * ".state")
    extra = (fsum = 0.0, fn = 0, history = Vector{Vector{Float64}}())
    if isfile(state)
        extra = load_state!(state, ch)
        say("state read: step ", ch.step, " t ", ch.t)
    else
        set_velocity!(ch, initial_velocity(ch.n, m, 182.088, 15.691))
    end
    fsum, fn, history = extra
    sp = channel_planes(m, 182.088)
    say("sample planes ready")
    tstats, tend = PARAMS["t_stats"], PARAMS["t_end"]
    dt = ch.dt
    start_step = ch.step
    tloop = time()
    while ch.t < tend - dt / 2 && time() - T0 < PARAMS["wall"]
        step!(ch)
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
            say("step ", ch.step, " t ", round(ch.t; digits = 3), " force ", round(ch.force; digits = 3), " cfl ",
                round(d.cfl; digits = 3), " vrms ", round(d.vrms; digits = 3), " its ", ch.its,
                " s/step ", round((time() - tloop) / (ch.step - start_step); digits = 3))
            d.cfl < 2.0 || error("run_mode: the CFL estimate is $(d.cfl)")
        end
        ch.step % 2000 == 0 && save_state(state, ch, (fsum = fsum, fn = fn, history = history))
    end
    save_state(state, ch, (fsum = fsum, fn = fn, history = history))
    stride = max(1, cld(length(history), 60))
    res = Dict{String,Any}("parity" => parity, "case" => name, "step" => ch.step, "t" => ch.t, "done" => ch.t >= tend - dt / 2,
                           "dt" => dt, "dofs" => ch.n, "cells" => ch.nc, "nsum" => ch.nsum, "force_samples" => fn,
                           "max_dihedral" => m.quality["max_dihedral_deg"],
                           "steps_this_job" => ch.step - start_step,
                           "s_per_step" => (time() - tloop) / max(1, ch.step - start_step),
                           "history" => history[1:stride:end])
    if ch.nsum > 0
        pr = profiles(sp, ch.run.host(ch.sums), ch.nsum)
        res["force_mean"] = fsum / fn
        res["profiles"] = Dict("y" => pr.y, "U" => pr.U, "uu" => pr.uu, "vv" => pr.vv, "ww" => pr.ww, "uv" => pr.uv)
    end
    return res
end

# Short runs of one case at several time steps, to find the stable step. Each records, every "every" steps, the
# largest velocity components and where they are, and stops when the flow is no longer bounded.
function probe_mode()
    name = PARAMS["case"]
    m = case_mesh(name)
    vdof, n = channel_dofs(size(m.pts, 1), m.allPairs)
    height = zeros(n)
    for v in 1:size(m.pts, 1)
        height[vdof[v]] = min(m.pts[v, 2], 2.0 - m.pts[v, 2]) * 182.088
    end
    out = Dict{String,Any}()
    for dt in PARAMS["dts"]
        ch = ChannelFlow(gpu_run(), m; dt = dt)
        set_velocity!(ch, initial_velocity(ch.n, m, 182.088, 15.691))
        rows = Vector{Vector{Float64}}()
        failed = 0
        for k in 1:round(Int, PARAMS["t_probe"] / dt)
            try
                step!(ch)
            catch e
                failed = k
                break
            end
            if ch.step % PARAMS["every"] == 0
                u = ch.run.host(ch.u1)
                i = argmax(abs.(view(u, :, 2)))
                d = diagnostics(ch)
                push!(rows, [ch.step, d.umax, abs(u[i, 2]), height[i], d.cfl, d.divplus, d.vrms])
                (d.umax < 80) || (failed = k; break)
            end
        end
        out[string(dt)] = Dict("failed_step" => failed, "rows" => rows)
        say("dt ", dt, ": failed at step ", failed, " (0 = bounded)")
        ch = nothing; GC.gc(); REHEARSAL || CUDA.reclaim()
    end
    return out
end

result = PARAMS["mode"] == "check" ? check_mode() : PARAMS["mode"] == "probe" ? probe_mode() : run_mode()
say("done")
println(jsonval(result))
