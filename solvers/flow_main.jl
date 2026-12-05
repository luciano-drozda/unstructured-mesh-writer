# Main script of the GPU flow job (tests T13 and T20 for the flow kernels). It runs in a batch job on an A30 node,
# started by batch_launch.jl. The argument is the name of the run. The script rewrites result_NAME.json after every step.
# Part 1: the flow solver on the CPU and on the GPU for the Poiseuille meshes, and the flux identity (T15) on the GPU.
# Part 2: the DFG cylinder benchmark on the GPU, level by level (T13).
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

# A run named only_KEY1+KEY2 runs the parts KEY1 and KEY2 alone. Any other name runs all parts.
const ONLY = startswith(name, "only_") ? split(name[6:end], "+") : nothing

# Run f and store its dictionary under res[key], or the error.
function part!(f, key)
    ONLY === nothing || key in ONLY || return nothing
    res["stage"] = key
    save()
    try
        res[key] = f()
    catch e
        res[key] = Dict{String,Any}("error" => first(sprint(showerror, e, catch_backtrace()), 2500))
    end
    save()
end

# Run nsteps steps on both backends for a Poiseuille mesh and return the differences.
function parity(meshName, dim, nsteps; levels = 0:1)
    out = Dict{String,Any}()
    allMeshes = getmeshes(meshName)
    walls = dim == 2 ? [1, 3] : [3, 4]
    for k in levels
        meshes = allMeshes[1:k + 1]
        Fs = [Flow(be, meshes; nu = 0.1, dt = 2.0, velMarkers = walls, outMarkers = Int[], force = [1.0, 0.0, 0.0]) for be in (cpu, gpu)]
        sts = [[step!(F) for _ = 1:nsteps][end] for F in Fs]
        d(F, k2) = F.be.host(k2 == 1 ? F.ux : k2 == 2 ? F.uy : F.p)
        c = Dict{String,Any}()
        for (lab, k2) in (("ux", 1), ("uy", 2), ("p", 3))
            a = d(Fs[1], k2); b = d(Fs[2], k2)
            c["rel_diff_" * lab] = maximum(abs.(a .- b)) / max(maximum(abs.(a)), 1e-300)
        end
        c["momentum_its_cpu"] = sts[1].momentum; c["momentum_its_gpu"] = sts[2].momentum
        c["pressure_its_cpu"] = sts[1].pressure; c["pressure_its_gpu"] = sts[2].pressure
        c["steps"] = nsteps
        out["level_$k"] = c
    end
    return out
end

part!(() -> parity("flow_poiseuille2d_layers", 2, 20; levels = 0:2), "parity_2d")
part!(() -> parity("flow_poiseuille3d_layers", 3, 10; levels = 0:1), "parity_3d")

part!(() -> begin
    out = Dict{String,Any}()
    for nm in ["flow_poiseuille3d_layers", "flow_dfg5"]
        meshes = getmeshes(nm)[1:2]
        m = meshes[end]
        mk = boundary_markers(m)
        fl = Dict{String,Any}()
        for (lab, be) in (("cpu", cpu), ("gpu", gpu))
            F = Flow(be, meshes; nu = 1.0, dt = 1.0, velMarkers = mk, outMarkers = Int[])
            rng = MersenneTwister(5)
            n = F.Lv.nd
            F.ux = be.dev(rand(rng, n)); F.uy = be.dev(rand(rng, n)); F.uz = be.dev(m.dim == 3 ? rand(rng, n) : zeros(n))
            fl[lab * "_flux"] = boundary_flux(F, mk)
            fl[lab * "_divergence"] = divergence_integral(F)
        end
        fl["gpu_identity_error"] = abs(fl["gpu_flux"] - fl["gpu_divergence"])
        fl["flux_cpu_gpu_diff"] = abs(fl["gpu_flux"] - fl["cpu_flux"])
        out[nm] = fl
    end
    return out
end, "flux_identity")

part!(() -> begin
    out = Dict{String,Any}()
    meshes = getmeshes("flow_dfg5")
    for k in 1:length(meshes)
        r = dfg_run(gpu, meshes[1:k]; maxSteps = 2500, tol = 1e-6)
        out["level_$(k - 1)"] = Dict{String,Any}("nv" => size(meshes[k].pts, 1), "steps" => length(r.hist), "seconds" => r.seconds,
                                                 "c_D" => r.cD, "c_L" => r.cL, "dp" => r.dp, "last_change" => r.hist[end])
        res["dfg"] = out
        save()
        if k <= 2
            rc = dfg_run(cpu, meshes[1:k]; maxSteps = 2500, tol = 1e-6)
            out["level_$(k - 1)"]["cpu_c_D"] = rc.cD; out["level_$(k - 1)"]["cpu_dp"] = rc.dp; out["level_$(k - 1)"]["cpu_steps"] = length(rc.hist)
        end
    end
    return out
end, "dfg")
# Experiment on c_L (DFG 2D-1): SUPG off, pressure stabilization off, both off, and a tighter tolerance.
part!(() -> begin
    out = Dict{String,Any}()
    meshes = getmeshes("flow_dfg5")
    variants = (("tight_tol", 1.0, 1.0, 1e-9, 0:2), ("neither", 0.0, 0.0, 1e-6, 0:1))
    for (lab, supg, pstab, tol, lv) in variants
        rows = Dict{String,Any}()
        for k in lv
            r = dfg_run(gpu, meshes[1:k+1]; maxSteps = 8000, tol = tol, supg = supg, pstab = pstab)
            rows["level_$k"] = Dict{String,Any}("nv" => size(meshes[k+1].pts, 1), "steps" => length(r.hist), "seconds" => r.seconds,
                                                "c_D" => r.cD, "c_L" => r.cL, "dp" => r.dp, "last_change" => r.hist[end])
            out[lab] = rows
            res["cl_experiment"] = out
            save()
        end
    end
    return out
end, "cl_experiment")
# Experiment on c_L (DFG 2D-1): the cylinder polygon. The case flow_dfg5 has a 24-gon on all levels.
# A refined level keeps the polygon of level 0. The cases flow_dfg_b, _c and _d have 50, 102 and 195 vertices
# on the cylinder. Each case has one level fewer for each halving of the size. So its finest level has the
# same size next to the cylinder as level 4 of flow_dfg5. The far field of these cases is coarser.
# The cases flow_dfg_e (57 vertices) and flow_dfg_g (103) have a far field twice as fine.
function polygon_part(names, key)
    return () -> begin
        out = Dict{String,Any}()
        for nm in names
            meshes = getmeshes(nm)
            rows = Dict{String,Any}("cylinder_vertices" => count(==(10), meshes[1].ptMk))
            for k in 1:length(meshes)
                r = dfg_run(gpu, meshes[1:k]; maxSteps = 4000, tol = 1e-6)
                rows["level_$(k - 1)"] = Dict{String,Any}("nv" => size(meshes[k].pts, 1), "steps" => length(r.hist), "seconds" => r.seconds,
                                                          "c_D" => r.cD, "c_L" => r.cL, "dp" => r.dp, "last_change" => r.hist[end])
                out[nm] = rows
                res[key] = out
                save()
            end
        end
        return out
    end
end
part!(polygon_part(("flow_dfg_d", "flow_dfg_c", "flow_dfg_b"), "cl_polygon"), "cl_polygon")
part!(polygon_part(("flow_dfg_g", "flow_dfg_e"), "cl_polygon2"), "cl_polygon2")
# The same cylinder with the hierarchy option boundary: projected.
part!(polygon_part(("flow_dfg5p", "flow_dfg_ep"), "cl_projected"), "cl_projected")
# One more level of the fine far field: 5 levels, the finest has the first height of flow_dfg_ep.
part!(polygon_part(("flow_dfg_ep5",), "cl_projected2"), "cl_projected2")
# Experiments on the gap of c_L (DFG 2D-1, projected boundary). Each part runs variants of the solver or of the far field.
# A variant is a label with the keywords of dfg_run. The levels are the levels of the hierarchy that run.
function variant_part(caseName, variants, levels, key)
    return () -> begin
        out = Dict{String,Any}()
        meshes = getmeshes(caseName)
        for (lab, kw) in variants
            rows = Dict{String,Any}()
            for k in levels
                k + 1 <= length(meshes) || continue
                r = dfg_run(gpu, meshes[1:k+1]; merge((maxSteps = 20000, tol = 1e-6), kw)...)
                rows["level_$k"] = Dict{String,Any}("nv" => size(meshes[k+1].pts, 1), "steps" => length(r.hist), "seconds" => r.seconds,
                                                    "c_D" => r.cD, "c_L" => r.cL, "dp" => r.dp, "last_change" => r.hist[end])
                out[lab] = rows
                res[key] = out
                save()
            end
        end
        return out
    end
end
# The time step. The steady state of the scheme depends on the time step through tau, and through the splitting.
part!(variant_part("flow_dfg_ep5", (("dt_0.1", (dt = 0.1,)), ("dt_0.05", (dt = 0.05,))), 3:4, "cl_dt"), "cl_dt")
# The strength of the SUPG term.
part!(variant_part("flow_dfg_ep5", (("supg_0.5", (supg = 0.5,)), ("supg_0.25", (supg = 0.25,)), ("supg_0", (supg = 0.0,))), 3:4, "cl_supg"), "cl_supg")
# The strength of the pressure stabilization.
part!(variant_part("flow_dfg_ep5", (("pstab_0.5", (pstab = 0.5,)), ("pstab_0.25", (pstab = 0.25,)), ("pstab_0", (pstab = 0.0,))), 3:4, "cl_pstab"), "cl_pstab")
# The stopping rule. The change per step is the test of the time march. A small time step makes the change per step small
# for the same distance from the steady state. These runs use the tolerance 1e-9 with 4 time steps.
part!(variant_part("flow_dfg_ep5", (("dt_0.25_tol_1e-9", (dt = 0.25, tol = 1e-9)), ("dt_1_tol_1e-9", (dt = 1.0, tol = 1e-9))), 3:4, "cl_tol_a"), "cl_tol_a")
part!(variant_part("flow_dfg_ep5", (("dt_0.1_tol_1e-9", (dt = 0.1, tol = 1e-9)), ("dt_0.05_tol_1e-9", (dt = 0.05, tol = 1e-9))), 3:4, "cl_tol_b"), "cl_tol_b")
# The steady state with the tight tolerance and a large time step. The tail of the march is slow, so a small time step needs
# thousands of steps. With dt = 1 or 2 the term (2/dt)^2 of tau is small, and the steady state does not depend on dt.
part!(variant_part("flow_dfg_ep5", (("dt_1_tol_1e-9", (dt = 1.0, tol = 1e-9)), ("dt_2_tol_1e-9", (dt = 2.0, tol = 1e-9))), 0:4, "cl_steady"), "cl_steady")
part!(variant_part("flow_dfg_ep5f", (("dt_1_tol_1e-9", (dt = 1.0, tol = 1e-9)),), 2:4, "cl_steady_fine"), "cl_steady_fine")
part!(variant_part("flow_dfg_ep5c", (("dt_1_tol_1e-9", (dt = 1.0, tol = 1e-9)),), 2:4, "cl_steady_coarse"), "cl_steady_coarse")
part!(variant_part("flow_dfg_ep5", (("supg_0_dt_1_tol_1e-9", (dt = 1.0, tol = 1e-9, supg = 0.0)), ("pstab_0_dt_1_tol_1e-9", (dt = 1.0, tol = 1e-9, pstab = 0.0))), 3:4, "cl_steady_stab"), "cl_steady_stab")
# The far field: the size 0.03 and 0.12 instead of 0.06 in the far field of level 0, with the standard solver.
part!(variant_part("flow_dfg_ep5f", (("standard", NamedTuple()),), 3:4, "cl_far_fine"), "cl_far_fine")
part!(variant_part("flow_dfg_ep5c", (("standard", NamedTuple()),), 2:4, "cl_far_coarse"), "cl_far_coarse")
# Converged runs of the DFG cases (v0.0.64). The time step is 0.1 on every level. The march stops at the change tol. The ladder
# records the values at the first step below 1e-6, 1e-7 and 1e-8, so one run shows how the values depend on the stopping change.
# An extrapolation of the change (stop when the sum of the later changes is small) failed here: on the fine levels a slow
# mode hides under the fast decay for the first 200 steps, and the run stopped there with c_L 3 % to 6 % too low.
function converged_part(cases, kw, levels, key)
    return () -> begin
        out = Dict{String,Any}()
        for nm in cases
            meshes = getmeshes(nm)
            rows = Dict{String,Any}()
            for k in levels
                k + 1 <= length(meshes) || continue
                r = dfg_run(gpu, meshes[1:k+1]; merge((dt = 0.1, maxSteps = 20000, tol = 1e-9, ladder = [1e-6, 1e-7, 1e-8]), kw)...)
                rows["level_$k"] = Dict{String,Any}("nv" => size(meshes[k+1].pts, 1), "steps" => length(r.hist), "seconds" => r.seconds,
                                                    "c_D" => r.cD, "c_L" => r.cL, "dp" => r.dp, "last_change" => r.hist[end],
                                                    "ladder" => [Dict{String,Any}(string(f) => getfield(x, f) for f in keys(x)) for x in r.rungs])
                out[nm] = rows
                res[key] = out
                save()
            end
        end
        return out
    end
end
part!(converged_part(("flow_dfg5", "flow_dfg5p"), NamedTuple(), 0:4, "conv_a"), "conv_a")
part!(converged_part(("flow_dfg_ep", "flow_dfg_e", "flow_dfg_g", "flow_dfg_b", "flow_dfg_c", "flow_dfg_d"), (tol = 1e-8,), 0:4, "conv_b"), "conv_b")
part!(converged_part(("flow_dfg_ep5",), NamedTuple(), 0:4, "conv_ep5"), "conv_ep5")
part!(converged_part(("flow_dfg_ep5c",), NamedTuple(), 2:4, "conv_far_coarse"), "conv_far_coarse")
part!(converged_part(("flow_dfg_ep5f",), (tol = 1e-8,), 2:4, "conv_far_fine"), "conv_far_fine")
part!(converged_part(("flow_dfg_ep5",), (supg = 0.0,), 3:4, "conv_supg0"), "conv_supg0")
part!(converged_part(("flow_dfg_ep5",), (pstab = 0.0,), 3:4, "conv_pstab0"), "conv_pstab0")
# T14 on the GPU: the three cases, all levels that fit the plan.
for (nm, maxLevel) in (("flow_step2d", 3), ("flow_step3d", 2), ("flow_sphere_duct", 2))
    part!(() -> begin
        r = t14_levels(gpu, nm, maxLevel; verbose = false)
        out = Dict{String,Any}("levels" => [Dict{String,Any}(string(k) => getfield(x, k) for k in keys(x)) for x in r])
        for key in (:energy, :pin, :drag)
            j = [getfield(x, key) for x in r]
            length(j) >= 3 && (out["richardson_order_" * string(key)] = richardson(j)[1]; out["richardson_ratio_" * string(key)] = richardson(j)[2])
        end
        return out
    end, "t14_" * nm)
end
# T14 at converged state (v0.0.65). Same time step on every level. The march stops at the change 1e-9.
# The ladder holds the functionals at the first step below 1e-6, 1e-7 and 1e-8.
for (nm, maxLevel) in (("flow_step2d", 3), ("flow_step3d", 2), ("flow_sphere_duct", 2))
    part!(() -> begin
        r = t14_levels(gpu, nm, maxLevel; verbose = false, maxSteps = 30000, tol = 1e-9, ladder = [1e-6, 1e-7, 1e-8])
        rows = [Dict{String,Any}("nv" => x.nv, "steps" => x.steps, "seconds" => x.seconds, "energy" => x.energy, "pin" => x.pin,
                                 "drag" => x.drag, "change" => x.change,
                                 "ladder" => [Dict{String,Any}(string(f) => getfield(g, f) for f in keys(g)) for g in x.ladder]) for x in r]
        out = Dict{String,Any}("levels" => rows)
        for key in (:energy, :pin, :drag)
            j = [getfield(x, key) for x in r]
            length(j) >= 3 && (out["richardson_order_" * string(key)] = richardson(j)[1]; out["richardson_ratio_" * string(key)] = richardson(j)[2])
        end
        return out
    end, "t14c_" * nm)
end
# T16 smoke run: the 3-D channel with layers on the levels 1 and 2 (6 428 and 45 511 vertices), 1000 steps of dt = 0.02 with the
# Smagorinsky constants 0 and 0.1. The history of every 10th step is in the result. The mesh levels are 0 to 2.
for (lev, nm) in ((1, "t16_level1"), (2, "t16_level2"))
    part!(() -> begin
        meshes = getmeshes("flow_channel3d")
        out = Dict{String,Any}("nv" => size(meshes[lev+1].pts, 1))
        for smag in (0.0, 0.1)
            r = channel_run(gpu, meshes[1:lev+1]; nsteps = 1000, smag = smag)
            every = 10:10:length(r.energy)
            out["smag_$smag"] = Dict{String,Any}("seconds" => r.seconds, "energy" => r.energy[every], "vmax" => r.vmax[every],
                                                 "bulk" => r.bulk[every], "nutmax" => r.nutmax[every],
                                                 "energy_min" => minimum(r.energy), "energy_max" => maximum(r.energy),
                                                 "vmax_max" => maximum(r.vmax), "finite" => all(isfinite, r.energy) && all(isfinite, r.vmax),
                                                 "volume" => r.volume)
        end
        return out
    end, nm)
end
# The sphere on 4 levels, with the sphere fixed (frozen) and projected on the fine levels (v0.0.66). The change 1e-8 ends the march.
for nm in ("flow_sphere_duct4", "flow_sphere_duct4p")
    part!(() -> begin
        r = t14_levels(gpu, nm, 3; verbose = false, maxSteps = 30000, tol = 1e-8, ladder = [1e-6, 1e-7])
        rows = [Dict{String,Any}("nv" => x.nv, "steps" => x.steps, "seconds" => x.seconds, "energy" => x.energy, "pin" => x.pin,
                                 "drag" => x.drag, "change" => x.change,
                                 "ladder" => [Dict{String,Any}(string(f) => getfield(g, f) for f in keys(g)) for g in x.ladder]) for x in r]
        out = Dict{String,Any}("levels" => rows)
        for key in (:energy, :pin, :drag)
            j = [getfield(x, key) for x in r]
            length(j) >= 3 && (out["richardson_order_" * string(key)] = richardson(j)[1]; out["richardson_ratio_" * string(key)] = richardson(j)[2])
            length(j) >= 4 && (out["richardson_order_first_" * string(key)] = richardson(j[1:3])[1])
        end
        return out
    end, "t14s_" * nm)
end
res["stage"] = "done"
save()
println(jsonval(res))
