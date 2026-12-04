# Flow tests of the mesh writer with the test flow solver (package S4 of solver_test_plan.md).
# Usage: julia --project=. solvers/test_flow.jl [GROUP ...]
# GROUP is one of: T11 T12 T13 T14 T15.
using Writer, Printf, Random
const SOLVERS = @__DIR__
const REPO = dirname(SOLVERS)
include(joinpath(SOLVERS, "core.jl"))
include(joinpath(SOLVERS, "diffusion.jl"))
include(joinpath(SOLVERS, "flow.jl"))
include(joinpath(SOLVERS, "common.jl"))
include(joinpath(SOLVERS, "flow_cases.jl"))

nFail = 0
nPass = 0
# Count one check. Print a line for each failed check.
function check(name, ok)
    global nFail, nPass
    if ok
        nPass += 1
    else
        nFail += 1
        println("  FAIL: ", name)
    end
end
selected = Set(ARGS)
want(g) = isempty(selected) || g in selected
cpu = cpu_backend()

# ── T11 and T12: Poiseuille flow ─────────────────────────────────────────
# Channel or duct 0 < y < 1, periodic in x (and z in 3-D), driven by the body force f. Exact: u = f y (1 - y) / (2 nu).
function poiseuille(name, dim; nu = 0.1, f = 1.0, dt = 2.0)
    uex = y -> f * y * (1 - y) / (2nu)
    allMeshes = getmeshes(name)
    wall = dim == 2 ? [1] : [3]
    walls = dim == 2 ? [1, 3] : [3, 4]
    out = []
    for k in 1:length(allMeshes)
        meshes = allMeshes[1:k]
        m = meshes[end]
        F = Flow(cpu, meshes; nu = nu, dt = dt, velMarkers = walls, outMarkers = Int[], force = [f, 0.0, 0.0])
        t = @elapsed hist = run_to_steady!(F; tol = 2e-5, maxSteps = 150)
        L = F.Lv
        ux = F.be.host(F.ux); uy = F.be.host(F.uy); uz = F.be.host(F.uz)
        err = maximum(abs(ux[d] - uex(m.pts[L.rep[d], 2])) for d in 1:L.nd) / uex(0.5)
        cross = max(maximum(abs.(uy)), maximum(abs.(uz))) / uex(0.5)
        area = m.boxLength[1] * (dim == 3 ? m.boxLength[3] : 1.0)
        shear = abs(boundary_reaction(F, wall)[1]) / area / (f / 2)
        both = boundary_reaction(F, walls)[1]
        vol = sum(m.cellVol)
        @printf("  %-26s level %d  nv %5d  steps %3d  %3.0f s  error of ux %.2e  cross flow %.1e  wall shear / exact %.5f  walls - body force %.1e\n",
                name, k - 1, size(m.pts, 1), length(hist), t, err, cross, shear, abs(both - f * vol) / (f * vol))
        push!(out, (hist = hist, err = err, cross = cross, shear = shear, balance = abs(both - f * vol) / (f * vol)))
    end
    return out
end

if want("T11")
    println("T11 Poiseuille flow in 2-D")
    for name in ["flow_poiseuille2d_layers", "flow_poiseuille2d_plain"]
        r = poiseuille(name, 2)
        check("T11 $name: the change of the velocity falls below 2e-5", all(x -> x.hist[end] < 2e-5, r))
        check("T11 $name: relative error of ux is 1 percent or less on the finest level", r[end].err <= 1e-2)
        check("T11 $name: the error falls by a factor of 2 or more from the last level but one", r[end - 1].err / r[end].err >= 2)
        check("T11 $name: the wall shear is within 1 percent", abs(r[end].shear - 1) <= 1e-2)
        check("T11 $name: the force on the walls balances the body force (5e-3 on all levels, 1e-3 on the finest)", all(x -> x.balance <= 5e-3, r) && r[end].balance <= 1e-3)
    end
end

if want("T12")
    println("T12 Poiseuille flow in 3-D")
    for name in ["flow_poiseuille3d_layers", "flow_poiseuille3d_plain"]
        r = poiseuille(name, 3)
        check("T12 $name: the change of the velocity falls below 2e-5", all(x -> x.hist[end] < 2e-5, r))
        check("T12 $name: the error of ux falls by a factor of 2 or more from the last level but one", r[end - 1].err / r[end].err >= 2)
        check("T12 $name: the wall shear is within 1 percent", abs(r[end].shear - 1) <= 1e-2)
        check("T12 $name: the force on the walls balances the body force (5e-3 on all levels, 1e-3 on the finest)", all(x -> x.balance <= 5e-3, r) && r[end].balance <= 1e-3)
    end
end

# ── T13: flow around a cylinder in a channel (DFG benchmark 2D-1, see flow_cases.jl) ──
if want("T13")
    println("T13 flow around a cylinder in a channel (DFG 2D-1, Re = 20): reference c_D 5.57-5.59, c_L 0.0104-0.0110, dp 0.1172-0.1176")
    # The estimate of the remaining change on changes that fall by a fixed factor in each step.
    geo = [0.5^s for s in 1:60]
    check("T13: remaining change of a geometric series", abs(remaining_change(geo, 20) - geo[end]) < 1e-12 * 2)
    check("T13: remaining change is Inf for a short list", remaining_change(geo[1:10], 20) == Inf)
    check("T13: remaining change is Inf when the changes grow", remaining_change(reverse(geo), 20) == Inf)
    slow = [0.9979^s for s in 1:400]
    check("T13: remaining change of a slow tail is the change times rho / (1 - rho)", abs(remaining_change(slow, 20) / slow[end] - 0.9979 / 0.0021) < 1e-6)
    meshes = getmeshes("flow_dfg")
    errCD = Float64[]
    for k in 1:length(meshes)
        r = dfg_run(cpu, meshes[1:k]; verbose = false)
        m = meshes[k]
        @printf("  level %d  nv %6d  steps %3d  %4.0f s  c_D %.4f (%.2f%%)  c_L %.5f  dp %.5f (%.2f%%)  last change %.1e\n", k - 1, size(m.pts, 1),
                length(r.hist), r.seconds, r.cD, 100 * (r.cD / 5.58 - 1), r.cL, r.dp, 100 * (r.dp / 0.1174 - 1), r.hist[end])
        push!(errCD, abs(r.cD / 5.58 - 1))
        check("T13 level $(k - 1): the run converges", r.hist[end] < 1e-4)
    end
    # The plan rule: in the published range, or converging toward it over the levels.
    check("T13: the error of c_D falls on every level", all(errCD[i+1] < errCD[i] for i in 1:length(errCD)-1))
    check("T13: the error of c_D on the finest level is 5 percent or less", errCD[end] <= 0.05)
end

# ── T14: self-convergence ────────────────────────────────────────────────
# The sandbox runs the 2-D step on the first 3 levels. The cluster job runs all cases on all levels (flow_main.jl).
if want("T14")
    println("T14 self-convergence of the functionals on the levels of a hierarchy")
    r = t14_levels(cpu, "flow_step2d", 2)
    for (lab, key) in (("kinetic energy", :energy), ("inlet pressure", :pin))
        j = [getfield(x, key) for x in r]
        order, ratio = richardson(j)
        @printf("  %-16s Richardson order %.2f  ratio %.2f\n", lab, order, ratio)
        check("T14 flow_step2d: $lab: the differences between the levels fall", abs(j[3] - j[2]) < abs(j[2] - j[1]))
        check("T14 flow_step2d: $lab: the order is between 0.5 and 3", 0.5 <= order <= 3.0)
    end
end

# ── T15: flux identity ───────────────────────────────────────────────────
# The boundary flux of any P1 velocity equals the integral of its divergence. The velocity is random,
# periodic by construction (one value for each dof).
if want("T15")
    println("T15 flux through the boundary against the integral of the divergence")
    for name in ["triangle_circle", "step_triangle", "tetra_plain", "step_tetra", "lh_channel", "lh_tetra", "layers_tetra_sphere"]
        meshes = getmeshes(name)
        m = meshes[end]
        mk = boundary_markers(m)
        F = Flow(cpu, meshes; nu = 1.0, dt = 1.0, velMarkers = mk, outMarkers = Int[])
        rng = MersenneTwister(5)
        F.ux = rand(rng, F.Lv.nd); F.uy = rand(rng, F.Lv.nd); F.uz = m.dim == 3 ? rand(rng, F.Lv.nd) : zeros(F.Lv.nd)
        flux = boundary_flux(F, mk)
        dv = divergence_integral(F)
        @printf("  %-22s boundary flux %.8f  integral of the divergence %.8f  difference %.1e\n", name, flux, dv, abs(flux - dv))
        check("T15 $name: flux equals the integral of the divergence", abs(flux - dv) <= 1e-12 * max(1.0, abs(dv)) * 10)
    end
end

println("passed: ", nPass, "   failed: ", nFail)
exit(nFail == 0 ? 0 : 1)
