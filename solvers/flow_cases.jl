# Flow cases shared by the sandbox tests and the cluster jobs: the DFG cylinder benchmark and the T14 cases.
# The benchmark is the test case 2D-1 of Schaefer and Turek (1996): steady, Re = 20.
# The channel is 2.2 by 0.41. The cylinder has the diameter 0.1 and its center is at (0.2, 0.2).
# The inflow is u = 4 Um y (H - y) / H^2 with Um = 0.3. The viscosity is 1e-3 and the density is 1.
# The mean velocity is 2 Um / 3 = 0.2.
# The reference intervals of the paper (Table 3) are c_D 5.57 to 5.59 and c_L 0.0104 to 0.0110.
# The pressure difference between (0.15, 0.2) and (0.25, 0.2) lies in 0.1172 to 0.1176.

# Return the value of the P1 field p (a dof vector of level L) at the point x, or NaN when no cell contains x.
function interpolate_at(L::Level, p, x)
    m = L.m
    for c in 1:L.nc
        v = [m.cells[c, a] for a in 1:3]
        A = [m.pts[v[1], 1] m.pts[v[2], 1] m.pts[v[3], 1]; m.pts[v[1], 2] m.pts[v[2], 2] m.pts[v[3], 2]; 1.0 1.0 1.0]
        w = A \ [x[1], x[2], 1.0]
        all(w .>= -1e-12) && return sum(w[a] * p[L.vdof[v[a]]] for a in 1:3)
    end
    return NaN
end

# Return the coefficients c_D and c_L and the pressure difference of the flow F in the DFG benchmark.
function dfg_values(be, F::Flow)
    Um = 0.3
    react = boundary_reaction(F, [10])
    Ubar = 2 * Um / 3
    p = be.host(F.p)
    dp = interpolate_at(F.Lv, p, [0.15, 0.2]) - interpolate_at(F.Lv, p, [0.25, 0.2])
    return (cD = 2 * react[1] / (Ubar^2 * 0.1), cL = 2 * react[2] / (Ubar^2 * 0.1), dp = dp)
end

# Run the DFG benchmark 2D-1 (Re = 20) to the steady state. The march stops when the change in one step is below tol.
# The list ladder holds larger changes. The result then has the values at the first step below each of them (field rungs).
# The ladder shows how far the values are from the steady state when the march stops early.
function dfg_run(be, meshes; dt = 0.25, maxSteps = 400, tol = 1e-6, verbose = false, pstab = 1.0, supg = 1.0,
                 ladder::Vector{Float64} = Float64[])
    Um = 0.3; H = 0.41
    F = Flow(be, meshes; nu = 1e-3, dt = dt, velMarkers = [1, 3, 4, 10], outMarkers = [2], pstab = pstab, supg = supg)
    set_velocity!(F, [4], x -> [4 * Um * x[2] * (H - x[2]) / H^2, 0.0, 0.0])
    set_velocity!(F, [1, 3, 10], x -> [0.0, 0.0, 0.0])
    rungs = NamedTuple[]
    pending = sort(filter(>(tol), ladder); rev = true)
    t0 = time()
    hist = Float64[]
    t = @elapsed for s in 1:maxSteps
        st = step!(F)
        push!(hist, st.change)
        verbose && @printf("    step %4d  change %.3e  momentum %s  pressure %d\n", s, st.change, string(st.momentum), st.pressure)
        while !isempty(pending) && st.change < pending[1]
            push!(rungs, merge((tol = pending[1], steps = s, seconds = time() - t0), dfg_values(be, F)))
            popfirst!(pending)
        end
        st.change < tol && break
    end
    v = dfg_values(be, F)
    return (F = F, hist = hist, cD = v.cD, cL = v.cL, dp = v.dp, seconds = t, rungs = rungs)
end


# Return the kinetic energy 1/2 u . M u of the velocity of F, with the consistent mass matrix.
function kinetic_energy(F::Flow)
    L = F.Lv
    be = F.be
    t = newvec(L)
    e = 0.0
    for k in 1:F.dim
        u = velocity_component(F, k)
        kcall(be, vec_zero_kernel, t, L.nd)
        apply!(L, u, t; mass = true, masked = false)
        e += 0.5 * vdot(L, u, t)
    end
    return e
end

# Return the mean over the boundary facets with a marker in markers of the P1 dof vector v, weighted by the facet measure.
function facet_average(F::Flow, markers::Vector{Int}, v)
    L = F.Lv
    be = F.be
    sel = [f for f in eachindex(L.facets.mark) if L.facets.mark[f] in markers]
    nf = length(sel)
    d_area = be.alloc(Float64, nf)
    d_nrm = be.alloc(Float64, nf, 3)
    kcall(be, facet_area_kernel, L.d_cvn, be.dev(L.facets.cell[sel]), be.dev(L.facets.opp[sel]), nf, d_area, d_nrm)
    area = be.host(d_area)
    vh = be.host(v)
    fv = L.facets.fv[sel, :]
    tot = 0.0
    for f in 1:nf
        tot += area[f] * sum(vh[L.vdof[fv[f, a]]] for a in 1:L.dim) / L.dim
    end
    return tot / sum(area)
end

# Run a steady case on the meshes. The inlet profile is inflow(x). The walls and obstacles hold zero velocity. Return the
# flow, the history of the change, and the functionals: kinetic energy, mean pressure at the inlet, force on the obstacles.
# The list ladder holds larger changes. The result then has the functionals at the first step below each of them (field rungs).
function steady_case(be, meshes; nu, dt, inlet, inflow, walls, outlet, obstacles = Int[], maxSteps = 1500, tol = 1e-6,
                     ladder::Vector{Float64} = Float64[])
    F = Flow(be, meshes; nu = nu, dt = dt, velMarkers = vcat(inlet, walls, obstacles), outMarkers = outlet)
    set_velocity!(F, inlet, inflow)
    set_velocity!(F, vcat(walls, obstacles), x -> [0.0, 0.0, 0.0])
    values() = (energy = kinetic_energy(F), pin = facet_average(F, inlet, F.p),
                force = isempty(obstacles) ? zeros(3) : boundary_reaction(F, obstacles))
    rungs = NamedTuple[]
    pending = sort(filter(>(tol), ladder); rev = true)
    t0 = time()
    hist = Float64[]
    t = @elapsed for s in 1:maxSteps
        st = step!(F)
        push!(hist, st.change)
        while !isempty(pending) && st.change < pending[1]
            push!(rungs, merge((tol = pending[1], steps = s, seconds = time() - t0), values()))
            popfirst!(pending)
        end
        st.change < tol && break
    end
    v = values()
    return (F = F, hist = hist, seconds = t, energy = v.energy, pin = v.pin, force = v.force, rungs = rungs)
end

# Return the order estimated from three values of a functional on three levels, and the ratio of the two differences.
function richardson(j)
    n = length(j)
    n >= 3 || return (NaN, NaN)
    ratio = (j[n - 1] - j[n - 2]) / (j[n] - j[n - 1])
    return (log2(abs(ratio)), ratio)
end

# The self-convergence cases of T14: the keys are the case names. Each entry holds the mesh config, the markers and the data.
const T14_CASES = Dict(
    "flow_step2d" => (nu = 0.01, dt = 0.1, inlet = [4], outlet = [2], walls = [1, 3, 5, 6], obstacles = Int[],
                      inflow = x -> [4 * (x[2] - 1.0) * (2.0 - x[2]), 0.0, 0.0]),
    "flow_step3d" => (nu = 0.02, dt = 0.1, inlet = [1], outlet = [2], walls = [3, 4, 7, 8], obstacles = Int[],
                      inflow = x -> [4 * (x[2] - 0.5) * (1.0 - x[2]) / 0.25, 0.0, 0.0]),
    "flow_sphere_duct" => (nu = 0.02, dt = 0.1, inlet = [1], outlet = [2], walls = [3, 4, 5, 6], obstacles = [100],
                           inflow = x -> [16 * x[2] * x[3] * (0.5 - x[2]) * (0.5 - x[3]) / 0.5^4, 0.0, 0.0]),
    # The same sphere with 4 levels. The case with p keeps the sphere round on the fine levels (hierarchy boundary: projected).
    "flow_sphere_duct4" => (nu = 0.02, dt = 0.1, inlet = [1], outlet = [2], walls = [3, 4, 5, 6], obstacles = [100],
                            inflow = x -> [16 * x[2] * x[3] * (0.5 - x[2]) * (0.5 - x[3]) / 0.5^4, 0.0, 0.0]),
    "flow_sphere_duct4p" => (nu = 0.02, dt = 0.1, inlet = [1], outlet = [2], walls = [3, 4, 5, 6], obstacles = [100],
                             inflow = x -> [16 * x[2] * x[3] * (0.5 - x[2]) * (0.5 - x[3]) / 0.5^4, 0.0, 0.0]))

# Run the T14 case on the levels 0 to maxLevel and return one named tuple for each level.
function t14_levels(be, name, maxLevel; verbose = true, kw...)
    c = T14_CASES[name]
    meshes = getmeshes(name)
    out = []
    for k in 1:min(length(meshes), maxLevel + 1)
        r = steady_case(be, meshes[1:k]; nu = c.nu, dt = c.dt, inlet = c.inlet, inflow = c.inflow, walls = c.walls,
                        outlet = c.outlet, obstacles = c.obstacles, kw...)
        verbose && @printf("  %-18s level %d  nv %6d  steps %4d  %5.0f s  kinetic energy %.6e  inlet pressure %.6e  drag %.6e  last change %.1e\n",
                           name, k - 1, size(meshes[k].pts, 1), length(r.hist), r.seconds, r.energy, r.pin, r.force[1], r.hist[end])
        push!(out, (nv = size(meshes[k].pts, 1), steps = length(r.hist), seconds = r.seconds, energy = r.energy, pin = r.pin,
                    drag = r.force[1], change = r.hist[end],
                    ladder = [(tol = x.tol, steps = x.steps, energy = x.energy, pin = x.pin, drag = x.force[1]) for x in r.rungs]))
    end
    return out
end

# The smoke run of T16: a 3-D channel with walls at y = 0 and y = 1, periodic in x and z, the bulk velocity 1.
# The start is the laminar profile 6 y (1 - y) with a smooth perturbation of the three components. A body force keeps the bulk velocity.
# The subgrid model is the Smagorinsky model with the constant smag. Return the histories of the kinetic energy, the largest speed,
# the bulk velocity and the largest eddy viscosity, and the end state.
function channel_run(be, meshes; nu = 1 / 3000, dt = 0.02, nsteps = 100, smag = 0.1, amp = 0.2, verbose = false)
    m = meshes[end]
    lx, lz = m.boxLength[1], m.boxLength[3]
    F = Flow(be, meshes; nu = nu, dt = dt, velMarkers = [3, 4], outMarkers = Int[], force = [12 * nu, 0.0, 0.0], smag = smag)
    wall(y) = 4 * y * (1 - y)
    set_initial!(F, x -> [6 * x[2] * (1 - x[2]) + amp * wall(x[2]) * sin(2pi * x[1] / lx) * cos(4pi * x[3] / lz),
                          amp * wall(x[2])^2 * cos(2pi * x[1] / lx) * sin(2pi * x[3] / lz),
                          amp * wall(x[2]) * sin(2pi * x[1] / lx) * sin(2pi * x[3] / lz)])
    set_velocity!(F, [3, 4], x -> [0.0, 0.0, 0.0])
    energy = Float64[]; vmax = Float64[]; bulk = Float64[]; nutmax = Float64[]
    t = @elapsed for s in 1:nsteps
        step!(F)
        bulk_control!(F, 1, 1.0, 12 * nu)
        push!(energy, kinetic_energy(F))
        push!(vmax, maximum(maximum(abs.(be.host(velocity_component(F, k)))) for k in 1:3))
        push!(bulk, bulk_velocity(F, 1))
        push!(nutmax, smag > 0 ? maximum(be.host(F.nut)) : 0.0)
        verbose && @printf("  step %4d  energy %.5f  max |u| %.4f  bulk %.5f  max nut %.2e\n", s, energy[end], vmax[end], bulk[end], nutmax[end])
    end
    return (F = F, energy = energy, vmax = vmax, bulk = bulk, nutmax = nutmax, seconds = t, volume = sum(m.cellVol))
end
