# Tests of the mesh writer with the test solvers (solver_test_plan.md). This file runs the
# tests that fit on the CPU, on small meshes. The kernels run as plain Julia functions.
# Usage: julia --project=. solvers/test_solvers.jl [GROUP ...]
# GROUP is one of: T01 T02 T03 T04 T05 ... Without a group, every test runs.
using Writer, Printf, Random
const SOLVERS = @__DIR__
const REPO = dirname(SOLVERS)
include(joinpath(SOLVERS, "core.jl"))
include(joinpath(SOLVERS, "diffusion.jl"))
include(joinpath(SOLVERS, "common.jl"))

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

# Test selection from the command line.
selected = Set(ARGS)
want(g) = isempty(selected) || g in selected
cpu = cpu_backend()

# ── T01: patch test ──────────────────────────────────────────────────────
if want("T01")
    println("T01 patch test: linear solution, Dirichlet on the whole boundary")
    cases = ["triangle_plain", "triangle_circle", "triangle_rectangle", "equilateral_plain", "gridsplit_slash",
             "gridsplit_alternate", "gridsplit_stretched_symmetric", "step_triangle", "step_gridsplit",
             "tetra_plain", "kuhn_main", "kuhn_alternate_layers", "kuhn_stretched_onesided", "step_tetra"]
    for name in cases
        meshes = getmeshes(name)
        m = meshes[end]
        mk = boundary_markers(m)
        a = [0.7, -1.3, 0.4]
        a[m.dim + 1:3] .= 0.0
        uex = linear(0.25, a)
        mg = mgof(meshes, mk)
        r = solve_poisson(mg, uex, x -> 0.0, linear_grad(a))
        en = error_norms(mg.levels[end], r.uv, uex)
        @printf("  %-32s dim %d  nv %6d  its %3d  max error %.2e\n", name, m.dim, size(m.pts, 1), r.iters, en.max)
        check("T01 $name: nodal error", en.max <= 1e-8)
    end
end


# Return the markers of the obstacles and the step: every marker above the box sides.
inner_markers(m) = [k for k in boundary_markers(m) if k > (m.dim == 2 ? 4 : 6)]
side_markers(m) = [k for k in boundary_markers(m) if k <= (m.dim == 2 ? 4 : 6)]

# ── T02: Neumann patch test ──────────────────────────────────────────────
if want("T02")
    println("T02 Neumann patch test: linear solution, flux data on part of the boundary")
    cases = ["triangle_circle", "triangle_rectangle", "step_triangle", "step_gridsplit", "hier_triangle_circle",
             "step_tetra", "step_kuhn", "hier_tetra_sphere"]
    for name in cases
        meshes = getmeshes(name)
        m = meshes[end]
        a = [0.7, -1.3, 0.4]
        a[m.dim + 1:3] .= 0.0
        uex = linear(0.25, a)
        inner = inner_markers(m)
        sides = side_markers(m)
        # variant A: flux data on the obstacles and the step, Dirichlet data on the box sides
        if !isempty(inner)
            mg = mgof(meshes, sides)
            r = solve_poisson(mg, uex, x -> 0.0, linear_grad(a); neumann = inner)
            en = error_norms(mg.levels[end], r.uv, uex)
            @printf("  %-24s A: Neumann on %-12s its %3d  max error %.2e\n", name, string(inner), r.iters, en.max)
            check("T02 $name A: nodal error", en.max <= 1e-8)
        end
        # variant B: flux data on one box side, Dirichlet data on the rest
        nm = sides[1]
        mg = mgof(meshes, [k for k in sort(unique(vcat(sides, inner))) if k != nm])
        r = solve_poisson(mg, uex, x -> 0.0, linear_grad(a); neumann = [nm])
        en = error_norms(mg.levels[end], r.uv, uex)
        @printf("  %-24s B: Neumann on %-12s its %3d  max error %.2e\n", name, string([nm]), r.iters, en.max)
        check("T02 $name B: nodal error", en.max <= 1e-8)
    end
end

# ── T03: data identities ─────────────────────────────────────────────────
if want("T03")
    println("T03 divergence theorem, face normals, lumped mass, vertex markers")
    cases = ["triangle_circle", "step_triangle", "layers_channel", "layers_cylinder", "layers_step",
             "tetra_plain", "step_tetra", "step_kuhn", "hier_tetra_sphere", "layers_tetra_sphere"]
    for name in cases
        meshes = getmeshes(name)
        m = meshes[1]
        dim = m.dim
        F = boundary_facets(m; skipPeriodic = false)
        vol = sum(m.cellVol)
        # for u = x_i, the sum over the boundary of x_i n_j dS is the volume times delta_ij
        G = zeros(3, 3)
        onfacet = falses(size(m.pts, 1))
        for f in eachindex(F.cell)
            c = F.cell[f]; o = F.opp[f]
            nv = [m.cvn[c, o, k] for k in 1:3]
            xm = zeros(3)
            for a in 1:dim
                xm .+= m.pts[F.fv[f, a], :] ./ dim
                onfacet[F.fv[f, a]] = true
            end
            for i in 1:3, j in 1:3
                G[i, j] += nv[j] * xm[i]
            end
        end
        errG = maximum(abs.(G[1:dim, 1:dim] .- vol .* [i == j ? 1.0 : 0.0 for i in 1:dim, j in 1:dim])) / vol
        check("T03 $name: divergence theorem", errG <= 1e-12)
        # 3-D: the order of the vertices of a face gives the outward area vector of the cell
        if dim == 3
            worst = 0.0
            for f in 1:size(m.faceVerts, 1)
                p1 = m.pts[m.faceVerts[f, 1], :]; p2 = m.pts[m.faceVerts[f, 2], :]; p3 = m.pts[m.faceVerts[f, 3], :]
                nf = 0.5 .* cross(p2 .- p1, p3 .- p1)
                c = m.faceCell[f]
                F3 = boundary_facets(m; skipPeriodic = false)
                o = F3.opp[f]
                nc = [m.cvn[c, o, k] for k in 1:3]
                worst = max(worst, maximum(abs.(nf .- nc)) / (norm(nc) + 1e-300))
            end
            check("T03 $name: face vertex order gives the outward area vector", worst <= 1e-10)
            check("T03 $name: every boundary face has a marker", all(>(0), m.faceMk))
        end
        # The dual volume of a vertex is the sum of the cell measures divided by dim + 1.
        # A periodic image holds the sum over all images, so the images share one value.
        nvt = size(m.pts, 1)
        local_dual = zeros(nvt)
        for c in 1:size(m.cells, 1), a in 1:dim + 1
            local_dual[m.cells[c, a]] += m.cellVol[c] / (dim + 1)
        end
        vdof, rep, nd = build_dofs(nvt, m.allPairs)
        merged = zeros(nd)
        for v in 1:nvt
            merged[vdof[v]] += local_dual[v]
        end
        check("T03 $name: vertex volumes are the merged dual volumes", maximum(abs.(m.vertexVol .- merged[vdof])) <= 1e-12 * vol)
        check("T03 $name: one vertex volume for each dof sums to the volume", abs(sum(m.vertexVol[rep]) - vol) <= 1e-12 * vol)
        # lumped mass integrates a linear field that is periodic in the periodic directions
        co = [m.periodic[k] ? 0.0 : [1.1, -0.7, 0.5][k] for k in 1:dim]
        u = [0.3 + sum(co[k] * m.pts[v, k] for k in 1:dim) for v in 1:nvt]
        intCells = sum(m.cellVol[c] * sum(u[m.cells[c, a]] for a in 1:dim + 1) / (dim + 1) for c in 1:size(m.cells, 1))
        intVert = sum(m.vertexVol[rep] .* u[rep])
        check("T03 $name: vertex volumes integrate a linear field", abs(intVert - intCells) <= 1e-12 * abs(intCells))
        # the vertices with a marker are the vertices of the marked boundary facets
        check("T03 $name: vertex markers match the boundary facets", (m.ptMk .> 0) == onfacet)
        @printf("  %-22s divergence error %.1e\n", name, errG)
    end
end

# ── T04: periodic patch test ─────────────────────────────────────────────
if want("T04")
    println("T04 periodic patch test")
    for name in ["layers_channel", "layers_cylinder", "layers_tetra_sphere"]
        meshes = getmeshes(name)
        m = meshes[end]
        dim = m.dim
        # the pairs differ by a box length in the periodic directions and by 0 otherwise
        worst = 0.0
        for r in 1:size(m.allPairs, 1)
            d = m.pts[m.allPairs[r, 1], :] .- m.pts[m.allPairs[r, 2], :]
            for k in 1:dim
                shifts = m.periodic[k] ? [0.0, m.boxLength[k], -m.boxLength[k]] : [0.0]
                worst = max(worst, minimum(abs.(d[k] .- shifts)))
            end
        end
        check("T04 $name: periodic pairs differ by box lengths", worst <= 1e-9)
        a = [0.0, 1.1, 0.0]
        a[1] = m.periodic[1] ? 0.0 : 0.6
        dim == 3 && (a[3] = m.periodic[3] ? 0.0 : -0.4)
        uex = linear(0.1, a)
        mg = mgof(meshes, [k for k in boundary_markers(m)])
        r = solve_poisson(mg, uex, x -> 0.0, linear_grad(a))
        en = error_norms(mg.levels[end], r.uv, uex)
        pairErr = maximum(abs.(r.uv[m.allPairs[:, 1]] .- r.uv[m.allPairs[:, 2]]))
        @printf("  %-22s its %3d  max error %.2e  pair mismatch %.1e  pair spread %.1e\n", name, r.iters, en.max, pairErr, worst)
        check("T04 $name: nodal error", en.max <= 1e-8)
        check("T04 $name: values at periodic pairs agree", pairErr <= 1e-12)
    end
end

# ── T05: manufactured solution and order of convergence ──────────────────
if want("T05")
    println("T05 manufactured solution on the levels of the hierarchies")
    for name in ["hier_triangle_circle", "hier_gridsplit_stretched", "hier_kuhn", "hier_tetra_sphere"]
        meshes = getmeshes(name)
        dim = meshes[1].dim
        uex, f, gr = mms_functions(dim)
        errs = Float64[]
        for k in 1:length(meshes)
            mg = mgof(meshes[1:k], boundary_markers(meshes[k]))
            r = solve_poisson(mg, uex, f, gr)
            en = error_norms(mg.levels[end], r.uv, uex)
            push!(errs, en.l2)
            @printf("  %-26s level %d  nv %6d  its %2d  L2 error of u_h - I u %.3e\n", name, k - 1, size(meshes[k].pts, 1), r.iters, en.l2)
        end
        for k in 2:length(errs)
            order = log2(errs[k - 1] / errs[k])
            @printf("  %-26s order %d to %d: %.2f\n", name, k - 2, k - 1, order)
            check("T05 $name: the error falls from level $(k - 2) to $(k - 1)", order >= 0.5)
            k == length(errs) && check("T05 $name: order on the finest pair is 1.6 or more", order >= 1.6)
        end
    end
end

# ── T06: distance cross-check ────────────────────────────────────────────
# Solve -Laplace(phi) = 1 with phi = 0 on the walls. The distance is
# sqrt(|grad phi|^2 + 2 phi) - |grad phi|. It is exact for parallel plates.
function poisson_distance(meshes, walls)
    mg = mgof(meshes, walls)
    L = mg.levels[end]
    be = L.be
    r = solve_poisson(mg, x -> 0.0, x -> 1.0, x -> zeros(3))
    de = be.dev(r.uv)
    g = be.alloc(Float64, L.nc, 3)
    kcall(be, cell_grad_kernel, L.d_cells, L.d_cvn, L.d_vol, de, L.nc, L.nloc, L.dim, g)
    mean = be.alloc(Float64, L.nc)
    kcall(be, cell_mean_kernel, L.d_cells, de, L.nc, L.nloc, mean)
    gh = be.host(g); mh = be.host(mean)
    gn = [sqrt(gh[c, 1]^2 + gh[c, 2]^2 + gh[c, 3]^2) for c in 1:L.nc]
    return [sqrt(gn[c]^2 + 2.0 * mh[c]) - gn[c] for c in 1:L.nc]
end

if want("T06")
    println("T06 wall distance from a Poisson solution against layers/wall_distance_cell")
    for (name, walls, tolMax, tolMed) in [("lh_channel", [1, 3], 0.03, 0.01), ("layers_channel", [1, 3], 0.03, 0.02),
                                          ("lh_cylinder", [1, 3, 10], 0.05, 0.15)]
        meshes = getmeshes(name)
        m = meshes[end]
        est = poisson_distance(meshes, walls)
        ref = m.layers.wallDistanceCell
        rel = abs.(est .- ref) ./ max.(ref, 1e-12)
        near = ref .< 0.15
        # On a curved wall the layer data hold the distance to the true circle, and the solver sees the polygon.
        # The relative difference is then large for centroids that touch the circle, so the near-wall limit
        # of that case is an absolute difference. The Poisson formula is also only approximate near a curved wall.
        nearErr = name == "lh_cylinder" ? abs.(est .- ref)[near] : rel[near]
        @printf("  %-16s max relative difference %.3f, median %.4f, near the wall (distance < 0.15): max %.3f %s\n",
                name, maximum(rel), sort(rel)[div(end, 2)], maximum(nearErr), name == "lh_cylinder" ? "(absolute)" : "(relative)")
        check("T06 $name: median relative difference", sort(rel)[div(end, 2)] <= tolMed)
        check("T06 $name: near-wall maximum", maximum(nearErr) <= tolMax)
    end
end

# ── T07 and T17: layer data and y+ ───────────────────────────────────────
if want("T07")
    println("T07 layer data on the levels of layer hierarchies, and a priori y+")
    for name in ["lh_channel", "lh_cylinder", "lh_tetra"]
        meshes = getmeshes(name)
        childFactor = meshes[1].dim == 2 ? 4 : 8
        for k in 1:length(meshes)
            m = meshes[k]
            cl = Int.(m.layers.cellLayer)
            wd = m.layers.wallDistanceCell
            thick = maximum(r.thickness for r in m.layers.records)
            # a layer cell lies inside the layer, and the layer cells are the cells with cell_layer > 0
            check("T07 $name level $(k - 1): layer cells lie within the thickness", all(wd[cl .> 0] .<= thick * (1 + 1e-9)))
            # one record: the layer number means the same on every wall, so the mean distance grows with it
            if length(m.layers.records) == 1
                check("T07 $name level $(k - 1): the mean distance grows with the layer number",
                      issorted([sum(wd[cl .== j]) / count(==(j), cl) for j in 1:maximum(cl) if count(==(j), cl) > 0]))
            end
            if k > 1
                c0 = Int.(meshes[k - 1].layers.cellLayer)
                ok = all(count(==(j), cl) == childFactor * count(==(j), c0) for j in 0:maximum(c0))
                check("T07 $name level $(k - 1): children inherit the layer number", ok)
            end
        end
        # a priori y+ for a friction Reynolds number of 180 and the half height of the box. The finest level keeps
        # the first height of the config. The vertices of the first row lie at that distance from a flat wall.
        m = meshes[end]
        fh = m.layers.records[1].firstHeight
        half = m.boxLength[2] / 2
        vd = m.layers.wallDistance
        row1 = minimum(vd[vd .> 1e-3 * fh])
        # the cells that touch the wall form the first sublayer of the finest level
        wallCell = [any(vd[m.cells[c, :]] .< 1e-12) for c in 1:size(m.cells, 1)]
        ratio = sum(m.layers.wallDistanceCell[wallCell]) / count(wallCell) / fh
        @printf("  %-12s finest level: first height %.4f, first vertex row at %.4f, mean centroid distance of the wall cells / first height %.2f, y+ of the first row %.2f\n",
                name, fh, row1, ratio, fh * 180.0 / half)
        if name != "lh_cylinder"
            check("T17 $name: the first vertex row lies at the first height", abs(row1 - fh) <= 1e-6 * fh)
            check("T17 $name: the mean centroid distance of the wall cells is 0.3 to 0.7 of the first height", 0.3 <= ratio <= 0.7)
        end
    end
end

# ── T08: multigrid on layers ─────────────────────────────────────────────
function layer_text(template, fh)
    txt = read(joinpath(SOLVERS, "cases", template * ".yaml"), String)
    return replace(txt, r"first_height: [0-9.]+" => "first_height: $fh")
end

if want("T08")
    println("T08 multigrid convergence on layer meshes with growing aspect ratio")
    for (template, walls) in [("lh_channel", [1, 3]), ("lh_tetra", [3, 4])]
        for fh in (template == "lh_channel" ? [0.05, 0.025, 0.0125, 0.005, 0.0025] : [0.08, 0.05, 0.025, 0.0125])
            key = "$(template)_fh$fh"
            meshes = meshes_from_text(key, layer_text(template, fh))
            m = meshes[end]
            mg = mgof(meshes, walls)
            L = mg.levels[end]
            r = solve_poisson(mg, x -> 0.0, x -> 1.0, x -> zeros(3); tol = 1e-10)
            @printf("  %-10s first height %.3f  nv %6d  aspect ratio %7.1f  its %3d  factor %.3f\n", template, fh,
                    L.nv, m.quality["layer_max_aspect_ratio"], r.iters, conv_factor(r.hist))
            check("T08 $key: the multigrid converges", r.hist[end] < 1e-10 && conv_factor(r.hist) < 0.9)
        end
    end
end

# ── T09: Galerkin product ────────────────────────────────────────────────
if want("T09")
    println("T09 Galerkin product P' A_fine P = A_coarse")
    for name in ["hier_triangle_circle", "hier_gridsplit_stretched", "hier_kuhn", "hier_tetra_sphere",
                 "lh_channel", "lh_cylinder", "lh_tetra"]
        meshes = getmeshes(name)
        mg = mgof(meshes, boundary_markers(meshes[end]))
        check("T09 $name: periodic images have the same parents", mg.inconsistent == 0)
        for k in 2:length(meshes)
            e = galerkin_error(mg, k)
            @printf("  %-26s levels %d to %d: relative difference %.1e\n", name, k - 2, k - 1, e)
            check("T09 $name levels $(k - 2) to $(k - 1): Galerkin product", e <= 1e-12)
        end
        # The dense factor of the coarsest level and the conjugate gradient solve of that level give the same V-cycle.
        L = mg.levels[end]
        rhs = L.be.dev(L.mask .* [sin(0.7 * i) for i in 1:L.nd])
        x1 = newvec(L); x2 = newvec(L)
        vcycle!(mg, length(mg.levels), x1, rhs; zeroinit = true)
        saved = mg.coarseFactor
        mg.coarseFactor = nothing
        vcycle!(mg, length(mg.levels), x2, rhs; zeroinit = true)
        mg.coarseFactor = saved
        dv = maximum(abs.(x1 .- x2)) / max(maximum(abs.(x2)), 1e-300)
        @printf("  %-26s V-cycle with the dense factor against conjugate gradients: relative difference %.1e\n", name, dv)
        check("T09 $name: the dense coarse solve gives the V-cycle of the conjugate gradient solve", saved !== nothing && dv <= 1e-9)
    end
end

println("passed: ", nPass, "   failed: ", nFail)
exit(nFail == 0 ? 0 : 1)
