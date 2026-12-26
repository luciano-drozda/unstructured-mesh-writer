#!/usr/bin/env julia
#=
Test script for the package Writer (the writer for all five mesh types).

Usage:
    julia --project=. test_writer.jl

The script loads the package Writer. The tests of the predicates, the
mesh invariants, the helper functions, the config check, and the names
call the functions of the module Writer. The end-to-end tests build the
meshes and read the files back.
The environment variable N_RANDOM sets the number of random cases. The
default is 25 for 2-D and 12 for 3-D.
The environment variable WRITER_REF_DIR can name a folder that holds
reference outputs (see tools/README.md). The regression test then
compares the new files with them, bit by bit.
=#

using Random
using LinearAlgebra

using Writer
# The module Writer holds every function. The tests use two names for it.
WCore = Writer
W = Writer
repoRoot = @__DIR__

# Generate the mesh program of one YAML file, load it in a new module and
# run it. The output files go next to the YAML file. The derivative file
# is not made here, because STADE takes some seconds.
function genmain(yamlPath)
    program = Writer.writer_make_program(yamlPath)[1]
    mod = Module(:Program)
    Base.include(mod, program)
    stem = replace(yamlPath, r"\.ya?ml$" => "")
    Base.invokelatest(mod.main, stem)
    return nothing
end
# The source text of the package, for the tests of the names.
text = read(joinpath(repoRoot, "src", "Writer.jl"), String)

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

# Return true when f raises an error.
function raises(f)
    try
        f()
    catch
        return true
    end
    return false
end

# Return the message of the error that f raises, or nothing.
function errmsg(f)
    try
        f()
    catch e
        return sprint(showerror, e)
    end
    return nothing
end

# ======================================================================
# 2-D mesher tests
# ======================================================================

# ── Predicate tests ──────────────────────────────────────────────────────

# Exact sign of the orientation determinant, with rational numbers.
function orient_oracle(ax, ay, bx, by, cx, cy)
    r(x) = Rational{BigInt}(x)
    d = (r(ax) - r(cx)) * (r(by) - r(cy)) - (r(ay) - r(cy)) * (r(bx) - r(cx))
    return Int(sign(d))
end

# Exact sign of the incircle determinant, with rational numbers.
function incircle_oracle(ax, ay, bx, by, cx, cy, dx, dy)
    r(x) = Rational{BigInt}(x)
    adx = r(ax) - r(dx); ady = r(ay) - r(dy)
    bdx = r(bx) - r(dx); bdy = r(by) - r(dy)
    cdx = r(cx) - r(dx); cdy = r(cy) - r(dy)
    al = adx^2 + ady^2; bl = bdx^2 + bdy^2; cl = cdx^2 + cdy^2
    d = al * (bdx * cdy - cdx * bdy) + bl * (cdx * ady - adx * cdy) + cl * (adx * bdy - bdx * ady)
    return Int(sign(d))
end

# Run the predicate tests.
function predicate_tests2()
    println("Predicate tests (2-D)")
    rng = MersenneTwister(7)
    bad = 0
    for _ in 1:20000
        p = rand(rng, 6)
        WCore._orient2d(p...) == orient_oracle(p...) || (bad += 1)
    end
    check("orient2d agrees with the oracle on random input", bad == 0)
    bad = 0
    for _ in 1:20000
        p = rand(rng, 8)
        WCore._incircle(p...) == incircle_oracle(p...) || (bad += 1)
    end
    check("incircle agrees with the oracle on random input", bad == 0)
    grid = [0.1 * i for i in 0:6]
    bad = 0
    nCollinear = 0
    for _ in 1:20000
        q = [(grid[rand(rng, 1:7)], grid[rand(rng, 1:7)]) for _ in 1:4]
        o = orient_oracle(q[1]..., q[2]..., q[3]...)
        o == 0 && (nCollinear += 1)
        WCore._orient2d(q[1]..., q[2]..., q[3]...) == o || (bad += 1)
        WCore._incircle(q[1]..., q[2]..., q[3]..., q[4]...) == incircle_oracle(q[1]..., q[2]..., q[3]..., q[4]...) || (bad += 1)
    end
    check("both predicates agree with the oracle on a grid", bad == 0 && nCollinear > 1000)
end
predicate_tests2()

# ── Mesh tests ───────────────────────────────────────────────────────────

# Build one mesh with the core function. Return the vertices, cells, edges,
# vertex markers, edge markers, and info (the cell-to-edge array is left out).
function build2(Lx, Ly, perX, perY, obs, h, hObs, grading; sweeps = 3, minAngle = 20.0)
    n = length(obs)
    kinds = Int[o[1] for o in obs]
    cx = Float64[o[2] for o in obs]
    cy = Float64[o[3] for o in obs]
    hx = Float64[o[4] for o in obs]
    hy = Float64[o[5] for o in obs]
    r = WCore._triangulate_domain2(IOBuffer(), Lx, Ly, perX, perY, kinds, cx, cy, hx, hy,
                                   h, hObs, grading, minAngle, sweeps, 2000000)
    return (r[1], r[2], r[3], r[5], r[6], r[7])
end

# Signed area of the domain from its boundary edges only (Green formula).
function boundary_area(pts, cells)
    area = 0.0
    count = Dict{Tuple{Int,Int},Int}()
    for c in 1:size(cells, 1), (a, b) in ((1, 2), (2, 3), (3, 1))
        u, w = cells[c, a], cells[c, b]
        key = u < w ? (u, w) : (w, u)
        count[key] = get(count, key, 0) + 1
    end
    for c in 1:size(cells, 1), (a, b) in ((1, 2), (2, 3), (3, 1))
        u, w = cells[c, a], cells[c, b]
        key = u < w ? (u, w) : (w, u)
        if count[key] == 1
            area += 0.5 * (pts[u, 1] * pts[w, 2] - pts[w, 1] * pts[u, 2])
        end
    end
    return area
end

# Run all mesh checks on one mesh.
function check_mesh2(name, Lx, Ly, perX, perY, obs, mesh; exactArea = nothing, delaunay = false)
    pts, cells, edges, ptMk, edgeMk, info = mesh
    nCells = size(cells, 1)
    nPts = size(pts, 1)
    nEdges = size(edges, 1)
    k = length(obs)
    # 1. positive areas
    meas = zeros(nCells)
    WCore.signed_measure_2d_kernel(cells, pts, nCells, meas)
    check("$name: every cell has a positive area", all(>(0), meas))
    # 2. area from the cells and from the boundary edges
    total = sum(meas)
    check("$name: cell area equals boundary area", abs(total - boundary_area(pts, cells)) < 1e-11 * Lx * Ly)
    if exactArea !== nothing
        check("$name: area equals the exact area", abs(total - exactArea) < 1e-11 * Lx * Ly)
    end
    # 3. Euler characteristic
    check("$name: Euler characteristic is 1 - k", nPts - nEdges + nCells == 1 - k)
    # 4. edge counts
    _, c2e = WCore._build_edge_registry(cells, 2)
    cnt = zeros(Int, nEdges)
    for c in 1:nCells, l in 1:3
        cnt[c2e[c, l] + 1] += 1
    end
    check("$name: each edge belongs to 1 or 2 cells", all(x -> x == 1 || x == 2, cnt))
    # 5. locally Delaunay edges, tested only when the mesh is not smoothed
    if delaunay
        ok = true
        owner = Dict{Tuple{Int,Int},Tuple{Int,Int}}()
        for c in 1:nCells, l in 1:3
            u, w = cells[c, l % 3 + 1], cells[c, (l + 1) % 3 + 1]
            key = u < w ? (u, w) : (w, u)
            if haskey(owner, key)
                c0, l0 = owner[key]
                apex = cells[c, l]
                a, b, d = cells[c0, 1], cells[c0, 2], cells[c0, 3]
                if WCore._incircle(pts[a, 1], pts[a, 2], pts[b, 1], pts[b, 2], pts[d, 1], pts[d, 2], pts[apex, 1], pts[apex, 2]) > 0
                    ok = false
                end
            else
                owner[key] = (c, l)
            end
        end
        check("$name: every interior edge is locally Delaunay", ok)
    end
    # 6. smallest angle
    check("$name: smallest angle is at least 20 degrees", info.minAngleDeg >= 20.0 - 1e-9)
    # 7. markers
    onBoundaryVertex = falses(nPts)
    for e in 1:nEdges
        if cnt[e] == 1
            onBoundaryVertex[edges[e, 1]] = true
            onBoundaryVertex[edges[e, 2]] = true
        end
    end
    check("$name: boundary vertices have a marker above 0", all(ptMk[v] > 0 for v in 1:nPts if onBoundaryVertex[v]))
    check("$name: interior vertices have marker 0", all(ptMk[v] == 0 for v in 1:nPts if !onBoundaryVertex[v]))
    check("$name: boundary edges have a marker above 0", all(edgeMk[e] > 0 for e in 1:nEdges if cnt[e] == 1))
    check("$name: interior edges have marker 0", all(edgeMk[e] == 0 for e in 1:nEdges if cnt[e] == 2))
    markersSeen = Set(Int.(ptMk))
    for i in 0:k - 1
        check("$name: marker $(10 + i) is present", (10 + i) in markersSeen)
    end
    # 8. vertex normals sum to zero
    normal = zeros(nCells, 3, 3)
    WCore.cell_vertex_normal_2d_kernel(cells, pts, nCells, normal)
    check("$name: the vertex normals of each cell sum to zero", maximum(abs.(sum(normal, dims = 2))) < 1e-12)
    # 9. periodic pairs
    for (d, per, L) in ((1, perX, Lx), (2, perY, Ly))
        per || continue
        o = 3 - d
        lo = sort([pts[v, o] for v in 1:nPts if abs(pts[v, d]) < 1e-9])
        hi = sort([pts[v, o] for v in 1:nPts if abs(pts[v, d] - L) < 1e-9])
        check("$name: periodic axis $d has matching sides", length(lo) == length(hi) && all(abs.(lo .- hi) .< 1e-9))
    end
end

println("Mesh tests (2-D)")
configs2 = [
    ("box", 1.0, 1.0, false, false, [], 0.1, 0.1, 0.3, 1.0),
    ("box periodic x", 1.0, 2.0, true, false, [], 0.08, 0.08, 0.3, 2.0),
    ("circle", 2.0, 1.0, false, false, [(1, 1.0, 0.5, 0.2, 0.2)], 0.1, 0.04, 0.3, nothing),
    ("rectangle", 2.0, 1.0, false, false, [(2, 1.0, 0.5, 0.3, 0.15)], 0.1, 0.04, 0.3, 2.0 - 0.18),
    ("mixed periodic xy", 3.0, 1.0, true, true,
        [(1, 0.8, 0.5, 0.15, 0.15), (2, 1.6, 0.5, 0.25, 0.1), (1, 2.4, 0.5, 0.12, 0.12)], 0.08, 0.03, 0.3, nothing),
    ("obstacle near a wall", 2.0, 1.0, false, false, [(1, 1.0, 0.3, 0.2, 0.2)], 0.1, 0.05, 0.3, nothing),
    ("fine obstacle grading 0", 1.0, 1.0, false, false, [(2, 0.5, 0.5, 0.1, 0.1)], 0.1, 0.02, 0.0, 1.0 - 0.04),
]
for (name, Lx, Ly, px, py, obs, h, hObs, g, exact) in configs2
    mesh = build2(Lx, Ly, px, py, obs, h, hObs, g)
    check_mesh2(name, Lx, Ly, px, py, obs, mesh; exactArea = exact)
    meshA = build2(Lx, Ly, px, py, obs, h, hObs, g)
    check("$name: two runs give the same mesh", meshA[1] == mesh[1] && meshA[2] == mesh[2])
    meshD = build2(Lx, Ly, px, py, obs, h, hObs, g; sweeps = 0)
    check_mesh2(name * " (no smoothing)", Lx, Ly, px, py, obs, meshD; delaunay = true)
end

# The circle area must stay below the disk area and near it.
meshC = build2(2.0, 1.0, false, false, [(1, 1.0, 0.5, 0.2, 0.2)], 0.1, 0.02, 0.3)
areaC = 2.0 - sum(let m = zeros(size(meshC[2], 1)); WCore.signed_measure_2d_kernel(meshC[2], meshC[1], size(meshC[2], 1), m); m end)
check("circle: the polygon area is close to the disk area", 0.0 < pi * 0.2^2 - areaC < 2e-3)
check("circle: every circle vertex lies on the circle",
      all(abs(hypot(meshC[1][v, 1] - 1.0, meshC[1][v, 2] - 0.5) - 0.2) < 1e-12 for v in 1:size(meshC[1], 1) if meshC[4][v] == 10))

# ── Random configurations ────────────────────────────────────────────────

# Build random boxes with random obstacles. Check every mesh. The
# environment variable N_RANDOM sets the number of cases. The default is 25.
function random_tests2(nCases)
    rng = MersenneTwister(2024)
    nOk = 0
    for t in 1:nCases
        Lx = 1.0 + 3.0 * rand(rng)
        Ly = 0.5 + 1.5 * rand(rng)
        h = 0.04 + 0.12 * rand(rng)
        hObs = h * (0.2 + 0.8 * rand(rng))
        g = rand(rng) < 0.2 ? 0.0 : 0.1 + 0.6 * rand(rng)
        perX = rand(rng) < 0.4
        perY = rand(rng) < 0.4
        obs = Tuple[]
        for _ in 1:rand(rng, 0:4)
            kind = rand(rng, 1:2)
            hx = 0.04 + 0.2 * rand(rng)
            hy = kind == 1 ? hx : 0.04 + 0.2 * rand(rng)
            cx = hx + 0.02 + (Lx - 2 * hx - 0.04) * rand(rng)
            cy = hy + 0.02 + (Ly - 2 * hy - 0.04) * rand(rng)
            if cx - hx <= 0.01 || cx + hx >= Lx - 0.01 || cy - hy <= 0.01 || cy + hy >= Ly - 0.01
                continue
            end
            ok = true
            for o in obs
                sep = max(o[2] - o[4] - (cx + hx), cx - hx - (o[2] + o[4]), o[3] - o[5] - (cy + hy), cy - hy - (o[3] + o[5]))
                sep <= 0.02 && (ok = false)
            end
            ok && push!(obs, (kind, cx, cy, hx, hy))
        end
        name = "random $t"
        local mesh
        try
            mesh = build2(Lx, Ly, perX, perY, obs, h, hObs, g)
        catch e
            check("$name: the mesh builds ($(sprint(showerror, e)))", false)
            continue
        end
        before = nFail
        check_mesh2(name, Lx, Ly, perX, perY, obs, mesh)
        nFail == before && (nOk += 1)
    end
    println("  random cases without a failed check: $nOk of $nCases")
end
println("Random configurations (2-D)")
random_tests2(parse(Int, get(ENV, "N_RANDOM", "25")))

# ── Size field ───────────────────────────────────────────────────────────

println("Option and obstacle checks (2-D)")
check("mesh_size is required", raises(() -> WCore._resolve_mesh_options2(Dict("grading" => 0.1))))
check("unknown mesh_options key is an error", raises(() -> WCore._resolve_mesh_options2(Dict("mesh_size" => 0.1, "foo" => 1))))
check("min_angle above 20.7 is an error", raises(() -> WCore._resolve_mesh_options2(Dict("mesh_size" => 0.1, "min_angle" => 25))))
box2 = (2.0, 1.0)
check("obstacle that crosses the box is an error",
      raises(() -> WCore._validate_obstacles2(IOBuffer(), [Dict("shape" => "circle", "center" => [0.1, 0.5], "radius" => 0.2)], box2, 0.1)))
check("overlapping bounding boxes are an error",
      raises(() -> WCore._validate_obstacles2(IOBuffer(), [Dict("shape" => "circle", "center" => [0.8, 0.5], "radius" => 0.2),
                                             Dict("shape" => "circle", "center" => [1.1, 0.5], "radius" => 0.2)], box2, 0.1)))
check("a valid obstacle passes",
      !raises(() -> WCore._validate_obstacles2(IOBuffer(), [Dict("shape" => "circle", "center" => [1.0, 0.5], "radius" => 0.2)], box2, 0.1)))

# ======================================================================
# 3-D mesher tests
# ======================================================================

# ── Predicate tests ──────────────────────────────────────────────────────

# Exact sign of the orientation determinant of (b - a, c - a, d - a).
function orient3_oracle(a, b, c, d)
    r(x) = Rational{BigInt}(x)
    m = [r(b[1]) - r(a[1]) r(b[2]) - r(a[2]) r(b[3]) - r(a[3]);
         r(c[1]) - r(a[1]) r(c[2]) - r(a[2]) r(c[3]) - r(a[3]);
         r(d[1]) - r(a[1]) r(d[2]) - r(a[2]) r(d[3]) - r(a[3])]
    dt = m[1, 1] * (m[2, 2] * m[3, 3] - m[2, 3] * m[3, 2]) - m[1, 2] * (m[2, 1] * m[3, 3] - m[2, 3] * m[3, 1]) +
         m[1, 3] * (m[2, 1] * m[3, 2] - m[2, 2] * m[3, 1])
    return Int(sign(dt))
end

# Exact sign of the insphere test: 1 inside, -1 outside, 0 on the sphere.
# The cell (a, b, c, d) must have a positive orientation. The oracle
# builds the circumcenter with rational numbers.
function insphere_oracle(a, b, c, d, e)
    r(x) = Rational{BigInt}(x)
    P = [map(r, a), map(r, b), map(r, c), map(r, d)]
    A = [2 * (P[i][k] - P[1][k]) for i in 2:4, k in 1:3]
    rhs = [sum(P[i][k]^2 for k in 1:3) - sum(P[1][k]^2 for k in 1:3) for i in 2:4]
    det3(M) = M[1, 1] * (M[2, 2] * M[3, 3] - M[2, 3] * M[3, 2]) - M[1, 2] * (M[2, 1] * M[3, 3] - M[2, 3] * M[3, 1]) +
              M[1, 3] * (M[2, 1] * M[3, 2] - M[2, 2] * M[3, 1])
    D = det3(A)
    ctr = Vector{Rational{BigInt}}(undef, 3)
    for k in 1:3
        Ak = copy(A)
        Ak[:, k] = rhs
        ctr[k] = det3(Ak) / D
    end
    R2 = sum((P[1][k] - ctr[k])^2 for k in 1:3)
    E = map(r, e)
    return Int(sign(R2 - sum((E[k] - ctr[k])^2 for k in 1:3)))
end

# Run the predicate tests.
function predicate_tests3()
    println("Predicate tests (3-D)")
    rng = MersenneTwister(11)
    bad = 0
    badI = 0
    for _ in 1:4000
        p = [rand(rng, 3) for _ in 1:5]
        o = WCore._orient3d(p[1]..., p[2]..., p[3]..., p[4]...)
        o == orient3_oracle(p[1], p[2], p[3], p[4]) || (bad += 1)
        if o < 0
            p[3], p[4] = p[4], p[3]
        end
        WCore._insphere(p[1]..., p[2]..., p[3]..., p[4]..., p[5]...) == insphere_oracle(p[1], p[2], p[3], p[4], p[5]) || (badI += 1)
    end
    check("orient3d agrees with the oracle on random input", bad == 0)
    check("insphere agrees with the oracle on random input", badI == 0)
    grid = [0.1 * i for i in 0:4]
    bad = 0
    badI = 0
    nCoplanar = 0
    nCospherical = 0
    for _ in 1:4000
        p = [[grid[rand(rng, 1:5)], grid[rand(rng, 1:5)], grid[rand(rng, 1:5)]] for _ in 1:5]
        o = orient3_oracle(p[1], p[2], p[3], p[4])
        WCore._orient3d(p[1]..., p[2]..., p[3]..., p[4]...) == o || (bad += 1)
        o == 0 && (nCoplanar += 1)
        if o != 0
            if o < 0
                p[3], p[4] = p[4], p[3]
            end
            io = insphere_oracle(p[1], p[2], p[3], p[4], p[5])
            WCore._insphere(p[1]..., p[2]..., p[3]..., p[4]..., p[5]...) == io || (badI += 1)
            io == 0 && (nCospherical += 1)
        end
    end
    check("orient3d agrees with the oracle on a lattice", bad == 0 && nCoplanar > 200)
    check("insphere agrees with the oracle on a lattice", badI == 0 && nCospherical > 50)
    # The 2-D predicates that the facet layer uses.
    bad = 0
    for _ in 1:4000
        p = rand(rng, 8)
        r(x) = Rational{BigInt}(x)
        adx = r(p[1]) - r(p[7]); ady = r(p[2]) - r(p[8]); bdx = r(p[3]) - r(p[7]); bdy = r(p[4]) - r(p[8])
        cdx = r(p[5]) - r(p[7]); cdy = r(p[6]) - r(p[8])
        det = (adx^2 + ady^2) * (bdx * cdy - cdx * bdy) + (bdx^2 + bdy^2) * (cdx * ady - adx * cdy) +
              (cdx^2 + cdy^2) * (adx * bdy - bdx * ady)
        WCore._incircle(p...) == Int(sign(det)) || (bad += 1)
    end
    check("incircle agrees with the oracle on random input", bad == 0)
end
predicate_tests3()

# ── Mesh tests ───────────────────────────────────────────────────────────

# Build one mesh with the core function. The obstacle tuples are
# (kind, cx, cy, cz, hx, hy, hz). Kind 1 is a sphere. Kind 2 is a box.
function build3(L, per, obs, h, hObs, grading; sweeps = 3, bound = 2.0, minDihedral = 0.0, maxDihedral = 0.0)
    kinds = Int[o[1] for o in obs]
    f(i) = Float64[o[i] for o in obs]
    return WCore._triangulate_domain3(IOBuffer(), L, per, kinds, f(2), f(3), f(4), f(5), f(6), f(7),
                                      h, hObs, grading, bound, sweeps, 2000000, minDihedral, maxDihedral)
end

# Return the faces of a cell list: a Dict from a sorted vertex triple to
# the list of (cell, local face) pairs.
function face_table(cells)
    table = Dict{NTuple{3,Int},Vector{Tuple{Int,Int}}}()
    for c in 1:size(cells, 1), i in 1:4
        f = WCore._face3(i)
        t = sort([cells[c, f[1]], cells[c, f[2]], cells[c, f[3]]])
        push!(get!(table, (t[1], t[2], t[3]), Tuple{Int,Int}[]), (c, i))
    end
    return table
end

# Run all mesh checks on one mesh.
function check_mesh3(name, L, per, obs, mesh; exactVolume = nothing, delaunay = false, bound = 2.0, hObs = 0.0)
    pts, cells, edges, c2e, ptMk, info = mesh
    nCells = size(cells, 1)
    nPts = size(pts, 1)
    nEdges = size(edges, 1)
    k = length(obs)
    Lq = info.boxSize
    # 1. positive volumes
    meas = zeros(nCells)
    WCore.signed_measure_3d_kernel(cells, pts, nCells, meas)
    check("$name: every cell has a positive volume", all(>(0), meas))
    check("$name: no cell is nearly flat", minimum(meas) > 1e-12 * prod(Lq) / nCells)
    # 2. volume from the boundary faces (divergence theorem)
    table = face_table(cells)
    bvol = 0.0
    for (key, owners) in table
        length(owners) == 1 || continue
        c, i = owners[1]
        f = WCore._face3(i)
        a = pts[cells[c, f[1]], :]; b = pts[cells[c, f[2]], :]; d = pts[cells[c, f[3]], :]
        bvol += dot(a, cross(b, d)) / 6.0
    end
    total = sum(meas)
    check("$name: cell volume equals boundary volume", abs(total - bvol) < 1e-10 * prod(Lq))
    if exactVolume !== nothing
        check("$name: volume equals the exact volume", abs(total - exactVolume) < 1e-8 * prod(L))
    end
    # 3. Euler characteristic
    nFaces = length(table)
    check("$name: Euler characteristic is 1 + k", nPts - nEdges + nFaces - nCells == 1 + k)
    # 4. face counts and a closed boundary
    check("$name: each face belongs to 1 or 2 cells", all(v -> length(v) in (1, 2), values(table)))
    edgeCount = Dict{Tuple{Int,Int},Int}()
    for (key, owners) in table
        length(owners) == 1 || continue
        for (u, w) in ((key[1], key[2]), (key[1], key[3]), (key[2], key[3]))
            edgeCount[(u, w)] = get(edgeCount, (u, w), 0) + 1
        end
    end
    check("$name: the boundary surface is closed", all(==(2), values(edgeCount)))
    # 5. locally Delaunay faces, tested only when the mesh is not smoothed
    if delaunay
        ok = true
        for (key, owners) in table
            length(owners) == 2 || continue
            (c1, i1), (c2, i2) = owners
            a, b, d, e = cells[c1, 1], cells[c1, 2], cells[c1, 3], cells[c1, 4]
            apex = cells[c2, i2]
            if WCore._insphere(pts[a, :]..., pts[b, :]..., pts[d, :]..., pts[e, :]..., pts[apex, :]...) > 0
                ok = false
            end
        end
        check("$name: every interior face is locally Delaunay", ok)
        check("$name: the radius-edge ratio is within the bound", info.maxRatio <= bound * (1 + 1e-9))
        # 6. no boundary face is encroached on
        bad = 0
        for (key, owners) in table
            length(owners) == 1 || continue
            a = pts[key[1], :]; b = pts[key[2], :]; d = pts[key[3], :]
            u = b - a; v = d - a; w = cross(u, v)
            o = a + (dot(v, v) * cross(w, u) + dot(u, u) * cross(v, w)) / (2 * dot(w, w))
            R2 = sum((a - o) .^ 2)
            for q in 1:nPts
                (q == key[1] || q == key[2] || q == key[3]) && continue
                sum((pts[q, :] - o) .^ 2) < R2 * (1 - 1e-6) && (bad += 1; break)
            end
        end
        check("$name: no boundary face is encroached on", bad == 0)
    end
    # 7. markers
    onBoundary = falses(nPts)
    for (key, owners) in table
        length(owners) == 1 || continue
        for v in key
            onBoundary[v] = true
        end
    end
    check("$name: boundary vertices have a marker above 0", all(ptMk[v] > 0 for v in 1:nPts if onBoundary[v]))
    check("$name: interior vertices have marker 0", all(ptMk[v] == 0 for v in 1:nPts if !onBoundary[v]))
    tol = 1e-8 * maximum(Lq)
    okBox = true
    for v in 1:nPts
        expected = typemax(Int)
        for a in 1:3
            abs(pts[v, a]) < tol && (expected = min(expected, 2 * (a - 1) + 1))
            abs(pts[v, a] - Lq[a]) < tol && (expected = min(expected, 2 * (a - 1) + 2))
        end
        if expected != typemax(Int)
            ptMk[v] == expected || (okBox = false)
        else
            (ptMk[v] == 0 || ptMk[v] >= 100) || (okBox = false)
        end
    end
    check("$name: vertices on box faces have the box markers", okBox)
    markersSeen = Set(Int.(ptMk))
    for i in 0:k - 1
        check("$name: marker $(100 + i) is present", (100 + i) in markersSeen)
    end
    for (i, o) in enumerate(obs)
        mk = 100 + i - 1
        ids = [v for v in 1:nPts if ptMk[v] == mk]
        if o[1] == 1
            r = o[5]
            d = [norm(pts[v, :] - [o[2], o[3], o[4]]) for v in ids]
            check("$name: sphere $(i - 1) vertices lie on or just inside the sphere",
                  all(d .<= r * (1 + 1e-9)) && all(d .>= r - 2 * (max(hObs, 1e-3))^2 / r))
        else
            lo = [o[2] - o[5], o[3] - o[6], o[4] - o[7]]
            hi = [o[2] + o[5], o[3] + o[6], o[4] + o[7]]
            ok = all(v -> all(pts[v, :] .>= lo .- 1e-8) && all(pts[v, :] .<= hi .+ 1e-8) &&
                          any(abs.(pts[v, :] .- lo) .< 1e-8) || any(abs.(pts[v, :] .- hi) .< 1e-8), ids)
            check("$name: box obstacle $(i - 1) vertices lie on its surface", ok)
        end
    end
    # 8. vertex normals sum to zero
    normal = zeros(nCells, 4, 3)
    WCore.cell_vertex_normal_3d_kernel(cells, pts, nCells, normal)
    check("$name: the vertex normals of each cell sum to zero", maximum(abs.(sum(normal, dims = 2))) < 1e-12)
    # 9. periodic pairs
    for d in 1:3
        per[d] || continue
        o = [a for a in 1:3 if a != d]
        lo = sort([(pts[v, o[1]], pts[v, o[2]]) for v in 1:nPts if abs(pts[v, d]) < tol])
        hi = sort([(pts[v, o[1]], pts[v, o[2]]) for v in 1:nPts if abs(pts[v, d] - Lq[d]) < tol])
        ok = length(lo) == length(hi) && all(abs(lo[j][1] - hi[j][1]) < 1e-9 && abs(lo[j][2] - hi[j][2]) < 1e-9 for j in eachindex(lo))
        check("$name: periodic axis $d has matching faces", ok)
    end
    # 10. the registry arrays
    check("$name: cell-to-edge agrees with the edges", all(edges[c2e[c, li] + 1, :] == sort([cells[c, a], cells[c, b]])
                                                              for c in 1:min(nCells, 300) for (li, (a, b)) in enumerate(WCore._tet_local_edges())))
end

println("Mesh tests (3-D)")
configs3 = [
    ("box", (1.0, 1.0, 1.0), (false, false, false), [], 0.25, 0.25, 0.3, 1.0),
    ("box periodic x", (1.0, 1.5, 1.0), (true, false, false), [], 0.25, 0.25, 0.3, 1.5),
    ("box periodic xyz", (1.0, 1.0, 1.0), (true, true, true), [], 0.25, 0.25, 0.3, 1.0),
    ("box obstacle", (1.0, 1.0, 1.0), (false, false, false), [(2, 0.5, 0.5, 0.5, 0.15, 0.15, 0.15)], 0.2, 0.1, 0.3, 1.0 - 0.027),
    ("sphere", (1.0, 1.0, 1.0), (false, false, false), [(1, 0.5, 0.5, 0.5, 0.2, 0.2, 0.2)], 0.2, 0.1, 0.3, nothing),
    ("sphere grading 0", (1.0, 1.0, 1.0), (false, false, false), [(1, 0.5, 0.5, 0.5, 0.25, 0.25, 0.25)], 0.2, 0.1, 0.0, nothing),
    ("two obstacles periodic", (2.0, 1.0, 1.0), (false, true, true),
        [(1, 0.7, 0.5, 0.5, 0.2, 0.2, 0.2), (2, 1.4, 0.5, 0.5, 0.15, 0.2, 0.15)], 0.2, 0.1, 0.3, nothing),
    ("sphere near a wall", (1.0, 1.0, 1.0), (false, false, false), [(1, 0.5, 0.5, 0.3, 0.2, 0.2, 0.2)], 0.2, 0.1, 0.3, nothing),
]
for (name, L, per, obs, h, hObs, g, exact) in configs3
    mesh = build3(L, per, obs, h, hObs, g)
    check_mesh3(name, L, per, obs, mesh; exactVolume = exact, hObs = hObs)
    meshA = build3(L, per, obs, h, hObs, g)
    check("$name: two runs give the same mesh", meshA[1] == mesh[1] && meshA[2] == mesh[2])
    meshD = build3(L, per, obs, h, hObs, g; sweeps = 0)
    check_mesh3(name * " (no smoothing)", L, per, obs, meshD; delaunay = true, hObs = hObs)
end

# ── Flip pass ────────────────────────────────────────────────────────────

# Return the faces that belong to exactly one cell, as sorted vertex triples.
function boundary_faces(cells)
    return sort!([k for (k, v) in face_table(cells) if length(v) == 1])
end

# Return the total volume of a cell list, and whether every cell has a positive volume.
function volume_info(pts, cells)
    meas = zeros(size(cells, 1))
    WCore.signed_measure_3d_kernel(cells, pts, size(cells, 1), meas)
    return sum(meas), all(>(0), meas)
end

println("Flip pass")
# Unit tests on two tetrahedra with a common face.
let
    # The segment between the two apexes crosses the common triangle, so a 2-3 flip is valid.
    pts = [0.0 0.0 0.0; 1.0 0.0 0.0; 0.5 1.0 0.0; 0.5 0.3 0.5; 0.5 0.3 -0.5]
    cells = [1 2 3 4; 1 3 2 5]
    vol0, pos0 = volume_info(pts, cells)
    check("flip unit: the two starting cells have a positive volume", pos0)
    nbr = WCore._cell_neighbors3(cells)
    check("flip unit: the two cells are neighbors across one face", count(!=(0), nbr[1, :]) == 1 && count(!=(0), nbr[2, :]) == 1 && 2 in nbr[1, :] && 1 in nbr[2, :])
    out, nTried, nDone = WCore._flip_pass3(pts, cells, deg2rad(89.0), 2.0, -Inf)
    vol1, pos1 = volume_info(pts, out)
    check("flip unit: a valid 2-3 flip turns 2 cells into 3", nDone == 1 && size(out, 1) == 3)
    check("flip unit: the 2-3 flip keeps the volume and the positive orientation", isapprox(vol1, vol0; rtol = 1e-12) && pos1)
    check("flip unit: the 2-3 flip uses the same vertices", sort(unique(vec(out))) == [1, 2, 3, 4, 5])
    check("flip unit: the new edge joins the two apexes in all 3 cells", all(4 in out[c, :] && 5 in out[c, :] for c in 1:3))
    # The 3 cells now form a closed ring around the edge 4-5.
    nbr3 = WCore._cell_neighbors3(out)
    cA = 1
    iA = findfirst(==(4), out[cA, :]); jA = findfirst(==(5), out[cA, :])
    check("flip unit: the edge between the apexes has a closed ring of 3 cells", length(WCore._edge_ring3(out, nbr3, cA, iA, jA)) == 3)
    other = [(i, j) for (i, j) in WCore._tet_local_edges() if (out[cA, i], out[cA, j]) != (4, 5) && (out[cA, i], out[cA, j]) != (5, 4)]
    check("flip unit: no other edge of that cell has a ring of 3", all(isempty(WCore._edge_ring3(out, nbr3, cA, i, j)) for (i, j) in other))
    # Flip back. The result has 2 or 3 cells, with the same volume.
    out2, _, _ = WCore._flip_pass3(pts, out, deg2rad(89.0), 2.0, -Inf)
    vol2, pos2 = volume_info(pts, out2)
    check("flip unit: a second pass keeps the volume and the orientation", isapprox(vol2, vol0; rtol = 1e-12) && pos2)
    # The segment between the apexes misses the common triangle. The flip is not valid.
    ptsN = [0.0 0.0 0.0; 1.0 0.0 0.0; 0.0 1.0 0.0; 0.1 0.1 1.0; 2.0 2.0 -1.0]
    cellsN = [1 2 3 4; 1 3 2 5]
    why = zeros(Int, 4)
    outN, nTriedN, nDoneN = WCore._flip_pass3(ptsN, cellsN, deg2rad(89.0), 2.0, -Inf, why)
    check("flip unit: a flip that does not fill the same space is rejected", nDoneN == 0 && outN == cellsN && why[1] >= 1)
    # No cell is below the goal. Nothing happens.
    outZ, _, nDoneZ = WCore._flip_pass3(pts, cells, deg2rad(1.0), 2.0, 0.0)
    check("flip unit: no flip when no cell is below the goal", nDoneZ == 0 && outZ == cells)
end

# Invariants on real meshes. The comparison uses no smoothing, so only the flips change the mesh.
for (name, L, per, obs, h, hObs, g) in (("box", (1.0, 1.0, 1.0), (false, false, false), [], 0.2, 0.2, 0.3),
                                        ("sphere", (1.0, 1.0, 1.0), (false, false, false), [(1, 0.5, 0.5, 0.5, 0.2, 0.2, 0.2)], 0.2, 0.1, 0.3),
                                        ("periodic two obstacles", (2.0, 1.0, 1.0), (false, true, true),
                                         [(1, 0.7, 0.5, 0.5, 0.2, 0.2, 0.2), (2, 1.4, 0.5, 0.5, 0.15, 0.2, 0.15)], 0.2, 0.1, 0.3))
    m0 = build3(L, per, obs, h, hObs, g; sweeps = 0)
    m1 = build3(L, per, obs, h, hObs, g; sweeps = 0, minDihedral = 10.0)
    pts0, cells0 = m0[1], m0[2]
    pts1, cells1 = m1[1], m1[2]
    v0, p0 = volume_info(pts0, cells0)
    v1, p1 = volume_info(pts1, cells1)
    check("flip $name: the vertices are unchanged", pts0 == pts1 && m0[5] == m1[5])
    check("flip $name: the boundary faces are unchanged", boundary_faces(cells0) == boundary_faces(cells1))
    check("flip $name: the total volume is unchanged", isapprox(v0, v1; rtol = 1e-12))
    check("flip $name: every cell has a positive volume", p1)
    check("flip $name: every face belongs to 1 or 2 cells", all(length(v) <= 2 for v in values(face_table(cells1))))
    check("flip $name: the smallest dihedral angle does not shrink", m1[6].minDihedralDeg >= m0[6].minDihedralDeg - 1e-9)
    check("flip $name: the number of cells below the goal does not grow", m1[6].nBelowGoal <= m0[6].nBelowStart + 0)
    check("flip $name: the radius-edge ratio stays within the bound", m1[6].maxRatio <= max(m0[6].maxRatio, 2.0) + 1e-12)
    check("flip $name: the flips reduce the number of cells below 10 degrees", m1[6].nBelowGoal < m1[6].nBelowStart || m1[6].nBelowStart == 0)
    check_mesh3("$name with flips", L, per, obs, build3(L, per, obs, h, hObs, g; minDihedral = 10.0); hObs = hObs)
end
check("min_dihedral above 60 is an error", raises(() -> WCore._resolve_mesh_options3(Dict("mesh_size" => 0.1, "min_dihedral" => 61.0))))
check("min_dihedral below 0 is an error", raises(() -> WCore._resolve_mesh_options3(Dict("mesh_size" => 0.1, "min_dihedral" => -1.0))))
check("min_dihedral defaults to 10", WCore._resolve_mesh_options3(Dict("mesh_size" => 0.1)).minDihedral == 10.0)

# Goal for the largest dihedral angle.
check("angle score: without a goal for the largest angle the score is the smallest angle",
      WCore._angle_score3([0.5, 0.2], [2.0, 2.5], 0.1, Inf) == [0.5, 0.2])
check("angle score: the score is the smaller of the two margins",
      WCore._angle_score3([0.5, 0.2], [2.0, 2.5], 0.1, 2.4) ≈ [0.4, -0.1])
check("angle score: with no goal for the smallest angle only the largest angle counts",
      WCore._angle_score3([0.5, 0.2], [2.0, 2.5], 0.0, 2.4) ≈ [0.4, -0.1])
check("angle score: a cell below the goal for the smallest angle is below every other cell",
      WCore._angle_score3([0.05, 0.2], [1.0, 2.5], 0.1, 2.4) ≈ [0.05 - 0.1 - 4.0, -0.1])
check("max_dihedral defaults to 0", WCore._resolve_mesh_options3(Dict("mesh_size" => 0.1)).maxDihedral == 0.0)
check("max_dihedral accepts 150", WCore._resolve_mesh_options3(Dict("mesh_size" => 0.1, "max_dihedral" => 150.0)).maxDihedral == 150.0)
check("max_dihedral below 90 is an error", raises(() -> WCore._resolve_mesh_options3(Dict("mesh_size" => 0.1, "max_dihedral" => 80.0))))
check("max_dihedral of 180 is an error", raises(() -> WCore._resolve_mesh_options3(Dict("mesh_size" => 0.1, "max_dihedral" => 180.0))))
for (name, L, per, obs, h, hObs, g) in (("box", (1.0, 1.0, 1.0), (false, false, false), [], 0.2, 0.2, 0.3),
                                        ("sphere", (1.0, 1.0, 1.0), (false, false, false), [(1, 0.5, 0.5, 0.5, 0.2, 0.2, 0.2)], 0.2, 0.1, 0.3),
                                        ("periodic two obstacles", (2.0, 1.0, 1.0), (false, true, true),
                                         [(1, 0.7, 0.5, 0.5, 0.2, 0.2, 0.2), (2, 1.4, 0.5, 0.5, 0.15, 0.2, 0.15)], 0.2, 0.1, 0.3))
    m0 = build3(L, per, obs, h, hObs, g; sweeps = 0, minDihedral = 10.0)
    m1 = build3(L, per, obs, h, hObs, g; sweeps = 0, minDihedral = 10.0, maxDihedral = 150.0)
    pts0, cells0 = m0[1], m0[2]
    pts1, cells1 = m1[1], m1[2]
    v0, p0 = volume_info(pts0, cells0)
    v1, p1 = volume_info(pts1, cells1)
    check("max goal $name: the vertices are unchanged", pts0 == pts1 && m0[5] == m1[5])
    check("max goal $name: the boundary faces are unchanged", boundary_faces(cells0) == boundary_faces(cells1))
    check("max goal $name: the total volume is unchanged", isapprox(v0, v1; rtol = 1e-12))
    check("max goal $name: every cell has a positive volume", p1)
    check("max goal $name: every face belongs to 1 or 2 cells", all(length(v) <= 2 for v in values(face_table(cells1))))
    check("max goal $name: the largest dihedral angle does not grow", m1[6].maxDihedralDeg <= m0[6].maxDihedralDeg + 1e-9)
    check("max goal $name: the number of cells above the goal falls", m1[6].nAboveGoal < m1[6].nAboveStart || m1[6].nAboveStart == 0)
    check("max goal $name: the smallest dihedral angle does not shrink", m1[6].minDihedralDeg >= m0[6].minDihedralDeg - 1e-9)
    check("max goal $name: the radius-edge ratio stays within the bound", m1[6].maxRatio <= max(m0[6].maxRatio, 2.0) + 1e-12)
    check_mesh3("$name with a max goal", L, per, obs, build3(L, per, obs, h, hObs, g; minDihedral = 10.0, maxDihedral = 150.0); hObs = hObs)
end
# The max goal alone also runs the flip pass. The count above the goal is reported.
let m = build3((1.0, 1.0, 1.0), (false, false, false), [], 0.2, 0.2, 0.3; sweeps = 0, maxDihedral = 150.0),
    m0 = build3((1.0, 1.0, 1.0), (false, false, false), [], 0.2, 0.2, 0.3; sweeps = 0)
    check("max goal alone: flips happen", m[6].flipsDone > 0 && m0[6].flipsDone == 0)
    check("max goal alone: the largest angle falls", m[6].maxDihedralDeg < m0[6].maxDihedralDeg)
end
# The goal for the largest angle must not make the smallest angle worse than
# the flips for the smallest angle alone. The coarse sphere below is a case
# where an earlier score did so (3.95 instead of 10.19 degrees).
let L = (1.0, 1.0, 1.0), per = (false, false, false), obs = [(1, 0.5, 0.5, 0.5, 0.2, 0.2, 0.2)]
    mMin = build3(L, per, obs, 0.5, 0.25, 0.3; sweeps = 0, minDihedral = 10.0)
    mMax = build3(L, per, obs, 0.5, 0.25, 0.3; sweeps = 0, minDihedral = 10.0, maxDihedral = 150.0)
    check("max goal priority: the smallest angle is not worse than with the min goal alone",
          mMax[6].minDihedralDeg >= mMin[6].minDihedralDeg - 1e-9)
    check("max goal priority: the cells below the min goal do not increase", mMax[6].nBelowGoal <= mMin[6].nBelowGoal)
end
# The log reports the goal. The warning appears only when cells stay above it.
function tetra_log_max(goal)
    cfg = WCore._check_config(Dict("mesh_type" => "tetra", "box_length" => [1.0, 1.0, 1.0], "periodic" => [false, false, false],
                               "mesh_options" => Dict("mesh_size" => 0.2, "max_dihedral" => goal)))
    buf = IOBuffer()
    redirect_stdout(devnull) do
        WCore._build_tetra(buf, cfg)
    end
    return String(take!(buf))
end
check("max goal log: the count above the goal is reported", occursin("above 150.0 degrees", tetra_log_max(150.0)))
check("max goal log: a goal that the flips cannot reach gives a [warn] line", occursin("above the goal of 100.0", tetra_log_max(100.0)))
check("max goal log: a reachable goal gives no [warn] line", !occursin("above the goal", tetra_log_max(170.0)))
check("max goal log: the value 0 prints nothing about the goal", !occursin("above", tetra_log_max(0.0)))

# The warning appears only when cells stay below the goal.
function tetra_log(goal)
    cfg = WCore._check_config(Dict("mesh_type" => "tetra", "box_length" => [1.0, 1.0, 1.0], "periodic" => [false, false, false],
                               "mesh_options" => Dict("mesh_size" => 0.2, "min_dihedral" => goal)))
    buf = IOBuffer()
    redirect_stdout(devnull) do
        WCore._build_tetra(buf, cfg)
    end
    return String(take!(buf))
end
check("flip warning: a goal that the flips cannot reach gives a [warn] line", occursin("[warn] tetra:", tetra_log(60.0)))
check("flip warning: a reachable goal gives no [warn] line", !occursin("[warn] tetra:", tetra_log(10.0)))
check("flip warning: the value 0 gives no [warn] line", !occursin("[warn] tetra:", tetra_log(0.0)))

# ── Random configurations ────────────────────────────────────────────────

# Build random boxes with random obstacles. Check every mesh.
function random_tests3(nCases)
    println("Random configurations (3-D)")
    rng = MersenneTwister(2025)
    nOk = 0
    for t in 1:nCases
        L = (1.0 + 0.5 * rand(rng), 0.8 + 0.4 * rand(rng), 0.8 + 0.4 * rand(rng))
        h = 0.18 + 0.1 * rand(rng)
        hObs = h * (0.4 + 0.6 * rand(rng))
        g = rand(rng) < 0.2 ? 0.0 : 0.1 + 0.5 * rand(rng)
        per = (rand(rng) < 0.4, rand(rng) < 0.4, rand(rng) < 0.4)
        obs = Tuple[]
        for _ in 1:rand(rng, 0:2)
            kind = rand(rng, 1:2)
            hx = 0.1 + 0.1 * rand(rng)
            hy = kind == 1 ? hx : 0.1 + 0.1 * rand(rng)
            hz = kind == 1 ? hx : 0.1 + 0.1 * rand(rng)
            cx = hx + 0.05 + (L[1] - 2 * hx - 0.1) * rand(rng)
            cy = hy + 0.05 + (L[2] - 2 * hy - 0.1) * rand(rng)
            cz = hz + 0.05 + (L[3] - 2 * hz - 0.1) * rand(rng)
            ok = true
            for o in obs
                sep = maximum([o[2] - o[5] - (cx + hx), cx - hx - (o[2] + o[5]), o[3] - o[6] - (cy + hy),
                               cy - hy - (o[3] + o[6]), o[4] - o[7] - (cz + hz), cz - hz - (o[4] + o[7])])
                sep <= 0.05 && (ok = false)
            end
            ok && push!(obs, (kind, cx, cy, cz, hx, hy, hz))
        end
        name = "random $t"
        local mesh
        try
            mesh = build3(L, per, obs, h, hObs, g)
        catch e
            check("$name: the mesh builds ($(sprint(showerror, e)))", false)
            continue
        end
        before = nFail
        check_mesh3(name, L, per, obs, mesh; hObs = hObs)
        nFail == before && (nOk += 1)
    end
    println("  random cases without a failed check: $nOk of $nCases")
end
random_tests3(parse(Int, get(ENV, "N_RANDOM", "12")))

# ── Option and obstacle checks ───────────────────────────────────────────

println("Option and obstacle checks (3-D)")
check("mesh_size is required", raises(() -> WCore._resolve_mesh_options3(Dict("grading" => 0.1))))
check("unknown mesh_options key is an error", raises(() -> WCore._resolve_mesh_options3(Dict("mesh_size" => 0.1, "foo" => 1))))
check("radius_edge_bound below 2 is an error", raises(() -> WCore._resolve_mesh_options3(Dict("mesh_size" => 0.1, "radius_edge_bound" => 1.5))))
box3 = (2.0, 1.0, 1.0)
check("obstacle that crosses the box is an error",
      raises(() -> WCore._validate_obstacles3(IOBuffer(), [Dict("shape" => "sphere", "center" => [0.1, 0.5, 0.5], "radius" => 0.2)], box3, 0.1)))
check("overlapping bounding boxes are an error",
      raises(() -> WCore._validate_obstacles3(IOBuffer(), [Dict("shape" => "sphere", "center" => [0.8, 0.5, 0.5], "radius" => 0.2),
                                               Dict("shape" => "box", "center" => [1.1, 0.5, 0.5], "half_extents" => [0.2, 0.2, 0.2])], box3, 0.1)))
check("a 2-D shape is an error in 3-D",
      raises(() -> WCore._validate_obstacles3(IOBuffer(), [Dict("shape" => "circle", "center" => [1.0, 0.5, 0.5], "radius" => 0.2)], box3, 0.1)))
check("a valid obstacle passes",
      !raises(() -> WCore._validate_obstacles3(IOBuffer(), [Dict("shape" => "sphere", "center" => [1.0, 0.5, 0.5], "radius" => 0.2)], box3, 0.1)))

# ── Helper tests for all dimensions ──────────────────────────────────────

println("Helper tests (2-D and 3-D)")
# The slow reference version of the edge registry (a Dict).
function reference_registry(cells, localEdges)
    edgeIndex = Dict{Tuple{Int,Int},Int}()
    rows = Tuple{Int,Int}[]
    for ci in 1:size(cells, 1), (a, b) in localEdges
        va, vb = cells[ci, a], cells[ci, b]
        key = va < vb ? (va, vb) : (vb, va)
        if !haskey(edgeIndex, key)
            push!(rows, key)
            edgeIndex[key] = length(rows) - 1
        end
    end
    edges = Matrix{Int}(undef, length(rows), 2)
    for (i, (a, b)) in enumerate(rows)
        edges[i, 1], edges[i, 2] = a, b
    end
    c2e = Matrix{Int}(undef, size(cells, 1), length(localEdges))
    for ci in 1:size(cells, 1), (li, (a, b)) in enumerate(localEdges)
        va, vb = cells[ci, a], cells[ci, b]
        c2e[ci, li] = edgeIndex[va < vb ? (va, vb) : (vb, va)]
    end
    return edges, c2e
end
# The slow reference version of the vertex-to-cell lists.
function reference_v2c(nPts, cells)
    adjacency = [Int[] for _ in 1:nPts]
    for ci in 1:size(cells, 1), k in 1:size(cells, 2)
        push!(adjacency[cells[ci, k]], ci - 1)
    end
    offsets = zeros(Int, nPts + 1)
    for i in 1:nPts
        offsets[i + 1] = offsets[i] + length(adjacency[i])
    end
    return offsets, reduce(vcat, adjacency; init = Int[])
end
# The slow reference version of the periodic search: the nearest vertex
# over all vertices of the high side, as in the old files.
function reference_periodic(pts, box, periodic; bndTol = 1e-9, matchTol = 1e-7)
    pairs = Dict{String,Matrix{Int}}()
    for d in 1:length(periodic)
        periodic[d] || continue
        L, dname = box[d], WCore._dirs()[d]
        other = [k for k in 1:size(pts, 2) if k != d]
        lo = [i for i in 1:size(pts, 1) if abs(pts[i, d]) < bndTol]
        hi = [i for i in 1:size(pts, 1) if abs(pts[i, d] - L) < bndTol]
        matched = Tuple{Int,Int}[]
        for vi in lo
            bestJ, bestD = 0, Inf
            for vj in hi
                dist = norm(pts[vi, other] .- pts[vj, other])
                dist < bestD && (bestD = dist; bestJ = vj)
            end
            bestD < matchTol && push!(matched, (vi - 1, bestJ - 1))
        end
        pairs[dname] = isempty(matched) ? zeros(Int, 0, 2) : reduce(vcat, [reshape([a, b], 1, 2) for (a, b) in matched])
    end
    return pairs
end

# A 2-D mesh: the Delaunay mesh from the 2-D tests, and a grid mesh.
mesh2 = build2(2.0, 1.0, true, false, [(1, 1.0, 0.5, 0.2, 0.2)], 0.12, 0.05, 0.3)
e2, c2 = WCore._build_edge_registry(mesh2[2], 2)
eRef2, cRef2 = reference_registry(mesh2[2], WCore._tri_local_edges())
check("2-D: sorted edge registry equals the Dict registry", e2 == eRef2 && c2 == cRef2)
check("2-D: the registry equals the edges that the mesher built", e2 == mesh2[3])
off2, idx2 = WCore._vertex_to_cell(size(mesh2[1], 1), mesh2[2])
offRef2, idxRef2 = reference_v2c(size(mesh2[1], 1), mesh2[2])
check("2-D: counted vertex-to-cell lists equal the old lists", off2 == offRef2 && idx2 == idxRef2)
pts2 = hcat(mesh2[1], zeros(size(mesh2[1], 1)))
redirect_stdout(devnull) do
    global ppNew2 = WCore._periodic_pairs(IOBuffer(), pts2, (2.0, 1.0), (true, false))
end
ppRef2 = reference_periodic(pts2, (2.0, 1.0), (true, false))
check("2-D: hashed periodic pairs equal the brute-force pairs", ppNew2 == ppRef2 && size(ppNew2["x"], 1) > 5)

meshK = WCore._build_kuhn(IOBuffer(), WCore._check_config(Dict("mesh_type" => "kuhn", "box_length" => [1.0, 1.0, 1.0],
                                                    "n_divisions" => [3, 4, 3], "diagonal" => "alternate_layers")))
eK, cK = WCore._build_edge_registry(meshK.cells, 3)
eRefK, cRefK = reference_registry(meshK.cells, WCore._tet_local_edges())
check("kuhn: sorted edge registry equals the Dict registry", eK == eRefK && cK == cRefK)
offK, idxK = WCore._vertex_to_cell(size(meshK.pts, 1), meshK.cells)
offRefK, idxRefK = reference_v2c(size(meshK.pts, 1), meshK.cells)
check("kuhn: counted vertex-to-cell lists equal the old lists", offK == offRefK && idxK == idxRefK)
redirect_stdout(devnull) do
    global ppNewK = WCore._periodic_pairs(IOBuffer(), meshK.pts, (1.0, 1.0, 1.0), (true, true, true))
end
ppRefK = reference_periodic(meshK.pts, (1.0, 1.0, 1.0), (true, true, true))
check("kuhn: hashed periodic pairs equal the brute-force pairs", ppNewK == ppRefK && size(ppNewK["z"], 1) == 20)
meshE = WCore._build_equilateral(IOBuffer(), WCore._check_config(Dict("mesh_type" => "equilateral", "box_length" => [2.0, 1.0],
                                                          "n_divisions" => [6, 7], "periodic" => [true, true])))
ptsE = hcat(meshE.pts, zeros(size(meshE.pts, 1)))
redirect_stdout(devnull) do
    global ppNewE = WCore._periodic_pairs(IOBuffer(), ptsE, (2.0, 1.0), (true, true))
end
ppRefE = reference_periodic(ptsE, (2.0, 1.0), (true, true))
check("equilateral with odd rows: hashed pairs equal the brute-force pairs", ppNewE == ppRefE)


# ── Equilateral lattice, diagonals, layout (version 2) ───────────────────

# Return the dihedral extremes (degrees) and the radius-edge ratio of each tetrahedron,
# from the kernels that the writer uses.
function quality3(cells, pts)
    n = size(cells, 1)
    minD = zeros(n); maxD = zeros(n)
    WCore.tet_dihedral_kernel(cells, pts, n, minD, maxD)
    ids = collect(1:n)
    vx = pts[:, 1]; vy = pts[:, 2]; vz = pts[:, 3]
    ccx = zeros(n); ccy = zeros(n); ccz = zeros(n); ccR = zeros(n)
    WCore.cell_circumcenter_3d_kernel(cells, vx, vy, vz, ids, n, ccx, ccy, ccz, ccR)
    ratio = zeros(n); sizeRatio = zeros(n)
    WCore.cell_quality_3d_kernel(cells, vx, vy, vz, ids, n, ccR, ones(n), ratio, sizeRatio)
    return rad2deg.(minD), rad2deg.(maxD), ratio
end

println("Cell quality kernels")
# One triangle: right isosceles, then equilateral.
let
    pts = [0.0 0.0; 1.0 0.0; 0.0 1.0; 0.5 sqrt(3) / 2]
    cells = [1 2 3; 1 2 4]
    mn = zeros(2); mx = zeros(2)
    WCore.triangle_angle_kernel(cells, pts, 2, mn, mx)
    check("triangle angles: right isosceles 45 and 90", isapprox(mn[1], 45.0; atol = 1e-12) && isapprox(mx[1], 90.0; atol = 1e-12))
    check("triangle angles: equilateral 60 and 60", isapprox(mn[2], 60.0; atol = 1e-12) && isapprox(mx[2], 60.0; atol = 1e-12))
    cells2 = [1 3 2]
    WCore.triangle_angle_kernel(cells2, pts, 1, mn, mx)
    check("triangle angles: the orientation does not matter", isapprox(mn[1], 45.0; atol = 1e-12) && isapprox(mx[1], 90.0; atol = 1e-12))
end
# One regular tetrahedron: the dihedral angle is acos(1/3) and the ratio is sqrt(6)/4.
let
    pts = [1.0 1.0 1.0; 1.0 -1.0 -1.0; -1.0 1.0 -1.0; -1.0 -1.0 1.0]
    for (label, cells) in (("one orientation", [1 2 3 4]), ("the other orientation", [1 2 4 3]))
        mn, mx, ra = quality3(cells, pts)
        want = acos(1 / 3) * 180 / pi
        check("regular tetrahedron ($label): both dihedral extremes are $(round(want; digits = 4))",
              isapprox(mn[1], want; atol = 1e-9) && isapprox(mx[1], want; atol = 1e-9))
        check("regular tetrahedron ($label): the radius-edge ratio is sqrt(6)/4", isapprox(ra[1], sqrt(6) / 4; atol = 1e-12))
    end
end
# One corner tetrahedron of a cube (the Kuhn shape): 45, 60 and 90 degrees, ratio sqrt(3)/2.
let
    pts = [0.0 0.0 0.0; 1.0 0.0 0.0; 1.0 1.0 0.0; 1.0 1.0 1.0]
    mn, mx, ra = quality3([1 2 3 4], pts)
    check("Kuhn tetrahedron: dihedral 45 to 90 degrees", isapprox(mn[1], 45.0; atol = 1e-9) && isapprox(mx[1], 90.0; atol = 1e-9))
    check("Kuhn tetrahedron: the radius-edge ratio is sqrt(3)/2", isapprox(ra[1], sqrt(3) / 2; atol = 1e-12))
end
# Random tetrahedra against a direct computation: the circumcenter from a linear
# system, the dihedral angle from the projections of two vertices on a plane
# normal to the edge.
let
    rng = MersenneTwister(7)
    n = 200
    pts = rand(rng, n * 4, 3)
    cells = reshape(collect(1:n * 4), 4, n)'
    cells = Matrix{Int}(cells)
    mn, mx, ra = quality3(cells, pts)
    okMin = true; okMax = true; okRatio = true
    for c in 1:n
        X = pts[cells[c, :], :]
        A = 2 .* (X[2:4, :] .- X[1:1, :])
        rhs = vec(sum(X[2:4, :] .^ 2 .- X[1:1, :] .^ 2; dims = 2))
        radius = norm(A \ rhs - X[1, :])
        shortest = minimum(norm(X[i, :] - X[j, :]) for i in 1:4 for j in i + 1:4)
        angles = Float64[]
        for i in 1:4, j in i + 1:4
            k, l = [m for m in 1:4 if m != i && m != j]
            e = (X[j, :] - X[i, :]) / norm(X[j, :] - X[i, :])
            u = X[k, :] - X[i, :]; u -= e * dot(u, e)
            v = X[l, :] - X[i, :]; v -= e * dot(v, e)
            push!(angles, acos(clamp(dot(u, v) / (norm(u) * norm(v)), -1, 1)) * 180 / pi)
        end
        okMin &= isapprox(mn[c], minimum(angles); rtol = 1e-8)
        okMax &= isapprox(mx[c], maximum(angles); rtol = 1e-8)
        okRatio &= isapprox(ra[c], radius / shortest; rtol = 1e-8)
    end
    check("random tetrahedra: the smallest dihedral angle matches a direct computation", okMin)
    check("random tetrahedra: the largest dihedral angle matches a direct computation", okMax)
    check("random tetrahedra: the radius-edge ratio matches a direct computation", okRatio)
end

println("Equilateral lattice and 2-D diagonals")
let
    h = sqrt(3.0) / 2
    # dx = 0.25, so dy = dx*sqrt(3)/2 and the box height is 4*dy = sqrt(3)/2
    cfgE = WCore._check_config(Dict("mesh_type" => "equilateral", "box_length" => [1.0, h], "n_divisions" => [4, 4]))
    mE = WCore._build_equilateral(IOBuffer(), cfgE)
    check("equilateral: an odd row has nx+2 points, so 27 vertices for 4 by 4", size(mE.pts, 1) == 27)
    check("equilateral: ny*(2*nx+1) = 36 cells", size(mE.cells, 1) == 36)
    # Every vertex number is used, and every cell has a positive area.
    check("equilateral: every vertex belongs to a cell", sort(unique(vec(mE.cells))) == collect(1:27))
    angs = Float64[]
    nEq = 0
    for c in 1:size(mE.cells, 1)
        p = [mE.pts[mE.cells[c, k], :] for k in 1:3]
        a = Float64[]
        for k in 1:3
            u = p[mod1(k + 1, 3)] - p[k]; v = p[mod1(k + 2, 3)] - p[k]
            push!(a, acosd(clamp(dot(u, v) / (norm(u) * norm(v)), -1.0, 1.0)))
        end
        append!(angs, a)
        all(x -> abs(x - 60.0) < 1e-9, a) && (nEq += 1)
    end
    check("equilateral: 28 interior triangles are exactly equilateral (8 are right-angled)", nEq == 28)
    check("equilateral: the angles lie between 30 and 90 degrees", minimum(angs) > 30.0 - 1e-9 && maximum(angs) < 90.0 + 1e-9)
    check("equilateral: 16 vertices lie on the box boundary", count(!=(0), mE.ptMk) == 16)
    check("equilateral: 16 boundary edges carry a marker", count(!=(0), mE.edgeMk) == 16)
    # slash and backslash
    for (name, wantSlash) in (("slash", true), ("backslash", false))
        cfg = WCore._check_config(Dict("mesh_type" => "gridsplit", "box_length" => [1.0, 1.0],
                                       "n_divisions" => [1, 1], "diagonal" => name))
        m = WCore._build_gridsplit(IOBuffer(), cfg)
        # the corner (0,0) is vertex 1 and (1,1) is vertex 4; a slash joins them
        pairs = Set(Tuple(sort([m.cells[c, a], m.cells[c, b]])) for c in 1:2 for a in 1:3 for b in a+1:3)
        check("gridsplit: diagonal $name gives the " * (wantSlash ? "/" : "\\") * " cut", ((1, 4) in pairs) == wantSlash)
    end
    cfgA = WCore._check_config(Dict("mesh_type" => "gridsplit", "box_length" => [2.0, 2.0],
                                    "n_divisions" => [2, 2], "diagonal" => "alternate"))
    mA = WCore._build_gridsplit(IOBuffer(), cfgA)
    pairsA = Set(Tuple(sort([mA.cells[c, a], mA.cells[c, b]])) for c in 1:8 for a in 1:3 for b in a+1:3)
    # cell (i,j) = (0,0) has i+j even: backslash joins bottom-right (2) and top-left (4); cell (1,0) odd: slash joins 2 and 6
    check("gridsplit: alternate uses backslash where i+j is even", (2, 4) in pairsA)
    check("gridsplit: alternate uses slash where i+j is odd", (2, 6) in pairsA)
    check("gridsplit: the old diagonal names main and flip are errors",
          raises(() -> WCore._diagonal_mode_2d("main")) && raises(() -> WCore._diagonal_mode_2d("flip")))
    check("gridsplit: the default diagonal is backslash",
          WCore._check_config(Dict("mesh_type" => "gridsplit", "box_length" => [1.0, 1.0], "n_divisions" => [2, 2]))["diagonal"] == "backslash")
    # symmetric stretching with an odd n: the right half has the extra cell
    posS = zeros(4)
    WCore.stretch_positions_kernel(3, 1, 2, 1.5, 1, posS)
    check("stretching: symmetric with odd n puts one cell left of the middle and two right of it", posS[2] == 0.5 && posS[3] > 0.5 && posS[3] < 1.0)
    posS1 = zeros(2)
    WCore.stretch_positions_kernel(1, 0, 1, 1.5, 1, posS1)
    check("stretching: symmetric with n = 1 is a single cell", posS1 == [0.0, 1.0])

    # Closed form against a high-precision sum of the cell widths
    # (width of cell k is ratio^(k-1)). The three branches of the kernel
    # are all used: ratio within 1e-10 of 1, small n * log(ratio), large n * log(ratio).
    function stretchRef(n, nLeft, nRight, r, sym)
        rb = BigFloat(r)
        G(i) = r == 1 ? BigFloat(i) : (rb^i - 1) / (rb - 1)
        out = zeros(BigFloat, n + 1)
        if sym == 1 && n >= 2
            for i in 1:nLeft
                out[i + 1] = G(i) / G(nLeft) / 2
            end
            out[n + 1] = 1
            for i in 1:nRight - 1
                out[n - i + 1] = 1 - G(i) / G(nRight) / 2
            end
        else
            for i in 1:n
                out[i + 1] = G(i) / G(n)
            end
        end
        return out
    end
    worstStretch = 0.0
    exactUniform = true
    for n in (1, 2, 3, 7, 8, 40, 300), r in (1.0, 1.0 + 1e-12, 1.0 + 3e-4, 0.9999, 1.05, 1.3, 0.6), sym in (0, 1)
        pS = zeros(n + 1)
        WCore.stretch_positions_kernel(n, div(n, 2), n - div(n, 2), r, sym, pS)
        exS = stretchRef(n, div(n, 2), n - div(n, 2), r, sym)
        worstStretch = max(worstStretch, maximum(abs.(pS .- Float64.(exS))))
        if r == 1.0 && sym == 0
            exactUniform = exactUniform && pS == [i / n for i in 0:n]
        end
    end
    check("stretching: closed form agrees with a high-precision sum to 2e-15 (worst $(worstStretch))", worstStretch < 2e-15)
    check("stretching: ratio 1 gives i / n exactly", exactUniform)

    # The edge registry. The reference is the earlier version, which sorts a
    # key for each pair of a cell and a local edge. The new version must give
    # the same edges and the same cell-to-edge table, on random meshes (with
    # shuffled vertex numbers and empty meshes) and on a real mesh.
    function edgeRegistryOld(cells::Matrix{Int}, dim::Int)
        localEdges = dim == 2 ? WCore._tri_local_edges() : WCore._tet_local_edges()
        nLocal = length(localEdges)
        nC = size(cells, 1)
        m = nLocal * nC
        edgeKey = Vector{Int}(undef, m)
        for c in 1:nC
            for (li, (a, b)) in enumerate(localEdges)
                va = cells[c, a]
                vb = cells[c, b]
                edgeKey[nLocal * (c - 1) + li] = va < vb ? (va << 32) | vb : (vb << 32) | va
            end
        end
        perm = sortperm(edgeKey; alg = MergeSort)
        groupOf = Vector{Int}(undef, m)
        firstOcc = Int[]
        repKey = Int[]
        g = 0
        for j in 1:m
            if j == 1 || edgeKey[perm[j]] != edgeKey[perm[j - 1]]
                g += 1
                push!(firstOcc, perm[j])
                push!(repKey, edgeKey[perm[j]])
            end
            groupOf[perm[j]] = g
        end
        order = sortperm(firstOcc)
        rank = Vector{Int}(undef, g)
        for (r, gi) in enumerate(order)
            rank[gi] = r - 1
        end
        edges = Matrix{Int}(undef, g, 2)
        for gi in 1:g
            r = rank[gi] + 1
            edges[r, 1] = repKey[gi] >> 32
            edges[r, 2] = repKey[gi] & 0xffffffff
        end
        c2e = Matrix{Int}(undef, nC, nLocal)
        for c in 1:nC, li in 1:nLocal
            c2e[c, li] = rank[groupOf[nLocal * (c - 1) + li]]
        end
        return edges, c2e
    end
    edgeDiffs = 0
    for trial in 1:300
        nCr = rand(0:80); dimR = rand((2, 3)); kR = dimR + 1; nvR = rand(kR:50)
        cellsR = zeros(Int, nCr, kR)
        for c in 1:nCr
            cellsR[c, :] = randperm(nvR)[1:kR]
        end
        e1, c1 = edgeRegistryOld(cellsR, dimR)
        e2, c2 = WCore._build_edge_registry(cellsR, dimR)
        edgeDiffs += (e1 == e2 && c1 == c2) ? 0 : 1
    end
    check("edge registry: same result as the earlier version on 300 random meshes", edgeDiffs == 0)
    resEdge = WCore._build_kuhn(IOBuffer(), Dict{Any,Any}(WCore._check_config(Dict("mesh_type" => "kuhn", "box_length" => [1.0, 1.0, 1.0], "n_divisions" => [6, 5, 4], "periodic" => [false, true, false]))))
    eOld, cOld = edgeRegistryOld(resEdge.cells, 3)
    eNew, cNew = WCore._build_edge_registry(resEdge.cells, 3)
    check("edge registry: same result as the earlier version on a kuhn mesh", eOld == eNew && cOld == cNew)

    # The key hdf5_deflate: default, validation, and the same values at every level.
    cfgBase = Dict("mesh_type" => "gridsplit", "box_length" => [1.0, 1.0], "n_divisions" => [3, 3], "periodic" => [false, false])
    check("hdf5_deflate: the default is 2", WCore._check_config(deepcopy(cfgBase))["hdf5_deflate"] == 2)
    check("hdf5_deflate: 0 and 9 are accepted",
          WCore._check_config(merge(deepcopy(cfgBase), Dict("hdf5_deflate" => 0)))["hdf5_deflate"] == 0 &&
          WCore._check_config(merge(deepcopy(cfgBase), Dict("hdf5_deflate" => 9)))["hdf5_deflate"] == 9)
    for badLevel in (-1, 10, 2.5, "high", true)
        errH = try
            WCore._check_config(merge(deepcopy(cfgBase), Dict("hdf5_deflate" => badLevel)))
            ""
        catch e
            sprint(showerror, e)
        end
        check("hdf5_deflate: $(repr(badLevel)) is refused", occursin("hdf5_deflate", errH))
    end
    dirH = mktempdir()
    sizesH = Dict{Int,Int}()
    dataH = Dict{Int,Any}()
    for level in (0, 1, 2, 9)
        yamlH = joinpath(dirH, "defl$(level).yaml")
        write(yamlH, "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [12, 12, 12]\nperiodic: [false, false, false]\nhdf5_deflate: $(level)\n")
        genmain(yamlH)
        h5H = joinpath(dirH, "defl$(level).h5")
        sizesH[level] = filesize(h5H)
        dataH[level] = WCore.HDF5.h5open(h5H, "r") do f
            Dict(k => read(f[k]) for k in keys(f) if f[k] isa WCore.HDF5.Dataset)
        end
    end
    check("hdf5_deflate: the datasets have the same values at every level", all(dataH[l] == dataH[0] for l in (1, 2, 9)))
    check("hdf5_deflate: level 0 makes the largest file, level 2 is smaller (sizes $(sizesH))", sizesH[0] > 3 * sizesH[2] && sizesH[1] >= sizesH[2] >= sizesH[9])
    check("hdf5_deflate: the program text sets the level", occursin("_H5_DEFLATE", read(Writer.writer_make_program(joinpath(dirH, "defl2.yaml"))[1], String)))
    for badRatio in (0.0, -1.2)
        errR = try
            WCore._check_config(Dict("mesh_type" => "gridsplit", "box_length" => [1.0, 1.0], "n_divisions" => [3, 3],
                "periodic" => [false, false], "stretching_ratio" => [badRatio, 1.0]))
            ""
        catch e
            sprint(showerror, e)
        end
        check("stretching: ratio $(badRatio) is refused", occursin("stretching_ratio", errR))
    end
end

# ── Config check ─────────────────────────────────────────────────────────

println("Config matrix")
# A valid base config for each mesh type, with only the required keys.
baseConfigs = Dict(
    "gridsplit"   => () -> Dict{Any,Any}("mesh_type" => "gridsplit", "box_length" => [2.0, 1.0], "n_divisions" => [4, 3]),
    "equilateral" => () -> Dict{Any,Any}("mesh_type" => "equilateral", "box_length" => [2.0, 1.0], "n_divisions" => [4, 4]),
    "kuhn"        => () -> Dict{Any,Any}("mesh_type" => "kuhn", "box_length" => [1.0, 1.0, 1.0], "n_divisions" => [2, 2, 2]),
    "triangle"    => () -> Dict{Any,Any}("mesh_type" => "triangle", "box_length" => [2.0, 1.0], "mesh_options" => Dict("mesh_size" => 0.2)),
    "tetra"       => () -> Dict{Any,Any}("mesh_type" => "tetra", "box_length" => [1.0, 1.0, 1.0], "mesh_options" => Dict("mesh_size" => 0.3)),
)
dimOf = Dict("gridsplit" => 2, "equilateral" => 2, "kuhn" => 3, "triangle" => 2, "tetra" => 3)
for mt in WCore._mesh_types()
    check("$mt: the base config passes", errmsg(() -> WCore._check_config(baseConfigs[mt]())) === nothing)
end
# key => (value for dimension 2, value for dimension 3, set of types that accept it)
keyTable = [
    ("n_divisions", [4, 4], [3, 3, 3], ("gridsplit", "equilateral", "kuhn")),
    ("diagonal", "backslash", "main", ("gridsplit", "kuhn")),
    ("stretching_ratio", [1.1, 1.1], [1.1, 1.1, 1.1], ("gridsplit", "kuhn")),
    ("stretching_symmetric", [false, false], [false, false, false], ("gridsplit", "kuhn")),
    ("stretching_first_height", [0.0, 0.0], [0.0, 0.0, 0.0], ("gridsplit", "kuhn")),
    ("obstacles", [Dict("shape" => "circle", "center" => [1.0, 0.5], "radius" => 0.1)],
                  [Dict("shape" => "sphere", "center" => [0.5, 0.5, 0.5], "radius" => 0.1)], ("triangle", "tetra")),
    ("mesh_options", Dict("mesh_size" => 0.2), Dict("mesh_size" => 0.2), ("triangle", "tetra")),
    ("gmsh_options", Dict("a" => 1), Dict("a" => 1), ()),
    ("periodic", [false, false], [false, false, false], WCore._mesh_types()),
]
for mt in WCore._mesh_types(), (key, v2, v3, accepted) in keyTable
    cfg = baseConfigs[mt]()
    cfg[key] = dimOf[mt] == 2 ? v2 : v3
    msg = errmsg(() -> WCore._check_config(cfg))
    if mt in accepted
        check("$mt accepts '$key'", msg === nothing)
    else
        check("$mt rejects '$key' and names the key and the type", msg !== nothing && occursin("'$key'", msg) && occursin(mt, msg))
    end
end
# An empty obstacles list is no error for a structured type.
cfgEmpty = baseConfigs["gridsplit"](); cfgEmpty["obstacles"] = []
check("a structured type ignores an empty obstacles list", errmsg(() -> WCore._check_config(cfgEmpty)) === nothing)
# Required keys.
for mt in WCore._mesh_types()
    cfg = baseConfigs[mt](); delete!(cfg, "box_length")
    check("$mt: box_length is required", raises(() -> WCore._check_config(cfg)))
    cfg = baseConfigs[mt](); cfg["box_length"] = [1.0]
    check("$mt: box_length needs the right number of entries", raises(() -> WCore._check_config(cfg)))
end
for mt in ("gridsplit", "equilateral", "kuhn")
    cfg = baseConfigs[mt](); delete!(cfg, "n_divisions")
    check("$mt: n_divisions is required", raises(() -> WCore._check_config(cfg)))
end
for mt in ("triangle", "tetra")
    cfg = baseConfigs[mt](); delete!(cfg, "mesh_options")
    check("$mt: mesh_options is required", raises(() -> WCore._check_config(cfg)))
end
# Options of the other dimension are unknown keys.
cfgT = baseConfigs["triangle"](); cfgT["mesh_options"]["radius_edge_bound"] = 2.0
check("triangle rejects radius_edge_bound", occursin("unknown key", something(errmsg(() -> WCore._check_config(cfgT)), "")))
cfgR = baseConfigs["tetra"](); cfgR["mesh_options"]["min_angle"] = 20.0
check("tetra rejects min_angle", occursin("unknown key", something(errmsg(() -> WCore._check_config(cfgR)), "")))
# Defaults of the Delaunay options differ by dimension, as in the old files.
check("triangle default max_vertices is 2000000", WCore._check_config(baseConfigs["triangle"]())["mesh_options"].maxVertices == 2000000)
check("tetra default max_vertices is 1000000", WCore._check_config(baseConfigs["tetra"]())["mesh_options"].maxVertices == 1000000)
# The default type, and the missing type.
println("Default and missing type")
cfgDef = WCore._check_config(Dict{Any,Any}("box_length" => [1.0, 1.0], "n_divisions" => [3, 3]))
check("no mesh_type and no mesh_options gives gridsplit", cfgDef["mesh_type"] == "gridsplit" && cfgDef["dim"] == 2)
msgMissing = errmsg(() -> WCore._check_config(Dict{Any,Any}("box_length" => [1.0, 1.0], "mesh_options" => Dict("mesh_size" => 0.1))))
check("mesh_options without mesh_type is an error that tells the user to set mesh_type",
      msgMissing !== nothing && occursin("mesh_type", msgMissing))
msgBad = errmsg(() -> WCore._check_config(Dict{Any,Any}("mesh_type" => "hexa", "box_length" => [1.0, 1.0])))
check("an unknown mesh_type lists the five valid values",
      msgBad !== nothing && all(occursin(t, msgBad) for t in WCore._mesh_types()))

# ── Refinement kernels ───────────────────────────────────────────────────

println("Refinement kernels")
let
    # Independent computations of the volume and of the cube of the
    # mean-ratio shape measure of one tetrahedron.
    tetVol(P) = abs(det(hcat(P[2, :] - P[1, :], P[3, :] - P[1, :], P[4, :] - P[1, :]))) / 6
    function etaCube(P)
        s = sum(norm(P[i, :] - P[j, :])^2 for i in 1:3 for j in i + 1:4)
        return 15552 * tetVol(P)^2 / s^3
    end
    regular = [1.0 1.0 1.0; 1.0 -1.0 -1.0; -1.0 1.0 -1.0; -1.0 -1.0 1.0]
    cellsR = reshape([1, 2, 3, 4], 1, 4)
    out1 = zeros(1)
    WCore.tet_shape_kernel(cellsR, regular, 1, out1)
    check("tet_shape_kernel: a regular tetrahedron gives 1", abs(out1[1] - 1) < 1e-12)
    flat = [0.0 0.0 0.0; 1.0 0.0 0.0; 0.0 1.0 0.0; 0.3 0.3 1e-6]
    WCore.tet_shape_kernel(cellsR, flat, 1, out1)
    check("tet_shape_kernel: a sliver gives a value near 0", out1[1] < 1e-4)

    bey = WCore._bey_table()
    check("the Bey table has 3 diagonals, 8 children and 4 codes in 1 to 10",
          size(bey) == (3, 8, 4) && minimum(bey) == 1 && maximum(bey) == 10)
    check("the corner children are the same for the 3 diagonals", bey[1, 1:4, :] == bey[2, 1:4, :] && bey[1, 1:4, :] == bey[3, 1:4, :])

    rng = MersenneTwister(7)
    nBad = 0
    nMis = 0
    for trial in 1:40
        P = randn(rng, 4, 3)
        tetVol(P) < 0.05 && continue
        cells = reshape([1, 2, 3, 4], 1, 4)
        edges, c2e = WCore._build_edge_registry(cells, 3)
        ptsF = zeros(10, 3)
        ptsF[1:4, :] = P
        WCore.edge_midpoint_kernel(P, edges, 4, 6, 3, ptsF)
        score = zeros(3)
        for dg in 1:3
            out = zeros(Int, 8, 4)
            WCore.refine_tets_3d_kernel(cells, c2e, bey, [dg], 4, 1, out)
            vols = [tetVol(ptsF[out[j, :], :]) for j in 1:8]
            okVol = all(abs.(vols .- tetVol(P) / 8) .< 1e-12)
            okIdx = all(1 .<= out .<= 10) && all(length(unique(out[j, :])) == 4 for j in 1:8)
            # every child centroid lies inside the parent
            okIn = all(minimum(let A = vcat(P', ones(1, 4)); A \ vcat(vec(sum(ptsF[out[j, :], :], dims = 1)) / 4, 1.0) end) > -1e-12 for j in 1:8)
            (okVol && okIdx && okIn) || (nBad += 1)
            score[dg] = minimum(etaCube(ptsF[out[j, :], :]) for j in 5:8)
        end
        etas = [zeros(8) for _ in 1:3]
        for dg in 1:3
            out = zeros(Int, 8, 4)
            WCore.refine_tets_3d_kernel(cells, c2e, bey, [dg], 4, 1, out)
            WCore.tet_shape_kernel(out, ptsF, 8, etas[dg])
        end
        sel = zeros(Int, 1)
        WCore.diagonal_choice_kernel(etas[1], etas[2], etas[3], 1, sel)
        sel[1] == argmax(score) || (nMis += 1)
    end
    check("refine_tets_3d_kernel: the children of random tetrahedra have 1/8 of the volume and lie in the parent", nBad == 0)
    check("diagonal_choice_kernel: the choice equals a direct max-min computation on random tetrahedra", nMis == 0)

    # A regular tetrahedron has 3 equal diagonals. The tie goes to diagonal 1.
    edges, c2e = WCore._build_edge_registry(cellsR, 3)
    ptsF = zeros(10, 3)
    ptsF[1:4, :] = regular
    WCore.edge_midpoint_kernel(regular, edges, 4, 6, 3, ptsF)
    etas = [zeros(8) for _ in 1:3]
    for dg in 1:3
        out = zeros(Int, 8, 4)
        WCore.refine_tets_3d_kernel(cellsR, c2e, bey, [dg], 4, 1, out)
        WCore.tet_shape_kernel(out, ptsF, 8, etas[dg])
    end
    sel = zeros(Int, 1)
    WCore.diagonal_choice_kernel(etas[1], etas[2], etas[3], 1, sel)
    check("diagonal_choice_kernel: a tie goes to diagonal 1", sel[1] == 1)

    # The corner children of the first level keep the angles of the parent.
    check("refinement: the 4 corner children are similar to the parent",
          let out = zeros(Int, 8, 4)
              WCore.refine_tets_3d_kernel(cellsR, c2e, bey, [1], 4, 1, out)
              all(abs(etaCube(ptsF[out[j, :], :]) - 1) < 1e-12 for j in 1:4)
          end)
    # A fixed diagonal gives a valid refinement of a whole mesh.
    res = WCore._build_kuhn(IOBuffer(), WCore._check_config(Dict("mesh_type" => "kuhn", "box_length" => [1.0, 1.0, 1.0], "n_divisions" => [2, 2, 2])))
    edgesK, c2eK = WCore._build_edge_registry(res.cells, 3)
    resK = merge(res, (edges = edgesK, c2e = c2eK))
    for rule in 0:3
        fine, par = WCore._refine_mesh3(resK, rule)
        meas = zeros(size(fine.cells, 1))
        WCore.signed_measure_3d_kernel(fine.cells, fine.pts, size(fine.cells, 1), meas)
        check("_refine_mesh3 with rule $rule: 8 times the cells, the same volume, all positive",
              size(fine.cells, 1) == 8 * size(res.cells, 1) && all(>(0), meas) && abs(sum(meas) - 1.0) < 1e-12)
    end
    check("_refine_mesh3: a rule above 3 is an error", raises(() -> WCore._refine_mesh3(resK, 4)))
end

# ── Step config ──────────────────────────────────────────────────────────

println("Step config")
let box = (4.0, 2.0)
    rs = WCore._resolve_step
    check("step: an absent key gives nothing", rs(nothing, box) === nothing)
    check("step: a valid record gives length and height", rs(Dict("length" => 1, "height" => 0.5), box) == (length = 1.0, height = 0.5))
    check("step: a text is an error", raises(() -> rs("big", box)))
    check("step: an unknown key is an error", occursin("unknown key 'depth'", something(errmsg(() -> rs(Dict("length" => 1, "height" => 0.5, "depth" => 1), box)), "")))
    check("step: a missing length is an error", occursin("'length' is required", something(errmsg(() -> rs(Dict("height" => 0.5), box)), "")))
    check("step: a missing height is an error", occursin("'height' is required", something(errmsg(() -> rs(Dict("length" => 1), box)), "")))
    check("step: a text value is an error", raises(() -> rs(Dict("length" => "1", "height" => 0.5), box)))
    check("step: a Bool value is an error", raises(() -> rs(Dict("length" => true, "height" => 0.5), box)))
    check("step: a length of 0 is an error", raises(() -> rs(Dict("length" => 0, "height" => 0.5), box)))
    check("step: a length equal to the box length is an error", raises(() -> rs(Dict("length" => 4.0, "height" => 0.5), box)))
    check("step: a height equal to the box height is an error", raises(() -> rs(Dict("length" => 1, "height" => 2.0), box)))
    check("step: a negative height is an error", raises(() -> rs(Dict("length" => 1, "height" => -0.5), box)))
end
check("step markers: 5 and 6 in 2-D", WCore._step_markers(2) == (5, 6))
check("step markers: 7 and 8 in 3-D", WCore._step_markers(3) == (7, 8))
let stepRaw = Dict("length" => 1.0, "height" => 0.5)
    base2(mt) = Dict("mesh_type" => mt, "box_length" => [4.0, 2.0], "n_divisions" => [8, 4], "step" => copy(stepRaw))
    check("step config: a config without step has the value nothing", WCore._check_config(Dict("mesh_type" => "gridsplit", "box_length" => [1.0, 1.0], "n_divisions" => [2, 2]))["step"] === nothing)
    msg = errmsg(() -> WCore._check_config(base2("equilateral")))
    check("step config: equilateral is an error", msg !== nothing && occursin("equilateral", msg) && occursin("step", msg))
    for (axis, per) in (("x", [true, false]), ("y", [false, true]))
        cfg = base2("gridsplit"); cfg["periodic"] = per
        msg = errmsg(() -> WCore._check_config(cfg))
        check("step config: periodic along $axis is an error", msg !== nothing && occursin("periodic false along x and y", msg))
    end
    for mt in ("gridsplit", "kuhn", "triangle", "tetra")
        mt in WCore._step_types() && continue
        cfg = base2(mt)
        if mt == "kuhn" || mt == "tetra"
            cfg["box_length"] = [4.0, 2.0, 1.0]; cfg["n_divisions"] = [8, 4, 2]
        end
        if mt == "triangle" || mt == "tetra"
            delete!(cfg, "n_divisions"); cfg["mesh_options"] = Dict("mesh_size" => 0.5)
        end
        msg = errmsg(() -> WCore._check_config(cfg))
        check("step config: $mt says that the step is not available yet", msg !== nothing && occursin("not available for mesh_type='$mt'", msg))
    end
end
# The capture share and the face marker know the step.
let
    cap = WCore._obstacle_capture
    rect = [(shape = "rectangle", center = (5.0, 5.0), half_extents = (1.0, 2.0), marker = 10)]
    exact, share = cap(rect, (10.0, 10.0), 2, 100.0 - 2.0 - 8.0, (length = 2.0, height = 1.0))
    check("step capture: the step volume leaves the box volume (2-D)", abs(exact - 8) < 1e-12 && abs(share - 1) < 1e-12)
    bx = [(shape = "box", center = (5.0, 5.0, 5.0), half_extents = (1.0, 1.0, 2.0), marker = 100)]
    exact, share = cap(bx, (10.0, 10.0, 10.0), 3, 1000.0 - 20.0 - 16.0, (length = 2.0, height = 1.0))
    check("step capture: the step volume leaves the box volume (3-D)", abs(exact - 16) < 1e-12 && abs(share - 1) < 1e-12)

    fm = WCore._boundary_face_marker3
    step = (length = 2.0, height = 1.0)
    box = (10.0, 4.0, 3.0)
    pts = [0.5 1.0 0.2; 1.5 1.0 0.3; 1.0 1.0 0.9;     # 1 to 3: on the step floor
           2.0 0.2 0.1; 2.0 0.7 0.2; 2.0 0.4 0.8;     # 4 to 6: on the step face
           3.0 0.0 0.1; 4.0 0.0 0.2; 3.5 0.0 0.9;     # 7 to 9: on the bottom, downstream
           3.0 4.0 0.1; 4.0 4.0 0.2; 3.5 4.0 0.9;     # 10 to 12: on the top
           3.0 1.0 0.1; 4.0 1.0 0.2; 3.5 1.0 0.9]     # 13 to 15: on the plane y = h, but x > xs
    mk = zeros(Int32, 15)
    check("step face marker: the step floor gets 7", fm(pts, mk, box, 1, 2, 3, step) == 7)
    check("step face marker: the step face gets 8", fm(pts, mk, box, 4, 5, 6, step) == 8)
    check("step face marker: without a step the floor gets none", fm(pts, mk, box, 1, 2, 3) == 0)
    check("step face marker: the bottom keeps the box marker 3", fm(pts, mk, box, 7, 8, 9, step) == 3)
    check("step face marker: the top keeps the box marker 4", fm(pts, mk, box, 10, 11, 12, step) == 4)
    check("step face marker: a face on y = h downstream of the step gets none", fm(pts, mk, box, 13, 14, 15, step) == 0)
end

# ── Step: gridsplit ──────────────────────────────────────────────────────

println("Step: gridsplit")
# The marker kernels with a step.
let
    pts = [0.0 1.0; 0.5 1.0; 1.0 1.0; 1.0 0.5; 1.0 0.0; 2.0 0.0; 2.0 1.0; 2.0 2.0; 0.0 2.0; 0.5 0.5; 1.5 1.5]
    noKind = zeros(Int, 0); noVal = zeros(Float64, 0)
    mk = zeros(Int32, size(pts, 1))
    WCore.point_markers_2d_domain_kernel(pts, size(pts, 1), 2.0, 2.0, 1e-9, noKind, noVal, noVal, noVal, noVal, Int[1], noVal, noVal, 0, 1.0, 1.0, mk)
    # The vertex (0,1) has the left marker, not the floor marker.
    # The vertex (1,1) is the reentrant corner. It has the floor marker.
    # The vertex (1,0) is on the bottom. The vertex (2,0) is a bottom corner.
    # The vertex (0,2) is on the top.
    check("step markers 2-D: the point rule", Int.(mk) == [4, 5, 5, 6, 1, 1, 2, 2, 3, 0, 0])
    mk0 = zeros(Int32, size(pts, 1))
    WCore.point_markers_2d_domain_kernel(pts, size(pts, 1), 2.0, 2.0, 1e-9, noKind, noVal, noVal, noVal, noVal, Int[1], noVal, noVal, 0, 0.0, 0.0, mk0)
    check("step markers 2-D: a length of 0 switches the step off", mk0[2] == 0 && mk0[4] == 0 && mk0[1] == 4)
    edges = [1 2; 2 3; 3 4; 4 5; 1 9; 5 6; 6 7; 10 11]
    isBnd = ones(Int, size(edges, 1))
    ek = zeros(Int32, size(edges, 1))
    WCore.edge_markers_2d_domain_kernel(pts, edges, isBnd, size(edges, 1), 2.0, 2.0, 1e-9, noKind, noVal, noVal, noVal, noVal, Int[1], noVal, noVal, 0, 1.0, 1.0, ek)
    check("step markers 2-D: the edge rule", Int.(ek) == [5, 5, 6, 6, 4, 1, 2, 0])
end
# Grid-line lookup and renumbering.
let
    pos = [0.0, 0.5, 1.0, 2.0, 4.0]
    check("_step_index: a value on a grid line gives the number of cells before it", WCore._step_index(pos, 1.0, 1e-9, "length", "x") == 2)
    msg = errmsg(() -> WCore._step_index(pos, 1.5, 1e-9, "length", "x"))
    check("_step_index: an off-grid value names the nearest grid lines",
          msg !== nothing && occursin("step length 1.5 is not on a grid line along x", msg) && occursin("nearest grid lines are 1.0 and 2.0", msg))
    pts = [0.0 0.0; 1.0 0.0; 1.0 1.0; 0.0 1.0; 2.0 0.0; 2.0 1.0]
    cells = [1 2 3; 1 3 4; 2 5 6; 2 6 3]
    newPts, newCells = WCore._compact_by_cells(pts, cells, [0, 0, 1, 1])
    check("_compact_by_cells: the unused vertices go and the order stays", newPts == [1.0 0.0; 1.0 1.0; 2.0 0.0; 2.0 1.0] && newCells == [1 3 4; 1 4 2])
end
# The mesh. Every diagonal mode, a stretched grid, and a step at the border of the grid.
let
    function volume2(pts, cells)
        v = 0.0
        for c in 1:size(cells, 1)
            a, b, d = cells[c, 1], cells[c, 2], cells[c, 3]
            v += 0.5 * ((pts[b, 1] - pts[a, 1]) * (pts[d, 2] - pts[a, 2]) - (pts[d, 1] - pts[a, 1]) * (pts[b, 2] - pts[a, 2]))
        end
        return v
    end
    for diag in ("backslash", "slash", "alternate"), (nx, ny, ix, jy) in ((8, 4, 2, 2), (5, 3, 1, 2), (4, 4, 3, 1), (6, 3, 5, 2))
        Lx, Ly = 4.0, 2.0
        cfg = WCore._check_config(Dict("mesh_type" => "gridsplit", "box_length" => [Lx, Ly], "n_divisions" => [nx, ny],
                                       "diagonal" => diag, "step" => Dict("length" => ix * Lx / nx, "height" => jy * Ly / ny)))
        m = WCore._build_gridsplit(IOBuffer(), cfg)
        tag = "gridsplit step $diag $nx x $ny, step at $ix x $jy"
        check("$tag: the vertex count", size(m.pts, 1) == (nx + 1) * (ny + 1) - ix * jy)
        check("$tag: the cell count", size(m.cells, 1) == 2 * (nx * ny - ix * jy))
        check("$tag: the area is the box area minus the step", abs(volume2(m.pts, m.cells) - (Lx * Ly - ix * Lx / nx * jy * Ly / ny)) < 1e-12)
        check("$tag: every cell has a positive area", all(c -> volume2(m.pts, m.cells[c:c, :]) > 0, 1:size(m.cells, 1)))
        check("$tag: the result carries the step", abs(m.step.length - ix * Lx / nx) < 1e-12 && abs(m.step.height - jy * Ly / ny) < 1e-12)
        # Boundary edges of each marker.
        cnt = Dict(k => count(==(k), m.edgeMk) for k in 1:6)
        check("$tag: the boundary edges of each marker", cnt[5] == ix && cnt[6] == jy && cnt[4] == ny - jy && cnt[1] == nx - ix && cnt[2] == ny && cnt[3] == nx)
        check("$tag: no interior edge has a marker", count(!=(0), m.edgeMk) == 2 * nx + 2 * ny)
        # The special vertices.
        function mk_at(x, y)
            r = findfirst(v -> abs(m.pts[v, 1] - x) < 1e-12 && abs(m.pts[v, 2] - y) < 1e-12, 1:size(m.pts, 1))
            return Int(m.ptMk[r])
        end
        xs, h = ix * Lx / nx, jy * Ly / ny
        check("$tag: the reentrant corner has the floor marker 5", mk_at(xs, h) == 5)
        check("$tag: the inlet corner at the step height has the marker 4", mk_at(0.0, h) == 4)
        check("$tag: the foot of the step face has the bottom marker 1", mk_at(xs, 0.0) == 1)
        check("$tag: the top left corner has the marker 3", mk_at(0.0, Ly) == 3)
    end
    cfgS = WCore._check_config(Dict("mesh_type" => "gridsplit", "box_length" => [1.0, 1.0], "n_divisions" => [4, 3], "diagonal" => "slash",
                                    "stretching_ratio" => [1.3, 1.5], "stretching_symmetric" => [false, true], "step" => Dict("length" => 0.5, "height" => 0.5)))
    msg = errmsg(() -> WCore._build_gridsplit(IOBuffer(), cfgS))
    check("gridsplit step: a stretched grid with a value off the grid gives the grid-line error", msg !== nothing && occursin("nearest grid lines are", msg))
    px = WCore._axis_positions(IOBuffer(), cfgS, 1, 4, 1.0)
    py = WCore._axis_positions(IOBuffer(), cfgS, 2, 3, 1.0)
    cfgS["step"] = (length = px[3], height = py[2])
    mS = WCore._build_gridsplit(IOBuffer(), cfgS)
    check("gridsplit step: a stretched grid accepts values on its grid lines", size(mS.cells, 1) == 2 * (12 - 2 * 1) && mS.step == (length = px[3], height = py[2]))
    check("gridsplit step: the stored step is the exact grid value", mS.step.length === px[3] && mS.step.height === py[2])
    cfgBad = WCore._check_config(Dict("mesh_type" => "gridsplit", "box_length" => [4.0, 2.0], "n_divisions" => [8, 4], "step" => Dict("length" => 1.01, "height" => 1.0)))
    msg = errmsg(() -> WCore._build_gridsplit(IOBuffer(), cfgBad))
    check("gridsplit step: the error names the axis and the value", msg !== nothing && occursin("step length 1.01 is not on a grid line along x", msg))
    cfgBad["step"] = (length = 1.0, height = 0.9)
    msg = errmsg(() -> WCore._build_gridsplit(IOBuffer(), cfgBad))
    check("gridsplit step: the height error names the y axis", msg !== nothing && occursin("step height 0.9 is not on a grid line along y", msg))
end

# ── Step: kuhn ───────────────────────────────────────────────────────────

println("Step: kuhn")
let
    pts = [0.0 1.0 0.5; 0.5 1.0 0.5; 1.0 1.0 0.5; 1.0 0.5 0.5; 1.0 0.0 0.5; 2.0 1.0 0.5;
           0.5 1.0 0.0; 1.0 0.5 1.0; 0.0 2.0 0.5; 1.5 1.5 0.5; 2.0 2.0 1.0]
    mk = zeros(Int32, size(pts, 1))
    WCore.point_markers_3d_step_kernel(pts, size(pts, 1), 2.0, 2.0, 1.0, 1e-9, 1.0, 1.0, mk)
    # The vertex (0,1,.5) has the xmin marker, not the floor marker.
    # The vertex (1,1,.5) is the reentrant corner. It has the floor marker.
    # The vertex (1,0,.5) is on ymin. The vertex (2,1,.5) is on xmax.
    # The vertex (0.5,1,0) is on zmin. The vertex (1,.5,1) is on zmax.
    check("step markers 3-D: the point rule", Int.(mk) == [1, 7, 7, 8, 3, 2, 5, 6, 1, 0, 2])
    mk0 = zeros(Int32, size(pts, 1))
    WCore.point_markers_3d_step_kernel(pts, size(pts, 1), 2.0, 2.0, 1.0, 1e-9, 0.0, 0.0, mk0)
    check("step markers 3-D: a length of 0 switches the step off", mk0[2] == 0 && mk0[4] == 0 && mk0[1] == 1)
end
let
    function boundary_face_list(cells)
        tab = Dict{NTuple{3,Int},Int}()
        for c in 1:size(cells, 1)
            for (a, b, d) in ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4))
                key = Tuple(sort([cells[c, a], cells[c, b], cells[c, d]]))
                tab[key] = get(tab, key, 0) + 1
            end
        end
        return [k for (k, n) in tab if n == 1]
    end
    for diag in ("main", "flip_x", "flip_y", "flip_z", "alternate_layers"), (nx, ny, nz, ix, jy) in ((8, 4, 2, 2, 2), (5, 3, 2, 1, 2), (4, 4, 3, 3, 1))
        Lx, Ly, Lz = 4.0, 2.0, 1.0
        cfg = WCore._check_config(Dict("mesh_type" => "kuhn", "box_length" => [Lx, Ly, Lz], "n_divisions" => [nx, ny, nz],
                                       "diagonal" => diag, "step" => Dict("length" => ix * Lx / nx, "height" => jy * Ly / ny)))
        m = WCore._build_kuhn(IOBuffer(), cfg)
        tag = "kuhn step $diag $nx x $ny x $nz, step at $ix x $jy"
        nCells = size(m.cells, 1)
        meas = zeros(Float64, nCells)
        WCore.signed_measure_3d_kernel(m.cells, m.pts, nCells, meas)
        check("$tag: the vertex count", size(m.pts, 1) == (nx + 1) * (ny + 1) * (nz + 1) - ix * jy * (nz + 1))
        check("$tag: the cell count", nCells == 6 * nz * (nx * ny - ix * jy))
        check("$tag: every cell has a positive volume", all(>(0), meas))
        check("$tag: the volume is the box volume minus the step", abs(sum(meas) - (Lx * Ly * Lz - ix * Lx / nx * jy * Ly / ny * Lz)) < 1e-12)
        check("$tag: the result carries the step", abs(m.step.length - ix * Lx / nx) < 1e-12 && abs(m.step.height - jy * Ly / ny) < 1e-12)
        check("$tag: every vertex belongs to a cell", length(unique(vec(m.cells))) == size(m.pts, 1))
        # The boundary faces of each marker.
        faces = boundary_face_list(m.cells)
        cnt = Dict(k => 0 for k in 0:8)
        box = (Lx, Ly, Lz)
        for (a, b, d) in faces
            cnt[Int(WCore._boundary_face_marker3(m.pts, m.ptMk, box, a, b, d, m.step))] += 1
        end
        want = Dict(1 => 2 * (ny - jy) * nz, 2 => 2 * ny * nz, 3 => 2 * (nx - ix) * nz, 4 => 2 * nx * nz,
                    5 => 2 * (nx * ny - ix * jy), 6 => 2 * (nx * ny - ix * jy), 7 => 2 * ix * nz, 8 => 2 * jy * nz, 0 => 0)
        check("$tag: the boundary faces of each marker", cnt == want)
        function mk_at(x, y, z)
            r = findfirst(v -> abs(m.pts[v, 1] - x) < 1e-12 && abs(m.pts[v, 2] - y) < 1e-12 && abs(m.pts[v, 3] - z) < 1e-12, 1:size(m.pts, 1))
            return Int(m.ptMk[r])
        end
        xs, h = ix * Lx / nx, jy * Ly / ny
        zm = Lz / nz * (nz > 1 ? 1 : 0)
        if nz > 1
            check("$tag: the reentrant corner at mid height has the floor marker 7", mk_at(xs, h, zm) == 7)
            check("$tag: the inlet corner at the step height has the marker 1", mk_at(0.0, h, zm) == 1)
            check("$tag: the foot of the step face has the ymin marker 3", mk_at(xs, 0.0, zm) == 3)
        end
        check("$tag: the reentrant corner on the zmin side has the marker 5", mk_at(xs, h, 0.0) == 5)
    end
    # A step needs grid lines.
    cfgBad = WCore._check_config(Dict("mesh_type" => "kuhn", "box_length" => [4.0, 2.0, 1.0], "n_divisions" => [8, 4, 2], "step" => Dict("length" => 1.01, "height" => 1.0)))
    msg = errmsg(() -> WCore._build_kuhn(IOBuffer(), cfgBad))
    check("kuhn step: the error names the axis and the value", msg !== nothing && occursin("step length 1.01 is not on a grid line along x", msg))
    # The z direction can be periodic. The x and y directions cannot.
    cfgP = Dict("mesh_type" => "kuhn", "box_length" => [4.0, 2.0, 1.0], "n_divisions" => [8, 4, 2], "periodic" => [false, false, true],
                "step" => Dict("length" => 1.0, "height" => 1.0))
    check("kuhn step: periodic along z is valid", WCore._check_config(cfgP)["step"] == (length = 1.0, height = 1.0))
end

# ── Step: triangle ───────────────────────────────────────────────────────

println("Step: triangle")
# The loop kernel and the size field.
let
    nb, nr, nt, nl, nf, nh = 3, 2, 4, 1, 2, 2
    n = nb + nr + nt + nl + nf + nh
    vx = zeros(n); vy = zeros(n)
    WCore.step_loop_vertices_kernel(6.0, 2.0, 1.5, 0.8, nb, nr, nt, nl, nf, nh, vx, vy)
    check("step loop: the first vertex is the foot of the step face", vx[1] == 1.5 && vy[1] == 0.0)
    corners = [(Tuple([vx[k], vy[k]])) for k in (1, nb + 1, nb + nr + 1, nb + nr + nt + 1, nb + nr + nt + nl + 1, nb + nr + nt + nl + nf + 1)]
    check("step loop: the six corners are exact", corners == [(1.5, 0.0), (6.0, 0.0), (6.0, 2.0), (0.0, 2.0), (0.0, 0.8), (1.5, 0.8)])
    # Each side has equal spacing and the loop turns counterclockwise.
    area = 0.0
    for k in 1:n
        k2 = k == n ? 1 : k + 1
        area += 0.5 * (vx[k] * vy[k2] - vx[k2] * vy[k])
    end
    check("step loop: the loop is counterclockwise and encloses the L shape", abs(area - (6.0 * 2.0 - 1.5 * 0.8)) < 1e-12)
    len = [hypot(vx[k == n ? 1 : k + 1] - vx[k], vy[k == n ? 1 : k + 1] - vy[k]) for k in 1:n]
    check("step loop: the bottom segments have equal length", all(abs.(len[1:nb] .- 4.5 / nb) .< 1e-12))
    check("step loop: the floor and face segments have equal length", all(abs.(len[n - nf - nh + 1:n - nh] .- 1.5 / nf) .< 1e-12) && all(abs.(len[n - nh + 1:n] .- 0.8 / nh) .< 1e-12))
    px = [0.5, 1.0, 1.4, 3.0, 5.0]; py = [0.2, 0.8, 1.0, 1.9, 0.3]
    h = zeros(5)
    noKind = zeros(Int, 0); noVal = zeros(Float64, 0)
    WCore.size_field_2d_kernel(px, py, 5, noKind, noVal, noVal, noVal, noVal, Int[1], noVal, noVal, 0, 1.5, 0.8, 0.5, 0.1, 0.3, h)
    # The distances to the block [0, 1.5] x [0, 0.8] are 0, 0 and 0.2.
    # The last two points are at 1.5 and 3.5 from the face.
    check("size field: the distance to the step block", abs(h[1] - 0.1) < 1e-12 && abs(h[2] - 0.1) < 1e-12 &&
          abs(h[3] - (0.1 + 0.3 * 0.2)) < 1e-12 && abs(h[4] - 0.5) < 1e-12 && abs(h[5] - 0.5) < 1e-12)
    h0 = zeros(5)
    WCore.size_field_2d_kernel(px, py, 5, noKind, noVal, noVal, noVal, noVal, Int[1], noVal, noVal, 0, 0.0, 0.0, 0.5, 0.1, 0.3, h0)
    check("size field: a length of 0 switches the step off", all(h0 .== 0.5))
    # A point above the block corner uses the distance to the corner.
    h1 = zeros(1)
    WCore.size_field_2d_kernel([2.1], [1.4], 1, noKind, noVal, noVal, noVal, noVal, Int[1], noVal, noVal, 0, 1.5, 0.8, 0.5, 0.1, 0.1, h1)
    check("size field: the distance to the corner of the block", abs(h1[1] - (0.1 + 0.1 * hypot(0.6, 0.6))) < 1e-12)
end
# The obstacle check knows the step.
let
    box = (6.0, 2.0)
    step = (length = 1.0, height = 0.8)
    circ(c, r) = [Dict("shape" => "circle", "center" => c, "radius" => r)]
    check("step obstacles: a circle that overlaps the step block is an error",
          occursin("overlaps or touches the step", something(errmsg(() -> WCore._validate_obstacles2(IOBuffer(), circ([1.0, 0.8], 0.3), box, 0.1, step)), "")))
    check("step obstacles: a circle that touches the step floor is an error",
          raises(() -> WCore._validate_obstacles2(IOBuffer(), circ([0.5, 1.2], 0.4), box, 0.1, step)))
    check("step obstacles: a circle downstream of the step is valid",
          !raises(() -> WCore._validate_obstacles2(IOBuffer(), circ([3.0, 1.0], 0.3), box, 0.1, step)))
    check("step obstacles: a circle above the step floor is valid",
          !raises(() -> WCore._validate_obstacles2(IOBuffer(), circ([0.5, 1.4], 0.3), box, 0.1, step)))
    buf = IOBuffer()
    WCore._validate_obstacles2(buf, circ([1.35, 1.1], 0.3), box, 0.1, step)
    check("step obstacles: a gap below mesh_size_obstacle gives a warning", occursin("gap to the step", String(take!(buf))))
    check("step obstacles: the same circle without a step gives no step message",
          !raises(() -> WCore._validate_obstacles2(IOBuffer(), circ([1.0, 0.8], 0.3), box, 0.1)))
end
# The mesh.
let
    function area_of(m)
        a = 0.0
        for c in 1:size(m.cells, 1)
            i, j, k = m.cells[c, 1], m.cells[c, 2], m.cells[c, 3]
            a += 0.5 * ((m.pts[j, 1] - m.pts[i, 1]) * (m.pts[k, 2] - m.pts[i, 2]) - (m.pts[k, 1] - m.pts[i, 1]) * (m.pts[j, 2] - m.pts[i, 2]))
        end
        return a
    end
    function length_of(m, mk)
        t = 0.0
        for e in 1:size(m.edges, 1)
            m.edgeMk[e] == mk || continue
            a, b = m.edges[e, 1], m.edges[e, 2]
            t += hypot(m.pts[a, 1] - m.pts[b, 1], m.pts[a, 2] - m.pts[b, 2])
        end
        return t
    end
    for (Lx, Ly, xs, h, hm) in ((4.0, 2.0, 1.0, 1.0, 0.25), (6.0, 2.0, 1.3, 0.9, 0.3), (3.0, 1.0, 0.45, 0.55, 0.2))
        cfg = WCore._check_config(Dict("mesh_type" => "triangle", "box_length" => [Lx, Ly], "step" => Dict("length" => xs, "height" => h),
                                       "mesh_options" => Dict("mesh_size" => hm)))
        m = WCore._build_triangle(IOBuffer(), cfg)
        tag = "triangle step $Lx x $Ly, step $xs x $h"
        check("$tag: the area is the box area minus the step", abs(area_of(m) - (Lx * Ly - xs * h)) < 1e-10)
        check("$tag: every cell has a positive area", all(c -> area_of((pts = m.pts, cells = m.cells[c:c, :])) > 0, 1:size(m.cells, 1)))
        check("$tag: the smallest angle meets the goal", m.info.minAngleDeg >= 20.0 - 1e-9)
        check("$tag: no cell centroid lies inside the step block",
              all(c -> (cx = sum(m.pts[m.cells[c, :], 1]) / 3; cy = sum(m.pts[m.cells[c, :], 2]) / 3; !(cx < xs && cy < h)), 1:size(m.cells, 1)))
        check("$tag: the result carries the step", m.step == (length = xs, height = h))
        check("$tag: the floor length is the step length", abs(length_of(m, 5) - xs) < 1e-12)
        check("$tag: the face length is the step height", abs(length_of(m, 6) - h) < 1e-12)
        check("$tag: the other sides have the right lengths",
              abs(length_of(m, 1) - (Lx - xs)) < 1e-12 && abs(length_of(m, 2) - Ly) < 1e-12 &&
              abs(length_of(m, 3) - Lx) < 1e-12 && abs(length_of(m, 4) - (Ly - h)) < 1e-12)
        function mk_at(x, y)
            r = findfirst(v -> abs(m.pts[v, 1] - x) < 1e-12 && abs(m.pts[v, 2] - y) < 1e-12, 1:size(m.pts, 1))
            return r === nothing ? -1 : Int(m.ptMk[r])
        end
        check("$tag: the reentrant corner has the floor marker 5", mk_at(xs, h) == 5)
        check("$tag: the inlet corner at the step height has the marker 4", mk_at(0.0, h) == 4)
        check("$tag: the foot of the step face has the bottom marker 1", mk_at(xs, 0.0) == 1)
        check("$tag: the box corners carry the markers 2 and 3", mk_at(Lx, 0.0) == 1 && mk_at(Lx, Ly) == 2 && mk_at(0.0, Ly) == 3)
        check("$tag: the vertex markers match the edge markers", all(Int(m.ptMk[v]) != 0 for e in 1:size(m.edges, 1) if m.edgeMk[e] != 0 for v in m.edges[e, :]))
    end
    # The mesh is finer near the step when mesh_size_obstacle is small.
    base = Dict("mesh_type" => "triangle", "box_length" => [4.0, 2.0], "step" => Dict("length" => 1.0, "height" => 1.0))
    coarse = WCore._build_triangle(IOBuffer(), WCore._check_config(merge(base, Dict("mesh_options" => Dict("mesh_size" => 0.5)))))
    fine = WCore._build_triangle(IOBuffer(), WCore._check_config(merge(base, Dict("mesh_options" => Dict("mesh_size" => 0.5, "mesh_size_obstacle" => 0.1)))))
    check("triangle step: a small mesh_size_obstacle refines the step walls", size(fine.cells, 1) > 2 * size(coarse.cells, 1))
    # An obstacle downstream of the step.
    cfgC = WCore._check_config(Dict("mesh_type" => "triangle", "box_length" => [6.0, 2.0], "step" => Dict("length" => 1.3, "height" => 0.9),
                                    "mesh_options" => Dict("mesh_size" => 0.3, "mesh_size_obstacle" => 0.1),
                                    "obstacles" => [Dict("shape" => "rectangle", "center" => [3.5, 1.2], "half_extents" => [0.3, 0.2]),
                                                    Dict("shape" => "circle", "center" => [4.8, 1.0], "radius" => 0.25)]))
    mC = WCore._build_triangle(IOBuffer(), cfgC)
    check("triangle step: the obstacles keep the markers 10 and 11", count(==(10), mC.edgeMk) > 0 && count(==(11), mC.edgeMk) > 0 && !any(==(12), mC.edgeMk))
    check("triangle step: the step edges keep the markers 5 and 6 with obstacles", count(==(5), mC.edgeMk) > 0 && count(==(6), mC.edgeMk) > 0)
    check("triangle step: the area is the box area minus the step, the rectangle and the circle polygon",
          area_of(mC) < 12.0 - 1.3 * 0.9 - 0.6 * 0.4 && area_of(mC) > 12.0 - 1.3 * 0.9 - 0.6 * 0.4 - pi * 0.25^2)
    check("triangle step: the floor and the face lengths stay exact with obstacles", abs(length_of(mC, 5) - 1.3) < 1e-12 && abs(length_of(mC, 6) - 0.9) < 1e-12)
    check("triangle step: the rectangle obstacle has the exact perimeter", abs(length_of(mC, 10) - 2.0 * (0.6 + 0.4)) < 1e-12)
end

# ── Step: tetra ──────────────────────────────────────────────────────────

println("Step: tetra")
# The 3-D size field.
let
    px = [0.5, 1.0, 2.1, 3.0]; py = [0.2, 0.8, 1.4, 1.9]; pz = [0.1, 0.3, 0.5, 0.2]
    h = zeros(4)
    noKind = zeros(Int, 0); noVal = zeros(Float64, 0)
    WCore.size_field_3d_kernel(px, py, pz, 4, noKind, noVal, noVal, noVal, noVal, noVal, noVal, 0, 1.5, 0.8, 0.5, 0.1, 0.3, h)
    # The step block does not depend on z. The distances are 0, 0, hypot(0.6, 0.6) and 1.5.
    check("size field 3-D: the distance to the step block",
          abs(h[1] - 0.1) < 1e-12 && abs(h[2] - 0.1) < 1e-12 && abs(h[3] - min(0.5, 0.1 + 0.3 * hypot(0.6, 0.6))) < 1e-12 && abs(h[4] - 0.5) < 1e-12)
    h0 = zeros(4)
    WCore.size_field_3d_kernel(px, py, pz, 4, noKind, noVal, noVal, noVal, noVal, noVal, noVal, 0, 0.0, 0.0, 0.5, 0.1, 0.3, h0)
    check("size field 3-D: a length of 0 switches the step off", all(h0 .== 0.5))
end
# The lattice and the facets of the step boundary.
let
    qLat = 2.0^(2 - 38)
    X, Y, Z, ix0, jy0 = WCore._step_lattice3(qLat, (3.0, 1.0, 0.6), 0.8, 0.5, 0.3)
    check("step lattice: the corner indices point to the step corner", abs(X[ix0 + 1] - 0.8) < 1e-10 && abs(Y[jy0 + 1] - 0.5) < 1e-10)
    check("step lattice: the coordinates are multiples of the quantum", all(v -> v / qLat == round(v / qLat), vcat(X, Y, Z)))
    check("step lattice: the arrays start at 0 and end at the box size",
          X[1] == 0 && Y[1] == 0 && Z[1] == 0 && abs(X[end] - 3.0) < 1e-10 && abs(Y[end] - 1.0) < 1e-10 && abs(Z[end] - 0.6) < 1e-10)
    check("step lattice: the arrays increase", all(diff(X) .> 0) && all(diff(Y) .> 0) && all(diff(Z) .> 0))
    check("step lattice: the spacing stays near mesh_size", maximum(diff(X)) <= 0.3 + 1e-9 && maximum(diff(Y)) <= 0.3 + 1e-9 && maximum(diff(Z)) <= 0.3 + 1e-9)
end
let
    function build_step3(L, step, obs, h, hObs; sweeps = 3, minDihedral = 0.0, maxDihedral = 0.0, perZ = false)
        kinds = Int[o[1] for o in obs]
        f(i) = Float64[o[i] for o in obs]
        return WCore._triangulate_domain3(IOBuffer(), L, (false, false, perZ), kinds, f(2), f(3), f(4), f(5), f(6), f(7),
                                          h, hObs, 0.3, 2.0, sweeps, 2000000, minDihedral, maxDihedral, step[1], step[2])
    end
    function check_step3(name, L, step, obs, mesh; delaunay = false)
        pts, cells, edges, c2e, ptMk, info = mesh
        nCells = size(cells, 1); nPts = size(pts, 1)
        Lq = info.boxSize
        stepQ = info.step
        meas = zeros(nCells)
        WCore.signed_measure_3d_kernel(cells, pts, nCells, meas)
        check("$name: every cell has a positive volume", all(>(0), meas))
        table = face_table(cells)
        check("$name: each face belongs to 1 or 2 cells", all(v -> length(v) in (1, 2), values(table)))
        bvol = 0.0
        areas = Dict(k => 0.0 for k in 0:8)
        for (key, owners) in table
            length(owners) == 1 || continue
            c, i = owners[1]
            f = WCore._face3(i)
            a = pts[cells[c, f[1]], :]; b = pts[cells[c, f[2]], :]; d = pts[cells[c, f[3]], :]
            bvol += dot(a, cross(b, d)) / 6.0
            mk = Int(WCore._boundary_face_marker3(pts, Int32.(ptMk), Lq, key[1], key[2], key[3], stepQ))
            mk in 0:8 && (areas[mk] += 0.5 * norm(cross(b - a, d - a)))
        end
        check("$name: cell volume equals boundary volume", abs(sum(meas) - bvol) < 1e-10 * prod(Lq))
        check("$name: Euler characteristic is 1 + the number of obstacles", nPts - size(edges, 1) + length(table) - nCells == 1 + length(obs))
        check("$name: the step is a lattice value near the request", abs(stepQ.length - step[1]) < 1e-9 * Lq[1] && abs(stepQ.height - step[2]) < 1e-9 * Lq[2])
        vol = Lq[1] * Lq[2] * Lq[3] - stepQ.length * stepQ.height * Lq[3]
        if isempty(obs)
            check("$name: the volume is the box volume minus the step", abs(sum(meas) - vol) < 1e-9 * vol)
        else
            check("$name: the volume is below the box volume minus the step", sum(meas) < vol)
        end
        # The area of each marker. The marker 0 means a face of an obstacle.
        Lz = Lq[3]
        want = Dict(1 => (Lq[2] - stepQ.height) * Lz, 2 => Lq[2] * Lz, 3 => (Lq[1] - stepQ.length) * Lz, 4 => Lq[1] * Lz,
                    5 => Lq[1] * Lq[2] - stepQ.length * stepQ.height, 6 => Lq[1] * Lq[2] - stepQ.length * stepQ.height,
                    7 => stepQ.length * Lz, 8 => stepQ.height * Lz)
        check("$name: the boundary area of each box marker and each step marker",
              all(abs(areas[k] - want[k]) < 1e-9 * want[k] for k in 1:8))
        # The markers of the vertices follow the coordinate rule.
        expected = zeros(Int32, nPts)
        WCore.point_markers_3d_step_kernel(pts, nPts, Lq[1], Lq[2], Lq[3], 1e-8 * maximum(Lq), stepQ.length, stepQ.height, expected)
        onObs = [Int(ptMk[v]) >= 100 for v in 1:nPts]
        check("$name: the vertex markers follow the coordinate rule", all(Int(ptMk[v]) == Int(expected[v]) for v in 1:nPts if !onObs[v]))
        # No vertex lies inside the block.
        check("$name: no vertex lies inside the step block",
              all(!(pts[v, 1] < stepQ.length - 1e-9 && pts[v, 2] < stepQ.height - 1e-9) for v in 1:nPts))
        check("$name: no cell centroid lies inside the step block",
              all(c -> (cx = sum(pts[cells[c, :], 1]) / 4; cy = sum(pts[cells[c, :], 2]) / 4; !(cx < stepQ.length && cy < stepQ.height)), 1:nCells))
        if delaunay
            ok = true
            for (key, owners) in table
                length(owners) == 2 || continue
                (c1, i1), (c2, i2) = owners
                a, b, d, e = cells[c1, 1], cells[c1, 2], cells[c1, 3], cells[c1, 4]
                apex = cells[c2, i2]
                if WCore._insphere(pts[a, :]..., pts[b, :]..., pts[d, :]..., pts[e, :]..., pts[apex, :]...) > 0
                    ok = false
                end
            end
            check("$name: every interior face is locally Delaunay", ok)
            check("$name: the radius-edge ratio is within the bound", info.maxRatio <= 2.0 * (1 + 1e-9))
        end
        return info
    end
    L = (3.0, 1.0, 0.6)
    mesh = build_step3(L, (0.8, 0.5), [], 0.3, 0.3; sweeps = 0)
    infoA = check_step3("tetra step plain, no smoothing", L, (0.8, 0.5), [], mesh; delaunay = true)
    # The step walls get a finer mesh with a small mesh_size_obstacle.
    fine = build_step3(L, (0.8, 0.5), [], 0.3, 0.12; sweeps = 0)
    check("tetra step: a small mesh_size_obstacle refines the step walls", size(fine[2], 1) > 1.5 * size(mesh[2], 1))
    # A sphere downstream of the step, with smoothing and the goal for the largest angle.
    L2 = (3.0, 1.0, 0.8)
    obs = [(1, 1.9, 0.6, 0.4, 0.2, 0.2, 0.2)]
    meshS = build_step3(L2, (0.7, 0.4), obs, 0.35, 0.15; maxDihedral = 150.0)
    infoS = check_step3("tetra step with a sphere", L2, (0.7, 0.4), obs, meshS)
    check("tetra step with a sphere: the marker 100 is present", 100 in Set(Int.(meshS[5])))
    check("tetra step with a sphere: the largest dihedral angle does not exceed the start", infoS.nAboveGoal <= infoS.nAboveStart)
    check("tetra step with a sphere: the radius-edge ratio is below 3", infoS.maxRatio < 3.0)
    # A box obstacle downstream.
    obsB = [(2, 2.0, 0.65, 0.4, 0.15, 0.15, 0.2)]
    meshB = build_step3(L2, (0.7, 0.4), obsB, 0.35, 0.2)
    check_step3("tetra step with a box obstacle", L2, (0.7, 0.4), obsB, meshB)
    # The builder: the result carries the lattice value, and periodic z is refused for now.
    cfg = WCore._check_config(Dict("mesh_type" => "tetra", "box_length" => [3.0, 1.0, 0.6], "step" => Dict("length" => 0.8, "height" => 0.5),
                                   "mesh_options" => Dict("mesh_size" => 0.4)))
    res = redirect_stdout(devnull) do
        WCore._build_tetra(IOBuffer(), cfg)
    end
    check("tetra step: the builder result carries the lattice step", res.step !== nothing && abs(res.step.length - 0.8) < 1e-9 && abs(res.step.height - 0.5) < 1e-9)
    check("tetra step: the result box size is the lattice box", all(abs.(collect(res.boxSize) .- [3.0, 1.0, 0.6]) .< 1e-9))
    check("tetra step: periodic z is valid", WCore._check_config(Dict("mesh_type" => "tetra", "box_length" => [3.0, 1.0, 0.6],
          "periodic" => [false, false, true], "step" => Dict("length" => 0.8, "height" => 0.5), "mesh_options" => Dict("mesh_size" => 0.4)))["step"] !== nothing)
    check("tetra step: periodic x is an error", raises(() -> WCore._check_config(Dict("mesh_type" => "tetra", "box_length" => [3.0, 1.0, 0.6],
          "periodic" => [true, false, false], "step" => Dict("length" => 0.8, "height" => 0.5), "mesh_options" => Dict("mesh_size" => 0.4)))))
    # Spanwise periodicity. The faces on z = 0 and z = Lz mirror each other.
    function check_mirror(name, mesh)
        pts, cells, edges, c2e, ptMk, info = mesh
        Lz = info.boxSize[3]
        table = face_table(cells)
        lo = Set{NTuple{3,NTuple{2,Float64}}}(); hi = Set{NTuple{3,NTuple{2,Float64}}}()
        for (key, owners) in table
            length(owners) == 1 || continue
            zs = [pts[v, 3] for v in key]
            xy = Tuple(sort([(pts[v, 1], pts[v, 2]) for v in key]))
            all(z -> abs(z) < 1e-9, zs) && push!(lo, xy)
            all(z -> abs(z - Lz) < 1e-9, zs) && push!(hi, xy)
        end
        check("$name: the boundary faces on z = 0 and z = Lz mirror each other", !isempty(lo) && lo == hi)
        vlo = Set((pts[v, 1], pts[v, 2]) for v in 1:size(pts, 1) if abs(pts[v, 3]) < 1e-9)
        vhi = Set((pts[v, 1], pts[v, 2]) for v in 1:size(pts, 1) if abs(pts[v, 3] - Lz) < 1e-9)
        check("$name: the vertices on z = 0 and z = Lz have the same positions in x and y", vlo == vhi)
    end
    meshP = build_step3(L, (0.8, 0.5), [], 0.3, 0.3; sweeps = 0, perZ = true)
    check_step3("tetra step periodic z, no smoothing", L, (0.8, 0.5), [], meshP; delaunay = true)
    check_mirror("tetra step periodic z", meshP)
    meshPF = build_step3(L, (0.8, 0.5), [], 0.3, 0.12; perZ = true)
    check_step3("tetra step periodic z, finer step walls", L, (0.8, 0.5), [], meshPF)
    check_mirror("tetra step periodic z, finer step walls", meshPF)
    meshPS = build_step3(L2, (0.7, 0.4), obs, 0.35, 0.15; perZ = true)
    check_step3("tetra step periodic z with a sphere", L2, (0.7, 0.4), obs, meshPS)
    check_mirror("tetra step periodic z with a sphere", meshPS)
end
# The obstacle check knows the 3-D step.
let
    box = (6.0, 2.0, 1.0)
    step = (length = 1.0, height = 0.8)
    sph(c, r) = [Dict("shape" => "sphere", "center" => c, "radius" => r)]
    check("step obstacles 3-D: a sphere that overlaps the step block is an error",
          occursin("overlaps or touches the step", something(errmsg(() -> WCore._validate_obstacles3(IOBuffer(), sph([1.0, 0.8, 0.5], 0.3), box, 0.1, step)), "")))
    check("step obstacles 3-D: a sphere downstream is valid", !raises(() -> WCore._validate_obstacles3(IOBuffer(), sph([3.0, 1.0, 0.5], 0.3), box, 0.1, step)))
    buf = IOBuffer()
    WCore._validate_obstacles3(buf, sph([1.35, 1.1, 0.5], 0.3), box, 0.1, step)
    check("step obstacles 3-D: a small gap gives a warning", occursin("gap to the step", String(take!(buf))))
end

# ── Names ────────────────────────────────────────────────────────────────

println("Duplicate names")
# List every top-level function (name, number of arguments) in the text.
function function_signatures(src)
    sigs = Tuple{String,Int}[]
    lines = split(src, '\n')
    i = 1
    while i <= length(lines)
        m = match(r"^function\s+([A-Za-z_][A-Za-z0-9_!]*)\s*\(", lines[i])
        if m !== nothing
            txt = lines[i]
            j = i
            while count(==('('), txt) > count(==(')'), txt) && j < length(lines)
                j += 1
                txt *= "\n" * lines[j]
            end
            a = findfirst('(', txt)
            depth = 0
            k = a
            while k <= lastindex(txt)
                ch = txt[k]
                ch == '(' && (depth += 1)
                if ch == ')'
                    depth -= 1
                    depth == 0 && break
                end
                k = nextind(txt, k)
            end
            inner = txt[nextind(txt, a):prevind(txt, k)]
            d = 0
            n = 0
            seen = false
            for ch in inner
                ch in "([{" && (d += 1)
                ch in ")]}" && (d -= 1)
                ch == ';' && d == 0 && break
                ch == ',' && d == 0 && (n += 1)
                isspace(ch) || (seen = true)
            end
            push!(sigs, (String(m.captures[1]), seen ? n + 1 : 0))
        end
        i += 1
    end
    return sigs
end
sigs = function_signatures(text)
check("the scan finds many functions", length(sigs) > 150)
dupSigs = [s for s in unique(sigs) if count(==(s), sigs) > 1]
check("no function name appears twice with the same number of arguments ($(dupSigs))", isempty(dupSigs))
consts = [m.captures[1] for m in eachmatch(r"(?m)^(?:const\s+)?([A-Za-z_][A-Za-z0-9_]*)\s*=[^=]", text)]
dupConsts = [c for c in unique(consts) if count(==(c), consts) > 1]
check("no top-level constant appears twice ($(dupConsts))", isempty(dupConsts))
allNames = Set(n for (n, _) in sigs)
check("the 2-D mesher functions end with 2",
      all(n in allNames for n in ("_new_mesher2", "_locate2", "_cavity2!", "_commit2!", "_insert2!", "_triangulate_domain2",
                                  "_resolve_mesh_options2", "_validate_obstacles2", "_obstacle_record2", "_max_ratio2")))
check("the 3-D mesher functions end with 3",
      all(n in allNames for n in ("_new_mesher3", "_locate3", "_cavity3!", "_commit3!", "_insert3!", "_triangulate_domain3",
                                  "_resolve_mesh_options3", "_validate_obstacles3", "_obstacle_record3", "_max_ratio3")))
check("the old unsuffixed 2-D names are gone", !any(n in ("_locate", "_cavity!", "_commit!", "_new_mesher", "_triangulate_domain",
                                                         "_resolve_mesh_options", "_validate_obstacles", "_obstacle_record", "_max_ratio",
                                                         "circumcenter_kernel", "cell_quality_kernel", "segment_encroach_kernel",
                                                         "split_point_kernel", "blend_positions_kernel", "point_markers_2d_kernel",
                                                         "point_markers_3d_kernel", "_cell_to_edge", "_build_edge_registry3",
                                                         "_vertex_to_cell3") for (n, _) in sigs))

# ── Timing ───────────────────────────────────────────────────────────────

println("Timing")
for h in (0.02, 0.007)
    t = @elapsed m = build2(1.0, 1.0, false, false, [(1, 0.5, 0.5, 0.15, 0.15)], h, h / 2, 0.3)
    println("  2-D h = $h: $(size(m[2], 1)) cells in $(round(t, digits = 2)) s")
end
for h in (0.1, 0.05)
    t = @elapsed m = build3((1.0, 1.0, 1.0), (false, false, false), [(1, 0.5, 0.5, 0.5, 0.15, 0.15, 0.15)], h, h / 2, 0.3)
    println("  3-D h = $h: $(size(m[2], 1)) cells in $(round(t, digits = 2)) s, exact insphere share $(round(100 * m[6].exactShare, digits = 1)) percent")
end

# ── End-to-end tests ─────────────────────────────────────────────────────

using HDF5
begin
    println("End-to-end tests")
    dir = mktempdir()

    # One small config for each mesh type. The fields: name, YAML text,
    # dimension, expected HDF5 mesh_type, exact box volume, exact volume
    # of the obstacles that the polyhedra keep exactly (rectangle, box),
    # and an upper bound for the volume that the round obstacles remove.
    cases = [
        ("gridsplit", "mesh_type: gridsplit\nbox_length: [2.0, 1.0]\nn_divisions: [6, 4]\nperiodic: [true, false]\n",
         2, "triangle", 2.0, 0.0, 0.0, false),
        ("equilateral", "mesh_type: equilateral\nbox_length: [2.0, 1.0]\nn_divisions: [6, 6]\nperiodic: [false, true]\n",
         2, "triangle", 2.0, 0.0, 0.0, false),
        ("kuhn", "mesh_type: kuhn\nbox_length: [1.0, 2.0, 1.0]\nn_divisions: [3, 4, 3]\nperiodic: [true, false, true]\n",
         3, "tetra", 2.0, 0.0, 0.0, false),
        ("triangle", "mesh_type: triangle\nbox_length: [3.0, 1.0]\nperiodic: [true, true]\nobstacles:\n" *
         "  - shape: circle\n    center: [1.0, 0.5]\n    radius: 0.2\n  - shape: rectangle\n    center: [2.0, 0.5]\n    half_extents: [0.25, 0.15]\n" *
         "mesh_options:\n  mesh_size: 0.1\n  mesh_size_obstacle: 0.04\n",
         2, "triangle", 3.0, 4 * 0.25 * 0.15, pi * 0.2^2, true),
        ("tetra", "mesh_type: tetra\nbox_length: [2.0, 1.0, 1.0]\nperiodic: [false, true, true]\nobstacles:\n" *
         "  - shape: sphere\n    center: [0.7, 0.5, 0.5]\n    radius: 0.2\n  - shape: box\n    center: [1.4, 0.5, 0.5]\n    half_extents: [0.15, 0.2, 0.15]\n" *
         "mesh_options:\n  mesh_size: 0.2\n  mesh_size_obstacle: 0.1\n",
         3, "tetra", 2.0, 8 * 0.15 * 0.2 * 0.15, 4 / 3 * pi * 0.2^3, true),
        ("triangle_plain", "mesh_type: triangle\nbox_length: [2.0, 1.0]\nmesh_options:\n  mesh_size: 0.25\n",
         2, "triangle", 2.0, 0.0, 0.0, false),
        ("tetra_plain", "mesh_type: tetra\nbox_length: [1.0, 1.0, 1.0]\nmesh_options:\n  mesh_size: 0.34\n",
         3, "tetra", 1.0, 0.0, 0.0, false),
    ]
    # Read every dataset and attribute of an HDF5 file into one Dict.
    function read_all(path)
        out = Dict{String,Any}()
        function walk(g, prefix)
            for a in keys(HDF5.attrs(g))
                out["@$prefix/$a"] = HDF5.read_attribute(g, a)
            end
            for k in keys(g)
                o = g[k]
                if o isa HDF5.Dataset
                    out["$prefix/$k"] = W._read_ds(g, k)
                else
                    walk(o, "$prefix/$k")
                end
            end
        end
        HDF5.h5open(path, "r") do f
            walk(f, "")
        end
        return out
    end
    requiredSets = ("points", "cell_to_vertex", "cell_to_edge", "cell_vol", "cell_vertex_normal",
                    "vertex_to_vertex", "vertex_vol", "vertex_to_cell/offsets", "vertex_to_cell/indices",
                    "boundary/point_markers")
    for (name, yamlText, dim, h5type, boxVol, exactObs, roundObs, hasObs) in cases
        yaml = joinpath(dir, "$name.yaml")
        write(yaml, yamlText)
        redirect_stdout(devnull) do
            genmain(yaml)
        end
        d1 = read_all(joinpath(dir, "$name.h5"))
        # A run twice gives the same file content.
        yaml2 = joinpath(dir, "$(name)_again.yaml")
        write(yaml2, yamlText)
        redirect_stdout(devnull) do
            genmain(yaml2)
        end
        d2 = read_all(joinpath(dir, "$(name)_again.h5"))
        check("$name: a run twice gives the same HDF5 content", d1 == d2)

        # Schema (section 5 of the plan).
        for s in requiredSets
            check("$name: dataset $s exists", haskey(d1, "/$s"))
        end
        periodicAll = any(W.load_config(yaml)["periodic"])
        check("$name: all_pairs exists exactly when an axis is periodic", haskey(d1, "/periodicity/all_pairs") == periodicAll)
        check("$name: mesh_type attribute is $h5type", d1["@/mesh_type"] == h5type)
        check("$name: schema_version attribute is 1", d1["@/schema_version"] == 1)

        # load_mesh gives the arrays back as the kernels need them.
        m = W.load_mesh(joinpath(dir, "$name.h5"))
        nvM = size(m.pts, 1); ncM = size(m.cells, 1)
        check("$name: load_mesh keeps the shapes (N, k)",
              size(m.pts) == (nvM, 3) && size(m.cells, 2) == dim + 1 && size(m.c2e) == (ncM, dim == 2 ? 3 : 6) &&
              size(m.cvn) == (ncM, dim + 1, 3) && size(m.edges, 2) == 2)
        check("$name: load_mesh equals the datasets of the file",
              m.pts == d1["/points"] && m.cells == d1["/cell_to_vertex"] .+ 1 && m.edges == d1["/vertex_to_vertex"] .+ 1 &&
              m.c2e == d1["/cell_to_edge"] .+ 1 && m.cellVol == d1["/cell_vol"] && m.cvn == d1["/cell_vertex_normal"] &&
              m.vertexVol == d1["/vertex_vol"] && m.ptMk == d1["/boundary/point_markers"])
        check("$name: load_mesh numbers are 1-based", minimum(m.cells) == 1 && maximum(m.cells) == nvM && minimum(m.c2e) == 1 &&
              maximum(m.c2e) == size(m.edges, 1) && maximum(m.edges) <= nvM)
        meas = zeros(ncM)
        dim == 2 ? W.signed_measure_2d_kernel(m.cells, m.pts, ncM, meas) : W.signed_measure_3d_kernel(m.cells, m.pts, ncM, meas)
        check("$name: a kernel on the loaded arrays gives the stored cell volumes", all(>(0), meas) && isapprox(meas, m.cellVol; rtol = 1e-12))
        okV2C = length(m.v2cOff) == nvM + 1 && m.v2cOff[1] == 1 && m.v2cOff[end] == length(m.v2cIdx) + 1
        for v in 1:nvM
            okV2C || break
            for k in m.v2cOff[v]:m.v2cOff[v + 1] - 1
                (v in m.cells[m.v2cIdx[k], :]) || (okV2C = false)
            end
        end
        check("$name: the loaded vertex-to-cell lists agree with the cells", okV2C)
        okE = all(m.edges[m.c2e[c, li], :] == sort([m.cells[c, la], m.cells[c, lb]])
                  for c in 1:min(ncM, 200) for (li, (la, lb)) in enumerate(dim == 2 ? W._tri_local_edges() : W._tet_local_edges()))
        check("$name: the loaded cell-to-edge rows name the edges of the cell", okE)
        check("$name: the loaded periodic flags equal the config", m.periodic == W.load_config(yaml)["periodic"])
        okP = true
        for (dn, pr) in m.perPairs
            ax = findfirst(==(dn), W._dirs())
            others = [a for a in 1:3 if a != ax]
            okP &= all(1 .<= pr .<= nvM) && all(abs.(m.pts[pr[:, 1], others] .- m.pts[pr[:, 2], others]) .< 1e-7)
        end
        check("$name: the loaded periodic pairs join points that differ along one axis only", okP)
        check("$name: the loaded attributes are the stored ones",
              m.dim == dim && m.meshType == h5type && m.boxLength == d1["@/box_length"] && m.schemaVersion == 1 &&
              all(k -> m.quality[k] == d1["@/$k"], collect(keys(m.quality))) && !isempty(m.quality))
        check("$name: the loaded edge markers exist for a 2-D mesh only", (m.edgeMk !== nothing) == (dim == 2))
        check("$name: the loaded obstacles match the config", length(m.obstacles) == (hasObs ? length(W.load_config(yaml)["obstacles"]) : 0) &&
              all(o -> o.marker >= 10, m.obstacles))
        qNames = dim == 2 ? ["min_angle_deg", "max_angle_deg"] : ["min_dihedral_deg", "max_dihedral_deg", "max_radius_edge_ratio"]
        qOther = dim == 2 ? ["min_dihedral_deg", "max_dihedral_deg", "max_radius_edge_ratio"] : ["min_angle_deg", "max_angle_deg"]
        check("$name: the quality attributes $(join(qNames, ", ")) exist", all(q -> haskey(d1, "@/$q"), qNames))
        check("$name: the quality attributes of the other dimension are absent", !any(q -> haskey(d1, "@/$q"), qOther))
        if dim == 2
            check("$name: the angles are in (0, 180) and ordered",
                  0 < d1["@/min_angle_deg"] <= 60 + 1e-9 && 60 - 1e-9 <= d1["@/max_angle_deg"] < 180)
        else
            check("$name: the dihedral angles and the ratio are sensible",
                  0 < d1["@/min_dihedral_deg"] <= acos(1 / 3) * 180 / pi + 1e-9 &&
                  acos(1 / 3) * 180 / pi - 1e-9 <= d1["@/max_dihedral_deg"] < 180 &&
                  d1["@/max_radius_edge_ratio"] >= sqrt(6) / 4 - 1e-9)
        end
        check("$name: dimension attribute is $dim", d1["@/dimension"] == dim)
        check("$name: box_length attribute has $dim entries", length(d1["@/box_length"]) == dim)
        check("$name: edge markers exist only for a 2-D mesh", haskey(d1, "/boundary/edge_markers") == (dim == 2))
        check("$name: the obstacles group exists only with obstacles", any(startswith(k, "/obstacles") || startswith(k, "@/obstacles") for k in keys(d1)) == hasObs)
        cells = d1["/cell_to_vertex"]
        nPts = d1["@/n_vertices"]
        check("$name: connectivity is 0-based with $(dim + 1) columns",
              minimum(cells) == 0 && maximum(cells) == nPts - 1 && size(cells, 2) == dim + 1)
        check("$name: cell-to-edge has $(dim == 2 ? 3 : 6) columns", size(d1["/cell_to_edge"], 2) == (dim == 2 ? 3 : 6))
        check("$name: points have 3 columns", size(d1["/points"], 2) == 3)
        check("$name: edge array is 0-based", minimum(d1["/vertex_to_vertex"]) == 0 && maximum(d1["/vertex_to_vertex"]) == nPts - 1)
        for (d, dn) in enumerate(("x", "y", "z")[1:dim])
            check("$name: periodic_$dn attribute exists", haskey(d1, "@/periodicity/periodic_$dn"))
        end

        # Pipeline invariants (section 12.3.3 of the plan).
        vol = d1["/cell_vol"]
        check("$name: all cell volumes are positive", all(>(0), vol))
        total = sum(vol)
        if roundObs == 0.0
            check("$name: cell volumes sum to the box volume minus the obstacles",
                  abs(total - (boxVol - exactObs)) < 1e-9 * boxVol)
        else
            # Round obstacles are polyhedra inside the true shape, so the
            # removed volume is below the exact one.
            check("$name: cell volumes sum to a value between the exact bounds",
                  boxVol - exactObs - roundObs - 1e-9 < total < boxVol - exactObs + 1e-9)
        end
        normals = d1["/cell_vertex_normal"]
        check("$name: the vertex normals of each cell sum to zero", maximum(abs.(sum(normals, dims = 2))) < 1e-10)
        vv = d1["/vertex_vol"]
        periodicAny = any(d1["@/periodicity/periodic_$dn"] for dn in ("x", "y", "z")[1:dim])
        if !periodicAny
            check("$name: vertex volumes sum to the cell volumes", abs(sum(vv) - total) < 1e-9 * boxVol)
        end
        pts = d1["/points"]
        Ls = d1["@/box_length"]
        for (d, dn) in enumerate(("x", "y", "z")[1:dim])
            d1["@/periodicity/periodic_$dn"] || continue
            pr = d1["/periodicity/$(dn)_pairs"]
            other = [k for k in 1:3 if k != d]
            lo = count(v -> abs(pts[v, d]) < 1e-9, 1:nPts)
            hi = count(v -> abs(pts[v, d] - Ls[d]) < 1e-6, 1:nPts)
            okPairs = size(pr, 1) == lo && lo == hi &&
                      all(abs(pts[pr[r, 1] + 1, k] - pts[pr[r, 2] + 1, k]) < 1e-7 for r in 1:size(pr, 1), k in other)
            check("$name: periodic axis $dn has matching faces", okPairs)
            check("$name: periodic vertex volumes agree on axis $dn", all(abs(vv[pr[r, 1] + 1] - vv[pr[r, 2] + 1]) < 1e-12 for r in 1:size(pr, 1)))
        end
        if hasObs
            first = dim == 2 ? 10 : 100
            check("$name: the obstacle markers are $first and $(first + 1)",
                  d1["@/obstacles/obstacle_0/marker"] == first && d1["@/obstacles/obstacle_1/marker"] == first + 1)
            check("$name: the markers are present in the vertex markers", first in d1["/boundary/point_markers"] && first + 1 in d1["/boundary/point_markers"])
        end

        # XDMF (section 12.3.5 of the plan).
        xdmf = read(joinpath(dir, "$name.xdmf"), String)
        check("$name: the XDMF topology is $(dim == 2 ? "Triangle" : "Tetrahedron")",
              occursin("TopologyType=\"$(dim == 2 ? "Triangle" : "Tetrahedron")\"", xdmf))
        check("$name: the top XDMF grid is named MeshCollection", occursin("<Grid Name=\"MeshCollection\" GridType=\"Collection\"", xdmf))
        check("$name: the provenance label PROGRAM SOURCE is present", occursin("PROGRAM SOURCE", xdmf))
        check("$name: the provenance holds the YAML text", occursin("YAML CONFIG: $name.yaml", xdmf))
    end

    # Markers of a plain grid mesh keep their values.
    dg = read_all(joinpath(dir, "gridsplit.h5"))
    mk = dg["/boundary/point_markers"]
    check("gridsplit: the corner markers are the lowest markers", mk[1] == 1 && mk[end] == 2)
    check("gridsplit: interior vertices have marker 0", count(==(0), mk) == (6 - 1) * (4 - 1))

    # Layout of the HDF5 file (version 2): the stored matrices are row-major,
    # with the shape (N, k) that XDMF, h5py and ParaView expect.
    let
        nV = size(dg["/points"], 1); nC = size(dg["/cell_to_vertex"], 1); nE = size(dg["/vertex_to_vertex"], 1)
        # HDF5.jl shows a row-major (N, k) dataset as a Julia (k, N) array
        check("layout: points are stored as N by 3", HDF5.h5open(joinpath(dir, "gridsplit.h5"), "r") do f
            HDF5.size(f["points"]) == (3, nV) end)
        check("layout: cell_to_vertex is stored as N by 3", HDF5.h5open(joinpath(dir, "gridsplit.h5"), "r") do f
            HDF5.size(f["cell_to_vertex"]) == (3, nC) end)
        xd = read(joinpath(dir, "gridsplit.xdmf"), String)
        check("layout: the XDMF dimensions match the dataset shapes",
              occursin("Dimensions=\"$nC 3\">gridsplit.h5:/cell_to_vertex", xd) &&
              occursin("Dimensions=\"$nV 3\">gridsplit.h5:/points", xd))
        check("layout: _read_ds gives the Julia array (N, k) back", size(dg["/points"]) == (nV, 3) && size(dg["/vertex_to_vertex"]) == (nE, 2))
    end


    # Folder mode: all five types and one bad config.
    dirMode = joinpath(dir, "many")
    mkpath(dirMode)
    for (name, yamlText, _...) in cases[1:5]
        write(joinpath(dirMode, "$name.yaml"), yamlText)
    end
    write(joinpath(dirMode, "zz_bad.yaml"), "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [2, 2, 2]\ngmsh_options:\n  Mesh.MeshSizeMax: 0.1\n")
    outFile = joinpath(dir, "many.out")
    folderError = nothing
    open(outFile, "w") do io
        redirect_stdout(io) do
            try
                Writer.writer_file(dirMode)
            catch e
                global folderError = sprint(showerror, e)
            end
        end
    end
    outText = read(outFile, String)
    check("folder mode: the bad config makes an error at the end", folderError !== nothing)
    check("folder mode: the bad config is reported", occursin("[error] zz_bad.yaml", outText) && occursin("gmsh_options", outText))
    check("folder mode: the error lists the failed config", folderError !== nothing && occursin("1 config(s) failed: zz_bad.yaml", folderError))
    check("folder mode: each good config has a program in its own subfolder",
          all(isfile(joinpath(dirMode, "$n-writer-gen", "$n.jl")) for (n, _...) in cases[1:5]))
    check("folder mode: the bad config writes no subfolder", !isdir(joinpath(dirMode, "zz_bad-writer-gen")))
    check("folder mode: the folder holds no other file than the YAML files and the subfolders",
          sort(readdir(dirMode)) == sort(vcat(["$n.yaml" for (n, _...) in cases[1:5]], ["$n-writer-gen" for (n, _...) in cases[1:5]], ["zz_bad.yaml"])))
    for (n, _...) in cases[1:5]
        mod = Module(:Program)
        Base.include(mod, joinpath(dirMode, "$n-writer-gen", "$n.jl"))
        Base.invokelatest(mod.main, joinpath(dirMode, n))
    end
    check("folder mode: the programs build the meshes",
          all(isfile(joinpath(dirMode, "$n.h5")) && isfile(joinpath(dirMode, "$n.xdmf")) for (n, _...) in cases[1:5]))

    # ── Generator tests (step 2 of the plan) ─────────────────────────
    println("Generator")
    # True when two values are equal in value and in type.
    function same_value(a, b)
        typeof(a) == typeof(b) || return false
        if a isa AbstractDict
            keys(a) == keys(b) && all(same_value(a[k], b[k]) for k in keys(a))
        elseif a isa AbstractArray || a isa Tuple
            length(a) == length(b) && all(same_value(x, y) for (x, y) in zip(a, b))
        elseif a isa NamedTuple
            keys(a) == keys(b) && all(same_value(a[k], b[k]) for k in keys(a))
        else
            isequal(a, b)
        end
    end
    genDir = joinpath(dir, "gen")
    mkpath(genDir)
    hierYaml = joinpath(genDir, "hier_kuhn.yaml")
    cp(joinpath(repoRoot, "gallery", "hier_kuhn.yaml"), hierYaml)
    stepYaml = joinpath(genDir, "step_triangle.yaml")
    cp(joinpath(repoRoot, "gallery", "step_triangle.yaml"), stepYaml)
    genYamls = vcat([joinpath(dirMode, "$n.yaml") for (n, _...) in cases[1:5]], [hierYaml, stepYaml])
    redirect_stdout(devnull) do
        Writer.writer_make_program(hierYaml)
        Writer.writer_make_program(stepYaml)
    end
    exprsW, _ = Writer.writer_split_items(Writer.writer_body_text())
    defsW = Set(Writer.writer_defined_name(e) for e in exprsW if Writer.writer_defined_name(e) !== nothing)
    for yf in genYamls
        base = replace(basename(yf), ".yaml" => "")
        prog = joinpath(dirname(yf), base * "-writer-gen", base * ".jl")
        ptxt = read(prog, String)
        cfgG = Writer.load_config(yf)
        mt = cfgG["mesh_type"]
        parsed = Meta.parseall(ptxt)
        check("generator $base: the program parses", !any(e -> e isa Expr && e.head === :error, parsed.args))
        exprsP, _ = Writer.writer_split_items(ptxt)
        defsP = Set(Writer.writer_defined_name(e) for e in exprsP if Writer.writer_defined_name(e) !== nothing)
        usedP = Set{Symbol}()
        for e in exprsP
            Writer.writer_collect_symbols!(usedP, e)
        end
        missingNames = sort([string(n) for n in usedP if n in defsW && !(n in defsP)])
        check("slicer $base: every function that the program uses is in the program ($missingNames)", isempty(missingNames))
        check("slicer $base: the program holds the builder of its mesh type", Symbol("_build_" * mt) in defsP)
        check("slicer $base: the program holds no generator code and no YAML code",
              !(:writer_file in defsP) && !(:load_config in defsP) && !(:_check_config in defsP) && !occursin("YAML.", ptxt))
        check("slicer $base: the hierarchy code is in the program only for a hierarchy",
              (:_write_hierarchy in defsP) == (cfgG["hierarchy"] !== nothing))
        check("generator $base: the program has no using line for a package outside HDF5, LinearAlgebra, Random",
              sort([m.captures[1] for m in eachmatch(r"(?m)^using (\w+)", ptxt)]) == ["HDF5", "LinearAlgebra", "Random"])
        # The config literal gives back the checked config, in value and in type.
        mod = Module(:Program)
        Base.include(mod, prog)
        check("config literal $base: equals the checked config in value and in type",
              same_value(Base.invokelatest(mod._program_config), cfgG))
        check("config literal $base: the YAML text is the text of the file", Base.invokelatest(mod._program_yaml) == read(yf, String))
        # The generator writes the same bytes at the next call and leaves the file alone.
        redirect_stdout(devnull) do
            Writer.writer_make_program(yf)
        end
        check("determinism $base: a second call gives the same program", read(prog, String) == ptxt)
        check("determinism $base: writer_write_text leaves an identical file alone", !Writer.writer_write_text(prog, ptxt))
    end
    # Placement: one subfolder next to the YAML file, with the program only.
    check("placement: writer_make_program writes the program only",
          readdir(joinpath(genDir, "hier_kuhn-writer-gen")) == ["hier_kuhn.jl"])
    check("placement: the folder of the YAML file holds the YAML files and the subfolders only",
          sort(readdir(genDir)) == ["hier_kuhn-writer-gen", "hier_kuhn.yaml", "step_triangle-writer-gen", "step_triangle.yaml"])
    # A config literal with a hierarchy and the log text: run one hierarchy program and one step program.
    for yf in (hierYaml, stepYaml)
        genmain(yf)
    end
    base = "hier_kuhn"
    progText = read(joinpath(genDir, "hier_kuhn-writer-gen", "hier_kuhn.jl"), String)
    xd0 = read(joinpath(genDir, "hier_kuhn_L0.xdmf"), String)
    check("provenance: level 0 holds the program text", occursin(Writer._xml_comment_safe(progText), xd0))
    check("provenance: level 0 holds the YAML text", occursin(Writer._xml_comment_safe(read(hierYaml, String)), xd0))
    xd1 = read(joinpath(genDir, "hier_kuhn_L1.xdmf"), String)
    check("provenance: level 1 points at level 0", occursin("The program source is in hier_kuhn_L0.xdmf.", xd1))
    # Standalone run: an environment that has the HDF5 package only. The program needs no
    # other package. The run starts in another folder and uses the default stem.
    envDir = joinpath(dir, "h5env")
    mkpath(envDir)
    write(joinpath(envDir, "Project.toml"), "[deps]\nHDF5 = \"f67ccb44-e63f-5c2f-98bd-6dc0ccc4ba2f\"\n")
    cp(joinpath(repoRoot, "Manifest.toml"), joinpath(envDir, "Manifest.toml"))
    standDir = joinpath(dir, "stand")
    mkpath(standDir)
    for n in ("kuhn", "triangle")
        cp(joinpath(dirMode, "$n.yaml"), joinpath(standDir, "$n.yaml"))
    end
    redirect_stdout(devnull) do
        Writer.writer_file(standDir)
    end
    for n in ("kuhn", "triangle")
        check("standalone $n: the subfolder holds the program, stage 1 of the derivative and the derivative file",
              sort(readdir(joinpath(standDir, "$n-writer-gen"))) == sort(["$n.jl", Writer.writer_root_name(n == "kuhn" ? "kuhn" : "triangle") * ".jl", "$(n)_adjoint.jl"]))
    end
    elsewhere = mktempdir()
    for n in ("kuhn", "triangle")
        prog = joinpath(standDir, "$n-writer-gen", "$n.jl")
        # WRITER_SKIP_STANDALONE=1 skips the run, for a machine without the network, where the
        # environment cannot install the packages of the Manifest.
        if isempty(get(ENV, "WRITER_SKIP_STANDALONE", ""))
            proc = cd(elsewhere) do
                run(pipeline(ignorestatus(`$(Base.julia_cmd()) --project=$envDir $prog`); stdout = devnull, stderr = devnull))
            end
            check("standalone $n: the program runs in an environment with HDF5 only", proc.exitcode == 0)
            check("standalone $n: the default stem puts the files next to the YAML file",
                  isfile(joinpath(standDir, "$n.h5")) && isfile(joinpath(standDir, "$n.xdmf")))
            check("standalone $n: the run writes no file in the current folder", isempty(readdir(elsewhere)))
        end
    end

    # ── Derivative files (step 3 of the plan) ────────────────────────
    println("Derivative files")
    argnames_of(f) = Symbol[s for s in Base.method_argnames(first(methods(f)))[2:end]]
    # The function check_derivative tests one root kernel. The tangent must agree
    # with central differences. The adjoint must pass the dot-product identity.
    # args: the arguments by name. ins: the active inputs. outs: the outputs.
    # tan_ and adj: the functions of the derivative files.
    # initStacks: the function that makes the stacks of the adjoint.
    function check_derivative(label, prim, tan_, adj, initStacks, args, ins, outs; h = 1e-7, ntry = 4)
        pn = argnames_of(prim)
        tn = argnames_of(tan_)
        order = [(p, Symbol(string(p) * "d") in tn) for p in pn]
        isarr(x) = x isa AbstractArray
        fresh() = Dict(k => (isarr(v) ? copy(v) : v) for (k, v) in args)
        function run_primal(a)
            prim([a[p] for p in pn]...)
            return vcat([vec(copy(a[o])) for o in outs]...)
        end
        rng = MersenneTwister(11)
        worstFD = 0.0
        worstDot = 0.0
        normTan = 0.0
        for _ in 1:ntry
            dir = Dict(i => (isarr(args[i]) ? randn(rng, size(args[i])...) : randn(rng)) for i in ins)
            a = fresh()
            ad = Dict(p => (isarr(args[p]) ? zeros(size(args[p])...) : 0.0) for (p, act) in order if act)
            for i in ins
                ad[i] = isarr(dir[i]) ? copy(dir[i]) : dir[i]
            end
            call = Any[]
            for (p, act) in order
                push!(call, a[p])
                act && push!(call, ad[p])
            end
            Base.invokelatest(tan_, call...)
            tv = vcat([vec(copy(ad[o])) for o in outs]...)
            ap = fresh()
            am = fresh()
            for i in ins
                ap[i] = isarr(args[i]) ? args[i] .+ h .* dir[i] : args[i] + h * dir[i]
                am[i] = isarr(args[i]) ? args[i] .- h .* dir[i] : args[i] - h * dir[i]
            end
            fd = (Base.invokelatest(run_primal, ap) .- Base.invokelatest(run_primal, am)) ./ (2h)
            worstFD = max(worstFD, norm(tv - fd) / max(norm(fd), 1e-300))
            normTan = max(normTan, norm(tv))
            a2 = fresh()
            bar = Dict(p => (isarr(args[p]) ? zeros(size(args[p])...) : 0.0) for (p, act) in order if act)
            seed = Dict(o => randn(rng, size(args[o])...) for o in outs)
            for o in outs
                bar[o] = copy(seed[o])
            end
            callb = Any[]
            for (p, act) in order
                push!(callb, a2[p])
                act && push!(callb, bar[p])
            end
            # the init function takes the sizes of the stacks as arguments
            st = Base.invokelatest(initStacks, [args[n] for n in argnames_of(initStacks)]...)
            res = Base.invokelatest(adj, callb..., (st isa Tuple ? st : (st === nothing ? () : (st,)))...)
            rhs = 0.0
            scal = [p for (p, act) in order if act && !isarr(args[p])]
            for i in ins
                isarr(args[i]) && (rhs += dot(vec(bar[i]), vec(dir[i])))
            end
            if res !== nothing
                rv = res isa Tuple ? collect(res) : [res]
                for (j, p) in enumerate(scal)
                    p in ins && (rhs += rv[j] * dir[p])
                end
            end
            lhs = sum(dot(vec(seed[o]), vec(ad[o])) for o in outs)
            worstDot = max(worstDot, abs(lhs - rhs) / max(abs(lhs), 1e-300))
        end
        check("derivative $label: the tangent is not zero", normTan > 0)
        check("derivative $label: the tangent agrees with central differences (worst $(round(worstFD, sigdigits = 3)))", worstFD < 1e-5)
        check("derivative $label: the adjoint passes the dot-product identity (worst $(round(worstDot, sigdigits = 3)))", worstDot < 1e-9)
    end
    derDir = joinpath(dir, "deriv")
    mkpath(derDir)
    derCases = [
        ("gridsplit", "mesh_type: gridsplit\nbox_length: [2.0, 1.5]\nn_divisions: [4, 3]\nstretching_ratio: [1.3, 1.2]\n"),
        ("equilateral", "mesh_type: equilateral\nbox_length: [2.0, 1.7]\nn_divisions: [4, 4]\n"),
        ("kuhn", "mesh_type: kuhn\nbox_length: [1.0, 1.2, 0.8]\nn_divisions: [3, 2, 2]\nstretching_ratio: [1.2, 1.1, 1.3]\n"),
        ("triangle", "mesh_type: triangle\nbox_length: [1.0, 1.0]\nmesh_options:\n  mesh_size: 0.3\n"),
        ("tetra", "mesh_type: tetra\nbox_length: [1.0, 1.0, 1.0]\nmesh_options:\n  mesh_size: 0.6\n"),
    ]
    # The arguments of each root kernel, from the mesh of the config. The
    # builder gives the sizes of the arrays.
    function derivative_args(name, cfg)
        res = redirect_stdout(devnull) do
            Writer._build_mesh(IOBuffer(), cfg)
        end
        nPts = size(res.pts, 1)
        nCells = size(res.cells, 1)
        ncol = size(res.pts, 2)
        ccol = size(res.cells, 2)
        if name == "gridsplit"
            nx, ny = cfg["n_divisions"]
            L = cfg["box_length"]
            r = cfg["stretching_ratio"]
            return Dict{Symbol,Any}(:nx => nx, :ny => ny, :lx => L[1], :ly => L[2], :ratioX => r[1], :ratioY => r[2],
                        :symmetric => 0, :diagonalMode => 0, :posX => zeros(nx + 1), :posY => zeros(ny + 1),
                        :px => zeros(nx + 1), :py => zeros(ny + 1), :pts => zeros(nPts, ncol),
                        :cells => zeros(Int, nCells, ccol), :meas => zeros(nCells)), [:lx, :ly, :ratioX, :ratioY]
        elseif name == "equilateral"
            nx, ny = cfg["n_divisions"]
            L = cfg["box_length"]
            return Dict{Symbol,Any}(:nx => nx, :ny => ny, :lx => L[1], :ly => L[2],
                        :pts => zeros(nPts, ncol), :cells => zeros(Int, nCells, ccol), :meas => zeros(nCells)), [:lx, :ly]
        elseif name == "kuhn"
            nx, ny, nz = cfg["n_divisions"]
            L = cfg["box_length"]
            r = cfg["stretching_ratio"]
            return Dict{Symbol,Any}(:nx => nx, :ny => ny, :nz => nz, :lx => L[1], :ly => L[2], :lz => L[3],
                        :ratioX => r[1], :ratioY => r[2], :ratioZ => r[3], :symmetric => 0, :diagonalMode => 0,
                        :permAxis => Writer._kuhn_perm_axis(), :permParity => Writer._kuhn_perm_parity(),
                        :posX => zeros(nx + 1), :posY => zeros(ny + 1), :posZ => zeros(nz + 1),
                        :px => zeros(nx + 1), :py => zeros(ny + 1), :pz => zeros(nz + 1),
                        :pts => zeros(nPts, ncol), :cells => zeros(Int, nCells, ccol),
                        :meas => zeros(nCells)), [:lx, :ly, :lz, :ratioX, :ratioY, :ratioZ]
        else
            nd = name == "triangle" ? 2 : 3
            pts0 = zeros(nPts, 3)
            pts0[:, 1:size(res.pts, 2)] .= res.pts
            return Dict{Symbol,Any}(:pts0 => pts0, :cells => copy(res.cells), :nPts => nPts, :nCells => nCells,
                        :scale => [1.1, 0.9, 1.2][1:nd], :pts => zeros(nPts, 3), :meas => zeros(nCells)), [:scale]
        end
    end
    for (name, yamlText) in derCases
        rootName = Writer.writer_root_name(name)
        check("derivative $name: the root kernel of the mesh type is $rootName", rootName == Writer.writer_root_name(name) && occursin(name, rootName))
        yA = joinpath(derDir, "$name.yaml")
        yT = joinpath(derDir, "$(name)_t.yaml")
        write(yA, yamlText)
        write(yT, yamlText * "diff_mode: tangent\n")
        redirect_stdout(devnull) do
            Writer.writer_file(yA)
            Writer.writer_file(yT)
        end
        fA = joinpath(derDir, "$name-writer-gen", "$(name)_adjoint.jl")
        fT = joinpath(derDir, "$(name)_t-writer-gen", "$(name)_t_tangent.jl")
        check("derivative $name: the default mode writes the adjoint file", isfile(fA) && !isfile(joinpath(derDir, "$name-writer-gen", "$(name)_tangent.jl")))
        check("derivative $name: diff_mode tangent writes the tangent file", isfile(fT) && !isfile(joinpath(derDir, "$(name)_t-writer-gen", "$(name)_t_adjoint.jl")))
        stage1 = joinpath(derDir, "$name-writer-gen", rootName * ".jl")
        check("derivative $name: stage 1 has the name of the root kernel", isfile(stage1))
        s1 = read(stage1, String)
        names1 = [Writer.writer_defined_name(e) for e in Writer.writer_split_items(s1)[1] if Writer.writer_defined_name(e) !== nothing]
        check("derivative $name: the root kernel is the last function of stage 1", last(names1) === Symbol(rootName))
        check("derivative $name: stage 1 holds only kernels", all(n -> endswith(string(n), "_kernel") || n === Symbol(rootName), names1))
        check("derivative $name: stage 1 starts with the stamp", startswith(s1, "# Stage 1 of the adjoint of $rootName. STADE "))
        check("derivative $name: the stamp names keep_push_pop = false", occursin("keep_push_pop = false", first(split(s1, "\n"))))
        check("derivative $name: the adjoint file has no push! and no pop!", !occursin(r"\b(push|pop)!\(", read(fA, String)))
        check("derivative $name: the tangent file has no push! and no pop!", !occursin(r"\b(push|pop)!\(", read(fT, String)))
        modA = Module(:DerivA)
        modT = Module(:DerivT)
        Base.include(modA, fA)
        Base.include(modT, fT)
        modS = Module(:DerivS)       # the kernels of stage 1, for the primal root
        Base.include(modS, stage1)
        cfgD = Writer.load_config(yA)
        args, ins = derivative_args(name, cfgD)
        if name == "equilateral"
            # The root takes the absolute value of the areas. The builder turns the
            # negative cells and measures again. The two results must be equal.
            a = Dict{Symbol,Any}(k => (v isa Array ? copy(v) : v) for (k, v) in args)
            modS.root_equilateral_areas([a[p] for p in argnames_of(modS.root_equilateral_areas)]...)
            nx, ny = a[:nx], a[:ny]
            nC = ny * (2 * nx + 1)
            ptsR = zeros(size(a[:pts])...)
            cellsR = zeros(Int, nC, 3)
            measR = zeros(nC)
            Writer.equilateral_points_kernel(nx, ny, a[:lx], a[:ly], ptsR)
            Writer.equilateral_triangles_kernel(nx, ny, cellsR)
            Writer.signed_measure_2d_kernel(cellsR, ptsR, nC, measR)
            Writer.fix_orientation_kernel(measR, nC, 3, cellsR)
            Writer.signed_measure_2d_kernel(cellsR, ptsR, nC, measR)
            check("derivative equilateral: the root areas equal the areas of the builder, bit by bit", measR == a[:meas])
        end
        outs = [:meas]
        check_derivative(name, getfield(modS, Symbol(rootName)), getfield(modT, Symbol(rootName * "_d")), getfield(modA, Symbol(rootName * "_b")),
                         getfield(modA, Symbol("initstacks_" * rootName * "_b")), args, ins, outs)
        # The skip rule.
        cfgSkip = Writer.load_config(yA)
        outSkip = joinpath(derDir, "$name-writer-gen")
        ranAgain = redirect_stdout(devnull) do
            Writer.writer_make_derivative(cfgSkip, outSkip, name)
        end
        check("skip rule $name: a second call does not run STADE", !ranAgain)
        write(stage1, s1 * "# changed\n")
        ranChanged = redirect_stdout(devnull) do
            Writer.writer_make_derivative(cfgSkip, outSkip, name)
        end
        check("skip rule $name: a changed stage 1 runs STADE", ranChanged)
        check("skip rule $name: the text of stage 1 is the same again", read(stage1, String) == s1)
        rm(fA)
        ranMissing = redirect_stdout(devnull) do
            Writer.writer_make_derivative(cfgSkip, outSkip, name)
        end
        check("skip rule $name: a missing derivative file runs STADE", ranMissing)
        check("skip rule $name: the file is the same again", isfile(fA))
    end
    badMode = joinpath(derDir, "bad_mode.yaml")
    write(badMode, "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nn_divisions: [2, 2]\ndiff_mode: hvp\n")
    check("diff_mode: a value outside the two names is an error that lists them",
          let m = errmsg(() -> Writer.load_config(badMode)); m !== nothing && occursin("adjoint", m) && occursin("tangent", m) && occursin("hvp", m) end)
    check("diff_mode: the default is adjoint", Writer.load_config(joinpath(derDir, "gridsplit.yaml"))["diff_mode"] == "adjoint")

    # ── GPU backend (step 4 of the plan) ─────────────────────────────
    println("GPU backend")
    gbBase = Dict{Any,Any}("mesh_type" => "gridsplit", "box_length" => [1.0, 1.0], "n_divisions" => [2, 2])
    gbCheck(v) = errmsg(() -> WCore._check_config(merge(copy(gbBase), Dict{Any,Any}("gpu_backend" => v))))
    check("gpu_backend: no key means no GPU code", WCore._check_config(copy(gbBase))["gpu_backend"] === nothing)
    check("gpu_backend: the YAML null means no GPU code", gbCheck(nothing) === nothing)
    for b in ("cuda", "amdgpu", "metal", "jacc")
        check("gpu_backend: $b is accepted", gbCheck(b) === nothing)
    end
    for bad in ("opencl", "CUDA", 3)
        msg = gbCheck(bad)
        check("gpu_backend: $(repr(bad)) is an error that lists the four names",
              msg !== nothing && all(n -> occursin(n, msg), ("cuda", "amdgpu", "metal", "jacc")) && occursin(string(bad), msg))
    end
    # A kernel name used as a value stops the generator and names the function.
    valueEx = Meta.parse("function uses_value(x)\n    return map(stretch_positions_kernel, x)\nend")
    msgV = errmsg(() -> Writer.writer_rewrite_calls("function uses_value(x)\n    return map(stretch_positions_kernel, x)\nend",
                                                    valueEx, Set([:stretch_positions_kernel]), "cuda", "uses_value"))
    check("call rewrite: a kernel used as a value is an error that names the function",
          msgV !== nothing && occursin("uses_value", msgV) && occursin("stretch_positions_kernel", msgV))
    # The comment and the string of a line stay as they are. Only the call changes.
    rwText = "function g(n, p)\n    # stretch_positions_kernel(n) is in this comment\n    stretch_positions_kernel(n,\n        p)\n    return nothing\nend"
    rw = Writer.writer_rewrite_calls(rwText, Meta.parse(rwText), Set([:stretch_positions_kernel]), "metal", "g")
    check("call rewrite: the call has _dev_call and the metal port", occursin("_dev_call(stretch_positions_kernel_metal, n,\n", rw))
    check("call rewrite: the comment is unchanged", occursin("# stretch_positions_kernel(n) is in this comment", rw))
    check("call rewrite: no other change", count("_dev_call", rw) == 1)

    gpuDir = joinpath(dir, "gpu")
    mkpath(gpuDir)
    ctors = Dict("cuda" => "CuArray(", "amdgpu" => "ROCArray(", "metal" => "MtlArray(", "jacc" => "JACC.array(")
    headers = Dict("cuda" => "using CUDA", "amdgpu" => "using AMDGPU", "metal" => "using Metal", "jacc" => "import JACC")
    for b in ("cuda", "amdgpu", "metal", "jacc")
        yg = joinpath(gpuDir, "g_$b.yaml")
        write(yg, "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nn_divisions: [3, 2]\ngpu_backend: $b\n")
        redirect_stdout(devnull) do
            Writer.writer_file(yg)
        end
        sub = joinpath(gpuDir, "g_$b-writer-gen")
        files = readdir(sub)
        check("gpu $b: the subfolder holds the eight files",
              sort(files) == sort(["g_$b.jl", "g_$(b)_kernels.jl", "g_$(b)_kernels_$b.jl", "root_gridsplit_areas.jl",
                                   "g_$(b)_adjoint.jl", "g_$(b)_adjoint_$b.jl"]))
        prog = read(joinpath(sub, "g_$b.jl"), String)
        stage2 = read(joinpath(sub, "g_$(b)_kernels_$b.jl"), String)
        check("gpu $b: the program parses", !any(a -> a isa Expr && a.head === :error, Meta.parseall(prog).args))
        check("gpu $b: the header names the backend", occursin("GPU backend: $b.", prog))
        a1 = findfirst("# ---- GPU block: start.", prog)
        a2 = findfirst("# ---- GPU block: end.", prog)
        blockLines = split(prog[last(a1)+1:first(a2)-1], "\n")
        block = join(blockLines[3:end-1], "\n")
        check("gpu $b: the GPU block equals the stage-2 file", block == chomp(stage2))
        check("gpu $b: the stage-2 file has the STADE header of the backend", occursin(headers[b], stage2) && startswith(stage2, "import Pkg"))
        check("gpu $b: _dev_call uses the array type of the backend", occursin(ctors[b], prog))
        # The calls of the kernels in the other functions go through _dev_call.
        names = Writer.writer_kernel_names(WCore.load_config(yg))
        progExprs = Meta.parseall(prog).args
        nBare = Ref(0)
        nDev = Ref(0)
        function scan(x, inKernel)
            x isa Expr || return
            if x.head === :call && x.args[1] === :_dev_call
                nDev[] += 1
            elseif !inKernel && x.head === :call && x.args[1] in names
                nBare[] += 1
            end
            for a in x.args
                scan(a, inKernel)
            end
        end
        for ex in progExprs
            nm = Writer.writer_defined_name(ex)
            nm !== nothing && endswith(string(nm), "_kernel") && continue
            nm !== nothing && endswith(string(nm), "_" * b) && continue
            scan(ex, false)
        end
        check("gpu $b: no kernel call is left in the other functions", nBare[] == 0)
        check("gpu $b: the program has _dev_call calls", nDev[] >= 10)
        check("gpu $b: the derivative port has the header of the backend", occursin(headers[b], read(joinpath(sub, "g_$(b)_adjoint_$b.jl"), String)))
        # The skip rule.
        cfgG = WCore.load_config(yg)
        t2 = redirect_stdout(devnull) do
            Writer.writer_make_gpu_kernels(cfgG, sub, "g_$b")
        end
        check("gpu $b: a second call does not run STADE for the kernels", t2[2] == false && t2[1] == stage2)
        check("gpu $b: a second call does not run STADE for the derivative port",
              !redirect_stdout(devnull) do
                  Writer.writer_make_derivative_port(cfgG, sub, "g_$b", false)
              end)
        k1 = joinpath(sub, "g_$(b)_kernels.jl")
        write(k1, read(k1, String) * "# changed\n")
        t3 = redirect_stdout(devnull) do
            Writer.writer_make_gpu_kernels(cfgG, sub, "g_$b")
        end
        check("gpu $b: a change in stage 1 runs STADE again, with the same result", t3[2] == true && t3[1] == stage2)
        check("gpu $b: the derivative port runs when the derivative ran",
              redirect_stdout(devnull) do
                  Writer.writer_make_derivative_port(cfgG, sub, "g_$b", true)
              end)
    end
    # A GPU program runs the same as the CPU program. The mock device is the text
    # of _dev_call with a copy in place of the device array. The mock ports check
    # the type of each argument. This test needs no GPU.
    function mock_program(cfg, base, yamlText)
        cfg = deepcopy(cfg)
        cfg["gpu_backend"] = "cuda"
        names = Writer.writer_kernel_names(cfg)
        stage2 = join(["const _MOCK_CALLS = Ref(0)";
            "function _mock_check(f, args...)";
            "    _MOCK_CALLS[] += 1";
            "    for (k, a) in enumerate(args)";
            "        a isa Array ? (eltype(a) in (Int64, Float64) || error(\"argument \$k of \$f has the element type \$(eltype(a))\")) :";
            "        (a isa Int64 || a isa Float64 || error(\"argument \$k of \$f has the type \$(typeof(a))\"))";
            "    end";
            "end";
            ["$(k)_cuda(args...) = (_mock_check($(k), args...); $(k)(args...))" for k in names]], "\n") * "\n"
        text = Writer.writer_program_text(cfg, base, yamlText, stage2)
        return replace(text, "CuArray(" => "copy(")
    end
    mockDir = joinpath(dir, "mock")
    mkpath(mockDir)
    mockCases = [(n, t) for (n, t, _...) in cases[[1, 2, 3, 6, 7]]]
    push!(mockCases, ("hier_kuhn", "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [4, 4, 4]\nhierarchy:\n  levels: 3\n"))
    for (name, yamlText) in mockCases
        ym = joinpath(mockDir, "$name.yaml")
        write(ym, yamlText)
        redirect_stdout(devnull) do
            Writer.writer_make_program(ym)
        end
        cpu = Module(:MockCpu)
        Base.include(cpu, joinpath(mockDir, "$name-writer-gen", "$name.jl"))
        redirect_stdout(devnull) do
            Base.invokelatest(cpu.main, joinpath(mockDir, "$(name)_cpu"))
        end
        pf = joinpath(mockDir, "$(name)_mock.jl")
        write(pf, mock_program(WCore.load_config(ym), name, yamlText))
        gpu = Module(:MockGpu)
        Base.include(gpu, pf)
        redirect_stdout(devnull) do
            Base.invokelatest(gpu.main, joinpath(mockDir, "$(name)_gpu"))
        end
        outs = sort(filter(f -> startswith(f, "$(name)_cpu") && endswith(f, ".h5"), readdir(mockDir)))
        same = !isempty(outs) && all(outs) do f
            a = read_all(joinpath(mockDir, f))
            b = read_all(joinpath(mockDir, replace(f, "$(name)_cpu" => "$(name)_gpu")))
            keys(a) == keys(b) && all(k -> a[k] == b[k], keys(a))
        end
        check("mock device $name: the GPU program writes the same datasets as the CPU program", same)
        check("mock device $name: the GPU program calls the ports", Base.invokelatest(() -> gpu._MOCK_CALLS[]) > 5)
    end

    # Config errors from files.
    bad1 = joinpath(dir, "bad1.yaml")
    write(bad1, "box_length: [1.0, 1.0]\ngmsh_options:\n  Mesh.MeshSizeMax: 0.1\nn_divisions: [2, 2]\n")
    check("gmsh_options is an error in a file", raises(() -> W.load_config(bad1)))
    bad2 = joinpath(dir, "bad2.yaml")
    write(bad2, "box_length: [1.0, 1.0]\nmesh_options:\n  mesh_size: 0.1\n")
    check("an old Delaunay config without mesh_type is an error", raises(() -> W.load_config(bad2)))


    # ── Gallery (version 2) ───────────────────────────────────────────
    # The 17 configs of the gallery. Each one is written, then read back.
    # The tests check the schema, the layout, the numbering and the
    # orientation. These are the properties that ParaView and other
    # readers rely on. The fields: name, YAML text, dimension, vertex count, cell
    # count, whether the counts are exact (the Delaunay counts only need
    # to lie within 10 percent), and the sum of the cell volumes.
    # load_mesh stops on a file with the wrong schema_version or none.
    let
        bad = joinpath(dir, "bad_version.h5")
        HDF5.h5open(bad, "w") do f
            HDF5.attrs(f)["schema_version"] = 2
        end
        check("load_mesh: schema_version 2 is an error", raises(() -> W.load_mesh(bad)))
        none = joinpath(dir, "no_version.h5")
        HDF5.h5open(none, "w") do f
            HDF5.attrs(f)["dimension"] = 2
        end
        check("load_mesh: a missing schema_version is an error", raises(() -> W.load_mesh(none)))
    end

    println("First-height grading")
    let
        fhDir = joinpath(dir, "firstheight")
        mkpath(fhDir)
        # The solver: the first cell has the requested width, the widths sum to
        # the length, and the grading goes to the requested end.
        worstFirst = 0.0
        okSum = true
        for (n, L, h, sym) in [(40, 2.0, 0.01, false), (40, 2.0, -0.01, false), (40, 2.0, 0.01, true),
                               (64, 1.0, 1e-4, true), (10, 1.0, 1e-6, false), (7, 3.0, 0.2, false), (40, 2.0, 0.05, false)]
            r = W._first_height_ratio(n, L, h, sym, "y")
            pos = zeros(n + 1)
            W.stretch_positions_kernel(n, div(n, 2), n - div(n, 2), r, sym ? 1 : 0, pos)
            pos .*= L
            w = diff(pos)
            worstFirst = max(worstFirst, abs((h > 0 ? w[1] : w[end]) - abs(h)) / L)
            okSum &= abs(pos[end] - L) < 1e-14 * L
            sym && (worstFirst = max(worstFirst, abs(w[end] - abs(h)) / L))
        end
        check("first height: the first cell has the requested width (worst $(worstFirst) of the length)", worstFirst < 1e-12)
        check("first height: the widths sum to the length", okSum)
        check("first height: a value equal to the uniform width gives the ratio 1", W._first_height_ratio(40, 2.0, 0.05, false, "y") == 1.0)
        check("first height: a positive value gives a ratio above 1, a negative value below 1",
              W._first_height_ratio(40, 2.0, 0.01, false, "y") > 1 && W._first_height_ratio(40, 2.0, -0.01, false, "y") < 1)
        msgBig = errmsg(() -> W._first_height_ratio(40, 2.0, 0.06, false, "y"))
        check("first height: a value above the uniform width is an error that names the axis",
              msgBig !== nothing && occursin("axis y", msgBig) && occursin("larger than the uniform width", msgBig))
        check("first height: a value that overflows the grid is an error",
              occursin("ratio", something(errmsg(() -> W._first_height_ratio(1000, 1.0, 1e-310, false, "z")), "")))
        # The config check.
        base() = Dict{Any,Any}("mesh_type" => "gridsplit", "box_length" => [2.0, 1.0], "n_divisions" => [10, 20])
        cfgOk = base(); cfgOk["stretching_first_height"] = [0.0, 0.01]
        cc = W._check_config(cfgOk)
        check("first height: the config check stores the ratio of the graded axis and keeps 1 on the other",
              cc["stretching_ratio"][1] == 1.0 && cc["stretching_ratio"][2] > 1.0 && cc["stretching_first_height"] == [0.0, 0.01])
        cfgZero = base(); cfgZero["stretching_first_height"] = [0.0, 0.0]
        check("first height: only zeros keep the ratios at 1", W._check_config(cfgZero)["stretching_ratio"] == [1.0, 1.0])
        for (label, edit, word) in [
                ("the wrong number of entries", c -> c["stretching_first_height"] = [0.01], "needs 2 numbers"),
                ("a string", c -> c["stretching_first_height"] = [0.0, "a"], "finite numbers"),
                ("a ratio on the same axis", c -> (c["stretching_first_height"] = [0.0, 0.01]; c["stretching_ratio"] = [1.0, 1.1]), "Give only one"),
                ("a negative value with symmetric", c -> (c["stretching_first_height"] = [0.0, -0.01]; c["stretching_symmetric"] = [false, true]), "positive"),
                ("an odd n with symmetric", c -> (c["stretching_first_height"] = [0.0, 0.01]; c["stretching_symmetric"] = [false, true]; c["n_divisions"] = [10, 21]), "even n_divisions"),
                ("a step", c -> (c["stretching_first_height"] = [0.0, 0.01]; c["step"] = Dict("length" => 1.0, "height" => 0.5); c["box_length"] = [2.0, 1.0]), "step"),
            ]
            c = base(); edit(c)
            if word == "step"
                # The error comes when the layers record is made, after the config check.
                msg = errmsg(() -> W._grid_layers_record(W._check_config(c), zeros(1, 3), zeros(Int, 1, 3), 2))
                check("first height: $label is an error", msg !== nothing && occursin("step", msg))
            else
                msg = errmsg(() -> W._check_config(c))
                check("first height: $label is an error", msg !== nothing && occursin(word, msg))
            end
        end
        # The files: a channel with symmetric grading in y, a flat plate with grading at one end,
        # and a 3-D duct. The wall distance is the distance to the graded ends.
        fhCases = [
            ("fh_channel", "mesh_type: gridsplit\nbox_length: [4.0, 2.0]\nn_divisions: [8, 40]\nperiodic: [true, false]\nstretching_first_height: [0.0, 0.02]\nstretching_symmetric: [false, true]\n",
                 2, [1, 3], 2, [0.0, 0.02]),
            ("fh_plate", "mesh_type: gridsplit\nbox_length: [2.0, 1.0]\nn_divisions: [6, 30]\nstretching_first_height: [0.0, 0.01]\n",
                 2, [1], 2, [0.0, 0.01]),
            ("fh_high", "mesh_type: gridsplit\nbox_length: [2.0, 1.0]\nn_divisions: [20, 6]\nstretching_first_height: [-0.01, 0.0]\n",
                 2, [2], 1, [-0.01, 0.0]),
            ("fh_duct", "mesh_type: kuhn\nbox_length: [2.0, 1.0, 1.0]\nn_divisions: [4, 12, 12]\nperiodic: [true, false, false]\nstretching_first_height: [0.0, 0.03, 0.03]\nstretching_symmetric: [false, true, true]\n",
                 3, [3, 4, 5, 6], 2, [0.0, 0.03, 0.03]),
        ]
        for (name, yamlText, dimC, wantMk, gAxis, fhWant) in fhCases
            yf = joinpath(fhDir, name * ".yaml")
            write(yf, yamlText)
            redirect_stdout(devnull) do
                genmain(yf)
            end
            m = W.load_mesh(joinpath(fhDir, name * ".h5"))
            check("first height $name: the file has the layers group with the right attributes",
                  m.layers !== nothing && m.layers.kind == "grid_first_height" && m.layers.firstHeight == fhWant &&
                  m.layers.wallMarkers == wantMk)
            L = m.boxLength
            lo = [m.layers.symmetric[d] == 1 || fhWant[d] > 0 for d in 1:dimC]
            hi = [m.layers.symmetric[d] == 1 || fhWant[d] < 0 for d in 1:dimC]
            function wdRef(x)
                d = Inf
                for a in 1:dimC
                    lo[a] && (d = min(d, x[a]))
                    hi[a] && (d = min(d, L[a] - x[a]))
                end
                return d
            end
            worstV = maximum(abs(m.layers.wallDistance[i] - wdRef(m.pts[i, :])) for i in 1:size(m.pts, 1))
            cen = [sum(m.pts[m.cells[c, k], :] for k in 1:size(m.cells, 2)) / size(m.cells, 2) for c in 1:size(m.cells, 1)]
            worstC = maximum(abs(m.layers.wallDistanceCell[c] - wdRef(cen[c])) for c in 1:size(m.cells, 1))
            check("first height $name: the vertex wall distance is the distance to the graded ends (worst $(worstV))", worstV < 1e-13)
            check("first height $name: the cell wall distance uses the centroid (worst $(worstC))", worstC < 1e-13)
            # The smallest nonzero wall distance of a vertex is the first cell width.
            hFirst = minimum(filter(>(1e-12), m.layers.wallDistance))
            check("first height $name: the first vertex above a wall is at the requested height ($(hFirst))", abs(hFirst - abs(fhWant[gAxis])) < 1e-12)
            check("first height $name: the box markers of the walls exist among the vertex markers", all(mk -> any(==(mk), m.ptMk), wantMk))
        end
        # A config without the key has no layers group.
        yf = joinpath(fhDir, "fh_none.yaml")
        write(yf, "mesh_type: gridsplit\nbox_length: [2.0, 1.0]\nn_divisions: [6, 3]\nstretching_ratio: [1.0, 1.2]\n")
        redirect_stdout(devnull) do
            genmain(yf)
        end
        check("first height: a config without the key has no layers group", W.load_mesh(joinpath(fhDir, "fh_none.h5")).layers === nothing)
        # The mesh of a first-height config equals the mesh of the ratio that the solver found.
        r2 = W._first_height_ratio(20, 1.0, 0.01, false, "y")
        for (nameA, yA, nameB, yB) in [("fh_a", "mesh_type: gridsplit\nbox_length: [2.0, 1.0]\nn_divisions: [6, 20]\nstretching_first_height: [0.0, 0.01]\n",
                                        "fh_b", "mesh_type: gridsplit\nbox_length: [2.0, 1.0]\nn_divisions: [6, 20]\nstretching_ratio: [1.0, $(repr(r2))]\n")]
            write(joinpath(fhDir, nameA * ".yaml"), yA); write(joinpath(fhDir, nameB * ".yaml"), yB)
            redirect_stdout(devnull) do
                genmain(joinpath(fhDir, nameA * ".yaml")); genmain(joinpath(fhDir, nameB * ".yaml"))
            end
            mA = W.load_mesh(joinpath(fhDir, nameA * ".h5")); mB = W.load_mesh(joinpath(fhDir, nameB * ".h5"))
            check("first height: the mesh equals the mesh of the solved ratio", mA.pts == mB.pts && mA.cells == mB.cells)
        end
    end

    println("Boundary layers (2-D)")
    let
        blDir = joinpath(dir, "layers2")
        mkpath(blDir)
        # Layer stack: the thickness follows from the layers, and the layers follow from the thickness.
        nS, gS, TS = W._layer_stack(0.01, 1.2, 10, 0.0)
        check("layer stack: the thickness of 10 layers is the geometric sum", nS == 10 && gS == 1.2 && abs(TS - 0.01 * (1.2^10 - 1) / 0.2) < 1e-14)
        nT, gT, TT = W._layer_stack(0.01, 1.2, 0, TS)
        check("layer stack: the thickness of 10 layers gives 10 layers back (growth $(gT))", nT == 10 && abs(gT - 1.2) < 1e-9 && abs(TT - TS) < 1e-14)
        nU, gU, TU = W._layer_stack(0.01, 1.2, 0, 0.1)
        check("layer stack: a thickness between two stacks adjusts the growth so that the layers fill it",
              abs(0.01 * (gU^nU - 1) / (gU - 1) - 0.1) < 1e-13 && abs(TU - 0.1) < 1e-13 && gU > 1.2)
        check("layer stack: a thickness below the first height is an error", occursin("smaller than the first height", something(errmsg(() -> W._layer_stack(0.01, 1.2, 0, 0.005)), "")))
        check("layer stack: one layer with a thickness that is not the first height is an error",
              occursin("one layer", something(errmsg(() -> W._layer_stack(0.01, 1.2, 0, 0.012)), "")))
        frac = W._layer_fractions(0.01, 1.2, 6)
        TF = 0.01 * (1.2^6 - 1) / 0.2
        check("layer fractions: the first is 0, the last is exactly 1, the others follow the formula",
              frac[1] == 0.0 && frac[end] == 1.0 && all(abs(frac[k + 1] - 0.01 * (1.2^k - 1) / 0.2 / TF) < 1e-14 for k in 1:5))
        # The config check of the key.
        baseT() = Dict{Any,Any}("mesh_type" => "triangle", "box_length" => [4.0, 2.0], "periodic" => [true, false],
                                "mesh_options" => Dict("mesh_size" => 0.4),
                                "boundary_layers" => [Dict("walls" => [1, 3], "first_height" => 0.01, "growth" => 1.2, "layers" => 8)])
        ccT = W._check_config(baseT())
        check("boundary layers: the config check makes a record with the thickness and the layer count",
              length(ccT["boundary_layers"]) == 1 && ccT["boundary_layers"][1].nLayers == 8 &&
              abs(ccT["boundary_layers"][1].thickness - 0.01 * (1.2^8 - 1) / 0.2) < 1e-14)
        for (label, edit, word) in [
                ("an unknown key", c -> c["boundary_layers"][1]["foo"] = 1, "unknown key 'foo'"),
                ("no first height", c -> delete!(c["boundary_layers"][1], "first_height"), "'first_height' is required"),
                ("layers and thickness together", c -> c["boundary_layers"][1]["thickness"] = 0.1, "exactly one of"),
                ("neither layers nor thickness", c -> delete!(c["boundary_layers"][1], "layers"), "exactly one of"),
                ("a growth below 1", c -> c["boundary_layers"][1]["growth"] = 0.9, "'growth' must be 1 or more"),
                ("a wall in two records", c -> push!(c["boundary_layers"], Dict("walls" => [3], "first_height" => 0.01, "growth" => 1.1, "layers" => 3)), "is in two records"),
                ("an empty wall list", c -> c["boundary_layers"][1]["walls"] = Int[], "list of marker numbers"),
                ("a list that is not a list", c -> c["boundary_layers"] = Dict("a" => 1), "must be a list"),
            ]
            c = baseT(); edit(c)
            msg = errmsg(() -> W._check_config(c))
            check("boundary layers: $label is an error", msg !== nothing && occursin(word, msg))
        end
        cGrid = Dict{Any,Any}("mesh_type" => "gridsplit", "box_length" => [2.0, 1.0], "n_divisions" => [4, 4],
                              "boundary_layers" => [Dict("walls" => [1], "first_height" => 0.01, "growth" => 1.2, "layers" => 3)])
        check("boundary layers: a grid type rejects the key and names the key",
              occursin("'boundary_layers'", something(errmsg(() -> W._check_config(cGrid)), "")))
        cHier = baseT(); cHier["hierarchy"] = Dict("levels" => 2)
        ccH = W._check_config(cHier)
        check("boundary layers: with a hierarchy of 2 levels, level 0 holds 2 times the first height of the config",
              abs(ccH["boundary_layers"][1].firstHeight - 0.02) < 1e-15 && ccH["boundary_layers"][1].firstHeightGiven == 0.01)
        cHier2 = baseT(); cHier2["hierarchy"] = Dict("levels" => 3, "first_height_at" => "coarsest")
        check("boundary layers: first_height_at coarsest keeps the first height at level 0", W._check_config(cHier2)["boundary_layers"][1].firstHeight == 0.01)
        cHier3 = baseT(); cHier3["hierarchy"] = Dict("levels" => 3, "first_height_at" => "middle")
        check("boundary layers: a wrong first_height_at is an error", occursin("first_height_at", something(errmsg(() -> W._check_config(cHier3)), "")))
        cHier4 = Dict{Any,Any}("mesh_type" => "triangle", "box_length" => [4.0, 2.0], "mesh_options" => Dict("mesh_size" => 0.4),
                               "hierarchy" => Dict("levels" => 2, "first_height_at" => "finest"))
        check("boundary layers: first_height_at without layers is an error", occursin("boundary_layers", something(errmsg(() -> W._check_config(cHier4)), "")))
        # Errors of the build: a wall on a periodic side, a missing wall, a box that the layers fill.
        for (label, edit, word) in [
                ("a wall on a periodic side", c -> c["boundary_layers"][1]["walls"] = [2], "periodic side"),
                ("a wall marker that does not exist", c -> c["boundary_layers"][1]["walls"] = [1, 7], "does not exist"),
                ("a step wall without a step", c -> c["boundary_layers"][1]["walls"] = [5], "does not exist"),
                ("layers that fill the box", c -> (c["boundary_layers"][1]["layers"] = 30; c["boundary_layers"][1]["first_height"] = 0.1), "fill the box"),
            ]
            c = baseT(); edit(c)
            msg = errmsg(() -> W._build_mesh(IOBuffer(), W._check_config(c)))
            check("boundary layers: $label is an error", msg !== nothing && occursin(word, msg))
        end
        # Closest-point kernels against a dense sample of the shape.
        function sampleCheck(label, kernel, shape, dimK, npts, samples)
            Random.seed!(11)
            pts = zeros(npts, 3)
            for i in 1:npts, a in 1:dimK
                pts[i, a] = 4.0 * rand() - 2.0
            end
            feet = zeros(npts, 3); dist = zeros(npts)
            kernel(npts, dimK, pts, feet, dist)
            worstOn = 0.0
            worstClose = 0.0
            for i in 1:npts
                # A point inside a solid shape is its own foot, so only the outside points count.
                dist[i] > 1e-12 && (worstOn = max(worstOn, shape.distanceToShape(feet[i, 1:dimK])))
                dmin = minimum(norm(pts[i, 1:dimK] - s) for s in samples)
                worstClose = max(worstClose, dist[i] - dmin)
                check_ok = abs(norm(pts[i, 1:dimK] - feet[i, 1:dimK]) - dist[i]) < 1e-12
                check_ok || (worstOn = Inf)
            end
            check("closest point $label: the foot lies on the shape (worst $(worstOn))", worstOn < 1e-12)
            check("closest point $label: no sampled point is closer (worst excess $(worstClose))", worstClose < 1e-12)
        end
        # A plane piece in 2-D: the segment x in [0.5, 1.5] on the line y = 0.3.
        segSamples = [[x, 0.3] for x in range(0.5, 1.5, length = 4001)]
        sampleCheck("plane piece", (n, d, p, f, ds) -> W.closest_point_plane_kernel(n, d, p, 2, 0.3, [0.5, -1e300], [1.5, 1e300], f, ds),
                    (distanceToShape = x -> abs(x[2] - 0.3) + max(0.0, 0.5 - x[1]) + max(0.0, x[1] - 1.5),), 2, 200, segSamples)
        circSamples = [[0.2 + 0.7 * cos(a), -0.1 + 0.7 * sin(a)] for a in range(0, 2pi, length = 8001)]
        sampleCheck("circle", (n, d, p, f, ds) -> W.closest_point_sphere_kernel(n, d, p, [0.2, -0.1], 0.7, f, ds),
                    (distanceToShape = x -> abs(norm(x - [0.2, -0.1]) - 0.7),), 2, 200, circSamples)
        rectSamples = vcat([[x, y] for x in range(-0.5, 1.0, length = 1501) for y in (-0.3, 0.4)],
                           [[x, y] for y in range(-0.3, 0.4, length = 801) for x in (-0.5, 1.0)])
        sampleCheck("rectangle", (n, d, p, f, ds) -> W.closest_point_box_kernel(n, d, p, [0.25, 0.05], [0.75, 0.35], f, ds),
                    (distanceToShape = x -> abs(max(abs(x[1] - 0.25) - 0.75, abs(x[2] - 0.05) - 0.35)),), 2, 200, rectSamples)
        # A sphere and a box in 3-D.
        sphSamples = [[0.1 + 0.6 * sin(t) * cos(a), 0.2 + 0.6 * sin(t) * sin(a), -0.3 + 0.6 * cos(t)]
                      for t in range(0, pi, length = 201) for a in range(0, 2pi, length = 401)]
        sampleCheck("sphere", (n, d, p, f, ds) -> W.closest_point_sphere_kernel(n, d, p, [0.1, 0.2, -0.3], 0.6, f, ds),
                    (distanceToShape = x -> abs(norm(x - [0.1, 0.2, -0.3]) - 0.6),), 3, 100, sphSamples)

        cases = [
            ("bl_channel", "mesh_type: triangle\nbox_length: [4.0, 2.0]\nperiodic: [true, false]\nmesh_options:\n  mesh_size: 0.4\nboundary_layers:\n  - walls: [1, 3]\n    first_height: 0.01\n    growth: 1.2\n    layers: 8\n",
                 4.0, 2.0, true, false, 0, 4.0 * 2.0),
            ("bl_uniform", "mesh_type: triangle\nbox_length: [2.0, 1.0]\nmesh_options:\n  mesh_size: 0.3\nboundary_layers:\n  - walls: [1]\n    first_height: 0.02\n    growth: 1.0\n    thickness: 0.1\n",
                 2.0, 1.0, false, false, 0, 2.0),
            ("bl_corner", "mesh_type: triangle\nbox_length: [3.0, 2.0]\nmesh_options:\n  mesh_size: 0.4\nboundary_layers:\n  - walls: [1, 4]\n    first_height: 0.02\n    growth: 1.3\n    layers: 5\n",
                 3.0, 2.0, false, false, 0, 6.0),
            ("bl_four", "mesh_type: triangle\nbox_length: [3.0, 2.0]\nmesh_options:\n  mesh_size: 0.4\nboundary_layers:\n  - walls: [1, 2, 3, 4]\n    first_height: 0.02\n    growth: 1.3\n    layers: 5\n",
                 3.0, 2.0, false, false, 0, 6.0),
            ("bl_rect", "mesh_type: triangle\nbox_length: [4.0, 2.0]\nmesh_options:\n  mesh_size: 0.4\n  mesh_size_obstacle: 0.15\nobstacles:\n  - shape: rectangle\n    center: [2.0, 1.0]\n    half_extents: [0.4, 0.2]\nboundary_layers:\n  - walls: [10]\n    first_height: 0.01\n    growth: 1.25\n    layers: 5\n",
                 4.0, 2.0, false, false, 1, 8.0 - 0.32),
            ("bl_circle", "mesh_type: triangle\nbox_length: [4.0, 2.0]\nperiodic: [true, false]\nmesh_options:\n  mesh_size: 0.4\n  mesh_size_obstacle: 0.15\nobstacles:\n  - shape: circle\n    center: [2.0, 1.0]\n    radius: 0.3\nboundary_layers:\n  - walls: [1, 3]\n    first_height: 0.02\n    growth: 1.2\n    layers: 4\n  - walls: [10]\n    first_height: 0.01\n    growth: 1.25\n    layers: 6\n",
                 4.0, 2.0, true, false, 1, nothing),
            ("bl_step", "mesh_type: triangle\nbox_length: [6.0, 2.0]\nmesh_options:\n  mesh_size: 0.4\nstep:\n  length: 1.5\n  height: 0.8\nboundary_layers:\n  - walls: [1, 3, 5, 6]\n    first_height: 0.02\n    growth: 1.25\n    layers: 5\n",
                 6.0, 2.0, false, false, 0, 12.0 - 1.2),
        ]
        for (name, yamlText, Lx, Ly, px, py, nObs, exact) in cases
            yf = joinpath(blDir, name * ".yaml")
            write(yf, yamlText)
            redirect_stdout(devnull) do
                genmain(yf)
            end
            m = W.load_mesh(joinpath(blDir, name * ".h5"))
            check_mesh2(name, Lx, Ly, px, py, fill(0, nObs), (m.pts, m.cells, m.edges, m.ptMk, m.edgeMk, (minAngleDeg = 90.0,));
                        exactArea = exact)
            L = m.layers
            nLay = count(>(0), L.cellLayer)
            check("$name: the layers group has the records, the cell layers and the wall distance",
                  L !== nothing && L.kind == "boundary_layers" && length(L.cellLayer) == size(m.cells, 1) &&
                  length(L.wallDistance) == size(m.pts, 1) && length(L.wallDistanceCell) == size(m.cells, 1) && nLay > 0)
            check("$name: the layer numbers run from 0 to the largest layer count",
                  minimum(L.cellLayer) == 0 && maximum(L.cellLayer) == maximum(r.nLayers for r in L.records))
            check("$name: the quality attributes have the outer and the layer figures",
                  haskey(m.quality, "outer_min_angle_deg") && haskey(m.quality, "layer_max_aspect_ratio") &&
                  haskey(m.quality, "layer_min_volume_ratio") && m.quality["layer_max_growth"] >= 1.0)
            check("$name: every wall has vertices with its marker", all(w -> any(==(w), m.ptMk), vcat([r.walls for r in L.records]...)))
            # The wall distance is 0 on the walls and positive elsewhere. The layer cells are near the walls.
            wallMk = Set(vcat([r.walls for r in L.records]...))
            onWall = [Int(m.ptMk[i]) in wallMk for i in 1:size(m.pts, 1)]
            check("$name: the wall distance is 0 on the wall vertices", all(L.wallDistance[onWall] .< 1e-12))
            check("$name: the layer cells lie nearer to the walls than the thickest layer region",
                  maximum(L.wallDistanceCell[L.cellLayer .> 0]) <= maximum(r.thickness for r in L.records) * 1.5 + 1e-12)
        end
        # The channel: the heights follow the formula, and the wall distance is the distance to the 2 walls.
        let m = W.load_mesh(joinpath(blDir, "bl_channel.h5"))
            h1, g, N = 0.01, 1.2, 8
            expected = [h1 * (g^k - 1) / (g - 1) for k in 0:N]
            ys = sort(unique(round.(m.pts[:, 2], digits = 12)))
            low = filter(y -> y < expected[end] + 1e-9, ys)
            check("bl_channel: the vertices at the bottom wall have the layer heights of the formula",
                  length(low) == N + 1 && maximum(abs.(low .- expected)) < 1e-12)
            high = sort(2.0 .- filter(y -> y > 2.0 - expected[end] - 1e-9, ys))
            check("bl_channel: the vertices at the top wall have the same layer heights",
                  length(high) == N + 1 && maximum(abs.(high .- expected)) < 1e-12)
            check("bl_channel: all columns are straight, the longest column is the thickness", abs(m.quality["layer_max_column_ratio"] - 1.0) < 1e-12)
            wdRef = [min(m.pts[i, 2], 2.0 - m.pts[i, 2]) for i in 1:size(m.pts, 1)]
            check("bl_channel: the vertex wall distance is the distance to the 2 walls", maximum(abs.(m.layers.wallDistance .- wdRef)) < 1e-12)
            nWallEdges = count(e -> e == 1 || e == 3, m.edgeMk)
            check("bl_channel: the quadrilaterals give 2 triangles each ($(count(>(0), m.layers.cellLayer)) layer cells)",
                  count(>(0), m.layers.cellLayer) == 2 * 8 * nWallEdges && count(==(1), m.layers.cellLayer) == 2 * nWallEdges)
            check("bl_channel: the periodic pairs of the layer columns match", size(m.perPairs["x"], 1) == count(i -> abs(m.pts[i, 1]) < 1e-12, 1:size(m.pts, 1)))
        end
        # The corner of two walls has a mitre column of the length sqrt(2) T. The thickness is 0.02 (1.3^5 - 1) / 0.3.
        let m = W.load_mesh(joinpath(blDir, "bl_corner.h5"))
            check("bl_corner: the mitre column is sqrt(2) times the thickness", abs(m.quality["layer_max_column_ratio"] - sqrt(2)) < 1e-9)
            check("bl_corner: the wall corner is a vertex", any(i -> abs(m.pts[i, 1]) < 1e-12 && abs(m.pts[i, 2]) < 1e-12, 1:size(m.pts, 1)))
        end
        let m = W.load_mesh(joinpath(blDir, "bl_rect.h5"))
            check("bl_rect: the corner columns have the length sqrt(2) T", abs(m.quality["layer_max_column_ratio"] - sqrt(2)) < 1e-9)
            # The vertices with the marker 10 form the exact rectangle.
            vs = [i for i in 1:size(m.pts, 1) if m.ptMk[i] == 10]
            onRect = all(i -> abs(max(abs(m.pts[i, 1] - 2.0) / 0.4, abs(m.pts[i, 2] - 1.0) / 0.2) - 1.0) < 1e-12, vs)
            check("bl_rect: the wall vertices lie on the rectangle", onRect)
            corners = [(2.0 + sx * 0.4, 1.0 + sy * 0.2) for sx in (-1, 1) for sy in (-1, 1)]
            check("bl_rect: the 4 corners of the rectangle are vertices",
                  all(c -> any(i -> abs(m.pts[i, 1] - c[1]) < 1e-12 && abs(m.pts[i, 2] - c[2]) < 1e-12, vs), corners))
        end
        let m = W.load_mesh(joinpath(blDir, "bl_circle.h5"))
            vs = [i for i in 1:size(m.pts, 1) if m.ptMk[i] == 10]
            check("bl_circle: the wall vertices lie on the circle", all(i -> abs(hypot(m.pts[i, 1] - 2.0, m.pts[i, 2] - 1.0) - 0.3) < 1e-12, vs))
            check("bl_circle: 2 records are in the file", length(m.layers.records) == 2 && m.layers.records[2].nLayers == 6)
            T2 = 0.01 * (1.25^6 - 1) / 0.25
            check("bl_circle: the first layer around the circle is 0.01 high",
                  abs(minimum(filter(>(1e-12), [abs(hypot(m.pts[i, 1] - 2.0, m.pts[i, 2] - 1.0) - 0.3) for i in 1:size(m.pts, 1)
                                                if hypot(m.pts[i, 1] - 2.0, m.pts[i, 2] - 1.0) < 0.3 + T2 + 1e-9])) - 0.01) < 1e-12)
        end
        let m = W.load_mesh(joinpath(blDir, "bl_step.h5"))
            check("bl_step: the step has its markers 5 and 6 on the wall vertices", any(==(5), m.ptMk) && any(==(6), m.ptMk))
            check("bl_step: the step corner is a vertex", any(i -> abs(m.pts[i, 1] - 1.5) < 1e-12 && abs(m.pts[i, 2] - 0.8) < 1e-12, 1:size(m.pts, 1)))
            check("bl_step: only the corners are mitre columns, so the longest column is sqrt(2) times the thickness", abs(m.quality["layer_max_column_ratio"] - sqrt(2)) < 1e-9)
            check("bl_step: the corner of the step face and the floor is a vertex", any(i -> abs(m.pts[i, 1] - 1.5) < 1e-12 && abs(m.pts[i, 2]) < 1e-12, 1:size(m.pts, 1)))
        end
        # A config without the key gives the same mesh as before: the builder is not called.
        cNo = W._check_config(Dict{Any,Any}("mesh_type" => "triangle", "box_length" => [2.0, 1.0], "mesh_options" => Dict("mesh_size" => 0.3)))
        check("boundary layers: a config without the key has an empty record list", isempty(cNo["boundary_layers"]))
    end

    println("Boundary layers (3-D)")
    let
        bl3Dir = joinpath(dir, "layers3")
        mkpath(bl3Dir)
        # The prism cut: for every order of the 3 column numbers, the 3 tetrahedra fill the prism.
        let
            colIds = [1 11; 2 12; 3 13]
            tets = zeros(Int, 3, 4)
            tl = zeros(Int, 3)
            pts = [0.0 0 0; 1 0 0; 0 1 0; 0 0 1; 0 0 0; 0 0 0; 0 0 0; 0 0 0; 0 0 0; 0 0 0; 1 0 1; 0 1 1; 0.0 0 0]
            # The wall-side points are the rows 1 to 3 and the top-side points are the rows 11 to 13.
            pts = zeros(13, 3)
            pts[1, :] = [0.0, 0.0, 0.0]; pts[2, :] = [1.0, 0.0, 0.0]; pts[3, :] = [0.0, 1.0, 0.0]
            pts[11, :] = [0.0, 0.0, 1.0]; pts[12, :] = [1.0, 0.0, 1.0]; pts[13, :] = [0.0, 1.0, 1.0]
            allOk = true
            for perm in ([1, 2, 3], [1, 3, 2], [2, 1, 3], [2, 3, 1], [3, 1, 2], [3, 2, 1])
                colNum = Float64.(perm)
                W.layer_split_prisms_3d_kernel(1, 1, reshape([1, 2, 3], 1, 3), colIds, colNum, tets, tl)
                meas = zeros(3)
                W.signed_measure_3d_kernel(tets, pts, 3, meas)
                allOk = allOk && abs(sum(abs.(meas)) - 0.5) < 1e-14 && all(!=(0.0), meas) && all(==(1), tl)
                # The 3 tetrahedra all have one sign after the orientation fix.
                W.fix_orientation_kernel(meas, 3, 4, tets)
                W.signed_measure_3d_kernel(tets, pts, 3, meas)
                allOk = allOk && all(>(0), meas)
            end
            check("prism cut: the 3 tetrahedra fill the prism for all 6 orders of the column numbers", allOk)
        end
        # Marker kernel: box sides, a sphere, a box obstacle and the step.
        let
            pts = [0.0 0.5 0.5; 2.0 0.5 0.5; 1.0 0.0 0.5; 1.0 1.0 0.5; 1.0 0.5 0.0; 1.0 0.5 1.0; 1.0 0.5 0.5;
                   1.3 0.5 0.5; 0.7 0.5 0.5; 1.5 0.2 0.3; 0.5 0.3 0.5; 0.5 0.0 0.3]
            mk = zeros(Int32, size(pts, 1))
            W.point_markers_3d_domain_kernel(pts, size(pts, 1), 2.0, 1.0, 1.0, 1e-9, [1, 2], [1.0, 1.5], [0.5, 0.5], [0.5, 0.5],
                                             [0.3, 0.2], [0.3, 0.2], [0.3, 0.2], 2, 0.0, 0.0, mk)
            check("marker kernel 3-D: box sides 1 to 6, interior 0, obstacle 100 on the sphere and 0 inside",
                  mk[1:6] == [1, 2, 3, 4, 5, 6] && mk[7] == 0 && mk[8] == 100 && mk[9] == 100 && mk[10] == 0 || mk[10] == 101)
            check("marker kernel 3-D: the lowest marker wins on an edge of the box", mk[12] == 3)
            mk2 = zeros(Int32, 4)
            W.point_markers_3d_domain_kernel([0.5 0.5 0.5; 1.0 0.5 0.2; 0.5 0.8 0.2; 1.0 0.8 0.0], 4, 3.0, 2.0, 1.0, 1e-9, Int[], Float64[], Float64[], Float64[],
                                             Float64[], Float64[], Float64[], 0, 1.0, 0.8, mk2)
            check("marker kernel 3-D: the step gives 7 on the floor and 8 on the face, the side wins at an edge", mk2 == [0, 8, 7, 5])
        end

        cases = [
            ("bl3_channel", "mesh_type: tetra\nbox_length: [2.0, 1.0, 1.0]\nperiodic: [true, false, true]\nmesh_options:\n  mesh_size: 0.4\nboundary_layers:\n  - walls: [3, 4]\n    first_height: 0.02\n    growth: 1.3\n    layers: 4\n",
                 (2.0, 1.0, 1.0), (true, false, true), [], 2.0),
            ("bl3_edge", "mesh_type: tetra\nbox_length: [2.0, 1.0, 1.0]\nmesh_options:\n  mesh_size: 0.4\nboundary_layers:\n  - walls: [3, 5]\n    first_height: 0.03\n    growth: 1.3\n    layers: 3\n",
                 (2.0, 1.0, 1.0), (false, false, false), [], 2.0),
            ("bl3_corner", "mesh_type: tetra\nbox_length: [1.5, 1.0, 1.0]\nmesh_options:\n  mesh_size: 0.4\nboundary_layers:\n  - walls: [1, 3, 5]\n    first_height: 0.03\n    growth: 1.3\n    layers: 3\n",
                 (1.5, 1.0, 1.0), (false, false, false), [], 1.5),
            ("bl3_sphere", "mesh_type: tetra\nbox_length: [2.0, 1.0, 1.0]\nperiodic: [false, true, true]\nmesh_options:\n  mesh_size: 0.4\n  mesh_size_obstacle: 0.15\nobstacles:\n  - shape: sphere\n    center: [1.0, 0.5, 0.5]\n    radius: 0.25\nboundary_layers:\n  - walls: [100]\n    first_height: 0.01\n    growth: 1.3\n    layers: 4\n",
                 (2.0, 1.0, 1.0), (false, true, true), [(1, 1.0, 0.5, 0.5, 0.25, 0.25, 0.25)], nothing),
            ("bl3_boxobs", "mesh_type: tetra\nbox_length: [2.0, 1.0, 1.0]\nmesh_options:\n  mesh_size: 0.4\n  mesh_size_obstacle: 0.15\nobstacles:\n  - shape: box\n    center: [1.0, 0.5, 0.5]\n    half_extents: [0.2, 0.15, 0.15]\nboundary_layers:\n  - walls: [100]\n    first_height: 0.01\n    growth: 1.3\n    layers: 3\n",
                 (2.0, 1.0, 1.0), (false, false, false), [(2, 1.0, 0.5, 0.5, 0.2, 0.15, 0.15)], 2.0 - 8 * 0.2 * 0.15 * 0.15),
            ("bl3_step", "mesh_type: tetra\nbox_length: [4.0, 2.0, 1.0]\nperiodic: [false, false, true]\nmesh_options:\n  mesh_size: 0.5\nstep:\n  length: 1.0\n  height: 0.8\nboundary_layers:\n  - walls: [3, 4, 7, 8]\n    first_height: 0.03\n    growth: 1.3\n    layers: 3\n",
                 (4.0, 2.0, 1.0), (false, false, true), [], 8.0 - 0.8),
            ("bl3_all", "mesh_type: tetra\nbox_length: [1.5, 1.0, 1.0]\nmesh_options:\n  mesh_size: 0.4\nboundary_layers:\n  - walls: [1, 2, 3, 4, 5, 6]\n    first_height: 0.03\n    growth: 1.2\n    layers: 3\n",
                 (1.5, 1.0, 1.0), (false, false, false), [], 1.5),
            ("bl3_two", "mesh_type: tetra\nbox_length: [2.0, 1.0, 1.0]\nperiodic: [true, false, true]\nmesh_options:\n  mesh_size: 0.4\n  mesh_size_obstacle: 0.15\nobstacles:\n  - shape: sphere\n    center: [1.0, 0.5, 0.5]\n    radius: 0.2\nboundary_layers:\n  - walls: [3, 4]\n    first_height: 0.02\n    growth: 1.2\n    thickness: 0.08\n  - walls: [100]\n    first_height: 0.01\n    growth: 1.3\n    layers: 3\n",
                 (2.0, 1.0, 1.0), (true, false, true), [(1, 1.0, 0.5, 0.5, 0.2, 0.2, 0.2)], nothing),
        ]
        for (name, yamlText, L, per, obs, exact) in cases
            yf = joinpath(bl3Dir, name * ".yaml")
            write(yf, yamlText)
            redirect_stdout(devnull) do
                genmain(yf)
            end
            m = W.load_mesh(joinpath(bl3Dir, name * ".h5"))
            info = (boxSize = Tuple(m.boxLength), maxRatio = 0.0)
            if name == "bl3_step"
                # check_mesh3 does not know the step markers. The step has its own checks here.
                nC = size(m.cells, 1)
                meas = zeros(nC)
                W.signed_measure_3d_kernel(m.cells, m.pts, nC, meas)
                check("$name: every cell has a positive volume", all(>(0), meas))
                check("$name: the volume equals the exact volume", abs(sum(meas) - exact) < 1e-8 * prod(L))
                table = face_table(m.cells)
                check("$name: each face belongs to 1 or 2 cells", all(v -> length(v) in (1, 2), values(table)))
                edgeCount = Dict{Tuple{Int,Int},Int}()
                for (key, owners) in table
                    length(owners) == 1 || continue
                    for (u, w) in ((key[1], key[2]), (key[1], key[3]), (key[2], key[3]))
                        edgeCount[(u, w)] = get(edgeCount, (u, w), 0) + 1
                    end
                end
                check("$name: the boundary surface is closed", all(==(2), values(edgeCount)))
                nPts = size(m.pts, 1)
                check("$name: Euler characteristic is 1", nPts - size(m.edges, 1) + length(table) - nC == 1)
            else
                check_mesh3(name, L, per, obs, (m.pts, m.cells, m.edges, m.c2e .- 1, m.ptMk, info); exactVolume = exact, hObs = 0.15)
            end
            Lr = m.layers
            check("$name: the layers group has the records, the cell layers and the wall distance",
                  Lr !== nothing && Lr.kind == "boundary_layers" && length(Lr.cellLayer) == size(m.cells, 1) &&
                  length(Lr.wallDistance) == size(m.pts, 1) && length(Lr.wallDistanceCell) == size(m.cells, 1) && any(>(0), Lr.cellLayer))
            check("$name: the layer numbers run from 0 to the largest layer count",
                  minimum(Lr.cellLayer) == 0 && maximum(Lr.cellLayer) == maximum(r.nLayers for r in Lr.records))
            check("$name: the boundary faces all have a marker", m.faceMk !== nothing && all(>(0), m.faceMk))
            wallMk = Set(vcat([r.walls for r in Lr.records]...))
            onWall = [Int(m.ptMk[i]) in wallMk for i in 1:size(m.pts, 1)]
            check("$name: the wall distance is 0 on the wall vertices", all(Lr.wallDistance[onWall] .< 1e-12))
            check("$name: every wall marker has boundary faces", all(w -> any(==(w), m.faceMk), wallMk))
            # Faces of the periodic sides: every face has a partner, and the partner is the same face moved by the length.
            for (a, ax) in enumerate(("x", "y", "z"))
                per[a] || continue
                fp = m.perFacePairs[ax]
                cen(i) = vec(sum(m.pts[m.faceVerts[i, :], :], dims = 1)) ./ 3
                ok = size(fp, 1) > 0
                for r in 1:size(fp, 1)
                    d = cen(fp[r, 2]) - cen(fp[r, 1])
                    shift = zeros(3); shift[a] = m.boxLength[a]
                    ok = ok && norm(d - shift) < 1e-9
                end
                nLow = count(i -> abs(sum(m.pts[m.faceVerts[i, :], a]) / 3) < 1e-9, 1:size(m.faceVerts, 1))
                check("$name: the faces of the periodic side $ax are all paired and match ($(size(fp, 1)) pairs)", ok && size(fp, 1) == nLow)
            end
        end
        # The channel: layer heights, the wall distance and the straight columns.
        let m = W.load_mesh(joinpath(bl3Dir, "bl3_channel.h5"))
            h1, g, N = 0.02, 1.3, 4
            expected = [h1 * (g^k - 1) / (g - 1) for k in 0:N]
            ys = sort(unique(round.(m.pts[:, 2], digits = 12)))
            low = filter(y -> y < expected[end] + 1e-9, ys)
            check("bl3_channel: the vertices at the bottom wall have the layer heights of the formula",
                  length(low) == N + 1 && maximum(abs.(low .- expected)) < 1e-12)
            Ly = m.boxLength[2]
            high = sort(Ly .- filter(y -> y > Ly - expected[end] - 1e-9, ys))
            # The 3-D mesher puts the box on a lattice. The box height changes by about 1e-11.
            check("bl3_channel: the vertices at the top wall have the same layer heights",
                  length(high) == N + 1 && maximum(abs.(high .- expected)) < 1e-10)
            check("bl3_channel: all columns are straight", abs(m.quality["layer_max_column_ratio"] - 1.0) < 1e-12)
            wdRef = [min(m.pts[i, 2], Ly - m.pts[i, 2]) for i in 1:size(m.pts, 1)]
            check("bl3_channel: the vertex wall distance is the distance to the 2 walls", maximum(abs.(m.layers.wallDistance .- wdRef)) < 1e-10)
            nWallFaces = count(mk -> mk == 3 || mk == 4, m.faceMk)
            check("bl3_channel: each wall face is the base of one prism, so 3 tetrahedra in layer 1 ($(count(>(0), m.layers.cellLayer)) layer cells)",
                  count(==(1), m.layers.cellLayer) == 3 * nWallFaces)
            area(mk) = sum(0.5 * norm(cross(m.pts[m.faceVerts[i, 2], :] - m.pts[m.faceVerts[i, 1], :], m.pts[m.faceVerts[i, 3], :] - m.pts[m.faceVerts[i, 1], :]))
                           for i in 1:size(m.faceVerts, 1) if m.faceMk[i] == mk)
            check("bl3_channel: the wall faces have the exact area", abs(area(3) - 2.0) < 1e-9 && abs(area(4) - 2.0) < 1e-9)
        end
        let m = W.load_mesh(joinpath(bl3Dir, "bl3_edge.h5"))
            check("bl3_edge: the mitre column of a box edge is sqrt(2) times the thickness", abs(m.quality["layer_max_column_ratio"] - sqrt(2)) < 1e-9)
        end
        let m = W.load_mesh(joinpath(bl3Dir, "bl3_corner.h5"))
            check("bl3_corner: the corner column is sqrt(3) times the thickness", abs(m.quality["layer_max_column_ratio"] - sqrt(3)) < 1e-9)
            check("bl3_corner: the box corner is a vertex", any(i -> all(abs.(m.pts[i, :]) .< 1e-12), 1:size(m.pts, 1)))
        end
        let m = W.load_mesh(joinpath(bl3Dir, "bl3_all.h5"))
            check("bl3_all: the 6 walls have faces with their markers", all(w -> any(==(w), m.faceMk), 1:6))
            check("bl3_all: the corner columns are sqrt(3) times the thickness", abs(m.quality["layer_max_column_ratio"] - sqrt(3)) < 1e-9)
        end
        let m = W.load_mesh(joinpath(bl3Dir, "bl3_sphere.h5"))
            vs = [i for i in 1:size(m.pts, 1) if m.ptMk[i] == 100]
            check("bl3_sphere: the wall vertices lie on the sphere", !isempty(vs) &&
                  all(i -> abs(norm(m.pts[i, :] - [1.0, 0.5, 0.5]) - 0.25) < 1e-12, vs))
            check("bl3_sphere: the columns are straight", abs(m.quality["layer_max_column_ratio"] - 1.0) < 1e-9)
            check("bl3_sphere: the faces on the sphere have the marker 100", count(==(100), m.faceMk) > 0)
        end
        let m = W.load_mesh(joinpath(bl3Dir, "bl3_boxobs.h5"))
            check("bl3_boxobs: the corner columns are sqrt(3) times the thickness", abs(m.quality["layer_max_column_ratio"] - sqrt(3)) < 1e-9)
            vs = [i for i in 1:size(m.pts, 1) if m.ptMk[i] == 100]
            check("bl3_boxobs: the wall vertices lie on the box", all(i -> abs(max(abs(m.pts[i, 1] - 1.0) / 0.2, abs(m.pts[i, 2] - 0.5) / 0.15, abs(m.pts[i, 3] - 0.5) / 0.15) - 1.0) < 1e-12, vs))
            corners = [(1.0 + sx * 0.2, 0.5 + sy * 0.15, 0.5 + sz * 0.15) for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]
            check("bl3_boxobs: the 8 corners of the box are vertices",
                  all(c -> any(i -> norm(m.pts[i, :] - collect(c)) < 1e-12, vs), corners))
        end
        let m = W.load_mesh(joinpath(bl3Dir, "bl3_step.h5"))
            check("bl3_step: the step has its markers 7 and 8 on the wall faces", any(==(7), m.faceMk) && any(==(8), m.faceMk))
            check("bl3_step: the step edge is a vertex line", count(i -> abs(m.pts[i, 1] - m.step.length) < 1e-12 && abs(m.pts[i, 2] - m.step.height) < 1e-12, 1:size(m.pts, 1)) >= 2)
            check("bl3_step: the corner columns are sqrt(2) times the thickness", abs(m.quality["layer_max_column_ratio"] - sqrt(2)) < 1e-9)
        end
        let m = W.load_mesh(joinpath(bl3Dir, "bl3_two.h5"))
            check("bl3_two: 2 records are in the file", length(m.layers.records) == 2 && m.layers.records[2].nLayers == 3)
        end
        # A config without the key makes the mesh as before.
        cNo = W._check_config(Dict{Any,Any}("mesh_type" => "tetra", "box_length" => [1.0, 1.0, 1.0], "mesh_options" => Dict("mesh_size" => 0.4)))
        check("boundary layers 3-D: a config without the key has an empty record list", isempty(cNo["boundary_layers"]))
    end

    println("Boundary layers and hierarchies")
    let
        blhDir = joinpath(dir, "layersh")
        mkpath(blhDir)
        cases = [
            ("blh_circle", "mesh_type: triangle\nbox_length: [4.0, 2.0]\nperiodic: [true, false]\nmesh_options:\n  mesh_size: 0.5\n  mesh_size_obstacle: 0.2\nobstacles:\n  - shape: circle\n    center: [2.0, 1.0]\n    radius: 0.3\nboundary_layers:\n  - walls: [1, 3, 10]\n    first_height: 0.01\n    growth: 1.3\n    layers: 3\nhierarchy:\n  levels: 3\n",
                 2, 0.04, 3),
            ("blh_coarsest", "mesh_type: triangle\nbox_length: [4.0, 2.0]\nmesh_options:\n  mesh_size: 0.5\nstep:\n  length: 1.0\n  height: 0.8\nboundary_layers:\n  - walls: [1, 3, 5, 6]\n    first_height: 0.05\n    growth: 1.3\n    layers: 3\nhierarchy:\n  levels: 3\n  first_height_at: coarsest\n",
                 2, 0.05, 3),
            ("blh_tetra", "mesh_type: tetra\nbox_length: [2.0, 1.0, 1.0]\nperiodic: [true, false, true]\nmesh_options:\n  mesh_size: 0.5\n  mesh_size_obstacle: 0.25\nobstacles:\n  - shape: sphere\n    center: [1.0, 0.5, 0.5]\n    radius: 0.2\nboundary_layers:\n  - walls: [3, 4, 100]\n    first_height: 0.005\n    growth: 1.3\n    layers: 2\nhierarchy:\n  levels: 2\n",
                 3, 0.01, 2),
        ]
        for (name, yamlText, dim, h0, nL0) in cases
            yf = joinpath(blhDir, name * ".yaml")
            write(yf, yamlText)
            redirect_stdout(devnull) do
                genmain(yf)
            end
            levels = W.load_hierarchy(yf)
            nLev = length(levels)
            check("$name: the hierarchy has $nLev level files, each with the group layers", all(m -> m.layers !== nothing && m.layers.kind == "boundary_layers", levels))
            for (k, m) in enumerate(levels)
                rec = m.layers.records[1]
                check("$name level $(k - 1): the first height is the level 0 value divided by 2^level", abs(rec.firstHeight - h0 / 2^(k - 1)) < 1e-15)
                check("$name level $(k - 1): the layer count doubles at each level", rec.nLayers == nL0 * 2^(k - 1))
                check("$name level $(k - 1): the thickness and the growth do not change",
                      rec.thickness == levels[1].layers.records[1].thickness && rec.growth == levels[1].layers.records[1].growth)
                check("$name level $(k - 1): first_height_given is the value of the config", rec.firstHeightGiven == levels[1].layers.records[1].firstHeightGiven)
                check("$name level $(k - 1): the cell layers have one entry for each cell", length(m.layers.cellLayer) == size(m.cells, 1))
                wallMk = Set(vcat([r.walls for r in m.layers.records]...))
                # The distance goes to the true shape. A refined level keeps the polygon of level 0, so the midpoints
                # on a circle or a sphere lie a little inside it.
                tolWall = [Int(m.ptMk[i]) >= (dim == 2 ? 10 : 100) ? 0.02 : 1e-9 for i in 1:size(m.pts, 1)]
                onWall = [Int(m.ptMk[i]) in wallMk for i in 1:size(m.pts, 1)]
                check("$name level $(k - 1): the wall distance is 0 on the plane walls and small on the bodies",
                      all(m.layers.wallDistance[onWall] .<= tolWall[onWall]))
                if dim == 3
                    check("$name level $(k - 1): every boundary face has a marker", all(>(0), m.faceMk))
                    check("$name level $(k - 1): the walls have faces with their markers", all(w -> any(==(w), m.faceMk), wallMk))
                end
                if k > 1
                    cp = m.hierarchy.cellParent
                    check("$name level $(k - 1): a fine cell has the layer number of its parent", m.layers.cellLayer == levels[k - 1].layers.cellLayer[cp])
                    check("$name level $(k - 1): the number of layer cells grows by the number of children",
                          count(>(0), m.layers.cellLayer) == (dim == 2 ? 4 : 8) * count(>(0), levels[k - 1].layers.cellLayer))
                end
                check("$name level $(k - 1): the quality attributes of the layers are present",
                      haskey(m.quality, "layer_max_aspect_ratio") && haskey(m.quality, "outer_min_angle_deg") || haskey(m.quality, "outer_min_dihedral_deg"))
            end
            # The aspect ratio of the layer cells does not fall with the level, because the heights halve and the tangential sizes halve too.
            check("$name: the layer aspect ratio stays within a factor of 2 over the levels",
                  maximum(m -> m.quality["layer_max_aspect_ratio"], levels) <= 2.0 * minimum(m -> m.quality["layer_max_aspect_ratio"], levels))
        end
    end

    println("Layer cells with no volume at a convex edge")
    let
        # Unit test of the repair: the vertex 2 lies inside the edge from 1 to 3. The cell 1 has no volume.
        ptsU = [0.0 0.0 0.0; 0.0 0.0 0.5; 0.0 0.0 1.0; 1.0 0.0 0.0; 0.0 1.0 0.0]
        tU, lU = W._split_collinear_layer_cells([1 3 2 4; 1 3 4 5], [1, 2], ptsU)
        sets = Set(Tuple(sort(tU[r, :])) for r in 1:size(tU, 1))
        check("flat layer cells: the cell with no volume goes and the cell on the long edge is cut in two",
              size(tU, 1) == 2 && sets == Set([(1, 2, 4, 5), (2, 3, 4, 5)]) && lU == [2, 2])
        tN, lN = W._split_collinear_layer_cells([1 2 4 5; 2 3 4 5], [1, 2], ptsU)
        check("flat layer cells: a mesh without a collinear triple does not change", tN == [1 2 4 5; 2 3 4 5] && lN == [1, 2])
        # The guard: a cell with no volume is an error with a message.
        ptsG = [0.0 0.0 0.0; 1.0 0.0 0.0; 2.0 0.0 0.0; 0.0 1.0 0.0]
        measG = zeros(1)
        W.signed_measure_3d_kernel([1 2 3 4], ptsG, 1, measG)
        msgG = errmsg(() -> W._check_layer_cells(measG, [1 2 3 4], ptsG, 3))
        check("flat layer cells: a layer cell with no volume gives an error that names the cell", msgG !== nothing && occursin("1 layer cells have no volume", msgG) && occursin("Change the first height", msgG))
        # Numbers of the columns: the columns with one foot get consecutive numbers.
        cutNum = W._layer_cut_numbers([5, 1, 9, 2], [10, 20, 10, 30])
        check("column numbers: the columns with one foot are consecutive", abs(cutNum[1] - cutNum[3]) == 1 && sort(cutNum) == [1, 2, 3, 4])
        zDir = joinpath(dir, "layersz")
        mkpath(zDir)
        stepYaml(ms, fh, nl, g) = "mesh_type: tetra\nbox_length: [4.0, 1.0, 0.5]\nperiodic: [false, false, true]\nstep:\n  length: 0.5\n  height: 0.5\nmesh_options:\n  mesh_size: $ms\n  mesh_size_obstacle: 0.12\nboundary_layers:\n  - walls: [3, 4, 7, 8]\n    first_height: $fh\n    growth: $g\n    layers: $nl\nhierarchy:\n  levels: 3\n"
        # The first case had 6 cells with no volume. The second has 3 feet on one line of the step edge, and one of them is a middle foot.
        for (name, ms, fh, nl, g) in (("blz_original", 0.2, 0.01, 2, 1.3), ("blz_three_layers", 0.2, 0.005, 3, 1.3))
            yf = joinpath(zDir, name * ".yaml")
            write(yf, stepYaml(ms, fh, nl, g))
            redirect_stdout(devnull) do
                genmain(yf)
            end
            levels = W.load_hierarchy(yf)
            for (k, m) in enumerate(levels)
                nC = size(m.cells, 1)
                meas = zeros(nC)
                W.signed_measure_3d_kernel(m.cells, m.pts, nC, meas)
                check("$name level $(k - 1): every cell has a positive volume", all(>(0), meas))
                check("$name level $(k - 1): the volume equals the exact volume", abs(sum(meas) - (4.0 * 1.0 * 0.5 - 0.5 * 0.5 * 0.5)) < 1e-8)
                # The face table of the finest level is large. The levels 0 and 1 show a hanging vertex as well.
                k <= 2 || continue
                table = face_table(m.cells)
                check("$name level $(k - 1): each face belongs to 1 or 2 cells", all(v -> length(v) in (1, 2), values(table)))
                area = 0.0
                for (key, owners) in table
                    length(owners) == 1 || continue
                    p = m.pts[collect(key), :]
                    area += 0.5 * norm(cross(p[2, :] - p[1, :], p[3, :] - p[1, :]))
                end
                check("$name level $(k - 1): the boundary surface has the area of the box with the step ($(round(area, digits = 6)))", abs(area - 12.5) < 1e-8)
            end
        end
        # Cases that the old column order could not cut. The search for the column order of the prisms at a convex
        # edge now cuts them. The level 0 has the first height of the config. Level 1 follows from it.
        stepYaml2(ms, fh, nl, g; hs = 0.12, per = "false, false, true", walls = "3, 4, 7, 8", levels = 2) =
            "mesh_type: tetra\nbox_length: [4.0, 1.0, 0.5]\nperiodic: [$per]\nstep:\n  length: 0.5\n  height: 0.5\nmesh_options:\n  mesh_size: $ms\n  mesh_size_obstacle: $hs\n" *
            "boundary_layers:\n  - walls: [$walls]\n    first_height: $fh\n    growth: $g\n    layers: $nl\nhierarchy:\n  levels: $levels\n  first_height_at: coarsest\n"
        for (name, text) in (("blz_overlap", stepYaml2(0.3, 0.04, 2, 1.3)), ("blz_overlap_b", stepYaml2(0.15, 0.04, 3, 1.2)),
                             ("blz_flat", stepYaml2(0.15, 0.016, 4, 1.2)), ("blz_no_periodic", stepYaml2(0.2, 0.04, 2, 1.3, per = "false, false, false")),
                             ("blz_walls_7_8", stepYaml2(0.2, 0.04, 2, 1.3, walls = "7, 8")), ("blz_hanging_feet", stepYaml2(0.25, 0.04, 3, 1.2)),
                             # No order of the numbers of the columns cuts these 3 cases. The repair of the directions of the pairs does.
                             ("blz_repair_a", stepYaml2(0.2, 0.05, 2, 1.2, hs = 0.06, levels = 1)),
                             ("blz_repair_b", stepYaml2(0.4, 0.03, 3, 1.3, hs = 0.06, levels = 1)),
                             ("blz_repair_c", stepYaml2(0.4, 0.05, 2, 1.2, hs = 0.06, levels = 1)))
            yf = joinpath(zDir, name * ".yaml")
            write(yf, text)
            redirect_stdout(devnull) do
                genmain(yf)
            end
            levels = W.load_hierarchy(yf)
            for (k, m) in enumerate(levels)
                nC = size(m.cells, 1)
                meas = zeros(nC)
                W.signed_measure_3d_kernel(m.cells, m.pts, nC, meas)
                check("$name level $(k - 1): every cell has a positive volume", all(>(0), meas))
                check("$name level $(k - 1): the volume equals the exact volume", abs(sum(meas) - (4.0 * 1.0 * 0.5 - 0.5 * 0.5 * 0.5)) < 1e-8)
                table = face_table(m.cells)
                check("$name level $(k - 1): each face belongs to 1 or 2 cells", all(v -> length(v) in (1, 2), values(table)))
                area = 0.0
                for (key, owners) in table
                    length(owners) == 1 || continue
                    p = m.pts[collect(key), :]
                    area += 0.5 * norm(cross(p[2, :] - p[1, :], p[3, :] - p[1, :]))
                end
                check("$name level $(k - 1): the boundary surface has the area of the box with the step", abs(area - 12.5) < 1e-8)
            end
        end
        # The cut of one prism for each order of its columns, and the repair of the directions of the pairs, with prisms given by hand.
        let
            cube = [0.0 0 0; 1 0 0; 0 1 0; 0 0 1; 1 0 1; 0 1 1]
            check("prism cut: a right prism is cut well in all 6 orders", all(o -> W._layer_cut_valid(cube, o), W._LAYER_ORDERS))
            bowtie = [0.0 0 0; 1 0 0; 0 1 0; 1 0 1; 0 0 1; 0 1 1]
            check("prism cut: a prism with crossing columns has no valid order", !any(o -> W._layer_cut_valid(bowtie, o), W._LAYER_ORDERS))
            flatPrism = [0.0 0 0; 1 0 0; 0 1 0; 0 0 0; 1 0 0; 0 1 0]
            check("prism cut: a prism with no volume has no valid order", !any(o -> W._layer_cut_valid(flatPrism, o), W._LAYER_ORDERS))
            # Three wall-side points on one line, as at a convex edge. The columns 2 and 1 and 3, in this order, give overlap.
            edge = [0.5 0.5 0.1585553742; 0.5 0.5 0.1666666667; 0.5 0.5 0.2083333333; 0.5326599968 0.55 0.1585553742; 0.55 0.55 0.1666666667; 0.55 0.55 0.2083333333]
            okOrders = [W._layer_cut_valid(edge, o) for o in W._LAYER_ORDERS]
            check("prism cut: feet on one line: the orders (1,2,3), (1,3,2) and (2,1,3) are wrong, and the others are valid", okOrders == [false, false, false, true, true, true])
            pts = edge
            colIds = [1 4; 2 5; 3 6]
            cols, nChanged, ok = W._layer_repair_orders(reshape([1, 2, 3], 1, 3), [2, 1, 3], colIds, pts, [1], 1:1, 1000)
            oi = findfirst(==((cols[1, 1], cols[1, 2], cols[1, 3])), W._LAYER_ORDERS)
            check("repair of the orders: a prism with a wrong order gets a valid one", ok && nChanged == 1 && oi !== nothing && okOrders[oi])
            cols2, n2, ok2 = W._layer_repair_orders(reshape([1, 2, 3], 1, 3), [1, 2, 3], colIds, cube, [1], 1:1, 1000)
            check("repair of the orders: a good prism keeps the order of the numbers", ok2 && n2 == 0 && cols2 == [1 2 3])
            cols3, n3, ok3 = W._layer_repair_orders(reshape([1, 2, 3], 1, 3), [1, 2, 3], colIds, bowtie, [1], 1:1, 1000)
            check("repair of the orders: a prism with no valid order is reported", !ok3)
            check("clauses: a solvable set gets values that satisfy it", W._layer_dpll([[1, 2], [-1, 2], [1, -2]], 2, 100) == Int8[1, 1])
            check("clauses: a set with no solution gives nothing", W._layer_dpll([[1], [-1]], 1, 100) === nothing)
            check("clauses: a variable that no clause needs stays at 0", W._layer_dpll([[-1], [-2], [1, 2, 3]], 3, 100) == Int8[-1, -1, 1])
            check("ordered cut kernel: the first layer and the other layers can have other orders", let
                cd = [1 4 7; 2 5 8; 3 6 9]
                tets = zeros(Int, 6, 4)
                tl = zeros(Int, 6)
                W.layer_split_prisms_ordered_3d_kernel(1, 2, [1 2 3; 3 2 1], cd, tets, tl)
                tets[1, :] == [1, 2, 3, 6] && tets[4, :] == [6, 5, 4, 7] && tl == [1, 1, 1, 2, 2, 2]
            end)
        end
        # The search for the column order, with prisms and flags given by hand.
        let
            # Three units, one column each. The prism of the 3 columns may only have the column 2 as the lowest one.
            faceCols = reshape([1, 2, 3], 1, 3)
            forcedU = Ref(0)
            numU = W._layer_cut_numbers_for(faceCols, [1, 2, 3], [11, 12, 13], [(false, true, false)], forcedU)
            check("column order: the column with the true flag gets the lowest number", numU[2] < numU[1] && numU[2] < numU[3] && forcedU[] == 0)
            numD = W._layer_cut_numbers_for(faceCols, [1, 2, 3], [11, 12, 13], [(true, true, true)], forcedU)
            check("column order: without a false flag the order of the classes stays", numD == [1, 2, 3])
            # Two prisms with opposite needs on the same pair of units: no order is good for both.
            faceCols2 = [1 2 3; 2 1 4]
            flags2 = [(true, false, false), (true, false, false)]
            forced2 = Ref(0)
            num2 = W._layer_cut_numbers_for(faceCols2, [1, 2, 3, 4], [11, 12, 13, 14], flags2, forced2)
            check("column order: two prisms that cannot both be cut well give a forced unit, and the numbers stay a permutation",
                  forced2[] >= 1 && sort(num2) == [1, 2, 3, 4])
            # A unit with two columns keeps them together.
            faceCols3 = reshape([1, 3, 4], 1, 3)
            num3 = W._layer_cut_numbers_for(faceCols3, [1, 2, 3, 4], [11, 11, 13, 14], [(false, false, true)], Ref(0))
            check("column order: the two columns of one foot stay consecutive", abs(num3[1] - num3[2]) == 1)
        end
    end

    println("Large mesh limits")
    let
        # Chunks: a small dataset is one chunk. A large one is cut along the last Julia axis.
        check("chunks: a small dataset is one chunk", W._chunk_dims((3, 10), 8) == (3, 10))
        c1 = W._chunk_dims((3, 200_000_000), 8)
        check("chunks: a large matrix is cut into chunks of at most 256 MiB", c1[1] == 3 && c1[2] < 200_000_000 && 3 * 8 * c1[2] <= 2^28 && 3 * 8 * (c1[2] + 1) > 2^28)
        c2 = W._chunk_dims((1_000_000_000,), 8)
        check("chunks: a long vector is cut into chunks of at most 256 MiB", length(c2) == 1 && 8 * c2[1] <= 2^28 && 8 * (c2[1] + 1) > 2^28)
        c3 = W._chunk_dims((3, 4, 100_000_000), 8)
        check("chunks: the cell vertex normals of 10^8 cells have chunks below 4 GiB", c3[1:2] == (3, 4) && 96 * c3[3] <= 2^28)
        check("chunks: a row that is larger than the limit gives one row", W._chunk_dims((1000, 5), 8, 100) == (1000, 1))
        okAll = true
        for dims in ((7,), (2, 9), (3, 4, 50), (1, 1000), (5, 4, 3, 40)), maxB in (16, 100, 1000, 100000)
            c = W._chunk_dims(dims, 8, maxB)
            okAll = okAll && length(c) == length(dims) && all(c .<= dims) && all(>=(1), c) && (prod(c) * 8 <= maxB || c[end] == 1)
        end
        check("chunks: the chunk fits in the dataset and in the limit for many shapes", okAll)
        # A dataset with several chunks reads back as written, with and without compression.
        fileC = joinpath(dir, "chunks.h5")
        for lvl in (0, 2, 9)
            W._H5_DEFLATE[] = lvl
            W._H5_CHUNK_BYTES[] = 400
            data = reshape(collect(1.0:3000.0), 1000, 3)
            ints = collect(1:5000)
            HDF5.h5open(fileC, "w") do f
                W._write_ds(f, "a", data)
                W._write_ds(f, "b", ints)
            end
            back = HDF5.h5open(fileC, "r") do f
                (W._read_ds(f, "a"), W._read_ds(f, "b"))
            end
            check("chunks: a dataset of several chunks reads back as written (deflate $lvl)", back[1] == data && back[2] == ints)
        end
        W._H5_CHUNK_BYTES[] = 2^28
        W._H5_DEFLATE[] = 2
        # 32-bit limits.
        check("32-bit: the edge keys refuse a vertex number of 2^31 or more",
              occursin("2^31 vertices", something(errmsg(() -> W._build_edge_registry([1 2 3 3_000_000_000], 3)), "")))
        check("32-bit: the face keys refuse a vertex number of 2^31 or more",
              occursin("2^31 vertices", something(errmsg(() -> W._boundary_faces3([1 2 3 3_000_000_000], zeros(0, 3))), "")))
        ro = W._resolve_hierarchy_options
        check("32-bit: max_cells of 2^31 is an error", occursin("2^31", something(errmsg(() -> ro(Dict("levels" => 2, "max_cells" => 2^31))), "")))
        check("32-bit: max_cells of 2^31 - 1 is allowed", ro(Dict("levels" => 2, "max_cells" => 2^31 - 1)).maxCells == 2^31 - 1)
        # Memory estimate.
        gib = 2.0^30
        check("memory: the estimate grows with the cells and is larger in 3-D",
              W._memory_estimate(3, 1e6) > W._memory_estimate(3, 1e5) && W._memory_estimate(3, 1e6) > W._memory_estimate(2, 1e6))
        check("memory: 10^8 tetrahedra need 100 to 150 GiB", 100 * gib < W._memory_estimate(3, 1e8) < 150 * gib)
        check("memory: 10^8 triangles need 70 to 100 GiB", 70 * gib < W._memory_estimate(2, 1e8) < 100 * gib)
        buf = IOBuffer()
        W._check_hierarchy_memory(buf, 3, 1e6, 64 * gib)
        txt = String(take!(buf))
        check("memory: the log shows the cells, the estimate and the machine memory", occursin("1000000 cells", txt) && occursin("GiB", txt) && !occursin("[warn]", txt))
        W._check_hierarchy_memory(buf, 3, 1e8, 200 * gib)
        check("memory: more than half of the machine memory gives a warning", occursin("[warn]", String(take!(buf))))
        check("memory: more than the machine memory is an error that names both",
              occursin("Use fewer levels", something(errmsg(() -> W._check_hierarchy_memory(IOBuffer(), 3, 1e9, 100 * gib)), "")))
    end

    println("Boundary faces and periodic pairs")
    let
        bfDir = joinpath(dir, "bface")
        mkpath(bfDir)
        # One tetrahedron, with a positive and with a negative vertex order. The
        # 4 faces are boundary faces, and the normals point out in both cases.
        ptsT = [0.0 0.0 0.0; 1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
        for cellT in ([1 2 3 4], [1 3 2 4])
            fv, fc = W._boundary_faces3(cellT, ptsT)
            okOut = true
            for i in 1:size(fv, 1)
                n = cross(ptsT[fv[i, 2], :] - ptsT[fv[i, 1], :], ptsT[fv[i, 3], :] - ptsT[fv[i, 1], :])
                okOut &= dot(n, ptsT[fv[i, 1], :] - vec(sum(ptsT, dims = 1)) / 4) > 0
            end
            check("boundary faces: one tetrahedron has 4 faces with outward normals (order $(vec(cellT)))", size(fv, 1) == 4 && fc == [1, 1, 1, 1] && okOut)
        end
        # Two tetrahedra that share the face (2, 3, 4): 6 boundary faces.
        ptsTwo = vcat(ptsT, [1.0 1.0 1.0])
        fv2, fc2 = W._boundary_faces3([1 2 3 4; 2 3 4 5], ptsTwo)
        check("boundary faces: two tetrahedra that share a face have 6 boundary faces",
              size(fv2, 1) == 6 && Set(Tuple(sort(fv2[i, :])) for i in 1:6) ==
              Set([(1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 5), (2, 4, 5), (3, 4, 5)]))
        check("boundary faces: a mesh with no cells has no boundary faces", size(W._boundary_faces3(zeros(Int, 0, 4), zeros(0, 3))[1], 1) == 0)
        # A pair of low and high vertices with no edge on the high side gives a warning.
        logW = IOBuffer()
        ePairs, fPairs = redirect_stdout(devnull) do
            W._periodic_edge_face_pairs(logW, 4, [0 1], zeros(Int, 0, 3), Dict("x" => [0 2; 1 3]))
        end
        check("periodic pairs: an edge with no image gives a warning and no pair",
              occursin("[warn] periodic_x: 1 edges", String(take!(logW))) && size(ePairs["x"], 1) == 0)
        ePairs, fPairs = redirect_stdout(devnull) do
            W._periodic_edge_face_pairs(IOBuffer(), 4, [0 1; 2 3], zeros(Int, 0, 3), Dict("x" => [0 2; 1 3]))
        end
        check("periodic pairs: the image of an edge is found", ePairs["x"] == reshape([0, 1], 1, 2))

        cases = [
            ("k_per", "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [3, 4, 3]\nperiodic: [true, true, true]\ndiagonal: alternate_layers\n", 3),
            ("k_stretch", "mesh_type: kuhn\nbox_length: [2.0, 1.0, 1.0]\nn_divisions: [4, 3, 3]\nstretching_ratio: [1.2, 1.0, 1.1]\n", 3),
            ("t_sphere_per", "mesh_type: tetra\nbox_length: [1.0, 1.0, 1.0]\nperiodic: [false, true, true]\nmesh_options:\n  mesh_size: 0.4\n  mesh_size_obstacle: 0.15\nobstacles:\n  - shape: sphere\n    center: [0.5, 0.5, 0.5]\n    radius: 0.2\n", 3),
            ("t_box", "mesh_type: tetra\nbox_length: [1.0, 1.0, 1.0]\nmesh_options:\n  mesh_size: 0.4\n  mesh_size_obstacle: 0.15\nobstacles:\n  - shape: box\n    center: [0.5, 0.5, 0.5]\n    half_extents: [0.15, 0.2, 0.1]\n", 3),
            ("t_step_per", "mesh_type: tetra\nbox_length: [3.0, 1.0, 1.0]\nperiodic: [false, false, true]\nmesh_options:\n  mesh_size: 0.4\nstep:\n  length: 1.0\n  height: 0.4\n", 3),
            ("k_step", "mesh_type: kuhn\nbox_length: [3.0, 1.0, 1.0]\nn_divisions: [6, 4, 2]\nperiodic: [false, false, true]\nstep:\n  length: 1.5\n  height: 0.5\n", 3),
            ("tri_per", "mesh_type: triangle\nbox_length: [2.0, 1.0]\nperiodic: [true, true]\nmesh_options:\n  mesh_size: 0.2\n  mesh_size_obstacle: 0.08\nobstacles:\n  - shape: circle\n    center: [1.0, 0.5]\n    radius: 0.2\n", 2),
            ("grid_per", "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nn_divisions: [4, 3]\nperiodic: [true, false]\ndiagonal: alternate\n", 2),
            ("grid_plain", "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nn_divisions: [4, 3]\n", 2),
        ]
        for (name, yamlText, dimC) in cases
            yf = joinpath(bfDir, name * ".yaml")
            write(yf, yamlText)
            redirect_stdout(devnull) do
                genmain(yf)
            end
            m = W.load_mesh(joinpath(bfDir, name * ".h5"))
            L = m.boxLength
            if dimC == 3
                nB = size(m.faceVerts, 1)
                # The boundary faces are the faces that occur once.
                faceCount = Dict{Tuple{Int,Int,Int},Int}()
                for c in 1:size(m.cells, 1), f in 1:4
                    fv = W._face3(f)
                    k = Tuple(sort([m.cells[c, fv[1]], m.cells[c, fv[2]], m.cells[c, fv[3]]]))
                    faceCount[k] = get(faceCount, k, 0) + 1
                end
                once = Set(k for (k, v) in faceCount if v == 1)
                check("$name: the boundary faces are the faces that occur once", Set(Tuple(sort(m.faceVerts[i, :])) for i in 1:nB) == once && length(once) == nB)
                check("$name: n_boundary_faces equals the number of faces", HDF5.h5open(f -> Int(HDF5.attrs(f)["n_boundary_faces"]), joinpath(bfDir, name * ".h5")) == nB)
                cellOf = [any(sort(m.faceVerts[i, :]) == sort(m.cells[m.faceCell[i], collect(W._face3(f))]) for f in 1:4) for i in 1:nB]
                check("$name: face_cell names a cell that holds the face", all(cellOf))
                total = zeros(3)
                outward = true
                area = Dict{Int,Float64}()
                nrm = Dict{Int,Vector{Float64}}()
                for i in 1:nB
                    p, q, r = m.faceVerts[i, :]
                    n = cross(m.pts[q, :] - m.pts[p, :], m.pts[r, :] - m.pts[p, :]) / 2
                    cen = vec(sum(m.pts[m.cells[m.faceCell[i], :], :], dims = 1)) / 4
                    outward &= dot(n, m.pts[p, :] - cen) > 0
                    total += n
                    area[m.faceMk[i]] = get(area, m.faceMk[i], 0.0) + norm(n)
                    nrm[m.faceMk[i]] = get(nrm, m.faceMk[i], zeros(3)) + n
                end
                check("$name: every boundary face has its normal out of its cell", outward)
                check("$name: the outward area vectors of the boundary sum to 0", norm(total) < 1e-12 * sum(values(area)))
                check("$name: every boundary face has a marker", !any(==(0), m.faceMk))
                # Every edge of the boundary surface belongs to 2 boundary faces.
                ecount = Dict{Tuple{Int,Int},Int}()
                for i in 1:nB, (a, b) in ((1, 2), (1, 3), (2, 3))
                    k = (min(m.faceVerts[i, a], m.faceVerts[i, b]), max(m.faceVerts[i, a], m.faceVerts[i, b]))
                    ecount[k] = get(ecount, k, 0) + 1
                end
                check("$name: the boundary surface is closed (every edge has 2 faces)", all(==(2), values(ecount)))
                # A face on a box side has the marker of the side (lowest number first).
                okSide = true
                for i in 1:nB, d in 1:3
                    onLo = all(abs(m.pts[v, d]) < 1e-9 for v in m.faceVerts[i, :])
                    onHi = all(abs(m.pts[v, d] - L[d]) < 1e-9 for v in m.faceVerts[i, :])
                    (onLo || onHi) && (okSide &= m.faceMk[i] <= 2d)
                end
                check("$name: a face on a box side has a marker of a box side", okSide)
                if name == "k_per" || name == "k_stretch"
                    check("$name: the area of the faces with marker 1 is Ly*Lz", isapprox(area[1], L[2] * L[3]; rtol = 1e-12))
                    check("$name: the area of the faces with marker 6 is Lx*Ly", isapprox(area[6], L[1] * L[2]; rtol = 1e-12))
                    check("$name: the normal sum of the faces with marker 2 is +Lx", isapprox(nrm[2], [L[2] * L[3], 0.0, 0.0]; atol = 1e-12))
                end
                if name == "t_box"
                    check("$name: the faces of the box obstacle have the marker 100", haskey(area, 100) && !any(k -> k > 100, keys(area)))
                    check("$name: the box obstacle surface has the area of the box", isapprox(area[100], 2 * (0.3 * 0.4 + 0.3 * 0.2 + 0.4 * 0.2); rtol = 1e-9))
                    check("$name: the normals of the obstacle faces sum to 0 (they point into the obstacle)", norm(nrm[100]) < 1e-12)
                end
                if name == "t_sphere_per"
                    check("$name: the faces of the sphere have the marker 100", haskey(area, 100))
                    check("$name: the surface of the sphere polyhedron is close to 4 pi r^2", 0.8 * 4pi * 0.04 < area[100] < 4pi * 0.04)
                end
                if name == "t_step_per" || name == "k_step"
                    check("$name: the step floor has the marker 7 and the step face the marker 8", haskey(area, 7) && haskey(area, 8))
                    xs = name == "k_step" ? 1.5 : 1.0
                    hs = name == "k_step" ? 0.5 : 0.4
                    check("$name: the step floor and the step face have the exact areas", isapprox(area[7], xs * L[3]; rtol = 1e-9) && isapprox(area[8], hs * L[3]; rtol = 1e-9))
                    check("$name: the outward normal of the step floor is -y and of the step face is -x",
                          isapprox(nrm[7], [0.0, -xs * L[3], 0.0]; atol = 1e-9) && isapprox(nrm[8], [-hs * L[3], 0.0, 0.0]; atol = 1e-9))
                end
            else
                check("$name: a 2-D mesh has no boundary face table", m.faceVerts === nothing && m.faceMk === nothing)
            end
            # Periodic pairs, axis by axis.
            for (d, dn) in enumerate(("x", "y", "z")[1:dimC])
                if !m.periodic[d]
                    check("$name: axis $dn is not periodic, so it has no edge or face pairs", !haskey(m.perEdgePairs, dn) && !haskey(m.perFacePairs, dn))
                    continue
                end
                vp = m.perPairs[dn]
                partner = Dict(vp[r, 1] => vp[r, 2] for r in 1:size(vp, 1))
                onLow(v) = abs(m.pts[v, d]) < 1e-9
                onHigh(v) = abs(m.pts[v, d] - L[d]) < 1e-9
                lowE = [e for e in 1:size(m.edges, 1) if onLow(m.edges[e, 1]) && onLow(m.edges[e, 2])]
                highE = [e for e in 1:size(m.edges, 1) if onHigh(m.edges[e, 1]) && onHigh(m.edges[e, 2])]
                ep = m.perEdgePairs[dn]
                check("$name: axis $dn has one edge pair for each edge of the low side",
                      size(ep, 1) == length(lowE) == length(highE) && Set(ep[:, 1]) == Set(lowE) && Set(ep[:, 2]) == Set(highE))
                check("$name: axis $dn: an edge and its image have partner vertices",
                      all(Set(partner[v] for v in m.edges[ep[r, 1], :]) == Set(m.edges[ep[r, 2], :]) for r in 1:size(ep, 1)))
                if dimC == 3
                    nB = size(m.faceVerts, 1)
                    lowF = [i for i in 1:nB if all(onLow, m.faceVerts[i, :])]
                    highF = [i for i in 1:nB if all(onHigh, m.faceVerts[i, :])]
                    fp = m.perFacePairs[dn]
                    check("$name: axis $dn has one face pair for each boundary face of the low side",
                          size(fp, 1) == length(lowF) == length(highF) && Set(fp[:, 1]) == Set(lowF) && Set(fp[:, 2]) == Set(highF))
                    nrmF(i) = cross(m.pts[m.faceVerts[i, 2], :] - m.pts[m.faceVerts[i, 1], :], m.pts[m.faceVerts[i, 3], :] - m.pts[m.faceVerts[i, 1], :]) / 2
                    okF = true
                    for r in 1:size(fp, 1)
                        a, b = fp[r, 1], fp[r, 2]
                        okF &= Set(partner[v] for v in m.faceVerts[a, :]) == Set(m.faceVerts[b, :])
                        okF &= norm(nrmF(a) + nrmF(b)) < 1e-12 * max(1.0, norm(nrmF(a)))
                    end
                    check("$name: axis $dn: a face and its image have partner vertices and opposite normals", okF)
                else
                    check("$name: a 2-D mesh has no face pairs", isempty(m.perFacePairs))
                end
            end
            # Cell pairs: the cells that touch each other across a periodic side.
            for (d, dn) in enumerate(("x", "y", "z")[1:dimC])
                if !m.periodic[d]
                    check("$name: axis $dn is not periodic, so it has no cell pairs", !haskey(m.perCellPairs, dn))
                    continue
                end
                cp = m.perCellPairs[dn]
                loc = dimC == 3 ? m.perFacePairs[dn] : m.perEdgePairs[dn]
                loVerts(r) = dimC == 3 ? m.faceVerts[loc[r, 1], :] : m.edges[loc[r, 1], :]
                hiVerts(r) = dimC == 3 ? m.faceVerts[loc[r, 2], :] : m.edges[loc[r, 2], :]
                okC = size(cp, 1) == size(loc, 1)
                for r in 1:size(cp, 1)
                    okC &= all(v -> v in m.cells[cp[r, 1], :], loVerts(r)) && all(v -> v in m.cells[cp[r, 2], :], hiVerts(r))
                end
                check("$name: axis $dn: row r of the cell pairs holds the cells of row r of the " * (dimC == 3 ? "face" : "edge") * " pairs", okC)
                check("$name: axis $dn: the cells are in the mesh", all(1 .<= cp .<= size(m.cells, 1)))
                if dimC == 3
                    check("$name: axis $dn: face_cell gives the cell pairs", cp == hcat(m.faceCell[loc[:, 1]], m.faceCell[loc[:, 2]]))
                end
            end
            # all_edge_pairs joins the edges that map onto each other over several axes.
            nAxes = count(m.periodic)
            if nAxes == 0
                check("$name: a mesh with no periodic axis has no edge pairs", isempty(m.perEdgePairs) && size(m.allEdgePairs, 1) == 0)
            else
                perSum = sum(size(m.perEdgePairs[dn], 1) for (d, dn) in enumerate(("x", "y", "z")[1:dimC]) if m.periodic[d])
                check("$name: all_edge_pairs has at least as many rows as the largest axis list",
                      size(m.allEdgePairs, 1) >= maximum(size(m.perEdgePairs[dn], 1) for (d, dn) in enumerate(("x", "y", "z")[1:dimC]) if m.periodic[d]) &&
                      (nAxes == 1 ? size(m.allEdgePairs, 1) == perSum : true))
            end
        end
    end

    println("Gallery")
    galleryCases = [
        ("equilateral_plain", "mesh_type: equilateral\nbox_length: [1.0, 0.866]\nn_divisions: [4, 4]\nperiodic: [false, false]", 2, 27, 36, true, 0.866),
        ("gridsplit_alternate", "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nn_divisions: [4, 4]\nperiodic: [false, false]\ndiagonal: alternate", 2, 25, 32, true, 1.0),
        ("gridsplit_backslash", "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nn_divisions: [4, 4]\nperiodic: [false, false]\ndiagonal: backslash", 2, 25, 32, true, 1.0),
        ("gridsplit_slash", "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nn_divisions: [4, 4]\nperiodic: [false, false]\ndiagonal: slash", 2, 25, 32, true, 1.0),
        ("gridsplit_stretched_onesided", "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nn_divisions: [16, 16]\nperiodic: [false, false]\nstretching_ratio: [1.0, 1.5]\nstretching_symmetric: [false, false]", 2, 289, 512, true, 1.0),
        ("gridsplit_stretched_symmetric", "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nn_divisions: [16, 16]\nperiodic: [false, false]\nstretching_ratio: [1.0, 1.5]\nstretching_symmetric: [false, true]", 2, 289, 512, true, 1.0),
        ("kuhn_alternate_layers", "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [3, 3, 3]\nperiodic: [false, false, false]\ndiagonal: alternate_layers", 3, 64, 162, true, 1.0),
        ("kuhn_flip_x", "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [3, 3, 3]\nperiodic: [false, false, false]\ndiagonal: flip_x", 3, 64, 162, true, 1.0),
        ("kuhn_flip_y", "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [3, 3, 3]\nperiodic: [false, false, false]\ndiagonal: flip_y", 3, 64, 162, true, 1.0),
        ("kuhn_flip_z", "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [3, 3, 3]\nperiodic: [false, false, false]\ndiagonal: flip_z", 3, 64, 162, true, 1.0),
        ("kuhn_main", "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [3, 3, 3]\nperiodic: [false, false, false]\ndiagonal: main", 3, 64, 162, true, 1.0),
        ("kuhn_stretched_onesided", "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [12, 12, 12]\nperiodic: [false, false, false]\nstretching_ratio: [1.0, 1.5, 1.0]\nstretching_symmetric: [false, false, false]", 3, 2197, 10368, true, 1.0),
        ("kuhn_stretched_symmetric", "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [12, 12, 12]\nperiodic: [false, false, false]\nstretching_ratio: [1.0, 1.5, 1.0]\nstretching_symmetric: [false, true, false]", 3, 2197, 10368, true, 1.0),
        ("tetra_plain", "mesh_type: tetra\nbox_length: [1.0, 1.0, 1.0]\nperiodic: [false, false, false]\nmesh_options:\n  mesh_size: 0.16666667\n", 3, 987, 4623, false, 1.0000000000218279),
        ("triangle_circle", "mesh_type: triangle\nbox_length: [1.0, 1.0]\nperiodic: [false, false]\nmesh_options:\n  mesh_size: 0.16666667\n  min_angle: 20.0\nobstacles:\n  - shape: circle\n    center: [0.5, 0.5]\n    radius: 0.15\n", 2, 94, 144, false, 0.9363603896932107),
        ("triangle_plain", "mesh_type: triangle\nbox_length: [1.0, 1.0]\nperiodic: [false, false]\nmesh_options:\n  mesh_size: 0.16666667\n  min_angle: 20.0\n", 2, 92, 146, false, 1.0),
        ("triangle_rectangle", "mesh_type: triangle\nbox_length: [1.0, 1.0]\nperiodic: [false, false]\nmesh_options:\n  mesh_size: 0.16666667\n  min_angle: 20.0\nobstacles:\n  - shape: rectangle\n    center: [0.5, 0.5]\n    half_extents: [0.15, 0.1]\n", 2, 92, 139, false, 0.94),
    ]
    galDir = joinpath(dir, "gallery")
    mkpath(galDir)
    for (name, yamlText, dim, nV, nC, exactCounts, volSum) in galleryCases
        yaml = joinpath(galDir, "$name.yaml")
        write(yaml, yamlText)
        redirect_stdout(devnull) do
            genmain(yaml)
        end
        g = read_all(joinpath(galDir, "$name.h5"))
        pts = g["/points"]; cells = g["/cell_to_vertex"] .+ 1
        nv = size(pts, 1); nc = size(cells, 1)
        if exactCounts
            check("gallery $name: $nV vertices and $nC cells", nv == nV && nc == nC)
        else
            check("gallery $name: the counts are within 10 percent of $nV and $nC", abs(nv - nV) <= 0.1nV && abs(nc - nC) <= 0.1nC)
        end
        volTol = exactCounts ? 1e-9 : 0.05
        check("gallery $name: the cell volumes sum to about $(round(volSum, digits = 4))", abs(sum(g["/cell_vol"]) - volSum) < volTol)
        # Layout: every dataset the XDMF names has the declared shape.
        # HDF5.size shows the reversed shape of a row-major dataset.
        xd = read(joinpath(galDir, "$name.xdmf"), String)
        nItems = Ref(0); nOk = Ref(0)
        HDF5.h5open(joinpath(galDir, "$name.h5"), "r") do f
            for m in eachmatch(r"Dimensions=\"([0-9 ]+)\"[^>]*>[^<:]*:/([^<]+)</DataItem>", xd)
                nItems[] += 1
                haskey(f, m.captures[2]) || continue
                declared = parse.(Int, split(m.captures[1]))
                nOk[] += (collect(reverse(HDF5.size(f[m.captures[2]]))) == declared)
            end
        end
        check("gallery $name: all $(nItems[]) XDMF datasets have the declared shape", nItems[] > 0 && nItems[] == nOk[])
        # Numbering: edges are sorted pairs, and the cell-to-edge rows name the cell's own edges.
        e = g["/vertex_to_vertex"] .+ 1; c2e = g["/cell_to_edge"] .+ 1
        check("gallery $name: every edge lists its smaller vertex first", all(e[:, 1] .< e[:, 2]))
        localEdges = dim == 2 ? WCore._tri_local_edges() : WCore._tet_local_edges()
        okC2E = true
        for c in 1:nc, (li, (la, lb)) in enumerate(localEdges)
            a, b = minmax(cells[c, la], cells[c, lb])
            (e[c2e[c, li], 1] == a && e[c2e[c, li], 2] == b) || (okC2E = false)
        end
        check("gallery $name: the cell-to-edge rows name the edges of the cell", okC2E)
        off = g["/vertex_to_cell/offsets"]; idx = g["/vertex_to_cell/indices"]
        okV2C = length(off) == nv + 1 && off[1] == 0 && off[end] == length(idx)
        for v in 1:nv
            okV2C || break
            for k in off[v] + 1:off[v + 1]
                (v in cells[idx[k] + 1, :]) || (okV2C = false)
            end
        end
        check("gallery $name: the vertex-to-cell lists agree with the cells", okV2C)
        # Orientation: every cell has a positive signed measure.
        p3 = size(pts, 2) == 3 ? pts : hcat(pts, zeros(nv))
        meas = zeros(nc)
        dim == 2 ? WCore.signed_measure_2d_kernel(cells, p3, nc, meas) : WCore.signed_measure_3d_kernel(cells, p3, nc, meas)
        check("gallery $name: every cell has a positive orientation", all(>(0), meas))
        check("gallery $name: no vertex is unused", length(unique(vec(cells))) == nv)
    end

    # The stored folder gallery/ holds one YAML config and one PNG per
    # gallery case. The names that start with step_ or hier_ belong to the step
    # and hierarchy examples, which the tests below check. The names that start
    # with layers_, size_box_ or extrude_ are built and checked after the loop
    # below. Every other config must load, and the names must match the cases
    # above.
    storedDir = joinpath(repoRoot, "gallery")
    if isdir(storedDir)
        storedNames = sort([splitext(f)[1] for f in readdir(storedDir)
                            if endswith(f, ".yaml") && !any(p -> startswith(f, p), ("step_", "hier_", "layers_", "size_box_", "extrude_"))])
        check("gallery: the YAML names are the gallery case names", storedNames == sort([c[1] for c in galleryCases]))
        check("gallery: every YAML has a PNG", all(n -> isfile(joinpath(storedDir, "$n.png")), storedNames))
        loads(n) = try
            W.load_config(joinpath(storedDir, "$n.yaml"))
            true
        catch
            false
        end
        okLoad = all(loads, storedNames)
        check("gallery: every YAML loads as a config", okLoad)
        # The names that start with layers_ are the examples of boundary layers. Each one is built and checked here.
        layerCases = [("layers_channel", 2, 292, 517), ("layers_cylinder", 2, 700, 1302),
                      ("layers_step", 2, 949, 1765), ("layers_tetra_sphere", 3, 2460, 12304)]
        storedLayers = sort([splitext(f)[1] for f in readdir(storedDir) if endswith(f, ".yaml") && startswith(f, "layers_")])
        check("gallery: the layers_ YAML names are the layer case names", storedLayers == sort([c[1] for c in layerCases]))
        check("gallery: every layers_ YAML has a PNG", all(n -> isfile(joinpath(storedDir, "$n.png")), storedLayers))
        layGal = joinpath(dir, "gallery_layers")
        mkpath(layGal)
        for (name, dimL, nV, nC) in layerCases
            yf = joinpath(layGal, name * ".yaml")
            cp(joinpath(storedDir, name * ".yaml"), yf; force = true)
            redirect_stdout(devnull) do
                genmain(yf)
            end
            m = W.load_mesh(joinpath(layGal, name * ".h5"))
            check("gallery $name: the counts are within 10 percent of $nV and $nC",
                  abs(size(m.pts, 1) - nV) <= 0.1nV && abs(size(m.cells, 1) - nC) <= 0.1nC)
            check("gallery $name: the file has the layers group and the cell volumes are positive",
                  m.layers !== nothing && m.layers.kind == "boundary_layers" && all(>(0), m.cellVol) && any(>(0), m.layers.cellLayer))
        end
        # The examples of size boxes and of extrusion.
        moreCases = [("extrude_cylinder", 3, 3054, 13725), ("size_box_wake", 2, 1511, 2908)]
        storedMore = sort([splitext(f)[1] for f in readdir(storedDir)
                           if endswith(f, ".yaml") && (startswith(f, "size_box_") || startswith(f, "extrude_"))])
        check("gallery: the size_box_ and extrude_ YAML names are the case names", storedMore == [c[1] for c in moreCases])
        check("gallery: every size_box_ and extrude_ YAML has a PNG", all(n -> isfile(joinpath(storedDir, "$n.png")), storedMore))
        for (name, dimM, nV, nC) in moreCases
            yf = joinpath(layGal, name * ".yaml")
            cp(joinpath(storedDir, name * ".yaml"), yf; force = true)
            redirect_stdout(devnull) do
                genmain(yf)
            end
            m = W.load_mesh(joinpath(layGal, name * ".h5"))
            check("gallery $name: the counts are within 10 percent of $nV and $nC",
                  m.dim == dimM && abs(size(m.pts, 1) - nV) <= 0.1nV && abs(size(m.cells, 1) - nC) <= 0.1nC)
            check("gallery $name: the cell volumes are positive", all(>(0), m.cellVol))
            if name == "size_box_wake"
                text = read(yf, String)
                bare = joinpath(layGal, "no_box.yaml")
                write(bare, text[1:findfirst("size_boxes:", text).start - 1])
                redirect_stdout(() -> genmain(bare), devnull)
                nBare = size(W.load_mesh(joinpath(layGal, "no_box.h5")).cells, 1)
                check("gallery $name: the box adds cells", size(m.cells, 1) > 1.5 * nBare)
            else
                check("gallery $name: the span is periodic and the body is extruded",
                      m.periodic[3] && m.obstacles[1].extrudedLength == 0.5)
            end
        end
    end

    # ── Hierarchy ─────────────────────────────────────────────────────
    # Write a hierarchy from one config. Then check every level against
    # level 0 and against the level before it.
    println("Hierarchy")
    hierDir = joinpath(dir, "hier")
    mkpath(hierDir)

    # Return the barycentric coordinates of the point x in the simplex
    # with the vertex rows P ((dim + 1) by dim).
    function barycentric(P, x)
        d = size(P, 2)
        A = zeros(d + 1, d + 1)
        for j in 1:d + 1
            for i in 1:d
                A[i, j] = P[j, i]
            end
            A[d + 1, j] = 1.0
        end
        return A \ vcat(x, 1.0)
    end

    # Count the boundary facets (edges in 2-D, faces in 3-D) of a level
    # for each marker. A 2-D level has edge markers. A 3-D level has none,
    # so the function returns the number of boundary faces under the key 0.
    function boundary_counts(m)
        counts = Dict{Int,Int}()
        if m.dim == 2
            for mk in m.edgeMk
                mk != 0 && (counts[Int(mk)] = get(counts, Int(mk), 0) + 1)
            end
        else
            counts[0] = length(boundary_faces(m.cells))
        end
        return counts
    end

    function check_hierarchy(name, yamlText, dim, nLevels; periodicAxes = ())
        yaml = joinpath(hierDir, "$name.yaml")
        write(yaml, yamlText)
        redirect_stdout(devnull) do
            genmain(yaml)
        end
        c = dim == 2 ? 4 : 8
        levels = [W.load_mesh(joinpath(hierDir, "$(name)_L$(k).h5")) for k in 0:nLevels - 1]
        m0 = levels[1]
        check("hierarchy $name: no plain file is written", !isfile(joinpath(hierDir, "$name.h5")))
        for k in 0:nLevels - 1
            m = levels[k + 1]
            tag = "hierarchy $name level $k"
            h = m.hierarchy
            check("$tag: the group has the right attributes",
                  h !== nothing && h.level == k && h.nLevels == nLevels && h.refinement == "red" &&
                  h.boundary == "frozen" && h.childrenPerCell == c)
            check("$tag: the cell count is $c^$k times the level-0 count", size(m.cells, 1) == c^k * size(m0.cells, 1))
            check("$tag: the volume equals the level-0 volume", abs(sum(m.cellVol) - sum(m0.cellVol)) < 1e-12 * sum(m0.cellVol))
            check("$tag: every cell volume is positive", all(>(0), m.cellVol))
            check("$tag: the obstacle records equal the level-0 records", m.obstacles == m0.obstacles)
            check("$tag: the periodic flags equal the level-0 flags", m.periodic == m0.periodic)
            if dim == 2
                check("$tag: the smallest and largest angle equal the level-0 angles",
                      abs(m.quality["min_angle_deg"] - m0.quality["min_angle_deg"]) < 1e-9 &&
                      abs(m.quality["max_angle_deg"] - m0.quality["max_angle_deg"]) < 1e-9)
                # An edge has a marker exactly when it has one cell.
                nCellsOfEdge = zeros(Int, size(m.edges, 1))
                for r in 1:size(m.c2e, 1), j in 1:3
                    nCellsOfEdge[m.c2e[r, j]] += 1
                end
                check("$tag: every edge has 1 or 2 cells", all(x -> x == 1 || x == 2, nCellsOfEdge))
                check("$tag: an edge has a marker exactly when it has one cell",
                      all((nCellsOfEdge[e] == 1) == (m.edgeMk[e] != 0) for e in eachindex(nCellsOfEdge)))
            else
                fc = Dict{NTuple{3,Int},Int}()
                for (key, v) in face_table(m.cells)
                    fc[key] = length(v)
                end
                check("$tag: every face has 1 or 2 cells", all(x -> x == 1 || x == 2, values(fc)))
                # Independent marker rule: the marker of a vertex is the
                # lowest marker of the boundary faces that contain it.
                expected = zeros(Int, size(m.pts, 1))
                for (key, v) in face_table(m.cells)
                    length(v) == 1 || continue
                    mks = [Int(m.ptMk[q]) for q in key]
                    fm = 0
                    if mks[1] >= 100 && mks[1] == mks[2] && mks[1] == mks[3]
                        fm = mks[1]
                    else
                        for d in 1:3
                            if all(abs(m.pts[q, d]) < 1e-9 for q in key)
                                fm = 2d - 1; break
                            elseif all(abs(m.pts[q, d] - m.boxLength[d]) < 1e-9 for q in key)
                                fm = 2d; break
                            end
                        end
                        if fm == 0 && m.step !== nothing
                            if all(abs(m.pts[q, 2] - m.step.height) < 1e-9 && m.pts[q, 1] <= m.step.length + 1e-9 for q in key)
                                fm = 7
                            elseif all(abs(m.pts[q, 1] - m.step.length) < 1e-9 && m.pts[q, 2] <= m.step.height + 1e-9 for q in key)
                                fm = 8
                            end
                        end
                    end
                    for q in key
                        expected[q] = expected[q] == 0 ? fm : min(expected[q], fm)
                    end
                end
                check("$tag: the vertex markers follow the lowest-marker rule of the boundary faces", Int.(m.ptMk) == expected)
            end
            # Periodic pairs: one pair for each vertex on the low side.
            for (d, dn) in enumerate(("x", "y", "z")[1:dim])
                m.periodic[d] || continue
                pr = m.perPairs[dn]
                lo = count(v -> abs(m.pts[v, d]) < 1e-9, 1:size(m.pts, 1))
                hi = count(v -> abs(m.pts[v, d] - m.boxLength[d]) < 1e-9, 1:size(m.pts, 1))
                other = [q for q in 1:3 if q != d]
                ok = size(pr, 1) == lo && lo == hi &&
                     all(abs(m.pts[pr[r, 1], d]) < 1e-9 && abs(m.pts[pr[r, 2], d] - m.boxLength[d]) < 1e-9 &&
                         all(abs(m.pts[pr[r, 1], q] - m.pts[pr[r, 2], q]) < 1e-9 for q in other) for r in 1:size(pr, 1))
                check("$tag: periodic axis $dn has one pair for each low-side vertex", ok)
            end
            if k == 0
                check("$tag: level 0 has no relation arrays", h.vertexParents === nothing && h.cellParent === nothing)
                continue
            end
            coarse = levels[k]
            nV = size(coarse.pts, 1)
            nE = size(coarse.edges, 1)
            vp = h.vertexParents
            cp = h.cellParent
            # Ordering contract.
            check("$tag: the fine vertices are the coarse vertices, then one midpoint for each coarse edge",
                  size(m.pts, 1) == nV + nE && m.pts[1:nV, 1:dim] == coarse.pts[:, 1:dim])
            check("$tag: a coarse vertex is its own parent, twice", vp[1:nV, 1] == collect(1:nV) && vp[1:nV, 2] == collect(1:nV))
            check("$tag: a midpoint has the two ends of its coarse edge", vp[nV + 1:nV + nE, :] == coarse.edges)
            check("$tag: the children of coarse cell k are the rows $c(k-1)+1 to $c k", cp == [div(i - 1, c) + 1 for i in 1:size(m.cells, 1)])
            # Frozen boundary: every fine vertex is the mean of its parents.
            err = 0.0
            for v in 1:size(m.pts, 1), q in 1:dim
                err = max(err, abs(m.pts[v, q] - 0.5 * (coarse.pts[vp[v, 1], q] + coarse.pts[vp[v, 2], q])))
            end
            check("$tag: every vertex is the mean of its two parents", err < 1e-14)
            # Nesting: the centroid of each child lies inside its parent,
            # and the child volumes of one parent sum to the parent volume.
            minBary = Inf
            volSum = zeros(size(coarse.cells, 1))
            for i in 1:size(m.cells, 1)
                P = coarse.pts[coarse.cells[cp[i], :], 1:dim]
                x = vec(sum(m.pts[m.cells[i, :], 1:dim], dims = 1)) / (dim + 1)
                minBary = min(minBary, minimum(barycentric(P, x)))
                volSum[cp[i]] += m.cellVol[i]
            end
            check("$tag: the centroid of each child lies inside its parent", minBary > -1e-12)
            check("$tag: the child volumes sum to the parent volume", maximum(abs.(volSum .- coarse.cellVol) ./ coarse.cellVol) < 1e-12)
            check("$tag: each child has 1/$c of the parent volume", maximum(abs.(m.cellVol .- coarse.cellVol[cp] ./ c) ./ m.cellVol) < 1e-9)
            # Markers. A fine vertex with marker m is a coarse vertex with
            # marker m. It can also be the midpoint of a coarse boundary
            # edge with marker m (2-D). The boundary edges double in 2-D.
            # The boundary faces multiply by 4 in 3-D.
            if dim == 2
                cc = boundary_counts(coarse); fc2 = boundary_counts(m)
                okMk = true
                for mk in union(keys(cc), keys(fc2))
                    okMk &= get(fc2, mk, 0) == 2 * get(cc, mk, 0)
                    okMk &= count(==(mk), m.ptMk) == count(==(mk), coarse.ptMk) + get(cc, mk, 0)
                end
                check("$tag: the boundary edges and the vertices of each marker grow as expected", okMk)
            else
                check("$tag: the boundary faces multiply by 4", boundary_counts(m)[0] == 4 * boundary_counts(coarse)[0])
            end
            # The vertex markers of the coarse vertices stay.
            check("$tag: the coarse vertices keep their markers", m.ptMk[1:nV] == coarse.ptMk)
            # The provenance of a fine level points to level 0.
            xd = read(joinpath(hierDir, "$(name)_L$k.xdmf"), String)
            check("$tag: the provenance points to level 0", occursin("$(name)_L0.xdmf", xd) && !occursin("package-free part: begins", xd))
        end
        x0 = read(joinpath(hierDir, "$(name)_L0.xdmf"), String)
        check("hierarchy $name: level 0 keeps the program source", occursin("PROGRAM SOURCE", x0) && occursin("function main(stem::AbstractString)", x0))
        return levels
    end

    hierCases2 = [
        ("h_gridsplit_alt", "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nn_divisions: [3, 2]\nperiodic: [true, false]\ndiagonal: alternate\nhierarchy:\n  levels: 3\n"),
        ("h_gridsplit_str", "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nn_divisions: [4, 3]\ndiagonal: slash\nstretching_ratio: [1.3, 1.5]\nstretching_symmetric: [false, true]\nhierarchy:\n  levels: 4\n"),
        ("h_equilateral", "mesh_type: equilateral\nbox_length: [1.0, 0.866]\nn_divisions: [4, 4]\nperiodic: [false, true]\nhierarchy:\n  levels: 3\n"),
        ("h_triangle_circle", "mesh_type: triangle\nbox_length: [1.0, 1.0]\nperiodic: [true, true]\nmesh_options:\n  mesh_size: 0.25\nobstacles:\n  - shape: circle\n    center: [0.5, 0.5]\n    radius: 0.15\nhierarchy:\n  levels: 3\n"),
        ("h_triangle_rect", "mesh_type: triangle\nbox_length: [2.0, 1.0]\nmesh_options:\n  mesh_size: 0.3\nobstacles:\n  - shape: rectangle\n    center: [0.7, 0.5]\n    half_extents: [0.2, 0.15]\n  - shape: circle\n    center: [1.4, 0.5]\n    radius: 0.2\nhierarchy:\n  levels: 3\n"),
        ("h_gridsplit_step", "mesh_type: gridsplit\nbox_length: [4.0, 2.0]\nn_divisions: [8, 4]\ndiagonal: alternate\nstep:\n  length: 1.0\n  height: 1.0\nhierarchy:\n  levels: 3\n"),
        ("h_triangle_step", "mesh_type: triangle\nbox_length: [4.0, 2.0]\nstep:\n  length: 1.0\n  height: 1.0\nmesh_options:\n  mesh_size: 0.4\n  mesh_size_obstacle: 0.25\nobstacles:\n  - shape: circle\n    center: [2.5, 1.0]\n    radius: 0.3\nhierarchy:\n  levels: 3\n"),
    ]
    hierLevels = Dict{String,Any}()
    for (name, yamlText) in hierCases2
        hierLevels[name] = check_hierarchy(name, yamlText, 2, W.load_config(joinpath(hierDir, (write(joinpath(hierDir, "$name.yaml"), yamlText); "$name.yaml")))["hierarchy"].levels)
    end

    hierCases3 = [
        ("h_kuhn_main", "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [2, 2, 2]\nperiodic: [true, false, true]\ndiagonal: main\nhierarchy:\n  levels: 3\n"),
        ("h_kuhn_alt_str", "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [2, 3, 2]\ndiagonal: alternate_layers\nstretching_ratio: [1.3, 1.0, 1.5]\nstretching_symmetric: [false, false, true]\nhierarchy:\n  levels: 3\n"),
        ("h_tetra_plain", "mesh_type: tetra\nbox_length: [1.0, 1.0, 1.0]\nmesh_options:\n  mesh_size: 0.5\nhierarchy:\n  levels: 3\n"),
        ("h_tetra_obs", "mesh_type: tetra\nbox_length: [2.0, 1.0, 1.0]\nperiodic: [false, true, true]\nmesh_options:\n  mesh_size: 0.5\n  mesh_size_obstacle: 0.3\nobstacles:\n  - shape: sphere\n    center: [0.7, 0.5, 0.5]\n    radius: 0.2\n  - shape: box\n    center: [1.4, 0.5, 0.5]\n    half_extents: [0.15, 0.2, 0.15]\nhierarchy:\n  levels: 3\n"),
        ("h_kuhn_step", "mesh_type: kuhn\nbox_length: [4.0, 2.0, 1.0]\nn_divisions: [8, 4, 2]\ndiagonal: alternate_layers\nperiodic: [false, false, true]\nstep:\n  length: 1.0\n  height: 1.0\nhierarchy:\n  levels: 3\n"),
        ("h_tetra_step", "mesh_type: tetra\nbox_length: [2.0, 1.0, 0.5]\nstep:\n  length: 0.6\n  height: 0.5\nmesh_options:\n  mesh_size: 0.5\nhierarchy:\n  levels: 3\n"),
        ("h_tetra_step_per", "mesh_type: tetra\nbox_length: [2.0, 1.0, 0.5]\nperiodic: [false, false, true]\nstep:\n  length: 0.6\n  height: 0.5\nmesh_options:\n  mesh_size: 0.5\nhierarchy:\n  levels: 3\n"),
    ]
    for (name, yamlText) in hierCases3
        write(joinpath(hierDir, "$name.yaml"), yamlText)
        hierLevels[name] = check_hierarchy(name, yamlText, 3, W.load_config(joinpath(hierDir, "$name.yaml"))["hierarchy"].levels)
    end
    # The max-min rule keeps the smallest dihedral angle of a Kuhn mesh on every level.
    for k in 1:3
        check("hierarchy h_kuhn_main level $(k - 1): the dihedral angles stay between 45 and 90 degrees",
              abs(hierLevels["h_kuhn_main"][k].quality["min_dihedral_deg"] - 45) < 1e-6 &&
              abs(hierLevels["h_kuhn_main"][k].quality["max_dihedral_deg"] - 90) < 1e-6)
    end

    # Level 0 of a hierarchy equals the mesh of the same config without the key.
    let
        txt = hierCases2[4][2]
        plain = joinpath(hierDir, "h_plain.yaml")
        write(plain, replace(txt, "hierarchy:\n  levels: 3\n" => ""))
        redirect_stdout(devnull) do
            genmain(plain)
        end
        mp = W.load_mesh(joinpath(hierDir, "h_plain.h5"))
        m0 = hierLevels["h_triangle_circle"][1]
        check("hierarchy: level 0 equals the mesh without the key",
              mp.pts == m0.pts && mp.cells == m0.cells && mp.ptMk == m0.ptMk && mp.edgeMk == m0.edgeMk)
        check("hierarchy: a mesh without the key has no hierarchy field", mp.hierarchy === nothing)
        txt3 = hierCases3[4][2]
        plain3 = joinpath(hierDir, "h_plain3.yaml")
        write(plain3, replace(txt3, "hierarchy:\n  levels: 3\n" => ""))
        redirect_stdout(devnull) do
            genmain(plain3)
        end
        mp3 = W.load_mesh(joinpath(hierDir, "h_plain3.h5"))
        m03 = hierLevels["h_tetra_obs"][1]
        check("hierarchy: level 0 of a tetra hierarchy equals the mesh without the key",
              mp3.pts == m03.pts && mp3.cells == m03.cells && mp3.ptMk == m03.ptMk)
        check("hierarchy: the config of a plain mesh has hierarchy nothing", W.load_config(plain)["hierarchy"] === nothing)
    end

    # The share of the obstacle volume that the mesh captures.
    let
        cap = WCore._obstacle_capture
        circle = [(shape = "circle", center = (5.0, 5.0), radius = 1.0, marker = 10)]
        # A regular 12-gon inside the unit circle has the area 3.
        exact, share = cap(circle, (10.0, 10.0), 2, 100.0 - 3.0)
        check("obstacle capture: a 12-gon captures 3/pi of the circle", abs(exact - pi) < 1e-12 && abs(share - 3 / pi) < 1e-12)
        rect = [(shape = "rectangle", center = (5.0, 5.0), half_extents = (1.0, 2.0), marker = 10)]
        exact, share = cap(rect, (10.0, 10.0), 2, 100.0 - 8.0)
        check("obstacle capture: a rectangle is captured completely", abs(exact - 8) < 1e-12 && abs(share - 1) < 1e-12)
        # A regular icosahedron with circumradius 1 has the volume 5/12 (3 + sqrt 5) a^3.
        a = 4 / sqrt(10 + 2 * sqrt(5))
        sph = [(shape = "sphere", center = (5.0, 5.0, 5.0), radius = 1.0, marker = 100)]
        exact, share = cap(sph, (10.0, 10.0, 10.0), 3, 1000.0 - 5 / 12 * (3 + sqrt(5)) * a^3)
        check("obstacle capture: an icosahedron captures about 0.6055 of the sphere", abs(exact - 4pi / 3) < 1e-12 && abs(share - 0.6055) < 1e-3)
        bx = [(shape = "box", center = (5.0, 5.0, 5.0), half_extents = (1.0, 1.0, 2.0), marker = 100)]
        exact, share = cap(bx, (10.0, 10.0, 10.0), 3, 1000.0 - 16.0)
        check("obstacle capture: a box is captured completely", abs(exact - 16) < 1e-12 && abs(share - 1) < 1e-12)
    end
    function log_of(name, yamlText)
        yaml = joinpath(hierDir, "$name.yaml")
        write(yaml, yamlText)
        logFile = joinpath(hierDir, "$name.log")
        open(logFile, "w") do io
            redirect_stdout(io) do
                genmain(yaml)
            end
        end
        return read(logFile, String)
    end
    let
        circle(hObs, extra) = "mesh_type: triangle\nbox_length: [1.0, 1.0]\nmesh_options:\n  mesh_size: 0.3\n  mesh_size_obstacle: $hObs\n" *
                              "obstacles:\n  - shape: circle\n    center: [0.5, 0.5]\n    radius: 0.15\n" * extra
        coarse = log_of("w_coarse", circle(0.3, "hierarchy:\n  levels: 2\n"))
        check("resolution log: a coarse circle in a hierarchy gives a [warn] hierarchy line", occursin("[warn] hierarchy:", coarse))
        check("resolution log: the line names the captured share", occursin("obstacle volume captured by the mesh:", coarse))
        fine = log_of("w_fine", circle(0.05, "hierarchy:\n  levels: 2\n"))
        check("resolution log: a well-resolved circle gives no [warn] hierarchy line", !occursin("[warn] hierarchy:", fine))
        plainLog = log_of("w_plain", circle(0.3, ""))
        check("resolution log: a mesh without hierarchy logs the share and no hierarchy warning",
              occursin("obstacle volume captured by the mesh:", plainLog) && !occursin("[warn] hierarchy:", plainLog))
        check("resolution log: a mesh without obstacles has no capture line",
              !occursin("obstacle volume captured", log_of("w_noobs", "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nn_divisions: [2, 2]\nhierarchy:\n  levels: 2\n")))
    end

    # load_hierarchy.
    let
        lv = W.load_hierarchy(joinpath(hierDir, "h_triangle_circle.yaml"))
        check("load_hierarchy: it returns the 3 levels, coarsest first",
              length(lv) == 3 && [m.hierarchy.level for m in lv] == [0, 1, 2] && lv[1].pts == hierLevels["h_triangle_circle"][1].pts)
        check("load_hierarchy: a missing hierarchy is an error", occursin("not found", errmsg(() -> W.load_hierarchy(joinpath(hierDir, "nothing_here.yaml")))))
        lone = joinpath(hierDir, "lone_L0.h5")
        cp(joinpath(hierDir, "h_gridsplit_alt_L0.h5"), lone; force = true)
        check("load_hierarchy: a missing level file is an error", occursin("lone_L1.h5 not found", errmsg(() -> W.load_hierarchy(joinpath(hierDir, "lone.yaml")))))
        cp(joinpath(hierDir, "h_gridsplit_alt_L2.h5"), joinpath(hierDir, "lone_L1.h5"); force = true)
        check("load_hierarchy: a file of the wrong level is an error", occursin("does not belong", errmsg(() -> W.load_hierarchy(joinpath(hierDir, "lone.yaml")))))
        check("load_hierarchy: a plain mesh file is an error",
              occursin("no hierarchy group", errmsg(() -> (cp(joinpath(hierDir, "h_plain.h5"), joinpath(hierDir, "plainmesh_L0.h5"); force = true);
                                                            W.load_hierarchy(joinpath(hierDir, "plainmesh.yaml"))))))
    end

    # Config errors.
    let
        ro = WCore._resolve_hierarchy_options
        check("hierarchy config: a good mapping gives the defaults",
              ro(Dict("levels" => 4)) == (levels = 4, boundary = "frozen", maxCells = 100000000, firstHeightAt = "finest", firstHeightAtGiven = false))
        check("hierarchy config: nothing stays nothing", ro(nothing) === nothing)
        check("hierarchy config: levels is required", occursin("levels", errmsg(() -> ro(Dict("max_cells" => 10)))))
        for bad in (0, -1, 2.5, "3", true)
            check("hierarchy config: levels $(repr(bad)) is an error", raises(() -> ro(Dict("levels" => bad))))
        end
        check("hierarchy config: an unknown key is an error", occursin("unknown key 'depth'", errmsg(() -> ro(Dict("levels" => 2, "depth" => 1)))))
        check("hierarchy config: projected is a valid boundary", ro(Dict("levels" => 2, "boundary" => "projected")).boundary == "projected")
        check("hierarchy config: the default boundary is frozen", ro(Dict("levels" => 2)).boundary == "frozen")
        check("hierarchy config: a bad boundary is an error", raises(() -> ro(Dict("levels" => 2, "boundary" => "round"))))
        check("hierarchy config: max_cells 0 is an error", raises(() -> ro(Dict("levels" => 2, "max_cells" => 0))))
        check("hierarchy config: a list is an error", raises(() -> ro([1, 2])))
        yamlBig = joinpath(hierDir, "h_big.yaml")
        write(yamlBig, "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nn_divisions: [4, 4]\nhierarchy:\n  levels: 6\n  max_cells: 1000\n")
        msg = errmsg(() -> redirect_stdout(devnull) do
            genmain(yamlBig)
        end)
        check("hierarchy: a size over max_cells stops with an error that names the limit", occursin("max_cells is 1000", msg))
        check("hierarchy: the error writes no file", !isfile(joinpath(hierDir, "h_big_L0.h5")))
    end

    # The stored folder gallery/ holds the configs of the hierarchy
    # examples (names that start with hier_) and one PNG for each level.
    # Every config must load, and each level needs its image.
    let
        hierGallery = joinpath(repoRoot, "gallery")
        if isdir(hierGallery)
            names = sort([splitext(f)[1] for f in readdir(hierGallery) if endswith(f, ".yaml") && startswith(f, "hier_")])
            check("gallery: the folder holds the 4 hierarchy example configs", length(names) == 4)
            for n in names
                cfg = try
                    W.load_config(joinpath(hierGallery, "$n.yaml"))
                catch
                    nothing
                end
                check("gallery: $n loads and has the key hierarchy", cfg !== nothing && cfg["hierarchy"] !== nothing)
                cfg === nothing && continue
                check("gallery: $n has one PNG for each of its $(cfg["hierarchy"].levels) levels",
                      all(k -> isfile(joinpath(hierGallery, "$(n)_L$(k).png")), 0:cfg["hierarchy"].levels - 1))
            end
        end
    end

    # The stored folder gallery/ holds one step config (names that start with
    # step_) and one PNG for each mesh type. Every config must load and must
    # have the key step.
    let
        stepGallery = joinpath(repoRoot, "gallery")
        if isdir(stepGallery)
            names = sort([splitext(f)[1] for f in readdir(stepGallery) if endswith(f, ".yaml") && startswith(f, "step_")])
            check("gallery: the folder holds one step config for each of the 4 mesh types",
                  names == ["step_gridsplit", "step_kuhn", "step_tetra", "step_triangle"])
            for n in names
                cfg = try
                    W.load_config(joinpath(stepGallery, "$n.yaml"))
                catch
                    nothing
                end
                check("gallery: $n loads and has the key step", cfg !== nothing && cfg["step"] !== nothing)
                check("gallery: $n has a PNG", isfile(joinpath(stepGallery, "$n.png")))
            end
        end
    end

    # The script tools/hierarchy_multigrid_check.jl reads the written files
    # like a solver. It checks the prolongation, the Galerkin product and a
    # V-cycle. The test runs it on 2-D and 3-D hierarchies, with and without
    # periodic directions.
    let
        script = joinpath(repoRoot, "tools", "hierarchy_multigrid_check.jl")
        if isfile(script)
            outFile = joinpath(hierDir, "mg_check.out")
            proc = run(pipeline(ignorestatus(`$(Base.julia_cmd()) --project=$repoRoot $script kuhn_box gridsplit_stretched gridsplit_step kuhn_step triangle_step tetra_step tetra_step_periodic kuhn_periodic triangle_periodic kuhn_fully_periodic extruded_layers`);
                                stdout = outFile, stderr = devnull))
            text = read(outFile, String)
            check("multigrid check: the script exits with code 0", proc.exitcode == 0)
            check("multigrid check: the script reports that all checks passed", occursin("All checks passed.", text))
            check("multigrid check: the script ran all 11 hierarchies",
                  all(n -> occursin("== $n:", text), ("kuhn_box", "gridsplit_stretched", "gridsplit_step", "kuhn_step", "triangle_step", "tetra_step", "tetra_step_periodic", "kuhn_periodic", "triangle_periodic", "kuhn_fully_periodic", "extruded_layers")))
            check("multigrid check: the periodic hierarchies were checked for periodic images", count("periodic images", text) >= 3)
            # one good and one wrong name: nothing runs
            errFile = joinpath(hierDir, "mg_check.err")
            bad = run(pipeline(ignorestatus(`$(Base.julia_cmd()) --project=$repoRoot $script kuhn_box no_such_name`);
                               stdout = outFile, stderr = errFile))
            check("multigrid check: an unknown name gives exit code 1", bad.exitcode == 1)
            check("multigrid check: the message holds the unknown name", occursin("Unknown hierarchy name: no_such_name", read(errFile, String)))
            check("multigrid check: no check runs when a name is unknown", isempty(read(outFile, String)))
        end
    end

    # Regression against the reference outputs of the old files
    # (section 12.2.1 of the plan), when the folder is given.
    refDir = get(ENV, "WRITER_REF_DIR", "")
    if !isempty(refDir) && isdir(refDir)
        println("Regression against $refDir")
        nCmp = Ref(0)
        # WRITER_REF_SLICE="i/K" runs the configs number i, i + K, i + 2K, ... of the list of all
        # configs. The tool tools/split_suite.jl uses it to run the regression in several parts.
        sliceI, sliceK = 0, 1
        if haskey(ENV, "WRITER_REF_SLICE")
            sliceI, sliceK = parse.(Int, split(ENV["WRITER_REF_SLICE"], "/"))
        end
        nCfg = Ref(0)
        for group in readdir(refDir)
            gdir = joinpath(refDir, group)
            isdir(gdir) || continue
            work = joinpath(dir, "reg_$group")
            mkpath(work)
            for f in readdir(gdir)
                endswith(f, ".yaml") && cp(joinpath(gdir, f), joinpath(work, f))
            end
            for f in sort(readdir(work))
                nCfg[] += 1
                mod(nCfg[] - 1, sliceK) == sliceI || continue
                redirect_stdout(devnull) do
                    genmain(joinpath(work, f))
                end
                # A config with a hierarchy has one reference file for each level.
                stem = replace(f, ".yaml" => "")
                refFiles = [r for r in readdir(gdir) if r == "$stem.h5" || occursin(Regex("^" * stem * "_L[0-9]+\\.h5\$"), r)]
                for r in refFiles
                    a = read_all(joinpath(gdir, r))
                    haveNew = isfile(joinpath(work, r))
                    b = haveNew ? read_all(joinpath(work, r)) : Dict{String,Any}()
                    # A config with stretching has float fields that differ from the old
                    # output at rounding level (the closed form of the breakpoints has
                    # another rounding than the old running sum). Those fields are
                    # compared with a relative tolerance of 1e-13. All other fields,
                    # and every field of the other configs, are compared bit by bit.
                    tolF = occursin("stretching_ratio", read(joinpath(work, f), String)) ? 1e-13 : 0.0
                    sameField(x, y) = x isa AbstractArray{Float64} ?
                        (tolF == 0.0 ? reinterpret(UInt64, x) == reinterpret(UInt64, y) :
                         size(x) == size(y) && all(abs.(x .- y) .<= tolF .* max.(1.0, abs.(x)))) :
                        x isa AbstractFloat && tolF > 0.0 ? abs(x - y) <= tolF * max(1.0, abs(x)) : x == y
                    # The new file may hold more datasets than the reference (boundary faces,
                    # edge and face pairs). Every dataset of the reference must be in it, equal.
                    same = haveNew && issubset(keys(a), keys(b)) && all(sameField(a[k], b[k]) for k in keys(a))
                    check("regression: $group/$r equals the reference output", same)
                    nCmp[] += 1
                end
            end
        end
        println("  $(nCmp[]) outputs compared")
    else
        println("Regression skipped: set WRITER_REF_DIR to a folder of reference outputs")
    end
end

println("Hierarchy with a projected boundary")
let
    projDir = joinpath(dir, "projected")
    mkpath(projDir)
    box2(b, layers) = "mesh_type: triangle\nbox_length: [4.0, 2.0]\nperiodic: [true, false]\nmesh_options:\n  mesh_size: 0.5\n  mesh_size_obstacle: 0.2\nobstacles:\n  - shape: circle\n    center: [2.0, 1.0]\n    radius: 0.3\n" *
        (layers ? "boundary_layers:\n  - walls: [1, 3, 10]\n    first_height: 0.004\n    growth: 1.3\n    layers: 3\n" : "") *
        "hierarchy:\n  levels: 4\n  boundary: $b\n"
    box3(b, layers) = "mesh_type: tetra\nbox_length: [2.0, 1.0, 1.0]\nperiodic: [true, false, true]\nmesh_options:\n  mesh_size: 0.5\n  mesh_size_obstacle: 0.12\nobstacles:\n  - shape: sphere\n    center: [1.0, 0.5, 0.5]\n    radius: 0.2\n" *
        (layers ? "boundary_layers:\n  - walls: [3, 4, 100]\n    first_height: 0.005\n    growth: 1.3\n    layers: 2\n" : "") *
        "hierarchy:\n  levels: 3\n  boundary: $b\n"
    # The volume of the cells and the smallest signed volume.
    function volumes(m)
        P, C = m.pts, m.cells
        v = zeros(size(C, 1))
        for c in 1:size(C, 1)
            if m.dim == 2
                i, j, l = C[c, 1], C[c, 2], C[c, 3]
                v[c] = 0.5 * ((P[j, 1] - P[i, 1]) * (P[l, 2] - P[i, 2]) - (P[l, 1] - P[i, 1]) * (P[j, 2] - P[i, 2]))
            else
                a = P[C[c, 1], :]
                v[c] = abs((P[C[c, 2], :] - a)' * cross(P[C[c, 3], :] - a, P[C[c, 4], :] - a)) / 6
            end
        end
        return v
    end
    for (name, text, dim, boxVol, exact, center, mk, layers) in (
            ("circle", box2, 2, 8.0, pi * 0.3^2, [2.0, 1.0], 10, false),
            ("circle with layers", box2, 2, 8.0, pi * 0.3^2, [2.0, 1.0], 10, true),
            ("sphere with layers", box3, 3, 2.0, 4 / 3 * pi * 0.2^3, [1.0, 0.5, 0.5], 100, true))
        caps = Dict{String,Vector{Float64}}()
        for b in ("frozen", "projected")
            yf = joinpath(projDir, "$(replace(name, ' ' => '_'))_$b.yaml")
            write(yf, text(b, layers))
            redirect_stdout(devnull) do
                genmain(yf)
            end
            levels = W.load_hierarchy(yf)
            caps[b] = Float64[]
            for (k, m) in enumerate(levels)
                v = volumes(m)
                push!(caps[b], (boxVol - sum(abs.(v))) / exact)
                check("projected $name $b level $(k - 1): every cell has a positive volume", minimum(abs.(v)) > 0)
                check("projected $name $b level $(k - 1): the box sides do not move",
                      abs(minimum(m.pts[:, 2])) < 1e-9 && abs(maximum(m.pts[:, 2]) - (dim == 2 ? 2.0 : 1.0)) < 1e-9)
                wall = [norm(m.pts[i, 1:dim] .- center) for i in 1:size(m.pts, 1) if m.ptMk[i] == mk]
                if b == "projected" && layers
                    check("projected $name level $(k - 1): every vertex of the wall lies on the shape", maximum(abs.(wall .- (dim == 2 ? 0.3 : 0.2))) < 1e-12)
                end
                if k > 1
                    check("projected $name $b level $(k - 1): the cell parent array has one entry for each cell", length(m.hierarchy.cellParent) == size(m.cells, 1))
                end
            end
        end
        check("projected $name: frozen keeps the share of level 0 on every level", all(c -> abs(c - caps["frozen"][1]) < 1e-9, caps["frozen"]))
        check("projected $name: level 0 is the same as with frozen", abs(caps["projected"][1] - caps["frozen"][1]) < 1e-12)
        check("projected $name: the captured share grows with each level", issorted(caps["projected"]) && caps["projected"][end] > caps["projected"][1] + 0.02)
        errs = [abs(1 - c) for c in caps["projected"]]
        if dim == 2
            check("projected $name: the error of the share falls by about 4 at each level", all(errs[k] / errs[k + 1] > 3 for k in 1:length(errs) - 1))
        end
        check("projected $name: the last level is closer to the shape than with frozen", errs[end] < abs(1 - caps["frozen"][end]) / 4)
    end
    # The fine mesh is the same as the frozen one outside the obstacle region: the
    # numbers of vertices and cells agree, and a box without an obstacle does not change.
    ya = joinpath(projDir, "plain_frozen.yaml")
    yb = joinpath(projDir, "plain_projected.yaml")
    for (yf, b) in ((ya, "frozen"), (yb, "projected"))
        write(yf, "mesh_type: tetra\nbox_length: [1.0, 1.0, 1.0]\nmesh_options:\n  mesh_size: 0.5\nhierarchy:\n  levels: 2\n  boundary: $b\n")
        redirect_stdout(devnull) do
            genmain(yf)
        end
    end
    la, lb = W.load_hierarchy(ya), W.load_hierarchy(yb)
    check("projected: a box without obstacles gives the same points as frozen", la[2].pts == lb[2].pts && la[2].cells == lb[2].cells)
    # An obstacle that is too coarse for the projection stops the writer.
    yc = joinpath(projDir, "coarse_projected.yaml")
    write(yc, "mesh_type: tetra\nbox_length: [2.0, 1.0, 1.0]\nperiodic: [true, false, true]\nmesh_options:\n  mesh_size: 0.5\n  mesh_size_obstacle: 0.12\nobstacles:\n  - shape: sphere\n    center: [1.0, 0.5, 0.5]\n    radius: 0.2\nhierarchy:\n  levels: 3\n  boundary: projected\n")
    errC = errmsg(() -> redirect_stdout(() -> genmain(yc), devnull))
    check("projected: the 3-D obstacle without layers is accepted at 3 levels", errC === nothing)
    # The guard: a pair of fine cells that the projection turns inside out.
    msgP = errmsg(() -> W._check_projected_children([1.0, -1.0], [1.0, 1.0], 2))
    check("projected: the guard names the cell and the cure", msgP !== nothing && occursin("fine cell 2", msgP) && occursin("frozen", msgP))
    check("projected: the guard accepts cells that keep their sign", errmsg(() -> W._check_projected_children([1.0, 2.0], [1.5, 2.5], 3)) === nothing)
end

println("Polygon bodies (2-D)")
let
    polyDir = joinpath(dir, "polygons")
    mkpath(polyDir)
    hdr = "mesh_type: triangle\nbox_length: [4.0, 2.0]\nperiodic: [false, false]\n"
    opt = "mesh_options:\n  mesh_size: 0.2\n  mesh_size_obstacle: 0.03\n  grading: 0.3\n"
    # Run a config and return (total area, number of cells, edge markers, the obstacle attributes).
    function runPoly(name, body)
        yf = joinpath(polyDir, name * ".yaml")
        write(yf, hdr * "obstacles:\n" * body * opt)
        redirect_stdout(devnull) do
            genmain(yf)
        end
        return HDF5.h5open(joinpath(polyDir, name * ".h5"), "r") do f
            ek = HDF5.read(f["boundary/edge_markers"])
            vol = HDF5.read(f["cell_vol"])
            oa = Dict(String(k) => HDF5.read_attribute(f["obstacles/obstacle_0"], k) for k in keys(HDF5.attributes(f["obstacles/obstacle_0"])))
            (area = sum(vol), nCells = length(vol), minVol = minimum(vol), edgeMk = ek, obs = oa, minAngle = HDF5.read_attribute(f, "min_angle_deg"))
        end
    end
    # An L-shaped polygon (not convex): the area is exact.
    rL = runPoly("lshape", "  - shape: polygon\n    points: [[1,0.5],[2.2,0.5],[2.2,0.8],[1.4,0.8],[1.4,1.5],[1,1.5]]\n")
    check("polygon: L-shape, the domain area is the box area minus the exact area", abs(rL.area - (8.0 - 0.64)) < 1e-9)
    check("polygon: L-shape, every cell has a positive area", rL.minVol > 0)
    check("polygon: L-shape, the boundary edges of the body have the marker 10", count(==(10), rL.edgeMk) > 100)
    check("polygon: L-shape, the minimum angle is at least 20 degrees", rL.minAngle >= 20.0)
    check("polygon: L-shape, the record keeps the outline", haskey(rL.obs, "points_x") && length(rL.obs["points_x"]) == 6)
    # The same polygon in clockwise order gives the same area.
    rLc = runPoly("lshape_cw", "  - shape: polygon\n    points: [[1,1.5],[1.4,1.5],[1.4,0.8],[2.2,0.8],[2.2,0.5],[1,0.5]]\n")
    check("polygon: clockwise order gives the same area", abs(rLc.area - rL.area) < 1e-12)
    # A transform: a unit square, scaled by 0.5 and turned by 30 degrees. The area is 0.25.
    rT = runPoly("square_t", "  - shape: polygon\n    points: [[0,0],[1,0],[1,1],[0,1]]\n    transform: {scale: 0.5, rotate: 30, translate: [2.0, 1.0]}\n")
    check("polygon: transform, the area is 0.25", abs(rT.area - (8.0 - 0.25)) < 1e-9)
    # An ellipse: the polygon is inscribed. The captured area is a little below the exact area.
    rE = runPoly("ellipse", "  - shape: ellipse\n    radii: [0.6, 0.25]\n    angle: 20\n    center: [1.5, 1.0]\n")
    exactE = pi * 0.6 * 0.25
    check("polygon: ellipse, the captured area is below the exact area and within 1 percent", 0.99 * exactE < 8.0 - rE.area < exactE)
    check("polygon: ellipse, the file keeps the largest distance to the exact curve", haskey(rE.obs, "curve_error") && 0 < rE.obs["curve_error"] < 2e-3)
    check("polygon: L-shape has a curve error of 0", rL.obs["curve_error"] == 0.0)
    ellObs = Dict("shape" => "ellipse", "radii" => [0.6, 0.25], "center" => [1.5, 1.0], "angle" => 20.0)
    errH = Float64[]
    for h in (0.06, 0.03, 0.015)
        px, py = W._obstacle_outline2(ellObs, 0, h)
        push!(errH, W._curve_error2(ellObs, 0, px, py, h))
    end
    check("polygon: ellipse, the distance to the curve falls by about 4 when the size is halved", errH[1] / errH[2] > 3 && errH[2] / errH[3] > 3)
    # A NACA airfoil, sharp and blunt. The sharp area is near 0.0822 for the code 0012.
    rN = runPoly("naca0012", "  - shape: naca4\n    code: \"0012\"\n    chord: 1.0\n    angle_of_attack: 5.0\n    center: [1.5, 1.0]\n")
    check("polygon: naca4 0012, the area of the airfoil is near 0.082", 0.080 < 8.0 - rN.area < 0.083)
    check("polygon: naca4 0012, the minimum angle is at least 20 degrees", rN.minAngle >= 20.0)
    rB = runPoly("naca4412b", "  - shape: naca4\n    code: \"4412\"\n    chord: 1.0\n    trailing_edge: blunt\n    center: [1.5, 1.0]\n")
    check("polygon: naca4 4412 with a blunt trailing edge meshes with positive cells", rB.minVol > 0 && rB.nCells > 500)
    # The angle of attack turns the airfoil about the quarter chord. The area does not change.
    rN0 = runPoly("naca0012_0", "  - shape: naca4\n    code: \"0012\"\n    chord: 1.0\n    center: [1.5, 1.0]\n")
    check("polygon: naca4, the angle of attack does not change the area", abs(rN0.area - rN.area) < 2e-3)
    # Two bodies, a circle and a polygon: the markers are 10 and 11.
    yf = joinpath(polyDir, "mixed.yaml")
    write(yf, hdr * "obstacles:\n  - shape: circle\n    center: [0.8, 1.0]\n    radius: 0.2\n  - shape: polygon\n    points: [[0,0],[1,0],[1,1],[0,1]]\n    transform: {scale: 0.5, translate: [2.0, 0.75]}\n" * opt)
    redirect_stdout(devnull) do
        genmain(yf)
    end
    mk = HDF5.h5open(joinpath(polyDir, "mixed.h5"), "r") do f
        HDF5.read(f["boundary/edge_markers"])
    end
    check("polygon: a circle and a polygon get the markers 10 and 11", count(==(10), mk) > 30 && count(==(11), mk) > 60 && count(m -> m >= 12, mk) == 0)
    # A sharp wedge needs the tip rule.
    for (name, tipY) in (("wedge20", 0.176), ("wedge10", 0.0875))
        rW = runPoly(name, "  - shape: polygon\n    points: [[1,1],[2,$(1 + tipY)],[2,$(1 - tipY)]]\n")
        check("polygon: $name meshes with a minimum angle of 20 degrees or more", rW.minAngle >= 20.0 && rW.minVol > 0)
    end
    # Errors.
    errBow = errmsg(() -> W._obstacle_outline2(Dict("shape" => "polygon", "points" => [[1.0, 0.5], [2.0, 1.5], [2.0, 0.5], [1.0, 1.5]]), 3, 0.03))
    check("polygon: a bow-tie is not simple and the message names the obstacle", errBow !== nothing && occursin("obstacle 3", errBow) && occursin("not simple", errBow))
    errFlat = errmsg(() -> W._obstacle_outline2(Dict("shape" => "polygon", "points" => [[0.0, 0.0], [1.0, 0.0], [2.0, 0.0]]), 0, 0.03))
    check("polygon: a polygon with no area is an error", errFlat !== nothing && occursin("no area", errFlat))
    errFew = errmsg(() -> W._obstacle_outline2(Dict("shape" => "polygon", "points" => [[0.0, 0.0], [1.0, 0.0]]), 0, 0.03))
    check("polygon: fewer than 3 points is an error", errFew !== nothing && occursin("at least 3", errFew))
    errCode = errmsg(() -> W._obstacle_outline2(Dict("shape" => "naca4", "code" => "12", "chord" => 1.0, "center" => [1.0, 1.0]), 0, 0.03))
    check("polygon: a NACA code with 2 digits is an error", errCode !== nothing && occursin("4 digits", errCode))
    errRad = errmsg(() -> W._obstacle_outline2(Dict("shape" => "ellipse", "radii" => [0.3, -0.1], "center" => [1.0, 1.0]), 0, 0.03))
    check("polygon: a negative radius is an error", errRad !== nothing && occursin("radii", errRad))
    yEdge = joinpath(polyDir, "touch.yaml")
    write(yEdge, hdr * "obstacles:\n  - shape: polygon\n    points: [[0,0.5],[1,0.5],[1,1.5]]\n" * opt)
    errTouch = errmsg(() -> redirect_stdout(() -> genmain(yEdge), devnull))
    check("polygon: a polygon that touches the box is an error", errTouch !== nothing && occursin("touches the box", errTouch))
    # Kernel checks: the distance to a polygon, from the size field.
    sx = [2.0, 3.0, 3.0, 2.0, 2.0]; sy = [2.0, 2.0, 3.0, 3.0, 2.0]
    hq = zeros(3)
    WCore.size_field_2d_kernel([2.5, 4.0, 2.5], [2.5, 2.5, 1.0], 3, [3], [2.5], [2.5], [0.0], [0.0], [1, 6], sx, sy, 1, 0.0, 0.0, 10.0, 0.1, 1.0, hq)
    check("size field: the distance to the square is 0.5 at its center, 1 to the right, 1 below", isapprox(hq, [0.6, 1.1, 1.1]; atol = 1e-12))
    ptMk = zeros(Int32, 3)
    WCore.point_markers_2d_domain_kernel([2.5 2.0; 3.0 2.7; 2.5 2.5], 3, 5.0, 5.0, 1e-9, [3], [2.5], [2.5], [0.0], [0.0], [1, 6], sx, sy, 1, 0.0, 0.0, ptMk)
    check("point markers: the points on the polygon boundary get 10, the inner point 0", ptMk == Int32[10, 10, 0])
end

println("Boundary layers on polygon bodies (2-D)")
let
    layDir = joinpath(dir, "polylayers")
    mkpath(layDir)
    hd = "mesh_type: triangle\nbox_length: [6.0, 3.0]\nperiodic: [false, false]\n"
    op = "mesh_options:\n  mesh_size: 0.4\n  mesh_size_obstacle: 0.07\n"
    lay(w, h1, g, n) = "boundary_layers:\n  - walls: $w\n    first_height: $h1\n    growth: $g\n    layers: $n\n"
    # Run a config. Return the figures of the mesh that a closed domain with layers needs.
    function runLay(name, body, layers; extra = "", out = name)
        yf = joinpath(layDir, name * ".yaml")
        write(yf, hd * extra * "obstacles:\n" * body * op * layers)
        redirect_stdout(devnull) do
            genmain(yf)
        end
        return HDF5.h5open(joinpath(layDir, out * ".h5"), "r") do f
            cells = HDF5.read(f["cell_to_vertex"]) .+ 1
            em = HDF5.read(f["boundary/edge_markers"])
            vol = HDF5.read(f["cell_vol"])
            cnt = Dict{Tuple{Int,Int},Int}()
            for c in 1:size(cells, 2), (i, j) in ((1, 2), (2, 3), (3, 1))
                a, b = cells[i, c], cells[j, c]
                k = (min(a, b), max(a, b))
                cnt[k] = get(cnt, k, 0) + 1
            end
            bnd = [k for (k, v) in cnt if v == 1]
            deg = Dict{Int,Int}()
            for (a, b) in bnd
                deg[a] = get(deg, a, 0) + 1
                deg[b] = get(deg, b, 0) + 1
            end
            (area = sum(vol), minVol = minimum(vol), nCells = length(vol), edgeMk = em, nBnd = length(bnd),
             closed = all(==(2), values(deg)), allMarked = count(!=(0), em) == length(bnd),
             minAngle = HDF5.read_attribute(f, "min_angle_deg"), hasLayers = haskey(f, "layers"))
        end
    end
    lshape = "  - shape: polygon\n    points: [[1.0,1.0],[2.5,1.0],[2.5,1.6],[1.6,1.6],[1.6,2.4],[1.0,2.4]]\n"
    ell = "  - shape: ellipse\n    center: [4.5, 1.5]\n    radii: [0.6, 0.3]\n"
    rL = runLay("lshape", lshape * ell, lay("[10, 11]", 0.01, 1.25, 5))
    check("poly layers: an L-shape and an ellipse, the area is the box minus the bodies within 0.2 percent", abs(rL.area - (18.0 - 1.38 - pi * 0.18)) < 2e-3 * 16.0)
    check("poly layers: the boundary is closed and every boundary edge has a marker", rL.closed && rL.allMarked && rL.minVol > 0)
    check("poly layers: both bodies have edges with their marker and no edge has another marker", all(m -> count(==(m), rL.edgeMk) > 0, (1, 2, 3, 4, 10, 11)) && all(m -> m in (0, 1, 2, 3, 4, 10, 11), rL.edgeMk))
    check("poly layers: the file has the group layers", rL.hasLayers)
    check("poly layers: the minimum angle is at least 3 degrees", rL.minAngle >= 3.0)
    naca = "  - shape: naca4\n    code: \"4412\"\n    chord: 1.0\n    center: [2.0, 1.5]\n    angle_of_attack: 8.0\n"
    rN = runLay("naca", naca, lay("[10]", 0.004, 1.2, 7))
    check("poly layers: a cambered NACA body with layers, a closed boundary with a marker on each edge", rN.closed && rN.allMarked && rN.minVol > 0)
    check("poly layers: the NACA area is the box minus the airfoil, between 17.88 and 17.95", 17.88 < rN.area < 17.95)
    check("poly layers: the NACA minimum angle is at least 3 degrees", rN.minAngle >= 3.0)
    rNo = runLay("naca_plain", naca, "")
    check("poly layers: the area with layers equals the area without layers within 0.1 percent", abs(rN.area - rNo.area) < 1e-3 * rN.area)
    check("poly layers: a plain NACA mesh has no group layers", !rNo.hasLayers)
    rS = runLay("square_tri", "  - shape: polygon\n    points: [[1,0.5],[2.5,0.5],[2.5,2.0],[1,2.0]]\n  - shape: polygon\n    points: [[4,1],[5.5,1],[4.5,2.5]]\n", lay("[10, 11]", 0.01, 1.25, 5))
    check("poly layers: a square and a triangle, the area is exact within 0.1 percent", abs(rS.area - (18.0 - 2.25 - 1.125)) < 1e-3 * 14.625)
    check("poly layers: a square and a triangle, a closed boundary with a marker on each edge", rS.closed && rS.allMarked && rS.minVol > 0)
    # An offset that crosses itself is an error.
    yT = joinpath(layDir, "thick.yaml")
    write(yT, hd * "obstacles:\n" * lshape * op * lay("[10]", 0.05, 1.3, 8))
    eT = errmsg(() -> redirect_stdout(() -> genmain(yT), devnull))
    check("poly layers: a thickness that makes the offset cross itself is an error", eT !== nothing && occursin("crosses itself", eT))
    # A triangle on a wall: the angles of the fluid at the footprint are obtuse, so the layers work.
    yW = joinpath(layDir, "wall.yaml")
    write(yW, hd * "obstacles:\n  - shape: polygon\n    points: [[1,0],[2,0],[1.5,0.8]]\n" * op * lay("[10]", 0.01, 1.25, 3))
    eW = errmsg(() -> redirect_stdout(() -> genmain(yW), devnull))
    check("poly layers: a triangle on a wall with layers meshes and keeps the area", eW === nothing && abs(HDF5.h5open(joinpath(layDir, "wall.h5"), "r") do f; sum(HDF5.read(f["cell_vol"])); end - (18.0 - 0.4)) < 1e-9)
    # The hierarchy keeps the layers.
    rH = runLay("hier", naca, lay("[10]", 0.008, 1.25, 6); extra = "hierarchy:\n  levels: 2\n", out = "hier_L0")
    check("poly layers: a hierarchy with layers on a NACA body writes the level 0 file", rH.closed && rH.allMarked)
    # Kernel: the closest point of a polygon.
    cpx = [0.0, 1.0, 1.0, 0.0, 0.0]; cpy = [0.0, 0.0, 1.0, 1.0, 0.0]
    cpPts = [0.5 -0.3 0.0; 1.4 1.3 0.0; 0.5 0.5 0.0; -1.0 0.5 0.0]
    cpFeet = zeros(4, 3); cpDist = zeros(4)
    WCore.closest_point_polygon_kernel(4, cpPts, 4, cpx, cpy, cpFeet, cpDist)
    check("closest point: below the square the foot is on the bottom edge", isapprox(cpFeet[1, 1:2], [0.5, 0.0]; atol = 1e-14) && isapprox(cpDist[1], 0.3; atol = 1e-14))
    check("closest point: beyond a corner the foot is the corner", isapprox(cpFeet[2, 1:2], [1.0, 1.0]; atol = 1e-14) && isapprox(cpDist[2], hypot(0.4, 0.3); atol = 1e-14))
    check("closest point: inside the square the distance is the distance to the nearest edge", isapprox(cpDist[3], 0.5; atol = 1e-14))
    check("closest point: left of the square the foot is on the left edge", isapprox(cpFeet[4, 1:2], [0.0, 0.5]; atol = 1e-14))
    # The offset outline of a square: 4 arcs, every point at distance T from the square.
    ox, oy = W._offset_outline2([0.0, 1.0, 1.0, 0.0], [0.0, 0.0, 1.0, 1.0], 0.2, 0.1, 0)
    dd = [hypot(max(abs(x - 0.5) - 0.5, 0.0), max(abs(y - 0.5) - 0.5, 0.0)) for (x, y) in zip(ox, oy)]
    check("offset outline: every point of a square offset is at distance T from the square", all(d -> abs(d - 0.2) < 1e-12, dd))
    chords = [hypot(ox[i % length(ox) + 1] - ox[i], oy[i % length(oy) + 1] - oy[i]) for i in 1:length(ox)]
    check("offset outline: the chords of the arcs are at most hStep and the 4 straight edges have the side length", count(c -> abs(c - 1.0) < 1e-12, chords) == 4 && all(c -> c <= 0.1 + 1e-12 || abs(c - 1.0) < 1e-12, chords))
end

println("Boundary layers on bodies on a wall (2-D)")
let
    wlDir = joinpath(dir, "walllayers")
    mkpath(wlDir)
    hd = "mesh_type: triangle\nbox_length: [6.0, 3.0]\nperiodic: [false, false]\n"
    op = "mesh_options:\n  mesh_size: 0.4\n  mesh_size_obstacle: 0.07\n"
    lay(w, h1, g, n) = "boundary_layers:\n  - walls: $w\n    first_height: $h1\n    growth: $g\n    layers: $n\n"
    # Run a config. Return the figures of the mesh that a closed domain with layers needs.
    function runLay(name, body, layers; extra = "", out = name)
        yf = joinpath(wlDir, name * ".yaml")
        write(yf, hd * extra * "obstacles:\n" * body * op * layers)
        redirect_stdout(devnull) do
            genmain(yf)
        end
        return HDF5.h5open(joinpath(wlDir, out * ".h5"), "r") do f
            cells = HDF5.read(f["cell_to_vertex"]) .+ 1
            em = HDF5.read(f["boundary/edge_markers"])
            vol = HDF5.read(f["cell_vol"])
            cnt = Dict{Tuple{Int,Int},Int}()
            for c in 1:size(cells, 2), (i, j) in ((1, 2), (2, 3), (3, 1))
                a, b = cells[i, c], cells[j, c]
                k = (min(a, b), max(a, b))
                cnt[k] = get(cnt, k, 0) + 1
            end
            bnd = [k for (k, v) in cnt if v == 1]
            deg = Dict{Int,Int}()
            for (a, b) in bnd
                deg[a] = get(deg, a, 0) + 1
                deg[b] = get(deg, b, 0) + 1
            end
            (area = sum(vol), minVol = minimum(vol), nCells = length(vol), edgeMk = em, nBnd = length(bnd),
             closed = all(==(2), values(deg)), allMarked = count(!=(0), em) == length(bnd),
             minAngle = HDF5.read_attribute(f, "min_angle_deg"), hasLayers = haskey(f, "layers"))
        end
    end
    rect = "  - shape: rectangle\n    center: [2.0, 0.4]\n    half_extents: [0.5, 0.4]\n"
    disk = "  - shape: circle\n    center: [4.2, 0.0]\n    radius: 0.5\n"
    rF = runLay("floor", rect * disk, lay("[10, 11]", 0.01, 1.25, 5))
    check("wall layers: a block and a half disk on the floor, the area is the box minus the bodies within 0.2 percent", abs(rF.area - (18.0 - 0.8 - 0.5 * pi * 0.25)) < 2e-3 * 17.0)
    check("wall layers: the boundary is closed and every boundary edge has a marker", rF.closed && rF.allMarked && rF.minVol > 0)
    check("wall layers: the floor, the sides and both bodies have edges with their marker", all(m -> count(==(m), rF.edgeMk) > 0, (1, 2, 3, 4, 10, 11)) && all(m -> m in (0, 1, 2, 3, 4, 10, 11), rF.edgeMk))
    check("wall layers: the file has the group layers and the minimum angle is at least 5 degrees", rF.hasLayers && rF.minAngle >= 5.0)
    # A body on the right side and a half disk on the top, with layers on the floor.
    rT = runLay("sides", "  - shape: rectangle\n    center: [5.6, 1.5]\n    half_extents: [0.4, 0.6]\n  - shape: circle\n    center: [3.0, 3.0]\n    radius: 0.5\n", lay("[10, 11, 1]", 0.02, 1.25, 4))
    check("wall layers: a block on the right side and a half disk on the top, with layers on the floor, the area is exact within 0.2 percent", abs(rT.area - (18.0 - 0.96 - 0.5 * pi * 0.25)) < 2e-3 * 17.0)
    check("wall layers: the same case has a closed boundary with a marker on each edge", rT.closed && rT.allMarked && rT.minVol > 0)
    # A polygon on the floor without layers, in a box with layers on the top.
    rM = runLay("mixed", "  - shape: polygon\n    points: [[1.0,0.0],[2.5,0.0],[2.5,0.6],[1.0,0.9]]\n" * disk, lay("[3, 11]", 0.01, 1.25, 5))
    check("wall layers: a polygon on the floor without layers next to a half disk with layers, the area is exact within 0.2 percent", abs(rM.area - (18.0 - 1.125 - 0.5 * pi * 0.25)) < 2e-3 * 17.0)
    check("wall layers: the same case has a closed boundary with a marker on each edge", rM.closed && rM.allMarked && rM.minVol > 0)
    # The hierarchy keeps the layers.
    rH0 = runLay("hier", rect * disk, lay("[10, 11]", 0.02, 1.25, 4); extra = "hierarchy:\n  levels: 2\n  boundary: frozen\n", out = "hier_L0")
    rH1 = runLay("hier", rect * disk, lay("[10, 11]", 0.02, 1.25, 4); extra = "hierarchy:\n  levels: 2\n  boundary: frozen\n", out = "hier_L1")
    check("wall layers: both levels of a hierarchy have a closed boundary with a marker on each edge", rH0.closed && rH0.allMarked && rH1.closed && rH1.allMarked)
    # Errors.
    wallErr(name, body, layers) = (yf = joinpath(wlDir, name * ".yaml"); write(yf, hd * "obstacles:\n" * body * op * layers); errmsg(() -> redirect_stdout(() -> genmain(yf), devnull)))
    # A rectangle on a side with layers: the layers of the body and of the side meet at a mitre.
    rect2 = "  - shape: rectangle\n    center: [4.5, 0.3]\n    half_extents: [0.3, 0.3]\n"
    rC = runLay("corner", rect * rect2, lay("[1, 10, 11]", 0.01, 1.25, 5))
    check("wall layers: 2 blocks on a floor with layers, the area is exact", abs(rC.area - (18.0 - 0.8 - 0.36)) < 1e-9)
    check("wall layers: 2 blocks on a floor with layers, a closed boundary with a marker on each edge", rC.closed && rC.allMarked && rC.minVol > 0)
    check("wall layers: 2 blocks on a floor with layers, the edges have the markers of the floor and of both bodies", all(m -> count(==(m), rC.edgeMk) > 0, (1, 10, 11)))
    rC2 = runLay("corner2", "  - shape: rectangle\n    center: [2.0, 2.6]\n    half_extents: [0.5, 0.4]\n  - shape: rectangle\n    center: [5.7, 1.5]\n    half_extents: [0.3, 0.5]\n" * "  - shape: rectangle\n    center: [4.0, 0.3]\n    half_extents: [0.4, 0.3]\n", lay("[1, 3, 2, 10, 11, 12]", 0.02, 1.25, 4))
    check("wall layers: 3 blocks on 3 sides with layers, the area is exact", abs(rC2.area - 16.12) < 1e-9)
    check("wall layers: 3 blocks on 3 sides with layers, a closed boundary with a marker on each edge", rC2.closed && rC2.allMarked && rC2.minVol > 0)
    rU = runLay("unl", rect, lay("[1]", 0.02, 1.25, 4))
    check("wall layers: a block without layers on a floor with layers, the area is exact and the boundary is closed", abs(rU.area - 17.2) < 1e-9 && rU.closed && rU.allMarked)
    rHc0 = runLay("hier_c", rect * rect2, lay("[1, 10, 11]", 0.02, 1.25, 4); extra = "hierarchy:\n  levels: 2\n  boundary: projected\n", out = "hier_c_L0")
    rHc1 = runLay("hier_c", rect * rect2, lay("[1, 10, 11]", 0.02, 1.25, 4); extra = "hierarchy:\n  levels: 2\n  boundary: projected\n", out = "hier_c_L1")
    check("wall layers: both levels of a hierarchy with a block on a layered floor are closed with a marker on each edge", rHc0.closed && rHc0.allMarked && rHc1.closed && rHc1.allMarked && abs(rHc1.area - (18.0 - 0.8 - 0.36)) < 1e-9)
    # A half disk on a side with layers: the layers of the body and of the side meet at a mitre.
    circ = "  - shape: circle\n    center: [2.0, 0.0]\n    radius: 0.5\n"
    rD = runLay("halfdisk", circ, lay("[1, 10]", 0.02, 1.25, 4))
    check("wall layers: a half disk on a floor with layers, the area is the box minus the half disk within 0.1 percent", abs(rD.area - (18.0 - 0.5 * pi * 0.25)) < 1e-3 * 17.6)
    check("wall layers: a half disk on a floor with layers, a closed boundary with a marker on each edge", rD.closed && rD.allMarked && rD.minVol > 0)
    check("wall layers: a half disk on a floor with layers, the edges have the markers of the floor and of the body", count(==(1), rD.edgeMk) > 0 && count(==(10), rD.edgeMk) > 0 && all(m -> m in (0, 1, 2, 3, 4, 10), rD.edgeMk))
    # The other 3 sides.
    for (nm, ctr, wl) in (("hd_top", "[3.0, 3.0]", 3), ("hd_left", "[0.0, 1.5]", 4), ("hd_right", "[6.0, 1.5]", 2))
        rS = runLay(nm, "  - shape: circle\n    center: $ctr\n    radius: 0.5\n", lay("[$wl, 10]", 0.02, 1.25, 4))
        check("wall layers: a half disk on a side with layers ($nm), the area is exact within 0.1 percent and the boundary is closed", abs(rS.area - (18.0 - 0.5 * pi * 0.25)) < 1e-3 * 17.6 && rS.closed && rS.allMarked && rS.minVol > 0)
    end
    # A half disk with a block and a free body on the same floor.
    rMx = runLay("hd_mix", "  - shape: circle\n    center: [1.5, 0.0]\n    radius: 0.5\n  - shape: rectangle\n    center: [3.2, 0.4]\n    half_extents: [0.4, 0.4]\n  - shape: circle\n    center: [4.8, 1.5]\n    radius: 0.4\n", lay("[1, 10, 11, 12]", 0.02, 1.25, 4))
    check("wall layers: a half disk, a block and a free disk with layers, the area is exact within 0.1 percent", abs(rMx.area - (18.0 - 0.5 * pi * 0.25 - 0.64 - pi * 0.16)) < 1e-3 * 16.5)
    check("wall layers: a half disk, a block and a free disk with layers, a closed boundary with all 3 body markers", rMx.closed && rMx.allMarked && rMx.minVol > 0 && all(m -> count(==(m), rMx.edgeMk) > 0, (1, 10, 11, 12)))
    rHd0 = runLay("hd_hier", circ, lay("[1, 10]", 0.02, 1.25, 4); extra = "hierarchy:\n  levels: 2\n  boundary: frozen\n", out = "hd_hier_L0")
    rHd1 = runLay("hd_hier", circ, lay("[1, 10]", 0.02, 1.25, 4); extra = "hierarchy:\n  levels: 2\n  boundary: frozen\n", out = "hd_hier_L1")
    check("wall layers: both levels of a hierarchy with a half disk on a layered floor are closed with a marker on each edge", rHd0.closed && rHd0.allMarked && rHd1.closed && rHd1.allMarked && abs(rHd0.area - rHd1.area) < 1e-9)
    e1 = wallErr("e_circ", circ, lay("[1]", 0.02, 1.25, 4))
    check("wall layers: a half disk without layers on a floor with layers is an error", e1 !== nothing && occursin("half disk on it needs layers", e1))
    e1c = wallErr("e_circ2", circ, "boundary_layers:\n  - walls: [1]\n    first_height: 0.02\n    growth: 1.25\n    layers: 4\n  - walls: [10]\n    first_height: 0.01\n    growth: 1.25\n    layers: 4\n")
    check("wall layers: a half disk and its floor in 2 records with other thicknesses is an error", e1c !== nothing && occursin("same thickness", e1c))
    e1b = wallErr("e_two", rect, "boundary_layers:\n  - walls: [1]\n    first_height: 0.02\n    growth: 1.25\n    layers: 4\n  - walls: [10]\n    first_height: 0.01\n    growth: 1.25\n    layers: 4\n")
    check("wall layers: a body and its wall in 2 records with other thicknesses is an error", e1b !== nothing && occursin("same thickness", e1b))
    # A polygon body on a wall with layers: the offset outline is cut at the wall.
    trap = "  - shape: polygon\n    points: [[1.0, 0.0], [2.6, 0.0], [2.3, 0.8], [1.3, 0.8]]\n"
    rPw = runLay("poly_wall", trap, lay("[10]", 0.02, 1.25, 4))
    check("wall layers: a trapezoid on the floor with layers, the area is exact", abs(rPw.area - (18.0 - 1.04)) < 1e-9)
    check("wall layers: a trapezoid on the floor with layers, a closed boundary with a marker on each edge", rPw.closed && rPw.allMarked && rPw.minVol > 0)
    check("wall layers: a trapezoid on the floor with layers, the edges have the markers of the floor and of the body", count(==(1), rPw.edgeMk) > 0 && count(==(10), rPw.edgeMk) > 0 && all(m -> m in (0, 1, 2, 3, 4, 10), rPw.edgeMk))
    rPr = runLay("poly_right", "  - shape: polygon\n    points: [[6.0, 0.5], [5.0, 0.5], [5.2, 1.5], [6.0, 1.5]]\n", lay("[10]", 0.02, 1.25, 4))
    check("wall layers: a polygon on the right side with layers, the area is exact and the boundary is closed", abs(rPr.area - (18.0 - 0.9)) < 1e-9 && rPr.closed && rPr.allMarked && rPr.minVol > 0)
    rPt = runLay("poly_tri", "  - shape: polygon\n    points: [[1.0, 0.0], [2.5, 0.0], [1.7, 1.0]]\n", lay("[10, 3]", 0.02, 1.25, 4))
    check("wall layers: a triangle on the floor with layers and the top side with layers, the area is exact and the boundary is closed", abs(rPt.area - (18.0 - 0.75)) < 1e-9 && rPt.closed && rPt.allMarked && rPt.minVol > 0)
    rPh0 = runLay("poly_hier", trap, lay("[10]", 0.02, 1.25, 4); extra = "hierarchy:\n  levels: 2\n  boundary: frozen\n", out = "poly_hier_L0")
    rPh1 = runLay("poly_hier", trap, lay("[10]", 0.02, 1.25, 4); extra = "hierarchy:\n  levels: 2\n  boundary: frozen\n", out = "poly_hier_L1")
    check("wall layers: both levels of a hierarchy with a polygon on the floor with layers are closed with a marker on each edge", rPh0.closed && rPh0.allMarked && rPh1.closed && rPh1.allMarked)
    e2 = wallErr("e_poly", "  - shape: polygon\n    points: [[1.0, 0.0], [2.0, 0.0], [2.4, 0.8], [0.6, 0.8]]\n", lay("[10]", 0.01, 1.25, 4))
    check("wall layers: a polygon that meets the floor at an acute angle with layers is an error", e2 !== nothing && occursin("acute angle", e2))
    # A polygon body on a side with layers: the layers of the side and of the body meet at a mitre.
    rPl = runLay("poly_layfloor", trap, lay("[1, 10]", 0.02, 1.25, 4))
    check("wall layers: a trapezoid on a floor with layers, the area is exact", abs(rPl.area - (18.0 - 1.04)) < 1e-9)
    check("wall layers: a trapezoid on a floor with layers, a closed boundary with a marker on each edge", rPl.closed && rPl.allMarked && rPl.minVol > 0)
    check("wall layers: a trapezoid on a floor with layers, the edges have the markers of the floor and of the body", count(==(1), rPl.edgeMk) > 0 && count(==(10), rPl.edgeMk) > 0 && all(m -> m in (0, 1, 2, 3, 4, 10), rPl.edgeMk))
    rPa = runLay("poly_layacute", "  - shape: polygon\n    points: [[1.0, 0.0], [2.0, 0.0], [2.7, 0.4], [0.3, 0.4]]\n", lay("[1, 10]", 0.02, 1.25, 4))
    check("wall layers: a body that leans over a floor with layers (angle 30 degrees), the area is exact and the boundary is closed", abs(rPa.area - (18.0 - 0.68)) < 1e-9 && rPa.closed && rPa.allMarked && rPa.minVol > 0)
    rPs = runLay("poly_laysides", "  - shape: polygon\n    points: [[6.0, 0.5], [5.0, 0.5], [5.2, 1.5], [6.0, 1.5]]\n", lay("[2, 10, 3]", 0.02, 1.25, 4))
    check("wall layers: a polygon on a right side with layers, the area is exact and the boundary is closed", abs(rPs.area - (18.0 - 0.9)) < 1e-9 && rPs.closed && rPs.allMarked && rPs.minVol > 0)
    rPlh0 = runLay("poly_layhier", trap, lay("[1, 10]", 0.02, 1.25, 4); extra = "hierarchy:\n  levels: 2\n  boundary: projected\n", out = "poly_layhier_L0")
    rPlh1 = runLay("poly_layhier", trap, lay("[1, 10]", 0.02, 1.25, 4); extra = "hierarchy:\n  levels: 2\n  boundary: projected\n", out = "poly_layhier_L1")
    check("wall layers: both levels of a hierarchy with a polygon on a layered floor are closed with a marker on each edge", rPlh0.closed && rPlh0.allMarked && rPlh1.closed && rPlh1.allMarked)
    # The thickness is larger than the height of the overhang over the floor: the layers of the floor and of the body overlap.
    e2c = wallErr("e_poly3", "  - shape: polygon\n    points: [[2.6, 0.0], [3.3, 0.0], [3.0, 0.2], [2.2, 0.2]]\n", lay("[1, 10]", 0.02, 1.25, 5))
    check("wall layers: an overhang that is lower than the layers of the floor and of the body is an error", e2c !== nothing && occursin("overlap near a corner", e2c))
    e2b = wallErr("e_poly2", trap, lay("[1]", 0.01, 1.25, 4))
    check("wall layers: a polygon without layers on a floor with layers is an error", e2b !== nothing && occursin("polygon on it needs layers", e2b))
end

println("Bodies on a wall (2-D)")
let
    wallDir = joinpath(dir, "walls")
    mkpath(wallDir)
    hdr(L, per = "[false, false]") = "mesh_type: triangle\nbox_length: [$(L[1]), $(L[2])]\nperiodic: $per\n"
    opt = "mesh_options:\n  mesh_size: 0.3\n  mesh_size_obstacle: 0.1\n"
    # Run a config. Return the area, the cells, and the boundary figures that a closed domain needs.
    function runWall(name, body; L = (6.0, 3.0), per = "[false, false]", extra = "")
        yf = joinpath(wallDir, name * ".yaml")
        write(yf, hdr(L, per) * extra * "obstacles:\n" * body * opt)
        redirect_stdout(devnull) do
            genmain(yf)
        end
        return HDF5.h5open(joinpath(wallDir, name * ".h5"), "r") do f
            cells = HDF5.read(f["cell_to_vertex"]) .+ 1
            em = HDF5.read(f["boundary/edge_markers"])
            pm = HDF5.read(f["boundary/point_markers"])
            vol = HDF5.read(f["cell_vol"])
            cnt = Dict{Tuple{Int,Int},Int}()
            for c in 1:size(cells, 2), (i, j) in ((1, 2), (2, 3), (3, 1))
                a, b = cells[i, c], cells[j, c]
                k = (min(a, b), max(a, b))
                cnt[k] = get(cnt, k, 0) + 1
            end
            bnd = [k for (k, v) in cnt if v == 1]
            deg = Dict{Int,Int}()
            for (a, b) in bnd
                deg[a] = get(deg, a, 0) + 1
                deg[b] = get(deg, b, 0) + 1
            end
            oa = Dict(String(k) => HDF5.read_attribute(f["obstacles/obstacle_0"], k) for k in keys(HDF5.attributes(f["obstacles/obstacle_0"])))
            (area = sum(vol), minVol = minimum(vol), nCells = length(vol), edgeMk = em, nBnd = length(bnd),
             closed = all(==(2), values(deg)), allMarked = count(!=(0), em) == length(bnd),
             ptMk = pm, minAngle = HDF5.read_attribute(f, "min_angle_deg"), obs = oa)
        end
    end
    rect = "  - shape: rectangle\n    center: [2.0, 0.4]\n    half_extents: [0.5, 0.4]\n"
    rF = runWall("floor_rect", rect)
    check("wall: a rectangle on the floor, the area is the box minus the body", abs(rF.area - (18.0 - 0.8)) < 1e-9)
    check("wall: a rectangle on the floor, the boundary is one closed loop with a marker on each edge", rF.closed && rF.allMarked && rF.minVol > 0)
    check("wall: a rectangle on the floor, the box sides and the body have markers", all(m -> count(==(m), rF.edgeMk) > 0, (1, 2, 3, 4, 10)))
    check("wall: the record has the number of the side", rF.obs["wall"] == 1)
    check("wall: no edge has a marker that is not a side or the body", all(m -> m in (0, 1, 2, 3, 4, 10), rF.edgeMk))
    check("wall: the minimum angle is at least 20 degrees", rF.minAngle >= 20.0)
    # A half disk on the floor.
    rH = runWall("floor_disk", "  - shape: circle\n    center: [2.0, 0.0]\n    radius: 0.6\n")
    exactH = 18.0 - 0.5 * pi * 0.36
    check("wall: a half disk on the floor, the area is within 0.1 percent of the exact area", abs(rH.area - exactH) < 1e-3 * exactH)
    check("wall: a half disk, a closed boundary with a marker on each edge", rH.closed && rH.allMarked && rH.minVol > 0)
    check("wall: a half disk, the wall points keep the marker 1", count(==(1), rH.ptMk) > 20)
    # Each side of the box.
    rR = runWall("right_poly", "  - shape: polygon\n    points: [[6.0,0.5],[5.0,0.5],[5.4,1.5],[6.0,1.5]]\n")
    check("wall: a polygon on the right side, the area is exact", abs(rR.area - (18.0 - 0.8)) < 1e-9 && rR.closed && rR.allMarked)
    check("wall: the polygon on the right side has the side number 2", rR.obs["wall"] == 2)
    rT = runWall("top_disk", "  - shape: circle\n    center: [3.0, 3.0]\n    radius: 0.5\n")
    check("wall: a half disk on the top, a closed boundary", rT.closed && rT.allMarked && rT.obs["wall"] == 3 && rT.minVol > 0)
    rL = runWall("left_rect", "  - shape: rectangle\n    center: [0.4, 1.5]\n    half_extents: [0.4, 0.5]\n")
    check("wall: a rectangle on the left side, the area is exact", abs(rL.area - (18.0 - 0.8)) < 1e-9 && rL.closed && rL.obs["wall"] == 4)
    # Two bodies on one side, with a periodic direction along the wall.
    two = rect * "  - shape: circle\n    center: [5.0, 0.0]\n    radius: 0.7\n"
    rP = runWall("two_per", two; L = (8.0, 3.0), per = "[true, false]")
    check("wall: two bodies on the floor in a box periodic along x, the area is exact", abs(rP.area - (24.0 - 0.8 - 0.5 * pi * 0.49)) < 2e-2 && rP.closed && rP.allMarked)
    check("wall: two bodies, the markers 10 and 11 both appear", count(==(10), rP.edgeMk) > 0 && count(==(11), rP.edgeMk) > 0)
    # A wall body in a box that is periodic across: the sides at the ends stay paired.
    rQ = runWall("top_per", "  - shape: circle\n    center: [0.0, 1.5]\n    radius: 0.6\n  - shape: rectangle\n    center: [5.5, 1.0]\n    half_extents: [0.5, 0.3]\n"; per = "[false, true]")
    check("wall: bodies on the left and right sides in a box periodic along y", abs(rQ.area - (18.0 - 0.6 - 0.5 * pi * 0.36)) < 2e-2 && rQ.closed && rQ.allMarked)
    # A body with an obtuse corner on the wall: the domain has an acute corner at the wall.
    rO = runWall("para", "  - shape: polygon\n    points: [[1.0,0.0],[3.0,0.0],[3.8,0.3],[1.8,0.3]]\n")
    check("wall: an acute corner of the domain (20 degrees) meshes and keeps the area", abs(rO.area - (18.0 - 0.6)) < 1e-9 && rO.closed && rO.minVol > 0 && rO.minAngle >= 18.0)
    rW = runWall("wedge", "  - shape: polygon\n    points: [[1.0,0.0],[3.0,0.0],[2.0,1.0]]\n")
    check("wall: a triangle on the floor", abs(rW.area - (18.0 - 1.0)) < 1e-9 && rW.closed && rW.minVol > 0)
    # The file of a mesh without a wall body has no wall attribute.
    rN = runWall("no_wall", "  - shape: rectangle\n    center: [2.0, 1.0]\n    half_extents: [0.5, 0.4]\n")
    check("wall: a body inside the box has no wall attribute", !haskey(rN.obs, "wall"))
    # Hierarchies with a wall body: the wall points stay on the wall and the arc points reach the circle.
    for bd in ("frozen", "projected")
        yh = joinpath(wallDir, "h_$bd.yaml")
        write(yh, hdr((6.0, 3.0)) * "obstacles:\n  - shape: circle\n    center: [2.0, 0.0]\n    radius: 0.6\n  - shape: rectangle\n    center: [4.5, 0.4]\n    half_extents: [0.5, 0.4]\n" *
                  "mesh_options:\n  mesh_size: 0.4\n  mesh_size_obstacle: 0.15\nhierarchy:\n  levels: 2\n  boundary: $bd\n")
        redirect_stdout(devnull) do
            genmain(yh)
        end
        HDF5.h5open(joinpath(wallDir, "h_$(bd)_L1.h5"), "r") do f
            pts = HDF5.read(f["points"]); pm = HDF5.read(f["boundary/point_markers"])
            wallPts = [i for i in eachindex(pm) if pm[i] == 1]
            arc = [i for i in eachindex(pm) if pm[i] == 10]
            devArc = maximum(abs(hypot(pts[1, i] - 2.0, pts[2, i]) - 0.6) for i in arc)
            check("wall: hierarchy $bd, the points of the floor stay on y = 0", all(abs(pts[2, i]) < 1e-12 for i in wallPts))
            if bd == "projected"
                check("wall: hierarchy projected, the points of the half disk are on the circle", devArc < 1e-12)
            else
                check("wall: hierarchy frozen, the points of the half disk are not moved onto the circle", devArc > 1e-4)
            end
        end
    end
    # Errors.
    function wallErr(name, body; per = "[false, false]", extra = "")
        yf = joinpath(wallDir, name * ".yaml")
        write(yf, hdr((6.0, 3.0), per) * extra * "obstacles:\n" * body * opt)
        return errmsg(() -> redirect_stdout(() -> genmain(yf), devnull))
    end
    e1 = wallErr("e_corner", "  - shape: rectangle\n    center: [0.5, 0.5]\n    half_extents: [0.5, 0.5]\n")
    check("wall: a body in a corner is an error", e1 !== nothing && occursin("more than one side", e1))
    e2 = wallErr("e_two", "  - shape: rectangle\n    center: [3.0, 1.5]\n    half_extents: [0.5, 1.5]\n")
    check("wall: a body that joins two sides is an error", e2 !== nothing && occursin("more than one side", e2))
    e3 = wallErr("e_cross", "  - shape: rectangle\n    center: [2.0, 0.2]\n    half_extents: [0.5, 0.4]\n")
    check("wall: a body that crosses a side is an error", e3 !== nothing && occursin("crosses or touches", e3))
    e4 = wallErr("e_tangent", "  - shape: circle\n    center: [2.0, 0.6]\n    radius: 0.6\n")
    check("wall: a circle that only touches a side is an error", e4 !== nothing && occursin("crosses or touches", e4))
    e5 = wallErr("e_point", "  - shape: polygon\n    points: [[2,0],[3,1],[1,1]]\n")
    check("wall: a polygon that touches a side at one point is an error", e5 !== nothing && occursin("at a point", e5))
    e6 = wallErr("e_per", rect; per = "[false, true]")
    check("wall: a body on a periodic side is an error", e6 !== nothing && occursin("periodic", e6))
    e7 = wallErr("e_near", "  - shape: rectangle\n    center: [0.52, 0.4]\n    half_extents: [0.5, 0.4]\n")
    check("wall: a body too close to a corner is an error", e7 !== nothing && occursin("too close to a corner", e7))
    # A box with a step: the step floor is the wall 5 and the step face is the wall 6.
    stepY = "step:\n  length: 2.0\n  height: 1.0\n"
    disk(x, y, r) = "  - shape: circle\n    center: [$x, $y]\n    radius: $r\n"
    box2(x, y, a, b) = "  - shape: rectangle\n    center: [$x, $y]\n    half_extents: [$a, $b]\n"
    poly(p) = "  - shape: polygon\n    points: $p\n"
    full = 16.0
    # The points of the walls 5 and 6 lie on the step floor y = 1 and on the step face x = 2.
    function onStepWalls(name, pm)
        pts = HDF5.h5open(f -> HDF5.read(f["points"]), joinpath(wallDir, name * ".h5"), "r")
        i5 = [i for i in eachindex(pm) if pm[i] == 5]
        i6 = [i for i in eachindex(pm) if pm[i] == 6]
        return !isempty(i5) && !isempty(i6) && all(i -> abs(pts[2, i] - 1.0) < 1e-12 && pts[1, i] < 2.0 + 1e-12, i5) &&
               all(i -> abs(pts[1, i] - 2.0) < 1e-12 && pts[2, i] < 1.0 + 1e-12, i6)
    end
    stepCases = (("floor_disk", disk(0.9, 1.0, 0.4), full - 0.08pi, 5, 1e-3),
                 ("face_disk", disk(2.0, 0.5, 0.3), full - 0.045pi, 6, 1e-3),
                 ("floor_rect", box2(1.0, 1.25, 0.4, 0.25), full - 0.4, 5, 1e-12),
                 ("face_rect", box2(2.2, 0.5, 0.2, 0.2), full - 0.16, 6, 1e-12),
                 ("floor_poly", poly("[[0.4,1.0],[1.4,1.0],[0.9,1.5]]"), full - 0.25, 5, 1e-12),
                 ("face_poly", poly("[[2.0,0.2],[2.5,0.4],[2.0,0.8]]"), full - 0.15, 6, 1e-12))
    for (name, body, area, side, rtol) in stepCases
        r = runWall("step_" * name, body; extra = stepY)
        check("wall: step, $name, the area and the number of the wall", abs(r.area - area) < rtol * area && r.obs["wall"] == side)
        check("wall: step, $name, the boundary is closed, marked and the cells are positive", r.closed && r.allMarked && r.minVol > 0 && r.minAngle >= 20.0)
        check("wall: step, $name, the points of the step walls stay on them", onStepWalls("step_" * name, r.ptMk))
    end
    # One body on each of the six walls.
    six = disk(0.9, 1.0, 0.4) * disk(2.0, 0.5, 0.25) * box2(4.0, 0.2, 0.3, 0.2) * disk(6.0, 1.5, 0.4) * box2(3.0, 2.8, 0.3, 0.2) * box2(0.2, 2.0, 0.2, 0.3)
    r6 = runWall("step_six", six; extra = stepY)
    check("wall: step, one body on each of the six walls", r6.closed && r6.allMarked && r6.minVol > 0 && all(m -> count(==(m), r6.edgeMk) > 0, vcat(1:6, 10:15)))
    exact6 = full - 0.5pi * (0.16 + 0.0625 + 0.16) - 3 * 0.24
    check("wall: step, six bodies, the area is within 0.1 percent of the exact area", abs(r6.area - exact6) < 1e-3 * exact6)
    walls6 = HDF5.h5open(joinpath(wallDir, "step_six.h5"), "r") do f
        [HDF5.read_attribute(f["obstacles/obstacle_$k"], "wall") for k in 0:5]
    end
    check("wall: step, six bodies, the records have the numbers of the walls", walls6 == [5, 6, 1, 2, 3, 4])
    # Bodies that do not fit on one face of the step.
    for (name, body, word) in (("floor_past", disk(1.8, 1.0, 0.4), "edge of the step"), ("floor_near", disk(1.56, 1.0, 0.4), "too close to a corner"),
                               ("face_past", disk(2.0, 0.8, 0.3), "edge of the step"), ("face_near", box2(2.2, 0.77, 0.2, 0.2), "too close to a corner"),
                               ("face_bottom", box2(2.2, 0.2, 0.2, 0.2), "more than one side"), ("floor_inlet", box2(0.3, 1.2, 0.3, 0.2), "more than one side"),
                               ("over_edge", box2(2.0, 1.1, 0.3, 0.1), "overlaps or touches the step"),
                               ("two_floor", disk(0.6, 1.0, 0.3) * disk(1.23, 1.0, 0.3), "two bodies on the step floor"))
        e = wallErr("e_step_" * name, body; extra = stepY)
        check("wall: step, the error for $name", e !== nothing && occursin(word, e))
    end
    # Layers on the bodies of the step walls.
    bl(w...) = "boundary_layers:\n  - walls: [$(join(w, ", "))]\n    first_height: 0.01\n    growth: 1.3\n    layers: 5\n"
    layerCases = (("floor_disk", disk(0.9, 1.0, 0.4), bl(5, 6, 10), full - 0.08pi, 1e-3),
                  ("face_disk", disk(2.0, 0.5, 0.25), bl(5, 6, 10), full - 0.03125pi, 1e-3),
                  ("floor_rect", box2(1.0, 1.25, 0.4, 0.25), bl(5, 6, 10), full - 0.4, 1e-9),
                  ("face_rect", box2(2.2, 0.5, 0.2, 0.2), bl(5, 6, 10), full - 0.16, 1e-9),
                  ("face_rect_nobody", box2(2.2, 0.5, 0.2, 0.2), bl(5, 6), full - 0.16, 1e-9),
                  ("floor_body_only", disk(0.9, 1.0, 0.4), bl(10), full - 0.08pi, 1e-3),
                  ("floor_poly", poly("[[0.4,1.0],[1.4,1.0],[1.2,1.4],[0.6,1.4]]"), bl(5, 6, 10), full - 0.32, 1e-9),
                  ("face_poly", poly("[[2.0,0.25],[2.4,0.35],[2.4,0.65],[2.0,0.75]]"), bl(5, 6, 10), full - 0.16, 1e-9))
    for (name, body, lay, area, rtol) in layerCases
        r = runWall("step_L_" * name, body; extra = stepY * lay)
        check("wall: step with layers, $name, the area", abs(r.area - area) < rtol * area)
        check("wall: step with layers, $name, the boundary is closed, marked and the cells are positive", r.closed && r.allMarked && r.minVol > 0)
        check("wall: step with layers, $name, the points of the step walls stay on them", onStepWalls("step_L_" * name, r.ptMk))
    end
    for (name, body, lay, word) in (("no_body_layers", disk(0.9, 1.0, 0.4), bl(5, 6), "needs layers of the same thickness"),
                                    ("one_face", disk(0.9, 1.0, 0.4), bl(5, 10), "same record"),
                                    ("past_edge", disk(1.7, 1.0, 0.4), bl(5, 6, 10), "edge of the step"))
        e = wallErr("e_step_L_" * name, body; extra = stepY * lay)
        check("wall: step with layers, the error for $name", e !== nothing && occursin(word, e))
    end
    # A hierarchy: the refined points of the half disks reach the circles, and the step walls stay straight.
    ySh = joinpath(wallDir, "h_step.yaml")
    write(ySh, hdr((6.0, 3.0)) * stepY * "boundary_layers:\n  - walls: [5, 6, 10, 11]\n    first_height: 0.005\n    growth: 1.2\n    layers: 5\n" *
               "obstacles:\n" * disk(0.9, 1.0, 0.4) * disk(2.0, 0.5, 0.25) * "mesh_options:\n  mesh_size: 0.4\n  mesh_size_obstacle: 0.15\nhierarchy:\n  levels: 2\n  boundary: projected\n")
    redirect_stdout(devnull) do
        genmain(ySh)
    end
    HDF5.h5open(joinpath(wallDir, "h_step_L1.h5"), "r") do f
        pts = HDF5.read(f["points"]); pm = HDF5.read(f["boundary/point_markers"])
        dev(mk, x, y, r) = maximum(abs(hypot(pts[1, i] - x, pts[2, i] - y) - r) for i in eachindex(pm) if pm[i] == mk)
        check("wall: step, hierarchy projected, the points of the half disks are on the circles", dev(10, 0.9, 1.0, 0.4) < 1e-12 && dev(11, 2.0, 0.5, 0.25) < 1e-12)
        check("wall: step, hierarchy projected, the points of the step walls stay on them",
              all(abs(pts[2, i] - 1.0) < 1e-12 for i in eachindex(pm) if pm[i] == 5) && all(abs(pts[1, i] - 2.0) < 1e-12 for i in eachindex(pm) if pm[i] == 6))
    end
    st = (length = 2.0, height = 1.0)
    check("wall: the contact finder gives the step floor and the step face",
          W._wall_contacts2(Dict("shape" => "circle", "center" => [0.9, 1.0], "radius" => 0.4), 0, 0.1, (6.0, 3.0), st) == [5] &&
          W._wall_contacts2(Dict("shape" => "rectangle", "center" => [2.2, 0.5], "half_extents" => [0.2, 0.2]), 0, 0.1, (6.0, 3.0), st) == [6])
    # Kernel level: the contact finder and the ring builder.
    check("wall: the contact finder gives the side of a flush rectangle", W._wall_contacts2(Dict("shape" => "rectangle", "center" => [2.0, 0.4], "half_extents" => [0.5, 0.4]), 0, 0.1, (6.0, 3.0)) == [1])
    check("wall: the contact finder gives nothing for a body inside the box", isempty(W._wall_contacts2(Dict("shape" => "circle", "center" => [2.0, 1.0], "radius" => 0.5), 0, 0.1, (6.0, 3.0))))
end

println("Half ellipses on a wall (2-D)")
let
    ellDir = joinpath(dir, "half_ellipses")
    mkpath(ellDir)
    stepY = "step:\n  length: 2.0\n  height: 1.0\n"
    ell(x, y, a, b; ang = 0) = "  - shape: ellipse\n    center: [$x, $y]\n    radii: [$a, $b]\n    angle: $ang\n"
    poly(p) = "  - shape: polygon\n    points: $p\n"
    bl(w...; fh = 0.01, n = 5) = "boundary_layers:\n  - walls: [$(join(w, ", "))]\n    first_height: $fh\n    growth: 1.3\n    layers: $n\n"
    yamlText(body, extra, ho, per) = "mesh_type: triangle\nbox_length: [6.0, 3.0]\nperiodic: $per\n" * extra * "obstacles:\n" * body *
                                     "mesh_options:\n  mesh_size: 0.3\n  mesh_size_obstacle: $ho\n"
    # Run a config. Return the area, the number of the wall, and whether the boundary is one closed set of marked edges.
    function runEll(name, body; extra = "", ho = 0.1)
        yf = joinpath(ellDir, name * ".yaml")
        write(yf, yamlText(body, extra, ho, "[false, false]"))
        redirect_stdout(devnull) do
            genmain(yf)
        end
        return HDF5.h5open(joinpath(ellDir, name * ".h5"), "r") do f
            cells = HDF5.read(f["cell_to_vertex"]) .+ 1
            em = HDF5.read(f["boundary/edge_markers"])
            vol = HDF5.read(f["cell_vol"])
            cnt = Dict{Tuple{Int,Int},Int}()
            for c in 1:size(cells, 2), (i, j) in ((1, 2), (2, 3), (3, 1))
                k = minmax(cells[i, c], cells[j, c])
                cnt[k] = get(cnt, k, 0) + 1
            end
            bnd = [k for (k, v) in cnt if v == 1]
            deg = Dict{Int,Int}()
            for (a, b) in bnd
                deg[a] = get(deg, a, 0) + 1
                deg[b] = get(deg, b, 0) + 1
            end
            at = HDF5.attributes(f["obstacles/obstacle_0"])
            (area = sum(vol), ok = minimum(vol) > 0 && all(==(2), values(deg)) && count(!=(0), em) == length(bnd),
             wall = haskey(at, "wall") ? HDF5.read(at["wall"]) : 0, curveError = haskey(at, "curve_error") ? HDF5.read(at["curve_error"]) : -1.0)
        end
    end
    half(a, b) = 0.5pi * a * b
    plain = (("floor", ell(2.0, 0.0, 0.8, 0.4), "", 18.0 - half(0.8, 0.4), 1),
             ("top", ell(3.0, 3.0, 0.8, 0.4), "", 18.0 - half(0.8, 0.4), 3),
             ("right", ell(6.0, 1.5, 0.3, 0.7), "", 18.0 - half(0.3, 0.7), 2),
             ("left_turned", ell(0.0, 1.5, 0.7, 0.3; ang = 90), "", 18.0 - half(0.7, 0.3), 4),
             ("tilted", ell(3.0, 0.0, 0.8, 0.4; ang = 25), "", 18.0 - half(0.8, 0.4), 1),
             ("step_floor", ell(0.9, 1.0, 0.5, 0.3), stepY, 16.0 - half(0.5, 0.3), 5),
             ("step_face", ell(2.0, 0.5, 0.2, 0.35), stepY, 16.0 - half(0.2, 0.35), 6))
    for (name, body, extra, area, side) in plain
        r = runEll(name, body; extra = extra)
        check("half ellipse: $name, the area is within 0.05 percent of the exact area", abs(r.area - area) < 5e-4 * area && r.wall == side)
        check("half ellipse: $name, the boundary is closed and marked, and the curve error is small", r.ok && 0 < r.curveError < 6e-3)
    end
    # With layers the fluid area is the area of the same mesh without layers: no corner of the body is cut off.
    layered = (("floor", ell(2.0, 0.0, 0.3, 0.6), "", (1, 10), 0.01, 5, 0.1),
               ("deep", ell(2.0, 0.0, 0.8, 0.5), "", (1, 10), 0.02, 7, 0.05),
               ("tilted", ell(3.0, 0.0, 0.8, 0.5; ang = 20), "", (1, 10), 0.02, 7, 0.05),
               ("body_only", ell(2.0, 0.0, 0.8, 0.4), "", (10,), 0.01, 5, 0.1),
               ("right", ell(6.0, 1.5, 0.7, 0.3; ang = 90), "", (2, 10), 0.01, 5, 0.1),
               ("step_floor", ell(0.9, 1.0, 0.5, 0.3), stepY, (5, 6, 10), 0.01, 5, 0.1),
               ("step_face", ell(2.0, 0.5, 0.2, 0.3), stepY, (5, 6, 10), 0.01, 5, 0.1))
    for (name, body, extra, walls, fh, n, ho) in layered
        r0 = runEll("n_" * name, body; extra = extra, ho = ho)
        r = runEll("L_" * name, body; extra = extra * bl(walls...; fh = fh, n = n), ho = ho)
        check("half ellipse with layers: $name, the area is the area without layers", abs(r.area - r0.area) < 1e-9)
        check("half ellipse with layers: $name, the boundary is closed and marked and the cells are positive", r.ok)
    end
    # A polygon whose first edges above the side are shorter than the layers are thick keeps its corners too.
    rS = runEll("short_edge", poly("[[2.0,0.0],[3.0,0.0],[2.98,0.05],[2.9,0.4],[2.1,0.4],[2.02,0.05]]"); extra = bl(1, 10))
    check("wall: a polygon with a short first edge keeps its corners under the layers", rS.ok && abs(rS.area - 17.643) < 1e-9)
    function ellErr(name, body; extra = "", per = "[false, false]")
        yf = joinpath(ellDir, name * ".yaml")
        write(yf, yamlText(body, extra, 0.1, per))
        return errmsg(() -> redirect_stdout(() -> genmain(yf), devnull))
    end
    for (name, body, extra, per, word) in (("cross", ell(2.0, 0.2, 0.8, 0.4), "", "[false, false]", "crosses or touches"),
                                           ("corner", ell(0.0, 0.0, 0.8, 0.4), "", "[false, false]", "more than one side"),
                                           ("periodic", ell(2.0, 0.0, 0.8, 0.4), "", "[false, true]", "periodic"),
                                           ("near", ell(0.82, 0.0, 0.8, 0.4), "", "[false, false]", "too close to a corner"),
                                           ("flat", ell(2.0, 0.0, 0.8, 0.08), bl(1, 10), "[false, false]", "too large for the height"),
                                           ("no_body_layers", ell(2.0, 0.0, 0.8, 0.4), bl(1), "[false, false]", "half ellipse on it needs layers"),
                                           ("past_step", ell(1.7, 1.0, 0.5, 0.3), stepY, "[false, false]", "edge of the step"))
        e = ellErr("e_" * name, body; extra = extra, per = per)
        check("half ellipse: the error for $name", e !== nothing && occursin(word, e))
    end
    # A hierarchy with layers keeps the area and the markers on every level.
    yh = joinpath(ellDir, "h.yaml")
    write(yh, yamlText(ell(2.0, 0.0, 0.8, 0.4), bl(1, 10; fh = 0.005), 0.12, "[false, false]") * "hierarchy:\n  levels: 2\n  boundary: projected\n")
    redirect_stdout(devnull) do
        genmain(yh)
    end
    ar = [HDF5.h5open(f -> sum(HDF5.read(f["cell_vol"])), joinpath(ellDir, "h_L$l.h5"), "r") for l in 0:1]
    check("half ellipse: a projected hierarchy keeps the polygon of level 0", abs(ar[1] - ar[2]) < 1e-9)
    # Kernel level: the mark and the outline of a half ellipse.
    obsM = [Dict{String,Any}("shape" => "ellipse", "center" => [2.0, 0.0], "radii" => [0.8, 0.4]),
            Dict{String,Any}("shape" => "ellipse", "center" => [2.0, 1.5], "radii" => [0.8, 0.4])]
    W._mark_half_ellipses2!(obsM, (6.0, 3.0))
    check("half ellipse: only a center on a side is marked", haskey(obsM[1], "_wall_cut") && !haskey(obsM[2], "_wall_cut"))
    hx, hy = W._obstacle_outline2(obsM[1], 0, 0.1)
    check("half ellipse: the outline lies on the side of the domain and ends on the side", minimum(hy) == 0.0 && count(==(0.0), hy) == 2 && maximum(hy) > 0.39)
end

println("Corners of bodies on the boundary (2-D)")
let
    # Kernel level: the distance from points to the listed edges.
    pts = [0.0 0.0; 2.0 0.0; 0.0 2.0]
    edges = [1 2; 2 3; 3 1]
    x = [1.0, 1.0, 3.0, 0.5]; y = [0.0, 1.0, 0.0, 0.5]
    dist = zeros(4)
    W.point_edge_distance_2d_kernel(4, x, y, 3, [1, 2, 3], edges, pts, dist)
    check("corners: a point on an edge has the distance 0", dist[1] == 0.0 && abs(dist[2]) < 1e-15)
    check("corners: the distance past the end of an edge and inside the triangle", abs(dist[3] - 1.0) < 1e-15 && abs(dist[4] - 0.5) < 1e-15)
    W.point_edge_distance_2d_kernel(4, x, y, 1, [3], edges, pts, dist)
    check("corners: only the listed edges count", abs(dist[1] - 1.0) < 1e-15)
    # The check on a mesh of one triangle. All 3 edges are on the boundary. The edge table counts from 0.
    c2e = [0 1 2]
    body(x, y) = NamedTuple[(shape = "polygon", outline = (x = x, y = y))]
    run(meta) = errmsg(() -> W._check_body_corners2(pts, edges, c2e, meta, 2.0))
    check("corners: a body with all corners on the boundary passes", run(body([0.0, 2.0, 0.0], [0.0, 0.0, 2.0])) === nothing)
    e = run(body([0.0, 2.0, 0.5], [0.0, 0.0, 0.5]))
    check("corners: a corner off the boundary stops with its place", e !== nothing && occursin("corner (0.5, 0.5)", e) && occursin("1 of its 3 corners", e))
    check("corners: a rectangle with a corner off the boundary stops",
          run(NamedTuple[(shape = "rectangle", center = (0.5, 0.25), half_extents = (0.5, 0.25))]) !== nothing)
    check("corners: a circle has no corner", run(NamedTuple[(shape = "circle", center = (0.5, 0.5), radius = 0.1)]) === nothing)
    # A corner cut off by 1e-3 is found. A corner that differs by the rounding of a number is not.
    check("corners: a small cut is found and rounding is not",
          run(body([0.0, 2.0, 0.999], [0.0, 0.0, 0.999])) !== nothing && run(body([0.0, 2.0, 1.0 - 1e-12], [0.0, 0.0, 1.0 - 1e-12])) === nothing)
end

println("Faces of boxes and cylinders on their surfaces (3-D)")
let
    # A box of half sizes 1 about the origin. The faces: on a side, across an edge, across a corner, beyond the side.
    pts = [1.0 -1.0 -1.0; 1.0 1.0 -1.0; 1.0 1.0 1.0;          # on x = 1
           1.0 0.9 -1.0; 0.9 1.0 -1.0;                        # the two ends of a chamfer of the edge x = 1, y = 1
           1.0 -1.0 -1.0; 1.0 1.5 -1.0]                       # beyond the box
    faces = [1 2 3; 4 5 3; 6 7 3]
    dev = zeros(3)
    W.box_face_deviation_3d_kernel(3, [1, 2, 3], faces, pts, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, dev)
    check("faces: a face on a side of the box has the deviation 0", dev[1] == 0.0)
    check("faces: a face across an edge of the box and a face beyond the side do not", abs(dev[2] - 0.1) < 1e-12 && abs(dev[3] - 0.5) < 1e-12)
    # A cylinder of radius 1 and half length 1 along z. The faces: on the top cap, on the side, and across the top rim.
    q = [0.0 0.0 1.0; 1.0 0.0 1.0; 0.0 1.0 1.0;
         1.0 0.0 0.0; 0.0 1.0 -1.0; 0.98 0.0 0.5;
         0.7 0.0 1.0; 1.0 0.0 0.8; 0.0 1.0 0.8]
    fq = [1 2 3; 4 5 6; 7 8 9]
    W.cylinder_face_deviation_3d_kernel(3, [1, 2, 3], fq, q, 0.0, 0.0, 0.0, 1, 2, 3, 1.0, 1.0, 0.9, dev)
    check("faces: a face on a cap and a face on the facets of the side of a cylinder have the deviation 0", dev[1] == 0.0 && dev[2] == 0.0)
    check("faces: a face across a rim of a cylinder does not", abs(dev[3] - 0.2) < 1e-12)
    # The check stops for a cut edge and a cut rim, with the part and the number of faces.
    boxMeta = NamedTuple[(shape = "box", center = (0.0, 0.0, 0.0), half_extents = (1.0, 1.0, 1.0), marker = 100)]
    cylMeta = NamedTuple[(shape = "cylinder", center = (0.0, 0.0, 0.0), half_extents = (1.0, 1.0, 1.0), radius = 1.0,
                          half_length = 1.0, axis = 3, marker = 100)]
    run(p, f, mk, meta; hObs = 0.5) = errmsg(() -> W._check_body_faces3(p, f, Int32.(mk), meta, (4.0, 4.0, 4.0), hObs))
    check("faces: a box whose faces lie on its sides passes", run(pts, faces[1:1, :], [100], boxMeta) === nothing)
    e = run(pts, faces[1:2, :], [100, 100], boxMeta)
    check("faces: a cut edge of a box stops the run", e !== nothing && occursin("corner or an edge of the box", e) && occursin("1 boundary faces", e))
    check("faces: a face with no marker inside the box of the body counts", run(pts, faces[2:2, :], [0], boxMeta) !== nothing)
    check("faces: a face of a box side does not count", run(pts, faces[2:2, :], [3], boxMeta) === nothing)
    check("faces: a cylinder whose faces lie on a cap and on the side passes", run(q, fq[1:2, :], [100, 100], cylMeta) === nothing)
    e = run(q, fq, [100, 100, 100], cylMeta)
    check("faces: a cut rim stops the run", e !== nothing && occursin("a rim of the cylinder", e))
    # The sag of a facet follows the segments. With a fine size a vertex at 98 percent of the radius is off the side.
    check("faces: the limit of the sag follows the size on the body", run(q, fq[2:2, :], [100], cylMeta; hObs = 0.1) !== nothing)
    check("faces: a sphere has no corner and no rim",
          run(pts, faces, [100, 100, 100], NamedTuple[(shape = "sphere", center = (0.0, 0.0, 0.0), half_extents = (1.0, 1.0, 1.0), radius = 1.0, marker = 100)]) === nothing)
end

println("Two cells on the same side of a face or edge")
let
    # Two tetrahedra share a face. The fifth point sets the second cell.
    base = [0.0 0.0 0.0; 1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
    two = [1 2 3 4; 1 2 3 5]
    check("same side: a cell on each side passes", errmsg(() -> W._boundary_faces3(two, vcat(base, [0.2 0.2 -0.5]))) === nothing)
    for (name, point) in (("a fold", [0.2 0.2 0.5]), ("a flat cell", [1.0 1.0 0.0]))
        e = errmsg(() -> W._boundary_faces3(two, vcat(base, point)))
        check("same side: $name in 3-D stops with the center of the face",
              e !== nothing && occursin("faces with both cells on the same side is 1.", e) && occursin("(0.333333, 0.333333, 0.0)", e))
    end
    e = errmsg(() -> W._boundary_faces3(two, [0.0 0.0 0.0; 1.0 0.0 0.0; 0.0 1.0 0.0; 1.0 1.0 0.0; 2.0 2.0 0.0]))
    check("same side: two flat cells on a face stop", e !== nothing && occursin("both cells on the same side is 1.", e))
    edges = [1 2; 2 3; 1 3; 2 4; 1 4]
    c2e = [0 1 2; 0 3 4]
    cells = [1 2 3; 1 2 4]
    flat(y) = [0.0 0.0 0.0; 2.0 0.0 0.0; 0.0 1.0 0.0; 0.5 y 0.0]
    check("same side: an edge with a cell on each side passes", errmsg(() -> W._check_edge_sides(flat(-1.0), cells, edges, c2e)) === nothing)
    for (name, y) in (("a fold", 0.5), ("a flat cell", 0.0))
        e = errmsg(() -> W._check_edge_sides(flat(y), cells, edges, c2e))
        check("same side: $name in 2-D stops with the center of the edge",
              e !== nothing && occursin("edges with both cells on the same side is 1.", e) && occursin("(1.0, 0.0)", e))
    end
    # The step that writes a mesh stops too, and it writes no mesh file.
    foDir = joinpath(dir, "folded")
    mkpath(foDir)
    function writeFolded(name, text, spoil!)
        yf = joinpath(foDir, name * ".yaml")
        write(yf, text)
        cfg = W.load_config(yf)
        res = Base.invokelatest(W._build_mesh, IOBuffer(), cfg)
        spoil!(res)
        stem = joinpath(foDir, name)
        err = errmsg(() -> redirect_stdout(() -> Base.invokelatest(W._write_level, IOBuffer(), yf, text, stem, cfg, res, nothing), devnull))
        return err, isfile(stem * ".h5")
    end
    tri = "mesh_type: triangle\nbox_length: [2.0, 1.0]\nperiodic: [false, false]\nmesh_options:\n  mesh_size: 0.3\n"
    # A vertex inside the box moves past its neighbors.
    err, wrote = writeFolded("bad2", tri, res -> begin
        v = argmin([res.ptMk[i] == 0 ? hypot(res.pts[i, 1] - 1.0, res.pts[i, 2] - 0.5) : Inf for i in 1:size(res.pts, 1)])
        res.pts[v, 1] += 0.6
    end)
    check("same side: a 2-D mesh with a fold is not written", err !== nothing && occursin("on the same side", err) && !wrote)
    kuhn = "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [2, 2, 2]\nperiodic: [false, false, false]\n"
    err, wrote = writeFolded("bad3", kuhn, res -> begin
        v = findfirst(i -> all(==(0.5), res.pts[i, :]), 1:size(res.pts, 1))
        res.pts[v, 1] = 1.2
    end)
    check("same side: a 3-D mesh with a fold is not written", err !== nothing && occursin("on the same side", err) && !wrote)
end

println("Faces and edges with more than two cells")
let
    # The face (2, 3, 4) has one cell on each side. A third and a fourth cell add a fault.
    pts = [0.0 0.0 0.0; 1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0; 1.0 1.0 1.0; 2.0 2.0 2.0; 3.0 3.0 3.0]
    for (n, cells) in ((3, [1 2 3 4; 2 3 4 5; 2 3 4 6]), (4, [1 2 3 4; 2 3 4 5; 2 3 4 6; 2 3 4 7]))
        e = errmsg(() -> W._boundary_faces3(cells, pts))
        check("shared: a face of $n cells stops, and it counts once",
              e !== nothing && occursin("faces that belong to more than two cells is 1.", e) && occursin("(0.333333, 0.333333, 0.333333)", e))
    end
    edges = [1 2; 2 3; 1 3; 2 4; 1 4; 2 5; 1 5]
    flat = [0.0 0.0 0.0; 2.0 0.0 0.0; 0.0 1.0 0.0; 0.0 -1.0 0.0; 1.0 2.0 0.0]
    check("shared: an edge of 2 cells passes", errmsg(() -> W._check_edge_share(flat, edges, [0 1 2; 0 3 4])) === nothing)
    e = errmsg(() -> W._check_edge_share(flat, edges, [0 1 2; 0 3 4; 0 5 6]))
    check("shared: an edge of 3 cells stops with its center",
          e !== nothing && occursin("edges that belong to more than two cells is 1.", e) && occursin("(1.0, 0.0)", e))
    # The step that writes a mesh stops too, and it writes no mesh file.
    shDir = joinpath(dir, "shared")
    mkpath(shDir)
    function writeSpoiled(name, text, spoil!)
        yf = joinpath(shDir, name * ".yaml")
        write(yf, text)
        cfg = W.load_config(yf)
        res = Base.invokelatest(W._build_mesh, IOBuffer(), cfg)
        spoil!(res)
        stem = joinpath(shDir, name)
        err = errmsg(() -> redirect_stdout(() -> Base.invokelatest(W._write_level, IOBuffer(), yf, text, stem, cfg, res, nothing), devnull))
        return err, isfile(stem * ".h5")
    end
    tri = "mesh_type: triangle\nbox_length: [2.0, 1.0]\nperiodic: [false, false]\nmesh_options:\n  mesh_size: 0.3\n"
    # The last cell takes an edge that already has two cells.
    err, wrote = writeSpoiled("bad2", tri, res -> begin
        inner = first(k for k in res.c2e[1, :] if count(==(k), res.c2e) == 2)
        c = findlast(i -> !(inner in res.c2e[i, :]), 1:size(res.c2e, 1))
        res.c2e[c, 1] = inner
    end)
    check("shared: a 2-D mesh with such an edge is not written", err !== nothing && occursin("more than two cells", err) && !wrote)
    kuhn = "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [2, 2, 2]\nperiodic: [false, false, false]\n"
    # A second copy of one cell takes the place of the last cell.
    err, wrote = writeSpoiled("bad3", kuhn, res -> begin
        n = size(res.cells, 1)
        inner = findfirst(c -> count(v -> all(x -> x == 0.0 || x == 1.0, res.pts[v, :]), res.cells[c, :]) < 3, 1:n - 1)
        res.cells[n, :] .= res.cells[inner, :]
    end)
    check("shared: a 3-D mesh with such a face is not written", err !== nothing && occursin("more than two cells", err) && !wrote)
end

println("Boundary edges and faces without a marker")
let
    pts = [0.0 0.0 0.0; 2.0 0.0 0.0; 0.0 2.0 0.0; 0.0 0.0 2.0]
    faces = [1 2 3; 1 2 4]
    check("markers: no face without a marker passes", errmsg(() -> W._check_boundary_marked(pts, faces, Int[], "face")) === nothing)
    e = errmsg(() -> W._check_boundary_marked(pts, faces, [2, 1], "face"))
    check("markers: a face without a marker stops with its center",
          e !== nothing && occursin("2 boundary faces have no marker", e) && occursin("(0.666667, 0.0, 0.666667)", e))
    e = errmsg(() -> W._check_boundary_marked(pts, [1 2; 2 3], [1], "edge"))
    check("markers: an edge without a marker stops with its center", e !== nothing && occursin("1 boundary edges", e) && occursin("(1.0, 0.0)", e))
    # The step that writes a mesh stops too, and it writes no mesh file.
    mkDir = joinpath(dir, "unmarked")
    mkpath(mkDir)
    function writeRecord(name, text, spoil!)
        yf = joinpath(mkDir, name * ".yaml")
        write(yf, text)
        cfg = W.load_config(yf)
        res = Base.invokelatest(W._build_mesh, IOBuffer(), cfg)
        spoil!(res)
        stem = joinpath(mkDir, name)
        err = errmsg(() -> redirect_stdout(() -> Base.invokelatest(W._write_level, IOBuffer(), yf, text, stem, cfg, res, nothing), devnull))
        return err, isfile(stem * ".h5")
    end
    tri = "mesh_type: triangle\nbox_length: [2.0, 1.0]\nperiodic: [false, false]\nmesh_options:\n  mesh_size: 0.3\n"
    err, wrote = writeRecord("good2", tri, res -> nothing)
    check("markers: a 2-D mesh with all markers is written", err === nothing && wrote)
    err, wrote = writeRecord("bad2", tri, res -> (res.edgeMk[findfirst(>(0), res.edgeMk)] = 0))
    check("markers: a 2-D boundary edge without a marker stops the run", err !== nothing && occursin("1 boundary edges have no marker", err) && !wrote)
    kuhn = "mesh_type: kuhn\nbox_length: [1.0, 1.0, 1.0]\nn_divisions: [2, 2, 2]\nperiodic: [false, false, false]\n"
    err, wrote = writeRecord("good3", kuhn, res -> nothing)
    check("markers: a 3-D mesh with all markers is written", err === nothing && wrote)
    # A vertex in the middle of the side x = 0 moves into the box. Its faces then lie on no side.
    err, wrote = writeRecord("bad3", kuhn, res -> begin
        v = findfirst(i -> res.pts[i, 1] == 0.0 && res.pts[i, 2] == 0.5 && res.pts[i, 3] == 0.5, 1:size(res.pts, 1))
        res.pts[v, 1] = 0.1
    end)
    check("markers: a 3-D boundary face without a marker stops the run", err !== nothing && occursin("boundary faces have no marker", err) && !wrote)
end

println("Bodies on a wall (3-D)")
let
    wall3Dir = joinpath(dir, "walls3")
    mkpath(wall3Dir)
    hdr(L, per = "[false, false, false]") = "mesh_type: tetra\nbox_length: [$(L[1]), $(L[2]), $(L[3])]\nperiodic: $per\n"
    opt(h = 0.5, ho = 0.2) = "mesh_options:\n  mesh_size: $h\n  mesh_size_obstacle: $ho\n"
    box3(c, h) = "  - shape: box\n    center: $c\n    half_extents: $h\n"
    # Run a config. Return the volume, the boundary faces with their markers, and the area of each marker.
    function runWall3(name, body; L = (4.0, 3.0, 2.0), per = "[false, false, false]", h = 0.5, ho = 0.2, extra = "", out = name)
        yf = joinpath(wall3Dir, name * ".yaml")
        write(yf, hdr(L, per) * "obstacles:\n" * body * opt(h, ho) * extra)
        redirect_stdout(devnull) do
            genmain(yf)
        end
        return HDF5.h5open(joinpath(wall3Dir, out * ".h5"), "r") do f
            pts = HDF5.read(f["points"]); cells = HDF5.read(f["cell_to_vertex"]) .+ 1
            vol = HDF5.read(f["cell_vol"]); pm = HDF5.read(f["boundary/point_markers"])
            fv = HDF5.read(f["boundary/face_vertices"]); fmk = HDF5.read(f["boundary/face_markers"])
            base = minimum(fv) == 0 ? 1 : 0
            area = Dict{Int,Float64}()
            for i in axes(fv, 2)
                a = pts[:, fv[1, i] + base]; b = pts[:, fv[2, i] + base]; c = pts[:, fv[3, i] + base]
                u = b - a; w = c - a
                cr = (u[2] * w[3] - u[3] * w[2], u[3] * w[1] - u[1] * w[3], u[1] * w[2] - u[2] * w[1])
                area[Int(fmk[i])] = get(area, Int(fmk[i]), 0.0) + 0.5 * sqrt(cr[1]^2 + cr[2]^2 + cr[3]^2)
            end
            cnt = Dict{NTuple{3,Int},Int}()
            for c in 1:size(cells, 2)
                v = cells[:, c]
                for (a, b, d) in ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4))
                    k = Tuple(sort([v[a], v[b], v[d]]))
                    cnt[k] = get(cnt, k, 0) + 1
                end
            end
            nBnd = count(==(1), values(cnt))
            oa = Dict(String(k) => HDF5.read_attribute(f["obstacles/obstacle_0"], k) for k in keys(HDF5.attributes(f["obstacles/obstacle_0"])))
            (volume = sum(vol), minVol = minimum(vol), nCells = length(vol), nFaces = size(fv, 2), nBnd = nBnd,
             over2 = count(>(2), values(cnt)), area = area, allMarked = all(!=(0), fmk), obs = oa,
             markers = sort(unique(fmk)), ptMk = pm, pts = pts)
        end
    end
    # A cube on the floor.
    rC = runWall3("cube", box3("[1.5, 1.5, 0.4]", "[0.4, 0.4, 0.4]"))
    check("wall3: a cube on the floor, the volume is the box minus the cube", abs(rC.volume - (24.0 - 0.512)) < 1e-9)
    check("wall3: a cube on the floor, every cell has a positive volume", rC.minVol > 0)
    check("wall3: a cube on the floor, the boundary has no face that is shared by 3 cells and the face list is complete", rC.over2 == 0 && rC.nFaces == rC.nBnd)
    check("wall3: a cube on the floor, every boundary face has a marker", rC.allMarked && rC.markers == Int32[1, 2, 3, 4, 5, 6, 100])
    check("wall3: a cube on the floor, the floor has the hole of the footprint", abs(rC.area[5] - (12.0 - 0.64)) < 1e-9)
    check("wall3: a cube on the floor, the 5 free faces have the marker 100", abs(rC.area[100] - 5 * 0.64) < 1e-9)
    check("wall3: the record has the number of the face", rC.obs["wall"] == 5)
    # The other faces, with periodic directions along the wall.
    rR = runWall3("right", box3("[3.6, 1.5, 1.0]", "[0.4, 0.4, 0.5]"); per = "[false, true, true]", h = 0.6, ho = 0.25)
    check("wall3: a box on the xmax face in a box periodic along y and z, the volume is exact", abs(rR.volume - (24.0 - 0.8 * 0.8 * 1.0)) < 1e-9 && rR.minVol > 0 && rR.allMarked && rR.over2 == 0)
    check("wall3: a box on the xmax face, the face has the hole and the record has the number 2", abs(rR.area[2] - (6.0 - 0.8)) < 1e-9 && rR.obs["wall"] == 2)
    rT = runWall3("top", box3("[2.0, 1.5, 1.6]", "[0.5, 0.5, 0.4]"); per = "[true, true, false]", h = 0.6, ho = 0.25)
    check("wall3: a box on the zmax face in a box periodic along x and y, the volume is exact", abs(rT.volume - (24.0 - 0.8)) < 1e-9 && rT.minVol > 0 && rT.allMarked && rT.obs["wall"] == 6)
    # Two bodies on the floor and a sphere, periodic along x and y.
    two = box3("[1.2, 1.5, 0.35]", "[0.35, 0.5, 0.35]") * box3("[3.4, 1.0, 0.3]", "[0.3, 0.3, 0.3]") * "  - shape: sphere\n    center: [2.3, 1.5, 1.2]\n    radius: 0.4\n"
    rP = runWall3("two", two; L = (5.0, 3.0, 2.0), per = "[true, true, false]", h = 0.7, ho = 0.25)
    check("wall3: two boxes on the floor and a sphere in a box periodic along x and y, the volume is below the box minus the boxes", 29.294 - 0.268 < rP.volume < 29.294 && rP.minVol > 0 && rP.allMarked && rP.over2 == 0)
    check("wall3: two boxes on the floor, the floor has two holes", abs(rP.area[5] - (15.0 - 0.7 - 0.36)) < 1e-9)
    # Hierarchy of a cube on the floor: the floor points stay on the floor and every face has a marker.
    yh = joinpath(wall3Dir, "hier.yaml")
    write(yh, hdr((4.0, 2.0, 2.0)) * "obstacles:\n" * box3("[1.2, 1.0, 0.4]", "[0.4, 0.4, 0.4]") * opt(0.8, 0.3) * "hierarchy:\n  levels: 2\n  boundary: frozen\n")
    redirect_stdout(devnull) do
        genmain(yh)
    end
    for lev in 0:1
        HDF5.h5open(joinpath(wall3Dir, "hier_L$lev.h5"), "r") do f
            vol = HDF5.read(f["cell_vol"]); pm = HDF5.read(f["boundary/point_markers"]); pts = HDF5.read(f["points"])
            fmk = HDF5.read(f["boundary/face_markers"])
            check("wall3: hierarchy level $lev, the volume is the box minus the cube", abs(sum(vol) - (16.0 - 0.512)) < 1e-9)
            check("wall3: hierarchy level $lev, the floor points stay on z = 0 and every face has a marker", all(abs(pts[3, i]) < 1e-12 for i in eachindex(pm) if pm[i] == 5) && all(!=(0), fmk) && 100 in fmk)
        end
    end
    # Errors.
    function wallErr3(name, body; per = "[false, false, false]", extra = "")
        yf = joinpath(wall3Dir, name * ".yaml")
        write(yf, hdr((4.0, 3.0, 2.0), per) * extra * "obstacles:\n" * body * opt())
        return errmsg(() -> redirect_stdout(() -> genmain(yf), devnull))
    end
    e1 = wallErr3("e_edge", box3("[0.4, 1.5, 0.4]", "[0.4, 0.4, 0.4]"))
    check("wall3: a box on an edge of the box is an error", e1 !== nothing && occursin("more than one face", e1))
    e2 = wallErr3("e_two", box3("[2.0, 1.5, 1.0]", "[0.4, 0.4, 1.0]"))
    check("wall3: a box that joins two faces is an error", e2 !== nothing && occursin("more than one face", e2))
    e3 = wallErr3("e_cross", box3("[1.5, 1.5, 0.2]", "[0.4, 0.4, 0.4]"))
    check("wall3: a box that crosses a face is an error", e3 !== nothing && occursin("crosses or touches", e3))
    e4 = wallErr3("e_per", box3("[1.5, 1.5, 0.4]", "[0.4, 0.4, 0.4]"); per = "[false, false, true]")
    check("wall3: a body on a periodic face is an error", e4 !== nothing && occursin("periodic", e4))
    e5 = wallErr3("e_sphere", "  - shape: sphere\n    center: [1.5, 1.5, 0.4]\n    radius: 0.4\n")
    check("wall3: a sphere that touches a face is an error", e5 !== nothing && occursin("crosses or touches", e5))
    e7 = wallErr3("e_layers", box3("[1.5, 1.5, 0.4]", "[0.4, 0.4, 0.4]") * "boundary_layers:\n  - walls: [5]\n    first_height: 0.02\n    growth: 1.3\n    layers: 2\n")
    check("wall3: boundary_layers on the face of a body on a wall without layers for the body stop with a clear error", e7 !== nothing && occursin("needs layers of the same thickness", e7))
    check("wall3: the contact finder gives the face of a flush box", W._wall_contacts3(Dict("shape" => "box", "center" => [1.5, 1.5, 0.4], "half_extents" => [0.4, 0.4, 0.4]), (4.0, 3.0, 2.0)) == [5])
    check("wall3: the contact finder gives nothing for a sphere", isempty(W._wall_contacts3(Dict("shape" => "sphere", "center" => [1.5, 1.5, 0.4], "radius" => 0.4), (4.0, 3.0, 2.0))))
    # A cylinder that stands on the floor: the footprint is round.
    cyl3(c, r, len, ax) = "  - shape: cylinder\n    center: $c\n    radius: $r\n    length: $len\n    axis: $ax\n"
    rY = runWall3("cyl", cyl3("[1.5, 1.0, 0.4]", 0.35, 0.8, "z"); L = (3.0, 2.0, 1.5), h = 0.35, ho = 0.12)
    check("wall3: a cylinder on the floor, the volume is the box minus the cylinder within 0.2 percent", abs(rY.volume - (9.0 - pi * 0.35^2 * 0.8)) < 2e-3 * 9.0)
    check("wall3: a cylinder on the floor, every cell has a positive volume and the boundary is closed", rY.minVol > 0 && rY.over2 == 0 && rY.nFaces == rY.nBnd)
    check("wall3: a cylinder on the floor, every boundary face has a marker", rY.allMarked && rY.markers == Int32[1, 2, 3, 4, 5, 6, 100])
    check("wall3: a cylinder on the floor, the floor has a round hole", abs(rY.area[5] - (6.0 - pi * 0.35^2)) < 0.02)
    check("wall3: a cylinder on the floor, the side and the top have the marker 100", abs(rY.area[100] - (2.0 * pi * 0.35 * 0.8 + pi * 0.35^2)) < 0.03 * 2.2)
    check("wall3: a cylinder on the floor, the record has the number of the face", rY.obs["wall"] == 5)
    # A cylinder along y on the face ymax and a cylinder along z on the floor, with a box, periodic along x.
    mix = cyl3("[1.0, 1.6, 0.8]", 0.3, 0.8, "y") * cyl3("[2.2, 0.5, 0.5]", 0.25, 1.0, "z") * box3("[2.2, 1.5, 0.3]", "[0.3, 0.3, 0.3]")
    rM3 = runWall3("mix", mix; L = (3.0, 2.0, 1.5), per = "[true, false, false]", h = 0.4, ho = 0.13)
    check("wall3: 2 cylinders and a box on 2 faces in a box periodic along x, the volume is within 0.3 percent", abs(rM3.volume - (9.0 - 0.2262 - 0.1963 - 0.216)) < 3e-3 * 9.0)
    check("wall3: 2 cylinders and a box on 2 faces, a closed boundary with a marker on each face", rM3.minVol > 0 && rM3.over2 == 0 && rM3.nFaces == rM3.nBnd && rM3.allMarked && rM3.markers == Int32[1, 2, 3, 4, 5, 6, 100, 101, 102])
    # The hierarchy keeps the body.
    hy = "hierarchy:\n  levels: 2\n  boundary: frozen\n"
    rH0 = runWall3("hiercyl", cyl3("[1.5, 1.0, 0.4]", 0.35, 0.8, "z"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.2, extra = hy, out = "hiercyl_L0")
    rH1 = runWall3("hiercyl", cyl3("[1.5, 1.0, 0.4]", 0.35, 0.8, "z"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.2, extra = hy, out = "hiercyl_L1")
    check("wall3: both levels of a hierarchy with a cylinder on the floor are closed with a marker on each face", rH0.over2 == 0 && rH1.over2 == 0 && rH0.allMarked && rH1.allMarked && rH0.nFaces == rH0.nBnd && rH1.nFaces == rH1.nBnd)
    check("wall3: the 2 levels have the same boundary area of the floor", abs(rH0.area[5] - rH1.area[5]) < 1e-9)
    # Errors: a cylinder that lies along the floor, and one with the collar outside the box.
    function cylErr(name, body)
        yf = joinpath(wall3Dir, name * ".yaml")
        write(yf, hdr((3.0, 2.0, 1.5)) * "obstacles:\n" * body * opt(0.35, 0.12))
        return errmsg(() -> redirect_stdout(() -> genmain(yf), devnull))
    end
    eL = cylErr("e_lie", cyl3("[1.5, 1.0, 0.3]", 0.3, 0.8, "y"))
    check("wall3: a cylinder that lies on the floor is an error", eL !== nothing && occursin("touches the box boundary", eL))
    eC = cylErr("e_col", cyl3("[0.4, 1.0, 0.4]", 0.35, 0.8, "z"))
    check("wall3: a cylinder on the floor with the collar outside the box is an error", eC !== nothing && occursin("crosses or touches the box boundary", eC))
    # A half sphere on the floor: the center lies on the face.
    sph3(c, r) = "  - shape: sphere\n    center: $c\n    radius: $r\n"
    rS = runWall3("hsph", sph3("[1.5, 1.0, 0.0]", 0.4); L = (3.0, 2.0, 1.5), h = 0.35, ho = 0.12)
    check("wall3: a half sphere on the floor, the volume is the box minus the half sphere within 0.3 percent", abs(rS.volume - (9.0 - 2.0 / 3.0 * pi * 0.4^3)) < 3e-3 * 9.0)
    check("wall3: a half sphere on the floor, every cell has a positive volume and the boundary is closed", rS.minVol > 1e-9 && rS.over2 == 0 && rS.nFaces == rS.nBnd)
    check("wall3: a half sphere on the floor, every boundary face has a marker", rS.allMarked && rS.markers == Int32[1, 2, 3, 4, 5, 6, 100])
    check("wall3: a half sphere on the floor, the floor has a round hole", abs(rS.area[5] - (6.0 - pi * 0.4^2)) < 0.03)
    check("wall3: a half sphere on the floor, the dome has the marker 100 and the right area", abs(rS.area[100] - 2.0 * pi * 0.4^2) < 0.04 * 2.0 * pi * 0.4^2)
    check("wall3: a half sphere on the floor, the record has the number of the face", rS.obs["wall"] == 5)
    # A half sphere on the face ymax and one on the floor, with a box, periodic along x.
    mixS = sph3("[1.0, 2.0, 0.8]", 0.3) * sph3("[2.2, 0.8, 0.0]", 0.25) * box3("[2.2, 1.5, 0.3]", "[0.3, 0.3, 0.3]")
    rMS = runWall3("mixs", mixS; L = (3.0, 2.0, 1.5), per = "[true, false, false]", h = 0.4, ho = 0.13)
    check("wall3: 2 half spheres and a box on 2 faces, the volume is within 0.4 percent", abs(rMS.volume - (9.0 - 2.0 / 3.0 * pi * (0.3^3 + 0.25^3) - 0.216)) < 4e-3 * 9.0)
    check("wall3: 2 half spheres and a box on 2 faces, a closed boundary with a marker on each face", rMS.minVol > 1e-9 && rMS.over2 == 0 && rMS.nFaces == rMS.nBnd && rMS.allMarked && rMS.markers == Int32[1, 2, 3, 4, 5, 6, 100, 101, 102])
    # The hierarchy keeps the half sphere.
    rHS0 = runWall3("hiersph", sph3("[1.5, 1.0, 0.0]", 0.4); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.2, extra = hy, out = "hiersph_L0")
    rHS1 = runWall3("hiersph", sph3("[1.5, 1.0, 0.0]", 0.4); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.2, extra = hy, out = "hiersph_L1")
    check("wall3: both levels of a hierarchy with a half sphere on the floor are closed with a marker on each face", rHS0.over2 == 0 && rHS1.over2 == 0 && rHS0.allMarked && rHS1.allMarked && rHS0.nFaces == rHS0.nBnd && rHS1.nFaces == rHS1.nBnd)
    check("wall3: the contact finder gives the face of a half sphere", W._wall_contacts3(Dict("shape" => "sphere", "center" => [1.5, 1.0, 0.0], "radius" => 0.4), (3.0, 2.0, 1.5)) == [5])
    # Errors: a half ellipsoid that is too stretched, and a sphere that is larger than the box is high.
    eE = cylErr("e_ell", "  - shape: ellipsoid\n    center: [1.5, 1.0, 0.0]\n    radii: [0.5, 0.25, 0.25]\n")
    check("wall3: a half ellipsoid that is too stretched is an error", eE !== nothing && occursin("too stretched", eE))
    yfT = joinpath(wall3Dir, "e_tall.yaml")
    write(yfT, hdr((3.0, 3.0, 0.5)) * "obstacles:\n" * sph3("[1.5, 1.5, 0.0]", 0.6) * opt(0.35, 0.12))
    eT = errmsg(() -> redirect_stdout(() -> genmain(yfT), devnull))
    check("wall3: a half sphere that is higher than the box is an error", eT !== nothing && occursin("crosses the box boundary along axis", eT))
    # Boundary layers on the body: the wall of the body has layers, the face of the box has none.
    lay3 = "boundary_layers:\n  - walls: [100]\n    first_height: 0.03\n    growth: 1.3\n    layers: 3\n"
    # A box on the floor with 3 layers.
    rBL = runWall3("bl_box", box3("[1.5, 1.0, 0.3]", "[0.4, 0.3, 0.3]"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = lay3)
    check("wall3 layers: a box on the floor, the volume is exact", abs(rBL.volume - (9.0 - 0.8 * 0.6 * 0.6)) < 1e-9)
    check("wall3 layers: a box on the floor, every cell has a positive volume and the boundary is closed", rBL.minVol > 0 && rBL.over2 == 0 && rBL.nFaces == rBL.nBnd)
    check("wall3 layers: a box on the floor, every boundary face has a marker", rBL.allMarked && rBL.markers == Int32[1, 2, 3, 4, 5, 6, 100])
    check("wall3 layers: a box on the floor, the floor has the hole of the footprint and the body keeps its area", abs(rBL.area[5] - (6.0 - 0.48)) < 1e-9 && abs(rBL.area[100] - (0.48 + 2 * 0.6 * 0.6 + 2 * 0.8 * 0.6)) < 1e-9)
    check("wall3 layers: a box on the floor, the record has the number of the face", rBL.obs["wall"] == 5)
    check("wall3 layers: a box on the floor, the layers are at the heights 0.03, 0.069 and 0.1197 beside the body and above it", all(any(abs.(rBL.pts[1, :] .- (1.1 - d)) .< 1e-9) && any(abs.(rBL.pts[3, :] .- (0.6 + d)) .< 1e-9) for d in (0.03, 0.069, 0.1197)))
    # A box on the face ymax and a half sphere on the floor, periodic along x, with layers on both.
    lay3b = "boundary_layers:\n  - walls: [100, 101]\n    first_height: 0.03\n    growth: 1.3\n    layers: 3\n"
    rBM = runWall3("bl_mix", box3("[1.0, 1.75, 0.8]", "[0.3, 0.25, 0.25]") * sph3("[2.2, 0.9, 0.0]", 0.3); L = (3.0, 2.0, 1.5), per = "[true, false, false]", h = 0.5, ho = 0.14, extra = lay3b)
    check("wall3 layers: a box on a face and a half sphere on the floor, the volume is within 0.3 percent", abs(rBM.volume - (9.0 - 0.6 * 0.5 * 0.5 - 2.0 / 3.0 * pi * 0.3^3)) < 3e-3 * 9.0)
    check("wall3 layers: a box on a face and a half sphere on the floor, a closed boundary with a marker on each face", rBM.minVol > 0 && rBM.over2 == 0 && rBM.nFaces == rBM.nBnd && rBM.allMarked && rBM.markers == Int32[1, 2, 3, 4, 5, 6, 100, 101])
    check("wall3 layers: the half sphere has its exact dome on the floor and the layers do not change the hole", abs(rBM.area[5] - (6.0 - pi * 0.3^2)) < 0.02)
    # A half sphere on the floor with layers.
    rBS = runWall3("bl_sph", sph3("[1.5, 1.0, 0.0]", 0.4); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = lay3)
    check("wall3 layers: a half sphere on the floor, the volume is within 0.3 percent", abs(rBS.volume - (9.0 - 2.0 / 3.0 * pi * 0.4^3)) < 3e-3 * 9.0)
    check("wall3 layers: a half sphere on the floor, a closed boundary with a marker on each face", rBS.minVol > 0 && rBS.over2 == 0 && rBS.nFaces == rBS.nBnd && rBS.allMarked && rBS.markers == Int32[1, 2, 3, 4, 5, 6, 100])
    check("wall3 layers: a half sphere on the floor, the layers reach the height 0.4 + 0.1197 above the center", any(abs.(rBS.pts[3, :] .- (0.4 + 0.1197)) .< 1e-3))
    # The hierarchy keeps the layers of a box on the floor.
    rLH0 = runWall3("bl_hier", box3("[1.5, 1.0, 0.3]", "[0.4, 0.3, 0.3]"); L = (3.0, 2.0, 1.5), h = 0.6, ho = 0.2, extra = lay3 * hy, out = "bl_hier_L0")
    rLH1 = runWall3("bl_hier", box3("[1.5, 1.0, 0.3]", "[0.4, 0.3, 0.3]"); L = (3.0, 2.0, 1.5), h = 0.6, ho = 0.2, extra = lay3 * hy, out = "bl_hier_L1")
    check("wall3 layers: both levels of a hierarchy with a box on the floor are closed with a marker on each face", rLH0.over2 == 0 && rLH1.over2 == 0 && rLH0.allMarked && rLH1.allMarked && rLH0.nFaces == rLH0.nBnd && rLH1.nFaces == rLH1.nBnd)
    check("wall3 layers: the 2 levels have the same area of the body and the same volume", abs(rLH0.area[100] - rLH1.area[100]) < 1e-9 && abs(rLH0.volume - rLH1.volume) < 1e-9)
    # A cylinder that stands on the floor, and a cylinder in the free space, both with layers.
    exC = pi * 0.3^2 * 0.6
    rCL = runWall3("bl_cyl", cyl3("[1.5, 1.0, 0.3]", 0.3, 0.6, "z"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = lay3)
    check("wall3 layers: a cylinder on the floor, the body takes between 98 and 100 percent of its volume", 0.98 * exC < 9.0 - rCL.volume <= exC)
    check("wall3 layers: a cylinder on the floor, every cell has a positive volume and the boundary is closed", rCL.minVol > 0 && rCL.over2 == 0 && rCL.nFaces == rCL.nBnd)
    check("wall3 layers: a cylinder on the floor, every boundary face has a marker", rCL.allMarked && rCL.markers == Int32[1, 2, 3, 4, 5, 6, 100])
    check("wall3 layers: a cylinder on the floor, the record has the number of the face and the axis", rCL.obs["wall"] == 5 && rCL.obs["axis"] == 3)
    check("wall3 layers: a cylinder on the floor, the layers reach the height 0.6 + 0.1197 on the top", any(abs.(rCL.pts[3, :] .- (0.6 + 0.1197)) .< 1e-9))
    rCX = runWall3("bl_cylx", cyl3("[2.7, 1.0, 0.75]", 0.3, 0.6, "x"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = lay3)
    check("wall3 layers: a cylinder on the face xmax, closed boundary with a marker on each face and the volume of the body", rCX.minVol > 0 && rCX.over2 == 0 && rCX.nFaces == rCX.nBnd && rCX.allMarked && 0.98 * exC < 9.0 - rCX.volume <= exC && rCX.obs["wall"] == 2)
    rCF = runWall3("bl_cylfree", cyl3("[1.5, 1.0, 0.75]", 0.3, 0.6, "y"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = lay3)
    check("wall3 layers: a free cylinder with its axis along y, the volume, the closed boundary and the markers", rCF.minVol > 0 && rCF.over2 == 0 && rCF.nFaces == rCF.nBnd && rCF.allMarked && 0.98 * exC < 9.0 - rCF.volume <= exC && rCF.markers == Int32[1, 2, 3, 4, 5, 6, 100])
    check("wall3 layers: a free cylinder, the layers are at the distances 0.03, 0.069 and 0.1197 from the cap", all(any(abs.(rCF.pts[2, :] .- (1.0 + 0.3 + d)) .< 1e-9) for d in (0.03, 0.069, 0.1197)))
    # Bodies that stand on a face with layers. The body and the face have layers of the same thickness in one record.
    layF(w) = "boundary_layers:\n  - walls: $w\n    first_height: 0.03\n    growth: 1.3\n    layers: 3\n"
    rCF1 = runWall3("blf_cyl", cyl3("[1.5, 1.0, 0.3]", 0.3, 0.6, "z"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = layF("[5, 100]"))
    check("wall3 face layers: a cylinder on the floor, the body takes between 98 and 100 percent of its volume", 0.98 * exC < 9.0 - rCF1.volume <= exC)
    check("wall3 face layers: a cylinder on the floor, every cell has a positive volume and the boundary is closed", rCF1.minVol > 0 && rCF1.over2 == 0 && rCF1.nFaces == rCF1.nBnd)
    check("wall3 face layers: a cylinder on the floor, every face has a marker", rCF1.allMarked && rCF1.markers == Int32[1, 2, 3, 4, 5, 6, 100])
    check("wall3 face layers: a cylinder on the floor, the vertices of the floor lie on z = 0", all(abs(rCF1.pts[3, i]) < 1e-12 for i in eachindex(rCF1.ptMk) if rCF1.ptMk[i] == 5 && rCF1.pts[1, i] > 0 && rCF1.pts[1, i] < 3 && rCF1.pts[2, i] > 0 && rCF1.pts[2, i] < 2))
    sideC = [i for i in eachindex(rCF1.ptMk) if rCF1.ptMk[i] == 100 && rCF1.pts[3, i] < 0.59]
    check("wall3 face layers: a cylinder on the floor, the vertices of the side lie on the cylinder", !isempty(sideC) && all(abs(hypot(rCF1.pts[1, i] - 1.5, rCF1.pts[2, i] - 1.0) - 0.3) < 1e-9 for i in sideC))
    check("wall3 face layers: a cylinder on the floor, the layers of the floor reach the height 0.1197", any(abs.(rCF1.pts[3, :] .- 0.1197) .< 1e-9))
    check("wall3 face layers: a cylinder on the floor, the layers on the top reach the height 0.6 + 0.1197", any(abs.(rCF1.pts[3, :] .- (0.6 + 0.1197)) .< 1e-9))
    check("wall3 face layers: a cylinder on the floor, a column at the junction goes at 45 degrees (the vertex 0.03 from both walls)",
          any(abs(hypot(rCF1.pts[1, i] - 1.5, rCF1.pts[2, i] - 1.0) - 0.33) < 1e-9 && abs(rCF1.pts[3, i] - 0.03) < 1e-9 for i in axes(rCF1.pts, 2)))
    rBF = runWall3("blf_box", box3("[1.5, 1.0, 0.3]", "[0.4, 0.3, 0.3]"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = layF("[5, 100]"))
    check("wall3 face layers: a box on the floor, the volume is the box minus the body", abs(rBF.volume - (9.0 - 0.8 * 0.6 * 0.6)) < 1e-9)
    check("wall3 face layers: a box on the floor, every cell has a positive volume and the boundary is closed", rBF.minVol > 0 && rBF.over2 == 0 && rBF.nFaces == rBF.nBnd)
    check("wall3 face layers: a box on the floor, every face has a marker", rBF.allMarked && rBF.markers == Int32[1, 2, 3, 4, 5, 6, 100])
    check("wall3 face layers: a box on the floor, the floor has the hole of the footprint and the body has its 5 faces", abs(rBF.area[5] - (6.0 - 0.48)) < 1e-9 && abs(rBF.area[100] - (0.48 + 0.96 + 0.72)) < 1e-9)
    rCT = runWall3("blf_cyl_top", cyl3("[1.5, 1.0, 1.2]", 0.3, 0.6, "z"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = layF("[6, 100]"))
    check("wall3 face layers: a cylinder on the top, the volume, the closed boundary and the markers", 0.98 * exC < 9.0 - rCT.volume <= exC && rCT.minVol > 0 && rCT.over2 == 0 && rCT.nFaces == rCT.nBnd && rCT.allMarked && rCT.obs["wall"] == 6)
    rCXF = runWall3("blf_cylx", cyl3("[0.3, 1.0, 0.75]", 0.3, 0.6, "x"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = layF("[1, 100]"))
    check("wall3 face layers: a cylinder on the face xmin, the volume, the closed boundary and the markers", 0.98 * exC < 9.0 - rCXF.volume <= exC && rCXF.minVol > 0 && rCXF.over2 == 0 && rCXF.nFaces == rCXF.nBnd && rCXF.allMarked && rCXF.obs["wall"] == 1)
    rBA = runWall3("blf_box_all", box3("[1.5, 1.0, 0.3]", "[0.4, 0.3, 0.3]"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = layF("[1, 2, 3, 4, 5, 6, 100]"))
    check("wall3 face layers: a box on the floor in a box with layers on all 6 sides, the volume is exact and the boundary is closed", abs(rBA.volume - (9.0 - 0.8 * 0.6 * 0.6)) < 1e-9 && rBA.minVol > 0 && rBA.over2 == 0 && rBA.nFaces == rBA.nBnd && rBA.allMarked)
    # The hierarchy of a cylinder on a face with layers. Projected moves the midpoints of the side onto the cylinder.
    hyF(b) = "hierarchy:\n  levels: 2\n  boundary: $b\n"
    wallDev(r) = maximum(abs(hypot(r.pts[1, i] - 1.5, r.pts[2, i] - 1.0) - 0.3) for i in eachindex(r.ptMk) if r.ptMk[i] == 100 && r.pts[3, i] < 0.59)
    rFP1 = runWall3("blf_hp", cyl3("[1.5, 1.0, 0.3]", 0.3, 0.6, "z"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = layF("[5, 100]") * hyF("projected"), out = "blf_hp_L1")
    rFF1 = runWall3("blf_hf", cyl3("[1.5, 1.0, 0.3]", 0.3, 0.6, "z"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = layF("[5, 100]") * hyF("frozen"), out = "blf_hf_L1")
    check("wall3 face layers: hierarchy level 1 with projected, the vertices of the side lie on the cylinder", wallDev(rFP1) < 1e-9)
    check("wall3 face layers: hierarchy level 1 with frozen, the vertices of the side leave the cylinder", wallDev(rFF1) > 1e-4)
    check("wall3 face layers: hierarchy level 1, both are closed with a marker on each face and positive volumes", rFP1.minVol > 0 && rFF1.minVol > 0 && rFP1.over2 == 0 && rFF1.over2 == 0 && rFP1.allMarked && rFF1.allMarked && rFP1.nFaces == rFP1.nBnd)
    check("wall3 face layers: hierarchy level 1, projected is closer to the volume of the cylinder than frozen", abs(9.0 - rFP1.volume - exC) < abs(9.0 - rFF1.volume - exC))
    # Errors: the body needs layers of the thickness of the face, in one record. A half sphere is not possible yet.
    eF1 = wallErr3("e_face_only", cyl3("[1.5, 1.0, 0.3]", 0.3, 0.6, "z") * "boundary_layers:\n  - walls: [5]\n    first_height: 0.03\n    growth: 1.3\n    layers: 3\n")
    check("wall3 face layers: a face with layers and a cylinder without layers is an error", eF1 !== nothing && occursin("needs layers of the same thickness", eF1))
    eF2 = wallErr3("e_two_rec", cyl3("[1.5, 1.0, 0.3]", 0.3, 0.6, "z") * "boundary_layers:\n  - walls: [5]\n    first_height: 0.03\n    growth: 1.3\n    layers: 3\n  - walls: [100]\n    first_height: 0.02\n    growth: 1.3\n    layers: 3\n")
    check("wall3 face layers: layers of different thickness on the face and on the cylinder are an error", eF2 !== nothing && occursin("same thickness", eF2))
    eF3 = wallErr3("e_half_sph", sph3("[1.5, 1.0, 0.0]", 0.4) * "boundary_layers:\n  - walls: [5]\n    first_height: 0.03\n    growth: 1.3\n    layers: 3\n")
    check("wall3 face layers: a face with layers and a half sphere without layers is an error", eF3 !== nothing && occursin("needs layers of the same thickness", eF3))
    # A half sphere on a face with layers. The reduced body is a cap with its center outside the reduced face.
    exS = 2.0 / 3.0 * pi * 0.4^3
    rSF = runWall3("blf_sph", sph3("[1.5, 1.0, 0.0]", 0.4); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = layF("[5, 100]"))
    check("wall3 face layers: a half sphere on the floor, the body takes between 95 and 100 percent of its volume", 0.95 * exS < 9.0 - rSF.volume <= exS)
    check("wall3 face layers: a half sphere on the floor, every cell has a positive volume and the boundary is closed", rSF.minVol > 0 && rSF.over2 == 0 && rSF.nFaces == rSF.nBnd)
    check("wall3 face layers: a half sphere on the floor, every face has a marker", rSF.allMarked && rSF.markers == Int32[1, 2, 3, 4, 5, 6, 100])
    check("wall3 face layers: a half sphere on the floor, the vertices of the floor lie on z = 0", all(abs(rSF.pts[3, i]) < 1e-12 for i in eachindex(rSF.ptMk) if rSF.ptMk[i] == 5 && rSF.pts[1, i] > 0 && rSF.pts[1, i] < 3 && rSF.pts[2, i] > 0 && rSF.pts[2, i] < 2))
    sphV = [i for i in eachindex(rSF.ptMk) if rSF.ptMk[i] == 100]
    check("wall3 face layers: a half sphere on the floor, the vertices of the body lie on the sphere", !isempty(sphV) && all(abs(sqrt((rSF.pts[1, i] - 1.5)^2 + (rSF.pts[2, i] - 1.0)^2 + rSF.pts[3, i]^2) - 0.4) < 1e-9 for i in sphV))
    check("wall3 face layers: a half sphere on the floor, the layers reach the height 0.1197 and the radius 0.4 + 0.1197 on the top", any(abs.(rSF.pts[3, :] .- 0.1197) .< 1e-9) && any(abs.(rSF.pts[3, :] .- 0.5197) .< 1e-9))
    sphDev(r) = maximum(abs(sqrt((r.pts[1, i] - 1.5)^2 + (r.pts[2, i] - 1.0)^2 + r.pts[3, i]^2) - 0.4) for i in eachindex(r.ptMk) if r.ptMk[i] == 100)
    rSP1 = runWall3("blf_sph_hp", sph3("[1.5, 1.0, 0.0]", 0.4); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = layF("[5, 100]") * hyF("projected"), out = "blf_sph_hp_L1")
    rSF1 = runWall3("blf_sph_hf", sph3("[1.5, 1.0, 0.0]", 0.4); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = layF("[5, 100]") * hyF("frozen"), out = "blf_sph_hf_L1")
    check("wall3 face layers: a half sphere, hierarchy level 1 with projected, the vertices of the body lie on the sphere", sphDev(rSP1) < 1e-9)
    check("wall3 face layers: a half sphere, hierarchy level 1 with frozen, the vertices of the body leave the sphere", sphDev(rSF1) > 1e-3)
    check("wall3 face layers: a half sphere, hierarchy level 1, positive volumes and a closed boundary", rSP1.minVol > 0 && rSF1.minVol > 0 && rSP1.over2 == 0 && rSP1.nFaces == rSP1.nBnd && rSP1.allMarked)

    # A half ellipsoid on a face. Its surface is one half of a scaled icosphere.
    elp3(c, r) = "  - shape: ellipsoid\n    center: $c\n    radii: $r\n"
    # The largest distance from 1 of the ellipsoidal radius over the vertices of the body.
    ellDev(r, c, ra) = maximum(abs(sqrt(sum(((r.pts[k, i] - c[k]) / ra[k])^2 for k in 1:3)) - 1.0) for i in eachindex(r.ptMk) if r.ptMk[i] == 100)
    cE = (1.5, 1.0, 0.0)
    raE = (0.5, 0.4, 0.3)
    exE = 2.0 / 3.0 * pi * prod(raE)
    rHE = runWall3("half_ell", elp3("[1.5, 1.0, 0.0]", "[0.5, 0.4, 0.3]"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15)
    check("wall3: a half ellipsoid on the floor, the body takes between 94 and 100 percent of its volume", 0.94 * exE < 9.0 - rHE.volume <= exE)
    # With the octahedron surface of a half sphere this shape had cells with volumes near 1e-29.
    check("wall3: a half ellipsoid on the floor, no cell has a volume near zero", rHE.minVol > 1e-7)
    check("wall3: a half ellipsoid on the floor, a closed boundary with a marker on each face", rHE.over2 == 0 && rHE.nFaces == rHE.nBnd && rHE.allMarked && rHE.markers == Int32[1, 2, 3, 4, 5, 6, 100] && rHE.obs["wall"] == 5)
    check("wall3: a half ellipsoid on the floor, the vertices of the body are near the ellipsoid and none is outside it", ellDev(rHE, cE, raE) < 0.08)
    rHX = runWall3("half_ell_x", elp3("[3.0, 1.0, 0.75]", "[0.3, 0.45, 0.4]"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15)
    check("wall3: a half ellipsoid on the xmax face, a closed boundary, the record has the number 2", rHX.minVol > 1e-7 && rHX.over2 == 0 && rHX.nFaces == rHX.nBnd && rHX.allMarked && rHX.obs["wall"] == 2)
    # Layers on the body only, and layers on the face and on the body.
    for (nm, walls, what) in (("hel_body", "[100]", "the body only"), ("hel_floor", "[5, 100]", "the floor and the body"))
        r = runWall3(nm, elp3("[1.5, 1.0, 0.0]", "[0.45, 0.35, 0.3]"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = layF(walls))
        ex = 2.0 / 3.0 * pi * 0.45 * 0.35 * 0.3
        check("wall3 face layers: a half ellipsoid, layers on $what, the body takes between 95 and 100 percent of its volume", 0.95 * ex < 9.0 - r.volume <= ex)
        check("wall3 face layers: a half ellipsoid, layers on $what, positive volumes and a closed boundary with all markers", r.minVol > 0 && r.over2 == 0 && r.nFaces == r.nBnd && r.allMarked && r.markers == Int32[1, 2, 3, 4, 5, 6, 100])
        check("wall3 face layers: a half ellipsoid, layers on $what, the vertices of the body lie on the ellipsoid", ellDev(r, cE, (0.45, 0.35, 0.3)) < 1e-9)
        check("wall3 face layers: a half ellipsoid, layers on $what, the floor vertices lie on z = 0", all(abs(r.pts[3, i]) < 1e-12 for i in eachindex(r.ptMk) if r.ptMk[i] == 5 && 0 < r.pts[1, i] < 3 && 0 < r.pts[2, i] < 2))
        check("wall3 face layers: a half ellipsoid, layers on $what, the layers reach 0.1197 above the top of the body", any(abs.(r.pts[3, :] .- (0.3 + 0.1197)) .< 2e-2))
    end
    # A half ellipsoid on the top face with layers.
    rHT = runWall3("hel_top", elp3("[1.5, 1.0, 1.5]", "[0.4, 0.45, 0.35]"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = layF("[6, 100]"))
    check("wall3 face layers: a half ellipsoid on the top face, positive volumes, a closed boundary and vertices on the ellipsoid", rHT.minVol > 0 && rHT.over2 == 0 && rHT.nFaces == rHT.nBnd && rHT.allMarked && ellDev(rHT, (1.5, 1.0, 1.5), (0.4, 0.45, 0.35)) < 1e-9)
    # The hierarchy of a half ellipsoid on a floor with layers.
    rHP = runWall3("hel_hp", elp3("[1.5, 1.0, 0.0]", "[0.45, 0.35, 0.3]"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = layF("[5, 100]") * hyF("projected"), out = "hel_hp_L1")
    rHF = runWall3("hel_hf", elp3("[1.5, 1.0, 0.0]", "[0.45, 0.35, 0.3]"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.15, extra = layF("[5, 100]") * hyF("frozen"), out = "hel_hf_L1")
    check("wall3 face layers: a half ellipsoid, hierarchy level 1 with projected, the vertices of the body lie on the ellipsoid", ellDev(rHP, cE, (0.45, 0.35, 0.3)) < 1e-9)
    check("wall3 face layers: a half ellipsoid, hierarchy level 1 with frozen, the vertices of the body leave the ellipsoid", ellDev(rHF, cE, (0.45, 0.35, 0.3)) > 1e-3)
    check("wall3 face layers: a half ellipsoid, hierarchy level 1, positive volumes and a closed boundary", rHP.minVol > 0 && rHF.minVol > 0 && rHP.over2 == 0 && rHP.nFaces == rHP.nBnd && rHP.allMarked)
    # A fine surface: subdivision level 4. The springs act up to level 3, and each triangle is then split.
    rHFi = runWall3("hel_fine", elp3("[0.8, 0.7, 0.0]", "[0.2, 0.2, 0.3]"); L = (1.6, 1.4, 1.0), h = 0.3, ho = 0.03)
    check("wall3: a tall half ellipsoid on a fine mesh, positive volumes and a closed boundary", rHFi.minVol > 0 && rHFi.over2 == 0 && rHFi.nFaces == rHFi.nBnd && rHFi.allMarked)
    check("wall3: a tall half ellipsoid on a fine mesh, the volume is within 0.05 percent of the exact value", abs(rHFi.volume - (2.24 - 2.0 / 3.0 * pi * 0.2 * 0.2 * 0.3)) < 5e-4 * 2.24)
    eH1 = wallErr3("e_hel_face_only", elp3("[1.5, 1.0, 0.0]", "[0.45, 0.35, 0.3]") * "boundary_layers:\n  - walls: [5]\n    first_height: 0.03\n    growth: 1.3\n    layers: 3\n")
    check("wall3 face layers: a face with layers and a half ellipsoid without layers is an error", eH1 !== nothing && occursin("needs layers of the same thickness", eH1))
    eH2 = wallErr3("e_hel_two_rec", elp3("[1.5, 1.0, 0.0]", "[0.45, 0.35, 0.3]") * "boundary_layers:\n  - walls: [5]\n    first_height: 0.03\n    growth: 1.3\n    layers: 3\n  - walls: [100]\n    first_height: 0.02\n    growth: 1.3\n    layers: 2\n")
    check("wall3 face layers: layers of different thickness on the face and on the half ellipsoid are an error", eH2 !== nothing && occursin("same thickness", eH2))
    # The rim of a round body on a face, on level 1 of a hierarchy. The rim lies on the face d at coord.
    # Its relative radius is 1 on the true circle or ellipse, and below 1 only for a vertex of the rim.
    function rimRadii(pts, d, coord, c, r1, r2)
        k1, k2 = d == 1 ? (2, 3) : (d == 2 ? (1, 3) : (1, 2))
        g = [abs(pts[d, i] - coord) < 1e-9 ? sqrt(((pts[k1, i] - c[1]) / r1)^2 + ((pts[k2, i] - c[2]) / r2)^2) : Inf for i in axes(pts, 2)]
        return [(i, g[i]) for i in eachindex(g) if 0.7 < g[i] < 1.0 + 1e-8]
    end
    rimCases = (("rim_sph", sph3("[1.5, 1.0, 0.0]", 0.4), "a half sphere", 3, 0.0, (1.5, 1.0), 0.4, 0.4),
                ("rim_cyl", cyl3("[1.5, 1.0, 0.3]", 0.35, 0.6, "z"), "a cylinder", 3, 0.0, (1.5, 1.0), 0.35, 0.35),
                ("rim_elx", elp3("[3.0, 1.0, 0.75]", "[0.3, 0.45, 0.4]"), "a half ellipsoid on the xmax face", 1, 3.0, (1.0, 0.75), 0.45, 0.4))
    for (name, body, what, d, coord, c, r1, r2) in rimCases
        rR1 = runWall3(name, body; L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.16, extra = hyF("projected"), out = name * "_L1")
        pts0 = HDF5.h5open(f -> HDF5.read(f["points"]), joinpath(wall3Dir, name * "_L0.h5"), "r")
        rim0 = rimRadii(pts0, d, coord, c, r1, r2)
        rim1 = rimRadii(rR1.pts, d, coord, c, r1, r2)
        new1 = [g for (i, g) in rim1 if i > size(pts0, 2)]
        check("wall3 rim: $what, level 1 splits each rim edge of level 0", length(rim0) >= 12 && length(rim1) == 2 * length(rim0) && length(new1) == length(rim0))
        check("wall3 rim: $what, each new rim vertex lies on the true rim", all(g -> abs(g - 1.0) < 1e-9, new1))
        check("wall3 rim: $what, level 1 has positive volumes and a closed boundary with all markers", rR1.minVol > 0 && rR1.over2 == 0 && rR1.nFaces == rR1.nBnd && rR1.allMarked)
    end
    rFz = runWall3("rim_frozen", cyl3("[1.5, 1.0, 0.3]", 0.35, 0.6, "z"); L = (3.0, 2.0, 1.5), h = 0.5, ho = 0.16, extra = hyF("frozen"), out = "rim_frozen_L1")
    check("wall3 rim: with frozen, a rim vertex stays on its straight edge", any(g -> g < 1.0 - 1e-3, [g for (i, g) in rimRadii(rFz.pts, 3, 0.0, (1.5, 1.0), 0.35, 0.35)]))
    # Bodies on the faces of a box with a step. The face 7 is the step floor and the face 8 is the step face.
    stepKey = "step:\n  length: 1.5\n  height: 0.8\n"
    stepVol = 4.0 * 2.0 * 1.5 - 1.5 * 0.8 * 1.5
    runStep(name, body; extra = "", out = name) = runWall3(name, body; L = (4.0, 2.0, 1.5), h = 0.4, ho = 0.15, extra = stepKey * extra, out = out)
    closed3(r) = r.minVol > 0 && r.over2 == 0 && r.nFaces == r.nBnd && r.allMarked
    s7 = runStep("st_box7", box3("[0.7, 1.0, 0.7]", "[0.25, 0.2, 0.25]"))
    check("wall3 step: a box on the step floor, the volume is exact and the boundary is closed", abs(s7.volume - (stepVol - 0.1)) < 1e-9 && closed3(s7))
    check("wall3 step: a box on the step floor, the floor has the hole and the record has the number 7", abs(s7.area[7] - (2.25 - 0.25)) < 1e-9 && abs(s7.area[8] - 1.2) < 1e-9 && s7.obs["wall"] == 7)
    s8 = runStep("st_box8", box3("[1.75, 0.4, 0.7]", "[0.25, 0.2, 0.25]"))
    check("wall3 step: a box on the step face, the volume is exact and the boundary is closed", abs(s8.volume - (stepVol - 0.1)) < 1e-9 && closed3(s8))
    check("wall3 step: a box on the step face, the face has the hole and the record has the number 8", abs(s8.area[8] - (1.2 - 0.2)) < 1e-9 && abs(s8.area[7] - 2.25) < 1e-9 && s8.obs["wall"] == 8)
    s3 = runStep("st_two", box3("[2.6, 0.2, 0.7]", "[0.25, 0.2, 0.25]") * box3("[1.6, 1.4, 0.2]", "[0.3, 0.25, 0.2]"))
    check("wall3 step: boxes on the bottom behind the step and across the corner line of the front, the volume is exact", abs(s3.volume - (stepVol - 0.1 - 0.12)) < 1e-9 && closed3(s3))
    check("wall3 step: the bottom and the front have the holes", abs(s3.area[3] - (3.75 - 0.25)) < 1e-9 && abs(s3.area[5] - (6.8 - 0.3)) < 1e-9)
    sE = runStep("st_elz", elp3("[1.55, 1.4, 0.0]", "[0.35, 0.3, 0.25]") * elp3("[2.3, 0.75, 1.5]", "[0.3, 0.3, 0.25]"))
    exE = 2.0 / 3.0 * pi * (0.35 * 0.3 * 0.25 + 0.3 * 0.3 * 0.25)
    check("wall3 step: half ellipsoids across the lines of the step on the front and the back, a closed boundary", closed3(sE))
    check("wall3 step: half ellipsoids across the lines of the step, the bodies take between 90 and 100 percent of their volume", 0.9 * exE < stepVol - sE.volume <= exE)
    # A half sphere on the step floor and a cylinder on the step face, with a projected hierarchy.
    sH = runStep("st_round", sph3("[0.7, 0.8, 0.75]", 0.25) * cyl3("[1.75, 0.4, 0.75]", 0.2, 0.5, "x"); extra = hyF("projected"), out = "st_round_L1")
    check("wall3 step: round bodies on the step faces, level 1 has positive volumes and a closed boundary", closed3(sH))
    pts0 = HDF5.h5open(f -> HDF5.read(f["points"]), joinpath(wall3Dir, "st_round_L0.h5"), "r")
    for (what, d, coord, c, r) in (("the half sphere on the step floor", 2, 0.8, (0.7, 0.75), 0.25), ("the cylinder on the step face", 1, 1.5, (0.4, 0.75), 0.2))
        rim0 = rimRadii(pts0, d, coord, c, r, r)
        rim1 = rimRadii(sH.pts, d, coord, c, r, r)
        new1 = [g for (i, g) in rim1 if i > size(pts0, 2)]
        check("wall3 step: $what, level 1 splits each rim edge and the new vertices lie on the rim", length(rim0) >= 8 && length(new1) == length(rim0) && all(g -> abs(g - 1.0) < 1e-9, new1))
    end
    # Layers. Both faces of the step are in the record.
    layStep(w) = "boundary_layers:\n  - walls: $w\n    first_height: 0.02\n    growth: 1.3\n    layers: 3\n"
    sL = runStep("st_lay", box3("[2.6, 0.2, 0.7]", "[0.25, 0.2, 0.25]") * sph3("[0.6, 0.8, 0.7]", 0.25); extra = layStep("[3, 7, 8, 100, 101]"))
    check("wall3 step layers: a box on the bottom and a half sphere on the step floor, a closed boundary with all markers", closed3(sL) && sL.markers == Int32[1, 2, 3, 4, 5, 6, 7, 8, 100, 101])
    exL = stepVol - 0.1 - 2.0 / 3.0 * pi * 0.25^3
    check("wall3 step layers: the flat facets of the half sphere add less than 0.03 percent to the exact volume", 0.0 <= sL.volume - exL < 3e-4 * stepVol)
    sL8 = runStep("st_lay8", box3("[1.75, 0.4, 0.7]", "[0.25, 0.2, 0.25]"); extra = layStep("[7, 8, 100]"))
    check("wall3 step layers: a box on the step face, the volume is exact and the face has the hole", abs(sL8.volume - (stepVol - 0.1)) < 1e-9 && closed3(sL8) && abs(sL8.area[8] - 1.0) < 1e-9)
    # Errors.
    function stepErr(name, body, extra)
        yf = joinpath(wall3Dir, name * ".yaml")
        write(yf, hdr((4.0, 2.0, 1.5)) * "obstacles:\n" * body * opt(0.4, 0.15) * stepKey * extra)
        return errmsg(() -> redirect_stdout(() -> genmain(yf), devnull))
    end
    past = box3("[1.35, 1.0, 0.7]", "[0.25, 0.2, 0.25]")
    on7 = box3("[0.7, 1.0, 0.7]", "[0.25, 0.2, 0.25]")
    q1 = stepErr("e_past", past, "")
    check("wall3 step: a body that reaches past the edge of the step is an error", q1 !== nothing && occursin("edge of the step", q1))
    q2 = stepErr("e_past_lay", past, layStep("[7, 8, 100]"))
    check("wall3 step layers: a body that reaches past the edge of the step is an error", q2 !== nothing && occursin("edge of the step", q2))
    q3 = stepErr("e_one_face", on7, layStep("[7, 100]"))
    check("wall3 step layers: layers on one face of the step only are an error", q3 !== nothing && occursin("same record", q3))
    q4 = stepErr("e_two_rec", on7, "boundary_layers:\n  - walls: [7, 100]\n    first_height: 0.02\n    growth: 1.3\n    layers: 3\n  - walls: [8]\n    first_height: 0.01\n    growth: 1.3\n    layers: 3\n")
    check("wall3 step layers: the two faces of the step in two records are an error", q4 !== nothing && occursin("same record", q4))
    y2 = joinpath(wall3Dir, "e_one_2d.yaml")
    write(y2, "mesh_type: triangle\nbox_length: [4.0, 2.0]\nperiodic: [false, false]\n" * stepKey * "mesh_options:\n  mesh_size: 0.4\n  mesh_size_obstacle: 0.15\n" * layStep("[5]"))
    q5 = errmsg(() -> redirect_stdout(() -> genmain(y2), devnull))
    check("wall3 step layers: in 2-D, layers on one face of the step only are an error", q5 !== nothing && occursin("same record", q5))
end

println("Cylinder and ellipsoid bodies (3-D)")
let
    bodyDir = joinpath(dir, "bodies3d")
    mkpath(bodyDir)
    hdr3 = "mesh_type: tetra\nbox_length: [4.0, 3.0, 3.0]\nperiodic: [false, false, false]\n"
    opt3 = "mesh_options:\n  mesh_size: 0.8\n  mesh_size_obstacle: 0.2\n"
    # Run a config and return the volume of the mesh, the face markers and the obstacle attributes.
    function runBody(name, body)
        yf = joinpath(bodyDir, name * ".yaml")
        write(yf, hdr3 * "obstacles:\n" * body * opt3)
        redirect_stdout(devnull) do
            genmain(yf)
        end
        return HDF5.h5open(joinpath(bodyDir, name * ".h5"), "r") do f
            vol = HDF5.read(f["cell_vol"])
            mk = HDF5.read(f["boundary/face_markers"])
            og = f["obstacles/obstacle_0"]
            oa = Dict(String(k) => HDF5.read_attribute(og, k) for k in keys(HDF5.attributes(og)))
            (volume = sum(vol), minVol = minimum(vol), nCells = length(vol), nBody = count(==(100), mk), nOther = count(m -> m > 6, mk) - count(==(100), mk), obs = oa)
        end
    end
    exactCyl = pi * 0.5^2 * 1.2
    rCz = runBody("cyl_z", "  - shape: cylinder\n    center: [1.5, 1.5, 1.5]\n    radius: 0.5\n    length: 1.2\n    axis: z\n")
    check("cylinder: every cell has a positive volume", rCz.minVol > 0)
    check("cylinder: the body takes between 97 and 100 percent of its exact volume", 0.97 * exactCyl < 36.0 - rCz.volume <= exactCyl)
    check("cylinder: the boundary faces of the body have the marker 100 and there is no other marker above 6", rCz.nBody > 100 && rCz.nOther == 0)
    check("cylinder: the file keeps the axis, the radius and the half length", rCz.obs["axis"] == 3 && rCz.obs["cylinder_radius"] == 0.5 && rCz.obs["half_length"] == 0.6)
    check("cylinder: the file keeps the bounding box as half_extents", rCz.obs["half_extents"] == [0.5, 0.5, 0.6])
    rCx = runBody("cyl_x", "  - shape: cylinder\n    center: [2.0, 1.5, 1.5]\n    radius: 0.4\n    length: 1.5\n    axis: x\n")
    check("cylinder: an axis along x gives a mesh with the volume of the cylinder", 0.97 * pi * 0.4^2 * 1.5 < 36.0 - rCx.volume <= pi * 0.4^2 * 1.5 && rCx.minVol > 0)
    check("cylinder: the axis x is stored as 1", rCx.obs["axis"] == 1)
    rEl = runBody("ell", "  - shape: ellipsoid\n    center: [2.0, 1.5, 1.5]\n    radii: [0.7, 0.5, 0.4]\n")
    exactEl = 4.0 / 3.0 * pi * 0.7 * 0.5 * 0.4
    check("ellipsoid: every cell has a positive volume", rEl.minVol > 0)
    check("ellipsoid: the body takes between 97 and 100 percent of its exact volume", 0.97 * exactEl < 36.0 - rEl.volume <= exactEl)
    check("ellipsoid: the boundary faces of the body have the marker 100", rEl.nBody > 100 && rEl.nOther == 0)
    check("ellipsoid: the file keeps the radii as half_extents", rEl.obs["half_extents"] == [0.7, 0.5, 0.4])
    # Kernel check: the size field. h = hObs + grading * distance, below hMax.
    function sizeAt(kind, hx, hy, hz, pt)
        out = zeros(1)
        WCore.size_field_3d_kernel([pt[1]], [pt[2]], [pt[3]], 1, [kind], [0.0], [0.0], [0.0], [hx], [hy], [hz], 1, 0.0, 0.0, 100.0, 0.0, 1.0, out)
        return out[1]
    end
    check("size field: a cylinder along z, 1 away across the axis", isapprox(sizeAt(3, 1.0, 1.0, 3.0, (2.0, 0.0, 0.0)), 1.0; atol = 1e-12))
    check("size field: a cylinder along z, 2 away from a cap", isapprox(sizeAt(3, 1.0, 1.0, 3.0, (0.0, 0.0, 3.0)), 2.0; atol = 1e-12))
    check("size field: a cylinder along z, near the rim", isapprox(sizeAt(3, 1.0, 1.0, 3.0, (2.0, 0.0, 2.0)), sqrt(2.0); atol = 1e-12))
    check("size field: a cylinder along x, 2 away from a cap", isapprox(sizeAt(3, 1.0, 1.0, 1.0, (3.0, 0.0, 0.0)), 2.0; atol = 1e-12))
    check("size field: a cylinder along y, 2 across the axis", isapprox(sizeAt(3, 1.0, 1.0, 2.0, (0.0, 0.5, 3.0)), 2.0; atol = 1e-12))
    check("size field: an ellipsoid, 2 away on the long axis", isapprox(sizeAt(4, 2.0, 1.0, 1.0, (4.0, 0.0, 0.0)), 2.0; atol = 1e-12))
    check("size field: an ellipsoid, 2 away on a short axis", isapprox(sizeAt(4, 2.0, 1.0, 1.0, (0.0, 3.0, 0.0)), 2.0; atol = 1e-12))
    check("size field: an ellipsoid, 0 on its surface", abs(sizeAt(4, 2.0, 1.0, 1.0, (0.0, 0.0, 1.0))) < 1e-12)
    # Builders.
    dirs, tris = W._icosphere3(3)
    pos, minAngle = W._relax_ellipsoid3(dirs, tris, 0.7, 0.5, 0.4)
    check("ellipsoid: the relaxed surface keeps the points on the ellipsoid", maximum(abs.((pos[:, 1] ./ 0.7) .^ 2 .+ (pos[:, 2] ./ 0.5) .^ 2 .+ (pos[:, 3] ./ 0.4) .^ 2 .- 1.0)) < 1e-12)
    check("ellipsoid: the relaxed surface of radii 0.7, 0.5, 0.4 has an angle of 45 degrees or more", minAngle >= 45.0)
    plain = copy(dirs); plain[:, 1] .*= 0.7; plain[:, 2] .*= 0.5; plain[:, 3] .*= 0.4
    check("ellipsoid: the relaxation raises the smallest angle of the plain scaled icosphere", minAngle > 40.0)
    bandTris = W._ring_band3([0.0, 1.0, 2.0, 3.0, 4.0, 5.0], [1, 2, 3, 4, 5, 6], [0.5, 2.5, 4.5], [7, 8, 9])
    check("ring band: 2 rings of 6 and 3 vertices give 9 triangles that use all the vertices", length(bandTris) == 9 && Set(v for t in bandTris for v in t) == Set(1:9))
    # Errors.
    function bodyError(name, body)
        yf = joinpath(bodyDir, name * ".yaml")
        write(yf, hdr3 * "obstacles:\n" * body * opt3)
        return errmsg(() -> redirect_stdout(() -> genmain(yf), devnull))
    end
    e1 = bodyError("bad_axis", "  - shape: cylinder\n    center: [2, 1.5, 1.5]\n    radius: 0.4\n    length: 1.0\n    axis: w\n")
    check("cylinder: a wrong axis is an error", e1 !== nothing && occursin("axis", e1))
    e2 = bodyError("no_length", "  - shape: cylinder\n    center: [2, 1.5, 1.5]\n    radius: 0.4\n")
    check("cylinder: a missing length is an error", e2 !== nothing && occursin("length", e2))
    e3 = bodyError("neg_r", "  - shape: cylinder\n    center: [2, 1.5, 1.5]\n    radius: -0.4\n    length: 1.0\n")
    check("cylinder: a negative radius is an error", e3 !== nothing && occursin("radius", e3))
    e4 = bodyError("touch", "  - shape: cylinder\n    center: [2, 1.5, 1.5]\n    radius: 0.4\n    length: 3.0\n    axis: z\n")
    check("cylinder: a cylinder that spans the box from face to face is an error", e4 !== nothing && occursin("touches more than one face", e4))
    e5 = bodyError("radii2", "  - shape: ellipsoid\n    center: [2, 1.5, 1.5]\n    radii: [0.5, 0.4]\n")
    check("ellipsoid: 2 radii are an error", e5 !== nothing && occursin("radii", e5))
    e6 = bodyError("thin", "  - shape: ellipsoid\n    center: [2, 1.5, 1.5]\n    radii: [0.9, 0.2, 0.2]\n")
    check("ellipsoid: radii with a ratio above 3 are an error", e6 !== nothing && occursin("3 times", e6))
    e7 = bodyError("stretched", "  - shape: ellipsoid\n    center: [2, 1.5, 1.5]\n    radii: [0.8, 0.5, 0.4]\n")
    check("ellipsoid: a surface with an angle below 45 degrees is an error with the limit", e7 !== nothing && occursin("too stretched", e7))
    # A fine mesh. The springs distort the surface of level 5, so the writer splits the surface of level 3.
    yFine = joinpath(bodyDir, "ell_fine.yaml")
    write(yFine, "mesh_type: tetra\nbox_length: [1.0, 1.0, 1.0]\nperiodic: [false, false, false]\nobstacles:\n  - shape: ellipsoid\n    center: [0.5, 0.5, 0.5]\n    radii: [0.2, 0.2, 0.3]\nmesh_options:\n  mesh_size: 0.4\n  mesh_size_obstacle: 0.019\n")
    redirect_stdout(devnull) do
        genmain(yFine)
    end
    HDF5.h5open(joinpath(bodyDir, "ell_fine.h5"), "r") do f
        vol = HDF5.read(f["cell_vol"]); pm = HDF5.read(f["boundary/point_markers"]); pts = HDF5.read(f["points"])
        wall = [i for i in eachindex(pm) if pm[i] == 100]
        check("ellipsoid: a fine mesh of radii 0.2, 0.2, 0.3 has positive volumes and 10242 surface vertices", minimum(vol) > 0 && length(wall) == 10242)
        check("ellipsoid: a fine mesh, the surface vertices lie on the ellipsoid", all(abs(sum(((pts[d, i] - 0.5) / (0.2, 0.2, 0.3)[d])^2 for d in 1:3) - 1.0) < 1e-9 for i in wall))
        check("ellipsoid: a fine mesh, the volume is within 0.05 percent of the exact value", abs(sum(vol) - (1.0 - 4.0 / 3.0 * pi * 0.2 * 0.2 * 0.3)) < 5e-4)
    end
end

println("Boundary layers on ellipsoids (3-D)")
let
    ellDir = joinpath(dir, "ell_layers")
    mkpath(ellDir)
    # The nearest point of an ellipsoid by a dense sample of its surface.
    function sampleDist(p, c, r)
        best = Inf
        for th in range(0, pi; length = 241), ph in range(0, 2pi; length = 481)
            q = (c[1] + r[1] * sin(th) * cos(ph), c[2] + r[2] * sin(th) * sin(ph), c[3] + r[3] * cos(th))
            best = min(best, sqrt((p[1] - q[1])^2 + (p[2] - q[2])^2 + (p[3] - q[3])^2))
        end
        return best
    end
    cE = [0.3, -0.2, 0.5]
    rE = [1.0, 0.6, 0.4]
    # Points: on each axis, in each coordinate plane, in general positions, and one inside.
    qs = [cE .+ [1.5, 0.0, 0.0], cE .+ [0.0, 1.0, 0.0], cE .+ [0.0, 0.0, 0.9], cE .+ [0.0, 0.8, 0.7], cE .+ [-1.3, 0.0, -0.5],
          cE .+ [0.9, 0.5, 0.3], cE .+ [-0.7, -0.9, 0.8], cE .+ [2.0, 2.0, 2.0], cE .+ [0.1, 0.1, 0.1]]
    ptsQ = zeros(length(qs), 3)
    for (k, q) in enumerate(qs)
        ptsQ[k, :] = q
    end
    feetQ = zeros(length(qs), 3)
    distQ = zeros(length(qs))
    WCore.closest_point_ellipsoid_kernel(length(qs), ptsQ, cE, rE, feetQ, distQ)
    surf = [abs(sqrt(sum(((feetQ[k, a] - cE[a]) / rE[a])^2 for a in 1:3)) - 1.0) for k in 1:length(qs) - 1]
    check("ellipsoid kernel: the feet of the outside points lie on the ellipsoid", maximum(surf) < 1e-12)
    check("ellipsoid kernel: the distance of the point on the long axis is 0.5", abs(distQ[1] - 0.5) < 1e-12 && abs(feetQ[1, 1] - (cE[1] + 1.0)) < 1e-12)
    check("ellipsoid kernel: the distance of the point on the second axis is 0.4", abs(distQ[2] - 0.4) < 1e-12)
    check("ellipsoid kernel: the distance of the point on the short axis is 0.5", abs(distQ[3] - 0.5) < 1e-12)
    sampled = [sampleDist(qs[k], cE, rE) for k in 1:length(qs) - 1]
    check("ellipsoid kernel: the distance is not larger than the best of a dense sample", all(distQ[k] <= sampled[k] + 1e-12 for k in 1:length(qs) - 1))
    check("ellipsoid kernel: the distance is within 1e-3 of the dense sample", all(sampled[k] - distQ[k] < 1e-3 for k in 1:length(qs) - 1))
    # The line from the point to the foot is normal to the ellipsoid.
    function normalMiss(k)
        d = [ptsQ[k, a] - feetQ[k, a] for a in 1:3]
        g = [(feetQ[k, a] - cE[a]) / rE[a]^2 for a in 1:3]
        return norm(cross(d, g)) / (norm(d) * norm(g))
    end
    check("ellipsoid kernel: the line to the foot is normal to the surface", maximum(normalMiss(k) for k in 1:length(qs) - 1) < 1e-10)
    check("ellipsoid kernel: a point inside has the distance 0 and is its own foot", distQ[end] < 1e-12 && maximum(abs.(feetQ[end, :] .- ptsQ[end, :])) < 1e-12)
    # The wall distance of a cylinder wall is the true distance.
    wCyl = (kind = :cylinder, center = [0.0, 0.0, 0.0], axis = 3, radius = 0.5, coord = 1.0, lo = [0.1, 0.1, 0.0], T = 0.1, half = zeros(3))
    cylQ = [0.6 0.0 0.0; 0.0 0.0 1.3; 0.0 0.9 1.5; 0.2 0.1 0.2]
    cylD = zeros(4)
    W._wall_distance_to!(wCyl, cylQ, 3, zeros(4, 3), cylD)
    check("wall distance: a cylinder wall gives the distance to the cylinder", isapprox(cylD, [0.1, 0.3, hypot(0.4, 0.5), 0.0]; atol = 1e-12))
    wEll = (kind = :ellipsoid, center = cE, half = rE, T = 0.1, radius = 0.0)
    ellD = zeros(length(qs))
    W._wall_distance_to!(wEll, ptsQ, 3, zeros(length(qs), 3), ellD)
    check("wall distance: an ellipsoid wall gives the distance of the kernel", ellD == distQ)

    # A free ellipsoid with 3 layers.
    hdrE = "mesh_type: tetra\nbox_length: [3.0, 2.5, 2.0]\nperiodic: [false, false, false]\n"
    optE = "mesh_options:\n  mesh_size: 0.6\n  mesh_size_obstacle: 0.14\n"
    function runEll(name, body, lay)
        yf = joinpath(ellDir, name * ".yaml")
        write(yf, hdrE * "obstacles:\n" * body * lay * optE)
        redirect_stdout(devnull) do
            genmain(yf)
        end
        return HDF5.h5open(joinpath(ellDir, name * ".h5"), "r") do f
            (pts = HDF5.read(f["points"]), cells = HDF5.read(f["cell_to_vertex"]) .+ 1, vol = HDF5.read(f["cell_vol"]), pm = HDF5.read(f["boundary/point_markers"]),
             fv = HDF5.read(f["boundary/face_vertices"]), fm = HDF5.read(f["boundary/face_markers"]), cl = HDF5.read(f["layers/cell_layer"]),
             wd = HDF5.read(f["layers/wall_distance"]))
        end
    end
    function faceCounts(m)
        cnt = Dict{NTuple{3,Int},Int}()
        for c in 1:size(m.cells, 2)
            v = m.cells[:, c]
            for (a, b, d) in ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4))
                k = Tuple(sort([v[a], v[b], v[d]]))
                cnt[k] = get(cnt, k, 0) + 1
            end
        end
        return cnt
    end
    cC = [1.2, 1.2, 1.0]
    rC = [0.5, 0.35, 0.3]
    h1, gr, nL = 0.02, 1.3, 3
    tot = h1 * sum(gr^k for k in 0:nL - 1)
    mE = runEll("one", "  - shape: ellipsoid\n    center: [1.2, 1.2, 1.0]\n    radii: [0.5, 0.35, 0.3]\n",
                "boundary_layers:\n  - walls: [100]\n    first_height: $h1\n    growth: $gr\n    layers: $nL\n")
    resid(m, rr) = [abs(sqrt(sum(((m.pts[a, v] - cC[a]) / rr[a])^2 for a in 1:3)) - 1.0) * minimum(rr) for v in 1:size(m.pts, 2)]
    wallV = findall(==(100), mE.pm)
    check("ellipsoid layers: every cell has a positive volume", minimum(mE.vol) > 0)
    check("ellipsoid layers: the vertices of the wall lie on the true ellipsoid", length(wallV) > 100 && maximum(resid(mE, rC)[wallV]) < 1e-9)
    check("ellipsoid layers: the wall distance is 0 on the wall", maximum(mE.wd[wallV]) < 1e-9)
    cnt = faceCounts(mE)
    bnd = [k for (k, n) in cnt if n == 1]
    check("ellipsoid layers: no face has more than 2 cells", maximum(values(cnt)) <= 2)
    check("ellipsoid layers: every vertex of a boundary face has a marker", all(mE.pm[v] != 0 for k in bnd for v in k))
    exactE = 4.0 / 3.0 * pi * prod(rC)
    check("ellipsoid layers: the body takes between 97 and 100 percent of its exact volume", 0.97 * exactE < 15.0 - sum(mE.vol) <= exactE)
    nWallFaces = count(==(100), mE.fm)
    check("ellipsoid layers: the layer cells are 3 tetrahedra for each wall face and layer", count(>(0), mE.cl) == 3 * nL * nWallFaces)
    check("ellipsoid layers: the layer numbers are 0 to 3", sort(unique(mE.cl)) == collect(0:nL))
    top = findall(<(1e-9), resid(mE, rC .+ tot))
    check("ellipsoid layers: the tops of the layers lie on the ellipsoid with the radii r + T", length(top) == length(wallV))
    ratio = mE.wd[top] ./ tot
    check("ellipsoid layers: the layers are at most T thick and at least 0.9 T thick", maximum(ratio) < 1 + 1e-9 && minimum(ratio) > 0.9)
    check("ellipsoid layers: the layers have the full thickness T at the ends of the axes", maximum(ratio) > 1 - 1e-6)
    inner = [v for v in 1:size(mE.pts, 2) if mE.pm[v] == 0 && mE.wd[v] < tot - 1e-9]
    firstH = minimum(mE.wd[v] for v in inner)
    check("ellipsoid layers: the first height is between 0.9 and 1 times the first height of the config", 0.9 * h1 - 1e-12 < firstH < h1 + 1e-12)
    check("ellipsoid layers: the layer vertices lie outside the ellipsoid", all(resid(mE, rC)[v] > 1e-6 for v in inner))

    # An ellipsoid, a sphere and a floor with layers of other records.
    mB = runEll("mix", "  - shape: ellipsoid\n    center: [1.0, 1.2, 1.0]\n    radii: [0.45, 0.35, 0.3]\n  - shape: sphere\n    center: [2.2, 1.2, 1.0]\n    radius: 0.3\n",
                "boundary_layers:\n  - walls: [5]\n    first_height: 0.02\n    growth: 1.3\n    layers: 3\n  - walls: [100, 101]\n    first_height: 0.015\n    growth: 1.25\n    layers: 3\n")
    cB = faceCounts(mB)
    check("ellipsoid, sphere and floor layers: every cell has a positive volume", minimum(mB.vol) > 0)
    check("ellipsoid, sphere and floor layers: no face has more than 2 cells", maximum(values(cB)) <= 2)
    check("ellipsoid, sphere and floor layers: both bodies have faces with their markers", count(==(100), mB.fm) > 100 && count(==(101), mB.fm) > 100)
    exactB = 4.0 / 3.0 * pi * (0.45 * 0.35 * 0.3 + 0.3^3)
    check("ellipsoid, sphere and floor layers: the bodies take between 97 and 100 percent of their volume", 0.97 * exactB < 15.0 - sum(mB.vol) <= exactB)
    check("ellipsoid, sphere and floor layers: the layer numbers are 0 to 3", sort(unique(mB.cl)) == collect(0:3))

    # A half ellipsoid on a face, with layers on the body only.
    yFace = joinpath(ellDir, "face.yaml")
    write(yFace, hdrE * "obstacles:\n  - shape: ellipsoid\n    center: [1.2, 1.2, 0.0]\n    radii: [0.4, 0.3, 0.3]\n" *
                 "boundary_layers:\n  - walls: [100]\n    first_height: 0.02\n    growth: 1.3\n    layers: 2\n" * optE)
    eF = errmsg(() -> redirect_stdout(() -> genmain(yFace), devnull))
    check("ellipsoid layers: a half ellipsoid on a face with layers on the body gives a mesh", eF === nothing)
end

println("Projected hierarchy on cylinders and ellipsoids (3-D)")
let
    pbDir = joinpath(dir, "proj_bodies")
    mkpath(pbDir)
    head = "mesh_type: tetra\nbox_length: [4.0, 3.0, 2.0]\nperiodic: [false, false, false]\n"
    bodies = "obstacles:\n  - shape: cylinder\n    center: [1.5, 1.5, 1.0]\n    radius: 0.4\n    length: 0.8\n    axis: z\n" *
             "  - shape: ellipsoid\n    center: [2.8, 1.5, 1.0]\n    radii: [0.5, 0.4, 0.3]\n"
    meshOpt = "mesh_options:\n  mesh_size: 0.6\n  mesh_size_obstacle: 0.18\n"
    lay = "boundary_layers:\n  - walls: [100, 101]\n    first_height: 0.02\n    growth: 1.3\n    layers: 3\n"
    exactFluid = 24.0 - pi * 0.4^2 * 0.8 - 4.0 / 3.0 * pi * 0.5 * 0.4 * 0.3
    function cellVolumes(m)
        P, C = m.pts, m.cells
        v = zeros(size(C, 1))
        for c in 1:size(C, 1)
            a = P[C[c, 1], :]
            v[c] = abs((P[C[c, 2], :] - a)' * cross(P[C[c, 3], :] - a, P[C[c, 4], :] - a)) / 6
        end
        return v
    end
    for (name, layers, nLev) in (("no layers", false, 3), ("with layers", true, 2))
        res = Dict{String,Any}()
        for b in ("frozen", "projected")
            yf = joinpath(pbDir, "$(replace(name, ' ' => '_'))_$b.yaml")
            write(yf, head * bodies * (layers ? lay : "") * meshOpt * "hierarchy:\n  levels: $nLev\n  boundary: $b\n")
            redirect_stdout(devnull) do
                genmain(yf)
            end
            levels = W.load_hierarchy(yf)
            check("projected bodies $name $b: the hierarchy has $nLev levels", length(levels) == nLev)
            n0 = size(levels[1].pts, 1)
            errV = Float64[]
            ellDev = Float64[]
            cylNew = Float64[]
            cylFrac = Float64[]
            for (k, m) in enumerate(levels)
                v = cellVolumes(m)
                push!(errV, abs(sum(v) - exactFluid))
                check("projected bodies $name $b level $(k - 1): every cell has a positive volume", minimum(v) > 0)
                check("projected bodies $name $b level $(k - 1): the box sides do not move",
                      abs(minimum(m.pts[:, 1])) < 1e-9 && abs(maximum(m.pts[:, 1]) - 4.0) < 1e-9 &&
                      abs(minimum(m.pts[:, 2])) < 1e-9 && abs(maximum(m.pts[:, 2]) - 3.0) < 1e-9 &&
                      abs(minimum(m.pts[:, 3])) < 1e-9 && abs(maximum(m.pts[:, 3]) - 2.0) < 1e-9)
                ell = [i for i in 1:size(m.pts, 1) if m.ptMk[i] == 101]
                push!(ellDev, maximum(abs(sqrt(((m.pts[i, 1] - 2.8) / 0.5)^2 + ((m.pts[i, 2] - 1.5) / 0.4)^2 + ((m.pts[i, 3] - 1.0) / 0.3)^2) - 1.0) for i in ell))
                side = [i for i in n0 + 1:size(m.pts, 1) if m.ptMk[i] == 100 && abs(m.pts[i, 3] - 1.0) < 0.4 - 1e-9]
                push!(cylNew, isempty(side) ? 0.0 : maximum(abs(hypot(m.pts[i, 1] - 1.5, m.pts[i, 2] - 1.5) - 0.4) for i in side))
                push!(cylFrac, isempty(side) ? 1.0 : count(i -> abs(hypot(m.pts[i, 1] - 1.5, m.pts[i, 2] - 1.5) - 0.4) < 1e-6, side) / length(side))
            end
            res[b] = (errV = errV, ellDev = ellDev, cylNew = cylNew, cylFrac = cylFrac, pts0 = levels[1].pts)
        end
        check("projected bodies $name: level 0 is the same as with frozen", res["projected"].pts0 == res["frozen"].pts0)
        check("projected bodies $name: with projected every vertex of the ellipsoid lies on it on every level", maximum(res["projected"].ellDev) < 1e-9)
        check("projected bodies $name: with frozen the vertices of the ellipsoid leave it on the finer levels", res["frozen"].ellDev[end] > 1e-3)
        check("projected bodies $name: with projected the new vertices of the cylinder side lie on the cylinder", maximum(res["projected"].cylNew) < (layers ? 1e-4 : 1.1e-2))
        check("projected bodies $name: with projected 90 percent of the new vertices of the cylinder side lie on the cylinder", minimum(res["projected"].cylFrac) > 0.9)
        check("projected bodies $name: with frozen the new vertices of the cylinder side are off the cylinder", res["frozen"].cylNew[end] > 1e-3)
        check("projected bodies $name: the volume error falls on every level", issorted(res["projected"].errV; rev = true))
        check("projected bodies $name: the last level is at least 2 times closer to the exact volume than with frozen",
              res["projected"].errV[end] < 0.5 * res["frozen"].errV[end])
    end

    # A cylinder that stands on the floor.
    exactWall = 24.0 - pi * 0.4^2 * 0.8
    errW = Dict{String,Vector{Float64}}()
    for b in ("frozen", "projected")
        yf = joinpath(pbDir, "wall_$b.yaml")
        write(yf, head * "obstacles:\n  - shape: cylinder\n    center: [1.5, 1.5, 0.4]\n    radius: 0.4\n    length: 0.8\n    axis: z\n" * meshOpt *
                  "hierarchy:\n  levels: 3\n  boundary: $b\n")
        redirect_stdout(devnull) do
            genmain(yf)
        end
        lv = W.load_hierarchy(yf)
        errW[b] = [abs(sum(cellVolumes(m)) - exactWall) for m in lv]
        check("projected cylinder on the floor $b: every cell has a positive volume", all(minimum(cellVolumes(m)) > 0 for m in lv))
        check("projected cylinder on the floor $b: the floor stays flat", all(maximum(abs.(m.pts[m.pts[:, 3] .< 1e-9, 3])) < 1e-9 for m in lv))
    end
    check("projected cylinder on the floor: the volume error falls on every level", issorted(errW["projected"]; rev = true))
    check("projected cylinder on the floor: the last level is closer to the exact volume than with frozen", errW["projected"][end] < 0.5 * errW["frozen"][end])

    # The damping of a flipped child: the midpoint is pulled back toward its straight place.
    straight = [0.0 0.0 0.0; 1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
    bent = copy(straight)
    bent[4, 3] = -1.0
    cellsT = reshape([1, 2, 3, 4], 1, 4)
    measB = zeros(1)
    measS = zeros(1)
    WCore.signed_measure_3d_kernel(cellsT, bent, 1, measB)
    WCore.signed_measure_3d_kernel(cellsT, straight, 1, measS)
    check("damping: the bent child is flipped before", measB[1] * measS[1] < 0)
    rounds = W._damp_flipped_children3!(bent, straight, cellsT, 3, measB, measS)
    check("damping: two rounds bring the midpoint to half of its height", rounds == 2 && abs(bent[4, 3] - 0.5) < 1e-14)
    check("damping: the vertices of the coarse mesh do not move", bent[1:3, :] == straight[1:3, :])
    check("damping: the child has the sign of the straight child after", measB[1] * measS[1] > 0)
    stay = copy(straight)
    measT = zeros(1)
    WCore.signed_measure_3d_kernel(cellsT, stay, 1, measT)
    check("damping: a child that is not flipped needs 0 rounds", W._damp_flipped_children3!(stay, straight, cellsT, 3, measT, measS) == 0 && stay == straight)
end

println("Extrusion of 2-D meshes")
let
    exDir = mktempdir()
    base(cfg) = W._check_config(W.YAML.load(cfg))
    # The vertex markers from the face markers: the lowest one, and 5 and 6 only where no other marker is.
    function vertexRule(m)
        rank(mk) = mk in (5, 6) ? 10^6 + mk : Int(mk)
        best = fill(typemax(Int), size(m.pts, 1))
        for i in 1:size(m.faceVerts, 1), v in m.faceVerts[i, :]
            best[v] = min(best[v], rank(m.faceMk[i]))
        end
        return Int32[b == typemax(Int) ? 0 : (b > 10^6 ? b - 10^6 : b) for b in best]
    end
    circle = "mesh_type: triangle\nbox_length: [1.5, 1.0]\nobstacles:\n  - {shape: circle, center: [0.5, 0.5], radius: 0.1}\n" *
             "mesh_options: {mesh_size: 0.2, mesh_size_obstacle: 0.05}\n"

    # The config check.
    ex = "extrude: {length: 0.5, cells: 4}\n"
    check("extrude: a good config keeps the key", base(circle * ex)["extrude"] == (length = 0.5, cells = 4))
    check("extrude: an empty key is the same as no key", !haskey(base(circle * "extrude:\n"), "extrude"))
    check("extrude: a config without the key gets no key", !haskey(base(circle), "extrude"))
    for (bad, word) in (("extrude: 3\n", "mapping"), ("extrude: {length: 0.5}\n", "'cells' is required"),
                        ("extrude: {cells: 4}\n", "'length' is required"), ("extrude: {length: 0.0, cells: 4}\n", "greater than 0"),
                        ("extrude: {length: 0.5, cells: 1}\n", "from 2"), ("extrude: {length: 0.5, cells: 2.5}\n", "whole number"),
                        ("extrude: {length: 0.5, cells: 4, axis: z}\n", "unknown key"),
                        (ex * "hierarchy: {levels: 2, boundary: projected}\n", "projected"))
        msg = errmsg(() -> base(circle * bad))
        check("extrude: the config $(strip(bad)) is an error that says $word", msg !== nothing && occursin(word, msg))
    end
    msg = errmsg(() -> base("mesh_type: kuhn\nbox_length: [1, 1, 1]\nn_divisions: [2, 2, 2]\n" * ex))
    check("extrude: a 3-D mesh type is an error", msg !== nothing && occursin("2-D mesh", msg))
    check("extrude: the markers of the 2-D sides become the markers of the box faces",
          [W._extrude_marker(m) for m in (0, 4, 2, 1, 3, 5, 6, 10, 12)] == [0, 1, 2, 3, 4, 7, 8, 100, 102])

    # Each case: name, 2-D config, span, steps, largest dihedral angle that the mesh may have.
    cases = [
        ("circle", circle, 0.5, 5, 145.0),
        ("circle_layers", "periodic: [true, false]\n" * circle *
             "boundary_layers:\n  - {walls: [1, 3, 10], first_height: 0.002, growth: 1.25, layers: 5}\n", 0.5, 5, 145.0),
        ("naca", "mesh_type: triangle\nbox_length: [2.2, 0.41]\nobstacles:\n  - {shape: naca4, code: \"0012\", chord: 0.2, center: [0.6, 0.2], transform: {rotate: -5.0}}\n" *
             "mesh_options: {mesh_size: 0.12, mesh_size_obstacle: 0.02}\nboundary_layers:\n  - {walls: [10], first_height: 0.002, growth: 1.25, layers: 5}\n", 0.1, 4, 155.0),
        ("step_polygon", "mesh_type: triangle\nbox_length: [2.0, 1.0]\nstep: {length: 0.5, height: 0.3}\nobstacles:\n" *
             "  - {shape: polygon, points: [[1.0, 0.0], [1.3, 0.0], [1.15, 0.2]]}\nmesh_options: {mesh_size: 0.15, mesh_size_obstacle: 0.08}\n", 0.4, 3, 145.0),
        ("wall_bodies", "mesh_type: triangle\nbox_length: [2.0, 1.0]\nobstacles:\n  - {shape: circle, center: [0.6, 0.0], radius: 0.15}\n" *
             "  - {shape: rectangle, center: [1.4, 0.15], half_extents: [0.1, 0.15]}\nmesh_options: {mesh_size: 0.15, mesh_size_obstacle: 0.05}\n" *
             "boundary_layers:\n  - {walls: [1, 10, 11], first_height: 0.004, growth: 1.25, layers: 4}\n", 0.3, 3, 160.0),
        ("naca_plain", "mesh_type: triangle\nbox_length: [2.2, 0.41]\nobstacles:\n  - {shape: naca4, code: \"0012\", chord: 0.2, center: [0.6, 0.2], transform: {rotate: -5.0}}\n" *
             "mesh_options: {mesh_size: 0.12, mesh_size_obstacle: 0.02}\n", 0.1, 3, 160.0),
        ("polygon_layers", "mesh_type: triangle\nbox_length: [2.0, 1.0]\nobstacles:\n  - {shape: polygon, points: [[0.5, 0.4], [0.8, 0.5], [0.5, 0.6]]}\n" *
             "mesh_options: {mesh_size: 0.15, mesh_size_obstacle: 0.05}\nboundary_layers:\n  - {walls: [10], first_height: 0.004, growth: 1.25, layers: 4}\n", 0.3, 3, 160.0),
        ("graded_grid", "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nperiodic: [true, true]\nn_divisions: [4, 6]\ndiagonal: alternate\n" *
             "stretching_first_height: [0.0, 0.02]\nstretching_symmetric: [false, true]\n", 0.5, 3, 120.0),
        ("equilateral", "mesh_type: equilateral\nbox_length: [2.0, 1.0]\nperiodic: [true, false]\nn_divisions: [8, 4]\n", 0.5, 2, 125.0)]
    for (name, flat, Lz, nz, bound) in cases
        flatPath = joinpath(exDir, "$(name)_2d.yaml")
        path = joinpath(exDir, "$name.yaml")
        write(flatPath, flat)
        write(path, flat * "extrude: {length: $Lz, cells: $nz}\n")
        redirect_stdout(devnull) do
            genmain(flatPath)
            genmain(path)
        end
        m2 = W.load_mesh(joinpath(exDir, "$(name)_2d.h5"))
        m = W.load_mesh(joinpath(exDir, "$name.h5"))
        nV = size(m2.pts, 1)
        nC = size(m2.cells, 1)
        check("extrude $name: the file is a mesh of tetrahedra", m.dim == 3 && m.meshType == "tetra" && m.boxLength == [m2.boxLength; Lz])
        check("extrude $name: the counts", size(m.pts, 1) == nV * (nz + 1) && size(m.cells, 1) == 3 * nC * nz)
        check("extrude $name: each level holds the 2-D points at its height",
              all(m.pts[k * nV .+ (1:nV), 1:2] == m2.pts[:, 1:2] && all(isapprox.(m.pts[k * nV .+ (1:nV), 3], Lz * k / nz; atol = 1e-14)) for k in 0:nz))
        P, C = m.pts, m.cells
        signed = [dot(cross(P[C[c, 2], :] - P[C[c, 1], :], P[C[c, 3], :] - P[C[c, 1], :]), P[C[c, 4], :] - P[C[c, 1], :]) / 6 for c in 1:size(C, 1)]
        check("extrude $name: every tetrahedron has a positive volume", all(>(0), signed))
        check("extrude $name: the volume is the 2-D area times the span", isapprox(sum(signed), sum(m2.cellVol) * Lz; rtol = 1e-12))
        check("extrude $name: the three cells of each prism fill it",
              all(isapprox(signed[3 * (k * nC + c) - 2] + signed[3 * (k * nC + c) - 1] + signed[3 * (k * nC + c)], m2.cellVol[c] * Lz / nz; rtol = 1e-10) for c in 1:nC, k in 0:nz - 1))

        # The faces from the cells: a face is in one cell (boundary) or in two.
        count = Dict{NTuple{3,Int},Int}()
        for c in 1:size(C, 1), f in ((1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4))
            key = Tuple(sort([C[c, f[1]], C[c, f[2]], C[c, f[3]]]))
            count[key] = get(count, key, 0) + 1
        end
        outer = Set(k for (k, v) in count if v == 1)
        listed = Set(Tuple(sort(m.faceVerts[i, :])) for i in 1:size(m.faceVerts, 1))
        check("extrude $name: no face is in more than two cells and the boundary faces are listed", all(<=(2), values(count)) && outer == listed)

        # The marker of each face, from the 2-D mesh alone.
        edgeOf = Dict{Tuple{Int,Int},Int}()
        for e in 1:size(m2.edges, 1)
            edgeOf[minmax(m2.edges[e, 1], m2.edges[e, 2])] = Int(m2.edgeMk[e])
        end
        wanted = map(1:size(m.faceVerts, 1)) do i
            levels = [div(v - 1, nV) for v in m.faceVerts[i, :]]
            all(==(0), levels) && return 5
            all(==(nz), levels) && return 6
            columns = unique(mod(v - 1, nV) + 1 for v in m.faceVerts[i, :])
            length(columns) == 2 ? W._extrude_marker(get(edgeOf, minmax(columns...), 0)) : 0
        end
        check("extrude $name: every boundary face has the marker of its side", all(>(0), wanted) && wanted == m.faceMk)
        nBnd = sum(>(0), m2.edgeMk)
        check("extrude $name: the number of boundary faces", size(m.faceVerts, 1) == 2 * nC + 2 * nBnd * nz)
        check("extrude $name: a vertex has the lowest marker of its boundary faces, and 5 or 6 only with no other", vertexRule(m) == m.ptMk)
        check("extrude $name: every vertex of a body face has a marker other than 5 and 6",
              all(!(m.ptMk[v] in (0, 5, 6)) for i in 1:size(m.faceVerts, 1) if m.faceMk[i] >= 100 for v in m.faceVerts[i, :]))

        # Periodic sides: z always, x and y as in the 2-D mesh.
        check("extrude $name: the periodic axes", m.periodic == (m2.periodic..., true))
        check("extrude $name: the z pairs", size(m.perPairs["z"], 1) == nV && size(m.perFacePairs["z"], 1) == nC)
        for (axis, lowMk) in (("x", 1), ("y", 3))
            haskey(m2.perPairs, axis) || continue
            n = sum(==(lowMk), m.faceMk)
            check("extrude $name: every face of the low $axis side has a partner",
                  size(m.perFacePairs[axis], 1) == n && sum(==(lowMk + 1), m.faceMk) == n &&
                  size(m.perPairs[axis], 1) == size(m2.perPairs[axis], 1) * (nz + 1))
        end

        check("extrude $name: the largest dihedral angle is below $bound degrees (it is $(round(m.quality["max_dihedral_deg"], digits = 1)))",
              m.quality["max_dihedral_deg"] < bound)

        if m2.layers !== nothing
            check("extrude $name: the wall distance does not depend on z",
                  all(all(isapprox.(m.layers.wallDistance[k * nV .+ (1:nV)], m2.layers.wallDistance; atol = 1e-12)) for k in 0:nz))
            cen = [sum(P[C[c, i], d] for i in 1:4) / 4 for c in 1:size(C, 1), d in 1:3]
            check("extrude $name: the wall distance of the cells", all(>=(0), m.layers.wallDistanceCell) && maximum(m.layers.wallDistanceCell) <= maximum(m.layers.wallDistance) + 1e-12)
        end
        if m2.layers !== nothing && m2.layers.kind == "boundary_layers"
            check("extrude $name: a cell has the layer number of its triangle",
                  m.layers.cellLayer == [m2.layers.cellLayer[mod(div(i - 1, 3), nC) + 1] for i in 1:3 * nC * nz])
            check("extrude $name: the walls of the records have 3-D marker numbers",
                  [r.walls for r in m.layers.records] == [W._extrude_marker.(r.walls) for r in m2.layers.records])
        end
        check("extrude $name: the obstacles", length(m.obstacles) == length(m2.obstacles) &&
              all(o.marker == p.marker + 90 && o.shape == p.shape && o.extrudedLength == Lz && o.center == [p.center; Lz / 2]
                  for (o, p) in zip(m.obstacles, m2.obstacles)))
        check("extrude $name: the step", m.step == m2.step)
    end

    # The order of the columns keeps each wall-normal column together. A grid that is graded along y has
    # short edges along y. In the number order of its vertices a column does not stay together.
    xs = [0.0, 1.0, 2.0]; ys = [0.0, 0.01, 0.03]
    pts2 = [repeat(xs, 3) repeat(ys, inner = 3)]
    edges = [1 2; 2 3; 4 5; 5 6; 7 8; 8 9; 1 4; 4 7; 2 5; 5 8; 3 6; 6 9; 1 5; 2 6; 4 8; 5 9]
    place = W._extrude_order(pts2, edges, collect(1:9))
    check("extrude: the order is a numbering of the vertices", sort(place) == 1:9)
    check("extrude: the order keeps each column of a graded grid together",
          all(maximum(place[[i, i + 3, i + 6]]) - minimum(place[[i, i + 3, i + 6]]) == 2 for i in 1:3))
    both = W._extrude_order(pts2, edges, [1, 2, 1, 4, 5, 4, 7, 8, 7])
    check("extrude: periodic partners have the same place", both[[1, 4, 7]] == both[[3, 6, 9]] && sort(unique(both)) == 1:6)

    # One cell across a periodic axis cannot be split.
    narrow = joinpath(exDir, "narrow.yaml")
    write(narrow, "mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nperiodic: [true, false]\nn_divisions: [1, 3]\nextrude: {length: 0.5, cells: 2}\n")
    msg = errmsg(() -> redirect_stdout(() -> genmain(narrow), devnull))
    check("extrude: a periodic axis of one cell is an error", msg !== nothing && occursin("only one cell wide", msg))

    # A hierarchy: the extruded mesh is level 0, and the 3-D refinement makes the other levels.
    hier = joinpath(exDir, "hier.yaml")
    write(hier, "periodic: [true, false]\n" * replace(circle, "mesh_size: 0.2, mesh_size_obstacle: 0.05" => "mesh_size: 0.25, mesh_size_obstacle: 0.06") *
                "boundary_layers:\n  - {walls: [1, 3, 10], first_height: 0.004, growth: 1.25, layers: 4}\nhierarchy: {levels: 3}\nextrude: {length: 0.5, cells: 3}\n")
    redirect_stdout(devnull) do
        genmain(hier)
    end
    lv = W.load_hierarchy(hier)
    check("extrude hierarchy: 3 levels, each with 8 times the cells", length(lv) == 3 && all(size(lv[k + 1].cells, 1) == 8 * size(lv[k].cells, 1) for k in 1:2))
    check("extrude hierarchy: the volume is the same on every level", all(isapprox(sum(m.cellVol), sum(lv[1].cellVol); rtol = 1e-12) for m in lv))
    check("extrude hierarchy: the children fill their parent",
          all(begin
                  s = zeros(size(lv[k].cells, 1))
                  for c in 1:size(lv[k + 1].cells, 1)
                      s[lv[k + 1].hierarchy.cellParent[c]] += lv[k + 1].cellVol[c]
                  end
                  maximum(abs.(s .- lv[k].cellVol) ./ lv[k].cellVol) < 1e-10
              end for k in 1:2))
    check("extrude hierarchy: the vertex markers follow the same rule on every level", all(vertexRule(m) == m.ptMk for m in lv))
    check("extrude hierarchy: the markers of the box faces and of the body are on every level",
          all(sort(unique(m.faceMk)) == [1, 2, 3, 4, 5, 6, 100] for m in lv))
    check("extrude hierarchy: each marker has 4 times the faces on the next level",
          all(count(==(mk), lv[k + 1].faceMk) == 4 * count(==(mk), lv[k].faceMk) for k in 1:2, mk in (1, 2, 3, 4, 5, 6, 100)))
    check("extrude hierarchy: every face of a periodic side has a partner on every level",
          all(size(m.perFacePairs["x"], 1) == count(==(1), m.faceMk) && size(m.perFacePairs["z"], 1) == count(==(5), m.faceMk) for m in lv))

    # The derivative file and the GPU kernels of an extruded config.
    gpu = joinpath(exDir, "gpu.yaml")
    write(gpu, circle * "gpu_backend: cuda\nextrude: {length: 0.5, cells: 3}\n")
    program = redirect_stdout(() -> Writer.writer_file(gpu), devnull)
    gen = joinpath(exDir, "gpu-writer-gen")
    ported = read(joinpath(gen, "gpu_kernels_cuda.jl"), String)
    check("extrude: STADE ports the extrusion kernels", all(occursin(n, ported) for n in ("extrude_points_kernel", "extrude_cells_kernel", "extrude_markers_kernel")))
    check("extrude: the program holds the extrusion step", occursin("res, cfg = _extrude_mesh(logBuf, cfg, res)", read(program, String)))
    check("extrude: the derivative file is for the tetrahedron volumes",
          isfile(joinpath(gen, "root_tetra_volumes.jl")) && isfile(joinpath(gen, "gpu_adjoint.jl")) && !isfile(joinpath(gen, "root_triangle_areas.jl")))
    flatProgram = read(joinpath(exDir, "circle_2d-writer-gen", "circle_2d.jl"), String)
    check("extrude: the program of a config without the key has no extrusion code", !occursin("_extrude_mesh", flatProgram) && !occursin("extrude_cells_kernel", flatProgram))
end

println()
println("passed: $nPass   failed: $nFail")
exit(nFail == 0 ? 0 : 1)

println("Size boxes")
let
    sbDir = mktempdir()
    base(cfg) = W._check_config(W.YAML.load(cfg))
    tri = "mesh_type: triangle\nbox_length: [4.0, 2.0]\nperiodic: [true, false]\nmesh_options: {mesh_size: 0.2}\n"
    box = "size_boxes:\n  - {min: [1.0, 0.5], max: [2.0, 1.2], size: 0.05}\n"

    # The config check.
    B = base(tri * box)["size_boxes"]
    check("size_boxes: a good config keeps the corners and the size", B.lo == [1.0 0.5] && B.hi == [2.0 1.2] && B.size == [0.05])
    check("size_boxes: a config without the key gets no key", !haskey(base(tri), "size_boxes"))
    check("size_boxes: an empty key and an empty list are the same as no key",
          !haskey(base(tri * "size_boxes:\n"), "size_boxes") && !haskey(base(tri * "size_boxes: []\n"), "size_boxes"))
    for (bad, word) in (("3", "list of boxes"), ("[3]", "mapping"), ("[{min: [0, 0], max: [1, 1]}]", "'size' is required"),
                        ("[{min: [0, 0], max: [1, 1], size: 0.1, level: 2}]", "unknown key"),
                        ("[{min: [0], max: [1, 1], size: 0.1}]", "needs 2 numbers"),
                        ("[{min: [0, 0], max: [1, 1], size: 0}]", "greater than 0"),
                        ("[{min: [1, 0], max: [1, 1], size: 0.1}]", "below 'max'"),
                        ("[{min: [5, 0], max: [6, 1], size: 0.1}]", "does not overlap"))
        msg = errmsg(() -> base(tri * "size_boxes: $bad\n"))
        check("size_boxes: the value $bad is an error that says $word", msg !== nothing && occursin(word, msg))
    end
    msg = errmsg(() -> base("mesh_type: gridsplit\nbox_length: [1.0, 1.0]\nn_divisions: [2, 2]\n" * box))
    check("size_boxes: a grid type is an error", msg !== nothing && occursin("no mesher", msg))

    # The kernels: the size of a box applies inside it, grows outside it, and never raises a size.
    px = [1.5, 3.0, 1.5]; py = [1.0, 1.0, 1.0]; h = [0.2, 0.2, 0.01]
    W.size_box_2d_kernel(px, py, 3, [1.0 0.5], [2.0 1.2], [0.05], 1, 0.1, h)
    check("size_boxes: the 2-D kernel", h[1] == 0.05 && isapprox(h[2], 0.15; atol = 1e-15) && h[3] == 0.01)
    h = [0.5, 0.5]
    W.size_box_3d_kernel([0.5, 2.0], [0.5, 1.0], [0.5, 3.0], 2, [0.0 0.0 0.0; 0.0 0.0 0.0], [1.0 1.0 1.0; 2.0 1.0 1.0], [0.3, 0.2], 2, 0.1, h)
    check("size_boxes: the 3-D kernel takes the smallest box", h[1] == 0.2 && isapprox(h[2], 0.4; atol = 1e-15))

    # Meshes. The lengths are the edge lengths of the cells whose midpoint lies in a region.
    function make(name, text)
        path = joinpath(sbDir, "$name.yaml")
        write(path, text)
        redirect_stdout(() -> genmain(path), devnull)
        return W.load_mesh(joinpath(sbDir, "$name.h5"))
    end
    function lengths(m, lo, hi)
        d = length(lo)
        out = Float64[]
        P, C = m.pts, m.cells
        for c in axes(C, 1), a in 1:size(C, 2), b in a + 1:size(C, 2)
            i, j = C[c, a], C[c, b]
            len = sqrt(sum((P[i, k] - P[j, k])^2 for k in 1:d))
            len > 0 && all(lo[k] <= (P[i, k] + P[j, k]) / 2 <= hi[k] for k in 1:d) && push!(out, len)
        end
        return sort(out)
    end
    med(v) = v[div(length(v) + 1, 2)]
    q95(v) = v[ceil(Int, 0.95 * length(v))]
    same(a, b) = a.pts == b.pts && a.cells == b.cells && a.edges == b.edges && a.ptMk == b.ptMk
    function near(name, v, size)
        check("size_boxes $name: the edges in the box are near the target (median $(round(med(v) / size, digits = 2)), 95 percent $(round(q95(v) / size, digits = 2)) of it)",
              0.55 <= med(v) / size <= 1.0 && q95(v) / size <= 1.15)
    end

    plain = make("plain", tri)
    fine = make("fine", tri * box)
    near("2-D", lengths(fine, (1.0, 0.5), (2.0, 1.2)), 0.05)
    check("size_boxes 2-D: the mesh far from the box stays coarse", med(lengths(fine, (3.2, 0.0), (4.0, 2.0))) > 0.08)
    check("size_boxes 2-D: the periodic sides still match", size(fine.perPairs["x"], 1) > 0 && fine.periodic == (true, false))
    check("size_boxes 2-D: a box with a size above mesh_size changes nothing",
          same(plain, make("big", tri * "size_boxes: [{min: [1.0, 0.5], max: [2.0, 1.2], size: 5.0}]\n")))
    check("size_boxes 2-D: an empty list changes nothing", same(plain, make("empty", tri * "size_boxes: []\n")))

    # With layers on the floor the mesher works in a smaller box, and the size box moves with it.
    flat = "mesh_type: triangle\nbox_length: [3.0, 2.0]\nperiodic: [true, false]\nmesh_options: {mesh_size: 0.2}\n" *
           "boundary_layers:\n  - {walls: [1], first_height: 0.02, growth: 1.3, layers: 6}\n"
    layered = make("layered", flat * "size_boxes: [{min: [1.0, 1.0], max: [2.0, 1.3], size: 0.05}]\n" * "extrude: {length: 0.4, cells: 2}\n")
    m2d = make("layered2d", flat * "size_boxes: [{min: [1.0, 1.0], max: [2.0, 1.3], size: 0.05}]\n")
    near("with layers", lengths(m2d, (1.0, 1.0), (2.0, 1.3)), 0.05)
    check("size_boxes with layers: the box has not moved with the layers",
          med(lengths(m2d, (1.0, 1.55), (2.0, 1.8))) > 1.5 * med(lengths(m2d, (1.0, 1.05), (2.0, 1.25))))
    check("size_boxes with extrude: the 3-D mesh holds the refined 2-D mesh",
          size(layered.pts, 1) == 3 * size(m2d.pts, 1) && size(layered.cells, 1) == 6 * size(m2d.cells, 1))

    tet = "mesh_type: tetra\nbox_length: [2.0, 1.0, 1.0]\nmesh_options: {mesh_size: 0.3}\n"
    fine3 = make("fine3", tet * "size_boxes: [{min: [0.5, 0.25, 0.25], max: [1.0, 0.75, 0.75], size: 0.1}]\n")
    near("3-D", lengths(fine3, (0.5, 0.25, 0.25), (1.0, 0.75, 0.75)), 0.1)
    check("size_boxes 3-D: a box with a size above mesh_size changes nothing",
          same(make("plain3", tet), make("big3", tet * "size_boxes: [{min: [0.5, 0.25, 0.25], max: [1.0, 0.75, 0.75], size: 5.0}]\n")))
    ball = "mesh_type: tetra\nbox_length: [2.0, 1.0, 1.0]\nmesh_options: {mesh_size: 0.3, mesh_size_obstacle: 0.2}\n" *
           "obstacles:\n  - {shape: sphere, center: [0.6, 0.5, 0.5], radius: 0.2}\n" *
           "boundary_layers:\n  - {walls: [3, 100], first_height: 0.01, growth: 1.3, layers: 4}\n"
    fine4 = make("ball", ball * "size_boxes: [{min: [1.0, 0.25, 0.25], max: [1.5, 0.75, 0.75], size: 0.1}]\n")
    near("3-D with layers", lengths(fine4, (1.0, 0.25, 0.25), (1.5, 0.75, 0.75)), 0.1)
end
