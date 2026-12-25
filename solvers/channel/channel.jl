# Turbulent channel flow with linear tetrahedra. It needs kernels.jl and amg.jl (include them first), and
# on a GPU the STADE port gen/channel_kernels_cuda.jl.
#
# Method. Velocity and pressure are linear on the same vertices. Periodic images share one unknown.
# Time: second-order backward difference. Convection is skew-symmetric with exact integration and is
# extrapolated from the last three levels. Viscous terms are implicit.
# Pressure: incremental pressure correction. There is no upwinding and no added stabilization.
# Mass: lumped, in the momentum equation and in the velocity correction. The two must use the same mass matrix.
# With a consistent mass in the momentum equation and a lumped one in the correction, the pressure grew without
# bound after a few hundred steps at every time step.
# Forcing: a uniform body force along x keeps the bulk velocity constant. Its time mean gives u_tau^2.
#
# Units: half height 1, friction velocity near 1, viscosity 1 / Re_tau.
using SparseArrays, LinearAlgebra, Random, Printf, Serialization

# The backend. dev moves an array to it, host brings it back.
struct Run
    gpu::Bool
    dev::Function
    host::Function
    cache::Dict{Symbol,Any}
end

cpu_run() = Run(false, identity, identity, Dict{Symbol,Any}())

# Call a kernel on the backend.
function (run::Run)(f, args...)
    run.gpu || return f(args...)
    g = get!(() -> getfield(Main, Symbol(nameof(f), "_cuda")), run.cache, nameof(f))
    g(args...)
    return nothing
end

# Dof numbers with periodic images merged. allPairs has one pair of vertices in each row.
function channel_dofs(nv::Int, allPairs)
    parent = collect(1:nv)
    root(i) = (while parent[i] != i; parent[i] = parent[parent[i]]; i = parent[i]; end; i)
    for r in 1:size(allPairs, 1)
        a, b = root(Int(allPairs[r, 1])), root(Int(allPairs[r, 2]))
        a == b || (parent[max(a, b)] = min(a, b))
    end
    vdof = zeros(Int, nv)
    n = 0
    for v in 1:nv
        r = root(v)
        r == v && (n += 1; vdof[v] = n)
        r == v || (vdof[v] = vdof[r])
    end
    return vdof, n
end

# Gradient of each shape function (nc, 4, 3) and volume of each cell.
function cell_geometry(pts, cells)
    nc = size(cells, 1)
    grad = zeros(nc, 4, 3)
    vol = zeros(nc)
    for c in 1:nc
        p1 = cells[c, 1]
        J = [pts[cells[c, a + 1], d] - pts[p1, d] for d in 1:3, a in 1:3]
        dj = det(J)
        vol[c] = abs(dj) / 6
        Ji = inv(J)
        for a in 1:3, d in 1:3
            grad[c, a + 1, d] = Ji[a, d]
        end
        for d in 1:3
            grad[c, 1, d] = -(grad[c, 2, d] + grad[c, 3, d] + grad[c, 4, d])
        end
    end
    return grad, vol
end

# Row pointers and sorted columns of the vertex graph (with the diagonal).
function csr_pattern(cd::Matrix{Int64}, n::Int)
    nc = size(cd, 1)
    count = zeros(Int, n)
    for c in 1:nc, a in 1:4
        count[cd[c, a]] += 4
    end
    start = cumsum(vcat(1, count))
    fill_at = start[1:n]
    raw = zeros(Int, start[end] - 1)
    for c in 1:nc, a in 1:4
        i = cd[c, a]
        for b in 1:4
            raw[fill_at[i]] = cd[c, b]
            fill_at[i] += 1
        end
    end
    ptr = zeros(Int64, n + 1)
    ptr[1] = 1
    col = Int64[]
    sizehint!(col, 16 * n)
    for i in 1:n
        row = view(raw, start[i]:start[i + 1] - 1)
        sort!(row)
        last = 0
        for j in row
            j == last || push!(col, j)
            last = j
        end
        ptr[i + 1] = length(col) + 1
    end
    return ptr, col
end

# The matrices on the vertex graph: stiffness K, the three first-derivative matrices
# G_d[a, b] = integral of phi_a d(phi_b)/dx_d, and the lumped mass.
function assemble(cd, grad, vol, n, ptr, col)
    nnzp = length(col)
    K = zeros(nnzp); Gx = zeros(nnzp); Gy = zeros(nnzp); Gz = zeros(nnzp)
    ml = zeros(n)
    for c in 1:size(cd, 1)
        V = vol[c]
        for a in 1:4
            i = cd[c, a]
            ml[i] += V / 4
            r0 = ptr[i]
            row = view(col, r0:ptr[i + 1] - 1)
            for b in 1:4
                k = r0 - 1 + searchsortedfirst(row, cd[c, b])
                K[k] += V * (grad[c, a, 1] * grad[c, b, 1] + grad[c, a, 2] * grad[c, b, 2] + grad[c, a, 3] * grad[c, b, 3])
                Gx[k] += V / 4 * grad[c, b, 1]
                Gy[k] += V / 4 * grad[c, b, 2]
                Gz[k] += V / 4 * grad[c, b, 3]
            end
        end
    end
    return K, Gx, Gy, Gz, ml
end

# Everything that does not change in time, plus the state.
mutable struct ChannelFlow
    run::Run
    n::Int
    nc::Int
    nb::Int                  # number of partial sums of a dot product
    volume::Float64
    nu::Float64
    ubulk::Float64
    dt::Float64
    # backend arrays
    cells::Any; grad::Any; vol::Any
    ptr::Any; col::Any; A::Any; K::Any; Gx::Any; Gy::Any; Gz::Any
    ml::Any; mli::Any; mask::Any; dinvA::Any; ones::Any
    amg::AMG
    part::Any
    wforce::Any              # velocity of a unit force
    wbulk::Float64
    # state
    u1::Any; u0::Any; us::Any
    p::Any; phi::Any
    conv1::Any; conv0::Any; convm::Any
    force::Float64
    step::Int
    t::Float64
    # work
    b::Any; w::Any; gp::Any; r::Any; z::Any; q::Any; d::Any
    s1::Any; s2::Any; s3::Any; s4::Any; s5::Any
    # statistics
    sums::Any
    nsum::Int
    its::Vector{Int}         # momentum and pressure iterations of the last step
end

# Set up the solver for the mesh m (the result of load_mesh). wallMarkers are the face markers of the walls.
function ChannelFlow(run::Run, m; retau::Float64 = 182.088, ubulk::Float64 = 15.691, dt::Float64 = 1.5e-3,
                 wallMarkers = (3, 4), verbose::Bool = false)
    t0 = time()
    note(s) = verbose && println(stderr, "setup: ", s, " at ", round(time() - t0; digits = 1), " s")
    pts = m.pts
    vdof, n = channel_dofs(size(pts, 1), m.allPairs)
    nc = size(m.cells, 1)
    cd = Matrix{Int64}(undef, nc, 4)
    for c in 1:nc, a in 1:4
        cd[c, a] = vdof[m.cells[c, a]]
    end
    grad, vol = cell_geometry(pts, m.cells)
    note("geometry, $n dofs, $nc cells")
    ptr, col = csr_pattern(cd, n)
    K, Gx, Gy, Gz, ml = assemble(cd, grad, vol, n, ptr, col)
    note("assembly, $(length(col)) entries")
    mask = ones(n)
    for f in eachindex(m.faceMk)
        m.faceMk[f] in wallMarkers || continue
        for a in 1:3
            mask[vdof[m.faceVerts[f, a]]] = 0.0
        end
    end
    count(==(0.0), mask) > 0 || error("ChannelFlow: no wall dof")
    nu = 1.0 / retau
    A = nu .* K
    dinvA = zeros(n)
    for i in 1:n
        k = ptr[i] - 1 + searchsortedfirst(view(col, ptr[i]:ptr[i + 1] - 1), i)
        A[k] += 1.5 / dt * ml[i]
        dinvA[i] = 1.0 / A[k]
    end
    # K is symmetric, so its CSR arrays are also CSC arrays
    Ks = SparseMatrixCSC(n, n, copy(ptr), copy(col), copy(K))
    amg = build_amg(Ks, run.dev; verbose = verbose)
    note("multigrid")
    dev = run.dev
    z1() = dev(zeros(n))
    z3() = dev(zeros(n, 3))
    nb = min(n, 4096)
    ch = ChannelFlow(run, n, nc, nb, sum(vol), nu, ubulk, dt,
                 dev(cd), dev(grad), dev(vol),
                 dev(ptr), dev(col), dev(A), dev(K), dev(Gx), dev(Gy), dev(Gz),
                 dev(ml), dev(1.0 ./ ml), dev(mask), dev(dinvA), dev(ones(n)),
                 amg, dev(zeros(nb)),
                 z3(), 0.0,
                 z3(), z3(), z3(), z1(), z1(), z3(), z3(), z3(),
                 0.0, 0, 0.0,
                 z3(), z3(), z3(), z3(), z3(), z3(), z3(),
                 z1(), z1(), z1(), z1(), z1(),
                 dev(zeros(n, 7)), 0, [0, 0])
    # response to a unit force
    bw = zeros(n, 3)
    bw[:, 1] .= mask .* ml
    momentum_solve!(ch, ch.wforce, dev(bw); tol = 1e-10)
    ch.wbulk = bulk(ch, ch.wforce)
    note("unit force response, bulk $(ch.wbulk)")
    return ch
end

function dot_blocks(ch::ChannelFlow, x, y, len)
    ch.run(dot_kernel, x, y, len, ch.nb, ch.part)
    return sum(ch.run.host(ch.part))
end

# Bulk (volume mean) velocity along x.
bulk(ch::ChannelFlow, u) = dot_blocks(ch, ch.ml, u, ch.n) / ch.volume

# Conjugate gradients with the diagonal preconditioner for A x = b, three components at once.
# x holds the start vector (zero on the walls).
function momentum_solve!(ch::ChannelFlow, x, b; tol::Float64 = 1e-6, maxit::Int = 200)
    run = ch.run
    n = ch.n
    n3 = 3 * n
    r, z, p, q = ch.r, ch.z, ch.d, ch.q
    run(spmv3_kernel, ch.ptr, ch.col, ch.A, ch.mask, x, n, q)
    run(lincomb_kernel, 1.0, b, -1.0, q, n3, r)
    bb = dot_blocks(ch, b, b, n3)
    bb == 0.0 && return 0
    run(jacobi3_kernel, ch.dinvA, r, n, z)
    run(lincomb_kernel, 1.0, z, 0.0, z, n3, p)
    rz = dot_blocks(ch, r, z, n3)
    for it in 1:maxit
        run(spmv3_kernel, ch.ptr, ch.col, ch.A, ch.mask, p, n, q)
        alpha = rz / dot_blocks(ch, p, q, n3)
        run(lincomb_kernel, 1.0, x, alpha, p, n3, x)
        run(lincomb_kernel, 1.0, r, -alpha, q, n3, r)
        rr = dot_blocks(ch, r, r, n3)
        rr <= tol^2 * bb && return it
        isfinite(rr) || error("momentum_solve!: not finite")
        run(jacobi3_kernel, ch.dinvA, r, n, z)
        rzNew = dot_blocks(ch, r, z, n3)
        run(lincomb_kernel, 1.0, z, rzNew / rz, p, n3, p)
        rz = rzNew
    end
    return maxit
end

# Conjugate gradients with one V-cycle as preconditioner for K x = b. b must have a zero sum.
function pressure_solve!(ch::ChannelFlow, x, b; tol::Float64 = 1e-3, maxit::Int = 200)
    run = ch.run
    n = ch.n
    r, z, p, q = ch.s1, ch.s2, ch.s3, ch.s4
    run(residual_kernel, ch.ptr, ch.col, ch.K, x, b, n, r)
    bb = dot_blocks(ch, b, b, n)
    bb == 0.0 && return 0
    dot_blocks(ch, r, r, n) <= tol^2 * bb && return 0
    vcycle!(run, ch.amg, 1, z, r)
    run(lincomb_kernel, 1.0, z, 0.0, z, n, p)
    rz = dot_blocks(ch, r, z, n)
    for it in 1:maxit
        run(spmv_kernel, ch.ptr, ch.col, ch.K, p, n, q)
        alpha = rz / dot_blocks(ch, p, q, n)
        run(lincomb_kernel, 1.0, x, alpha, p, n, x)
        run(lincomb_kernel, 1.0, r, -alpha, q, n, r)
        rr = dot_blocks(ch, r, r, n)
        rr <= tol^2 * bb && return it
        isfinite(rr) || error("pressure_solve!: not finite")
        vcycle!(run, ch.amg, 1, z, r)
        rzNew = dot_blocks(ch, r, z, n)
        run(lincomb_kernel, 1.0, z, rzNew / rz, p, n, p)
        rz = rzNew
    end
    return maxit
end

# Set the initial velocity from a host array (n, 3). The older levels equal the first.
function set_velocity!(ch::ChannelFlow, u)
    n3 = 3 * ch.n
    copyto!(ch.u1, ch.run.dev(u))
    ch.run(lincomb_kernel, 1.0, ch.u1, 0.0, ch.u1, n3, ch.u0)
    ch.run(fill_kernel, 0.0, n3, ch.conv1)
    ch.run(convection_kernel, ch.cells, ch.grad, ch.vol, ch.u1, ch.nc, ch.conv1)
    ch.run(lincomb_kernel, 1.0, ch.conv1, 0.0, ch.conv1, n3, ch.conv0)
    ch.run(lincomb_kernel, 1.0, ch.conv1, 0.0, ch.conv1, n3, ch.convm)
    ch.step = 0
    ch.t = 0.0
    return ch
end

# One time step.
function step!(ch::ChannelFlow)
    run = ch.run
    n = ch.n
    n3 = 3 * n
    dt = ch.dt
    # convection of the last level; the two older ones are in conv0 and convm
    if ch.step > 0
        ch.convm, ch.conv0, ch.conv1 = ch.conv0, ch.conv1, ch.convm
        run(fill_kernel, 0.0, n3, ch.conv1)
        run(convection_kernel, ch.cells, ch.grad, ch.vol, ch.u1, ch.nc, ch.conv1)
    end
    # right-hand side of the momentum equation with the last force
    run(history_kernel, ch.u1, ch.u0, dt, n3, ch.w)
    run(mass_kernel, ch.ml, ch.w, n, ch.b)
    run(gradient_kernel, ch.ptr, ch.col, ch.Gx, ch.Gy, ch.Gz, ch.p, n, ch.gp)
    run(momentum_rhs_kernel, ch.mask, ch.ml, ch.conv1, ch.conv0, ch.convm, ch.gp, ch.force, n, ch.b)
    run(lincomb_kernel, 2.0, ch.u1, -1.0, ch.u0, n3, ch.us)
    ch.its[1] = momentum_solve!(ch, ch.us, ch.b)
    # the force that gives the bulk velocity
    df = (ch.ubulk - bulk(ch, ch.us)) / ch.wbulk
    ch.force += df
    run(lincomb_kernel, 1.0, ch.us, df, ch.wforce, n3, ch.us)
    # pressure increment
    run(divergence_kernel, ch.ptr, ch.col, ch.Gx, ch.Gy, ch.Gz, ch.us, -1.5 / dt, n, ch.s5)
    run(shift_kernel, -dot_blocks(ch, ch.s5, ch.ones, n) / n, n, ch.s5)
    ch.its[2] = pressure_solve!(ch, ch.phi, ch.s5)
    # correction of the velocity and the pressure
    run(gradient_kernel, ch.ptr, ch.col, ch.Gx, ch.Gy, ch.Gz, ch.phi, n, ch.gp)
    run(correct_kernel, ch.mask, ch.mli, ch.gp, dt / 1.5, n, ch.us)
    run(lincomb_kernel, 1.0, ch.p, 1.0, ch.phi, n, ch.p)
    ch.u0, ch.u1, ch.us = ch.u1, ch.us, ch.u0
    ch.step += 1
    ch.t += dt
    if ch.step % 100 == 0
        run(shift_kernel, -dot_blocks(ch, ch.p, ch.ones, n) / n, n, ch.p)
    end
    return ch
end

# Numbers that show the state of the flow: convective CFL estimate, root mean square of v and w, root mean
# square of the nodal divergence in wall units, largest velocity component.
function diagnostics(ch::ChannelFlow)
    run = ch.run
    n = ch.n
    run(fill_kernel, 0.0, n, ch.s1)
    run(cfl_kernel, ch.cells, ch.grad, ch.vol, ch.u1, ch.dt, ch.nc, ch.s1)
    run(divergence_kernel, ch.ptr, ch.col, ch.Gx, ch.Gy, ch.Gz, ch.u1, 1.0, n, ch.s2)
    cfl = run.host(ch.s1) ./ run.host(ch.ml)
    div = run.host(ch.s2) ./ run.host(ch.ml)
    u = run.host(ch.u1)
    mask = run.host(ch.mask)
    free = mask .== 1.0
    return (cfl = maximum(cfl), vrms = sqrt(sum(abs2, view(u, :, 2)) / n), wrms = sqrt(sum(abs2, view(u, :, 3)) / n),
            divplus = sqrt(sum(abs2, div[free]) / count(free)) * ch.nu, umax = maximum(abs, u))
end

# Initial velocity: the mean profile of Reichardt scaled to the bulk velocity, plus large disturbances
# that are periodic in the box. Both meshes use the same field at their own vertices.
function initial_velocity(ch_n::Int, m, retau::Float64, ubulk::Float64; seed::Int = 2)
    vdof, n = channel_dofs(size(m.pts, 1), m.allPairs)
    n == ch_n || error("initial_velocity: dof count")
    Lx, Lz = m.boxLength[1], m.boxLength[3]
    reich(yp) = log(1 + 0.41yp) / 0.41 + 7.8 * (1 - exp(-yp / 11) - yp / 11 * exp(-yp / 3))
    ys = range(0.0, 1.0; length = 4001)
    prof = [reich(y * retau) for y in ys]
    meanU = (sum(prof) - 0.5 * (prof[1] + prof[end])) / 4000
    scale = ubulk / meanU
    rng = Xoshiro(seed)
    modes = [(1, 3, 1.0), (1, 4, 0.8), (2, 5, 0.7), (3, 2, 0.5)]
    phases = [2pi .* rand(rng, 4) for _ in modes]
    u = zeros(n, 3)
    done = falses(n)
    for v in 1:size(m.pts, 1)
        i = vdof[v]
        done[i] && continue
        done[i] = true
        x, y, z = m.pts[v, 1], m.pts[v, 2], m.pts[v, 3]
        eta = y - 1.0
        d = max(0.0, 1.0 - abs(eta))
        u[i, 1] = scale * reich(d * retau)
        f = (1 - eta^2)^2                       # zero value and slope at the walls
        fp = -4 * eta * (1 - eta^2)
        for (k, (mx, mz, amp)) in enumerate(modes)
            ax = 2pi * mx * x / Lx
            az = 2pi * mz * z / Lz
            kz = 2pi * mz / Lz
            ph = phases[k]
            # v = d(psi)/dz, w = -d(psi)/dy: streamwise vortices that change along x
            a = 2.0 * amp / kz
            cx = 1.0 + 0.5 * sin(ax + ph[1])
            u[i, 2] += a * f * kz * cos(az + ph[2]) * cx
            u[i, 3] += -a * fp * sin(az + ph[2]) * cx
            u[i, 1] += 1.5 * amp * (1 - eta^2) * sin(az + ph[3]) * cos(ax + ph[4])
        end
        if d > 0
            u[i, 1] += (rand(rng) - 0.5) * 2.0
            u[i, 2] += (rand(rng) - 0.5) * 1.0
            u[i, 3] += (rand(rng) - 0.5) * 1.0
        else
            u[i, :] .= 0.0
        end
    end
    return u
end

# Sample points on planes y = const, on a regular (x, z) grid. For each point: the four dofs of the cell that
# holds it and the barycentric weights.
function sample_planes(m, ys; nx::Int = 128, nz::Int = 64)
    vdof, _ = channel_dofs(size(m.pts, 1), m.allPairs)
    Lx, Lz = m.boxLength[1], m.boxLength[3]
    xs = [(i - 1 + 0.3819) * Lx / nx for i in 1:nx]
    zs = [(k - 1 + 0.6180) * Lz / nz for k in 1:nz]
    np = nx * nz
    dofs = zeros(Int, 4, np, length(ys))
    lam = zeros(4, np, length(ys))
    pts, cells = m.pts, m.cells
    T = zeros(3, 3)
    for c in 1:size(cells, 1)
        v1, v2, v3, v4 = cells[c, 1], cells[c, 2], cells[c, 3], cells[c, 4]
        y1, y2, y3, y4 = pts[v1, 2], pts[v2, 2], pts[v3, 2], pts[v4, 2]
        lo, hi = min(y1, y2, y3, y4), max(y1, y2, y3, y4)
        Ti = nothing
        for (j, y) in enumerate(ys)
            lo - 1e-12 <= y <= hi + 1e-12 || continue
            if Ti === nothing
                for d in 1:3
                    T[d, 1] = pts[v2, d] - pts[v1, d]
                    T[d, 2] = pts[v3, d] - pts[v1, d]
                    T[d, 3] = pts[v4, d] - pts[v1, d]
                end
                Ti = inv(T)
            end
            xlo, xhi = extrema((pts[v1, 1], pts[v2, 1], pts[v3, 1], pts[v4, 1]))
            zlo, zhi = extrema((pts[v1, 3], pts[v2, 3], pts[v3, 3], pts[v4, 3]))
            for ix in searchsortedfirst(xs, xlo - 1e-12):searchsortedlast(xs, xhi + 1e-12),
                iz in searchsortedfirst(zs, zlo - 1e-12):searchsortedlast(zs, zhi + 1e-12)
                q = (iz - 1) * nx + ix
                dofs[1, q, j] == 0 || continue
                dx, dy, dz = xs[ix] - pts[v1, 1], y - pts[v1, 2], zs[iz] - pts[v1, 3]
                l2 = Ti[1, 1] * dx + Ti[1, 2] * dy + Ti[1, 3] * dz
                l3 = Ti[2, 1] * dx + Ti[2, 2] * dy + Ti[2, 3] * dz
                l4 = Ti[3, 1] * dx + Ti[3, 2] * dy + Ti[3, 3] * dz
                l1 = 1 - l2 - l3 - l4
                min(l1, l2, l3, l4) >= -1e-9 || continue
                dofs[:, q, j] .= (vdof[v1], vdof[v2], vdof[v3], vdof[v4])
                lam[:, q, j] .= (l1, l2, l3, l4)
            end
        end
    end
    all(>(0), view(dofs, 1, :, :)) || error("sample_planes: a point is in no cell")
    return (ys = collect(ys), dofs = dofs, lam = lam)
end

# Plane statistics at each height: U, V, W, uu, vv, ww, uv. The variance in time is taken at each dof, about the
# time mean of that dof, and then interpolated. The variation of the time mean over the plane is added. So the
# mean shear between two heights of dofs does not count as a fluctuation.
function plane_stats(sp, sums::Matrix{Float64}, nsum::Int)
    np = size(sp.dofs, 2)
    out = zeros(length(sp.ys), 7)
    for j in eachindex(sp.ys)
        m = zeros(3); mm = zeros(4); cov = zeros(4)
        for q in 1:np
            u = v = w = 0.0
            for a in 1:4
                i = sp.dofs[a, q, j]
                l = sp.lam[a, q, j]
                ui, vi, wi = sums[i, 1] / nsum, sums[i, 2] / nsum, sums[i, 3] / nsum
                u += l * ui; v += l * vi; w += l * wi
                cov[1] += l * (sums[i, 4] / nsum - ui^2)
                cov[2] += l * (sums[i, 5] / nsum - vi^2)
                cov[3] += l * (sums[i, 6] / nsum - wi^2)
                cov[4] += l * (sums[i, 7] / nsum - ui * vi)
            end
            m .+= (u, v, w)
            mm .+= (u * u, v * v, w * w, u * v)
        end
        m ./= np; mm ./= np; cov ./= np
        out[j, 1:3] .= m
        out[j, 4] = cov[1] + mm[1] - m[1]^2
        out[j, 5] = cov[2] + mm[2] - m[2]^2
        out[j, 6] = cov[3] + mm[3] - m[3]^2
        out[j, 7] = cov[4] + mm[4] - m[1] * m[2]
    end
    return out
end

# Heights in wall units of the statistics (with u_tau = 1), for the lower half.
const YPLUS = [1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 12.0, 15.0, 18.0, 20.0, 25.0, 30.0, 40.0, 50.0, 60.0, 80.0,
               100.0, 120.0, 150.0, 182.0]

# The planes of both halves: the lower ones first, then their mirror images.
function channel_planes(m, retau; nx::Int = 128, nz::Int = 64)
    y = [min(yp / retau, 1.0) for yp in YPLUS]
    return sample_planes(m, vcat(y, 2.0 .- y); nx = nx, nz = nz)
end

# Profiles of the mean velocity and the Reynolds stresses from the sums. Both halves are averaged. v and uv
# change sign in the upper half. The units are those of the solver.
function profiles(sp, sums, nsum)
    pm = plane_stats(sp, sums, nsum)
    ny = length(YPLUS)
    U = zeros(ny); uu = zeros(ny); vv = zeros(ny); ww = zeros(ny); uv = zeros(ny)
    for j in 1:ny, (row, sgn) in ((j, 1.0), (j + ny, -1.0))
        a = view(pm, row, :)
        U[j] += 0.5 * a[1]
        uu[j] += 0.5 * a[4]
        vv[j] += 0.5 * a[5]
        ww[j] += 0.5 * a[6]
        uv[j] += 0.5 * sgn * a[7]
    end
    return (y = sp.ys[1:ny], U = U, uu = uu, vv = vv, ww = ww, uv = uv)
end

# Write and read the state of a run.
function save_state(path, ch::ChannelFlow, extra)
    h = ch.run.host
    open(path * ".tmp", "w") do io
        serialize(io, (step = ch.step, t = ch.t, force = ch.force, nsum = ch.nsum, dt = ch.dt,
                       u1 = h(ch.u1), u0 = h(ch.u0), p = h(ch.p), phi = h(ch.phi), conv1 = h(ch.conv1),
                       conv0 = h(ch.conv0), convm = h(ch.convm), sums = h(ch.sums), extra = extra))
    end
    mv(path * ".tmp", path; force = true)
    return nothing
end

function load_state!(path, ch::ChannelFlow)
    s = deserialize(path)
    s.dt == ch.dt || error("load_state!: the state has dt = $(s.dt)")
    for (name, value) in ((:u1, s.u1), (:u0, s.u0), (:p, s.p), (:phi, s.phi), (:conv1, s.conv1),
                          (:conv0, s.conv0), (:convm, s.convm), (:sums, s.sums))
        copyto!(getfield(ch, name), ch.run.dev(value))
    end
    ch.step, ch.t, ch.force, ch.nsum = s.step, s.t, s.force, s.nsum
    return s.extra
end
