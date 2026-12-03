# Core of the test solvers for the mesh writer (package S1 of solver_test_plan.md).
#
# The file has two parts.
#   1. The kernels, between the two banner lines. They follow the skill-stade house
#      style, so STADE can port them to the GPU. tools/check_style.py scans this block.
#   2. The driver code: the loader, the levels, the conjugate gradient solver and the
#      multigrid cycle. This code is plain Julia. It calls the kernels through a Backend.
#
# The discretization is the vertex-centered finite element method with linear shape
# functions on triangles and tetrahedra. Periodic images of a vertex share one unknown
# (a dof). The matrix is stored by edges. The entry of an edge is the same in both
# directions, so the matrix is symmetric. A kernel with one thread for each row applies it.
#
# Use: include this file, then include the STADE port when you run on the GPU.

using LinearAlgebra, Random

# computing kernels

# stiff_diag_kernel(cvn, vol, cells, vdof, nc, nloc, dim, diag)
#
# Add the diagonal entries of the Laplace stiffness of every cell to the dofs.
# The entry of local vertex a is the dot product of the area vector a with itself,
# divided by dim squared times the cell measure.
#
# cvn: area vectors of the faces opposite each vertex, nc by 3 * nloc
# vol: measure of each cell
# cells: vertex numbers of each cell, nc by nloc
# vdof: dof of each vertex
# nc: number of cells
# nloc: number of vertices of a cell (dim + 1)
# dim: dimension, 2 or 3
# diag: output, one entry for each dof. The caller sets it to zero before the call.
function stiff_diag_kernel(cvn, vol, cells, vdof, nc, nloc, dim, diag)
    # one thread for each cell and local vertex, the sums into a dof do not depend on the order
    for idx = 1:nc * nloc
        c = div(idx - 1, nloc) + 1
        a = mod(idx - 1, nloc) + 1
        f = 1.0 / (dim * dim * vol[c])
        nn = 0.0
        for k = 1:3
            nk = cvn[c, 3 * (a - 1) + k]
            nn += nk * nk
        end
        v = cells[c, a]
        dd = vdof[v]
        diag[dd] = diag[dd] + f * nn
    end
    return nothing
end

# stiff_edge_kernel(cvn, vol, c2e, pairA, pairB, nc, npair, dim, edgeCoef)
#
# Add the off-diagonal entries of the Laplace stiffness of every cell to the edges.
# The entry of the local vertices a and b is the dot product of the area vectors a and b.
# The cell divides it by dim squared times its measure.
#
# cvn: area vectors of the faces opposite each vertex, nc by 3 * nloc
# vol: measure of each cell
# c2e: edge numbers of each cell, nc by npair
# pairA: first local vertex of each local edge
# pairB: second local vertex of each local edge
# nc: number of cells
# npair: number of edges of a cell (3 or 6)
# dim: dimension, 2 or 3
# edgeCoef: output, one entry for each edge. The caller sets it to zero before the call.
function stiff_edge_kernel(cvn, vol, c2e, pairA, pairB, nc, npair, dim, edgeCoef)
    # one thread for each cell and local edge
    for idx = 1:nc * npair
        c = div(idx - 1, npair) + 1
        p = mod(idx - 1, npair) + 1
        a = pairA[p]
        b = pairB[p]
        f = 1.0 / (dim * dim * vol[c])
        dp = 0.0
        for k = 1:3
            dp += cvn[c, 3 * (a - 1) + k] * cvn[c, 3 * (b - 1) + k]
        end
        e = c2e[c, p]
        edgeCoef[e] = edgeCoef[e] + f * dp
    end
    return nothing
end

# mass_diag_kernel(vol, cells, vdof, nc, nloc, dim, diag)
#
# Add the diagonal entries of the consistent mass matrix of every cell to the dofs.
# The entry is 2 times the cell measure, divided by (dim + 1) * (dim + 2).
#
# vol: measure of each cell
# cells: vertex numbers of each cell, nc by nloc
# vdof: dof of each vertex
# nc: number of cells
# nloc: number of vertices of a cell
# dim: dimension, 2 or 3
# diag: output, one entry for each dof. The caller sets it to zero before the call.
function mass_diag_kernel(vol, cells, vdof, nc, nloc, dim, diag)
    for idx = 1:nc * nloc
        c = div(idx - 1, nloc) + 1
        a = mod(idx - 1, nloc) + 1
        v = cells[c, a]
        dd = vdof[v]
        diag[dd] = diag[dd] + 2.0 * vol[c] / ((dim + 1) * (dim + 2))
    end
    return nothing
end

# mass_edge_kernel(vol, c2e, nc, npair, dim, edgeCoef)
#
# Add the off-diagonal entries of the consistent mass matrix of every cell to the edges.
# The entry is the cell measure, divided by (dim + 1) * (dim + 2).
#
# vol: measure of each cell
# c2e: edge numbers of each cell, nc by npair
# nc: number of cells
# npair: number of edges of a cell
# dim: dimension, 2 or 3
# edgeCoef: output, one entry for each edge. The caller sets it to zero before the call.
function mass_edge_kernel(vol, c2e, nc, npair, dim, edgeCoef)
    for idx = 1:nc * npair
        c = div(idx - 1, npair) + 1
        p = mod(idx - 1, npair) + 1
        e = c2e[c, p]
        edgeCoef[e] = edgeCoef[e] + vol[c] / ((dim + 1) * (dim + 2))
    end
    return nothing
end

# sym_matvec_kernel(diag, edgeCoef, adjOff, adjEdge, adjOther, mask, x, n, y)
#
# Product of a symmetric edge matrix with a vector. A dof with mask 0 is fixed.
# Its row is the identity row, and the other rows do not see its value.
#
# diag: diagonal entry of each dof
# edgeCoef: entry of each edge
# adjOff: start of the list of each dof in adjEdge and adjOther, length n + 1
# adjEdge: edge of each list entry
# adjOther: dof at the other end of each list entry
# mask: 1 for a free dof, 0 for a fixed dof
# x: input vector of length n
# n: number of dofs
# y: output vector of length n
function sym_matvec_kernel(diag, edgeCoef, adjOff, adjEdge, adjOther, mask, x, n, y)
    # each row is independent, so each row runs as one thread
    for i = 1:n
        s = diag[i] * mask[i] * x[i]
        # running sum over the neighbors of the dof, carried from one entry to the next
        for k = adjOff[i]:adjOff[i + 1] - 1
            e = adjEdge[k]
            j = adjOther[k]
            s += edgeCoef[e] * mask[j] * x[j]
        end
        y[i] = mask[i] * s + (1.0 - mask[i]) * x[i]
    end
    return nothing
end

# vec_zero_kernel(x, n)
#
# Set a vector to zero.
#
# x: vector of length n
# n: number of entries
function vec_zero_kernel(x, n)
    for i = 1:n
        x[i] = 0.0
    end
    return nothing
end

# vec_fill_kernel(a, x, n)
#
# Set every entry of a vector to a.
#
# a: the value
# x: vector of length n
# n: number of entries
function vec_fill_kernel(a, x, n)
    for i = 1:n
        x[i] = a
    end
    return nothing
end

# vec_copy_kernel(x, y, n)
#
# Copy x into y.
#
# x: input vector of length n
# y: output vector of length n
# n: number of entries
function vec_copy_kernel(x, y, n)
    for i = 1:n
        y[i] = x[i]
    end
    return nothing
end

# vec_axpy_kernel(a, x, y, n)
#
# Add a times x to y.
#
# a: the factor
# x: input vector of length n
# y: vector of length n, updated in place
# n: number of entries
function vec_axpy_kernel(a, x, y, n)
    for i = 1:n
        y[i] = y[i] + a * x[i]
    end
    return nothing
end

# vec_xpay_kernel(x, a, y, n)
#
# Set y to x plus a times y. The conjugate gradient method uses it for the search direction.
#
# x: input vector of length n
# a: the factor
# y: vector of length n, updated in place
# n: number of entries
function vec_xpay_kernel(x, a, y, n)
    for i = 1:n
        y[i] = x[i] + a * y[i]
    end
    return nothing
end

# vec_sub_kernel(b, y, n, r)
#
# Set r to b minus y.
#
# b: first vector of length n
# y: second vector of length n
# n: number of entries
# r: output vector of length n
function vec_sub_kernel(b, y, n, r)
    for i = 1:n
        r[i] = b[i] - y[i]
    end
    return nothing
end

# vec_mul_kernel(x, y, n, z)
#
# Set z to the product of x and y, entry by entry.
#
# x: first vector of length n
# y: second vector of length n
# n: number of entries
# z: output vector of length n
function vec_mul_kernel(x, y, n, z)
    for i = 1:n
        z[i] = x[i] * y[i]
    end
    return nothing
end

# vec_dot_kernel(x, y, n, out)
#
# Dot product of two vectors. The caller sets out[1] to zero before the call.
#
# x: first vector of length n
# y: second vector of length n
# n: number of entries
# out: length-1 array that receives the sum
function vec_dot_kernel(x, y, n, out)
    # sum into one fixed entry, the order of the sums does not matter
    for i = 1:n
        out[1] = out[1] + x[i] * y[i]
    end
    return nothing
end

# cheb_first_kernel(c, dinv, r, d, x, n)
#
# First step of the Chebyshev smoother. Set d to c times dinv times r, and add d to x.
#
# c: the factor, 1 divided by the center of the eigenvalue interval
# dinv: inverse of the diagonal for a free dof, zero for a fixed dof
# r: residual of length n
# d: output step of length n
# x: solution of length n, updated in place
# n: number of entries
function cheb_first_kernel(c, dinv, r, d, x, n)
    for i = 1:n
        d[i] = c * dinv[i] * r[i]
        x[i] = x[i] + d[i]
    end
    return nothing
end

# cheb_update_kernel(c1, c2, dinv, r, d, x, n)
#
# Next step of the Chebyshev smoother. Set d to c1 times d plus c2 times dinv times r,
# and add d to x.
#
# c1: factor of the old step
# c2: factor of the preconditioned residual
# dinv: inverse of the diagonal for a free dof, zero for a fixed dof
# r: residual of length n
# d: step of length n, updated in place
# x: solution of length n, updated in place
# n: number of entries
function cheb_update_kernel(c1, c2, dinv, r, d, x, n)
    for i = 1:n
        d[i] = c1 * d[i] + c2 * dinv[i] * r[i]
        x[i] = x[i] + d[i]
    end
    return nothing
end

# prolong_add_kernel(ec, p1, p2, mask, nf, x)
#
# Add the linear interpolation of a coarse vector to a fine vector. A fine dof is the
# average of its two parents. A fixed fine dof (mask 0) gets no correction.
#
# ec: coarse vector
# p1: first parent of each fine dof
# p2: second parent of each fine dof
# mask: 1 for a free fine dof, 0 for a fixed one
# nf: number of fine dofs
# x: fine vector, updated in place
function prolong_add_kernel(ec, p1, p2, mask, nf, x)
    for i = 1:nf
        j1 = p1[i]
        j2 = p2[i]
        x[i] = x[i] + mask[i] * 0.5 * (ec[j1] + ec[j2])
    end
    return nothing
end

# prolong_kernel(ec, p1, p2, nf, uf)
#
# Set a fine vector to the linear interpolation of a coarse vector.
#
# ec: coarse vector
# p1: first parent of each fine dof
# p2: second parent of each fine dof
# nf: number of fine dofs
# uf: output fine vector
function prolong_kernel(ec, p1, p2, nf, uf)
    for i = 1:nf
        j1 = p1[i]
        j2 = p2[i]
        uf[i] = 0.5 * (ec[j1] + ec[j2])
    end
    return nothing
end

# restrict_kernel(rf, p1, p2, mask, nf, rc)
#
# Transpose of the interpolation. Each fine dof adds half of its masked value to each parent.
#
# rf: fine vector
# p1: first parent of each fine dof
# p2: second parent of each fine dof
# mask: 1 for a free fine dof, 0 for a fixed one
# nf: number of fine dofs
# rc: coarse vector. The caller sets it to zero before the call.
function restrict_kernel(rf, p1, p2, mask, nf, rc)
    # sum into the parents, the order of the sums does not matter
    for i = 1:nf
        j1 = p1[i]
        j2 = p2[i]
        w = 0.5 * mask[i] * rf[i]
        rc[j1] = rc[j1] + w
        rc[j2] = rc[j2] + w
    end
    return nothing
end

# gather_dof_kernel(vdof, u, nv, uv)
#
# Copy the value of the dof of each vertex into a vertex vector.
#
# vdof: dof of each vertex
# u: vector with one entry for each dof
# nv: number of vertices
# uv: output vector with one entry for each vertex
function gather_dof_kernel(vdof, u, nv, uv)
    for v = 1:nv
        dd = vdof[v]
        uv[v] = u[dd]
    end
    return nothing
end

# gather_rep_kernel(rep, uv, nd, u)
#
# Copy the value of the representative vertex of each dof into a dof vector.
#
# rep: representative vertex of each dof
# uv: vector with one entry for each vertex
# nd: number of dofs
# u: output vector with one entry for each dof
function gather_rep_kernel(rep, uv, nd, u)
    for dd = 1:nd
        v = rep[dd]
        u[dd] = uv[v]
    end
    return nothing
end

# cell_grad_kernel(cells, cvn, vol, u, nc, nloc, dim, g)
#
# Gradient of a linear field in each cell. The gradient of the shape function a is minus
# the area vector a, divided by dim times the cell measure.
#
# cells: vertex numbers of each cell, nc by nloc
# cvn: area vectors of the faces opposite each vertex, nc by 3 * nloc
# vol: measure of each cell
# u: vertex vector
# nc: number of cells
# nloc: number of vertices of a cell
# dim: dimension
# g: output, nc by 3. The third column is 0 in 2-D.
function cell_grad_kernel(cells, cvn, vol, u, nc, nloc, dim, g)
    for c = 1:nc
        g1 = 0.0
        g2 = 0.0
        g3 = 0.0
        # running sums over the local vertices
        for a = 1:nloc
            v = cells[c, a]
            ua = u[v]
            g1 -= ua * cvn[c, 3 * (a - 1) + 1]
            g2 -= ua * cvn[c, 3 * (a - 1) + 2]
            g3 -= ua * cvn[c, 3 * (a - 1) + 3]
        end
        f = 1.0 / (dim * vol[c])
        g[c, 1] = g1 * f
        g[c, 2] = g2 * f
        g[c, 3] = g3 * f
    end
    return nothing
end

# cell_mean_kernel(cells, u, nc, nloc, m)
#
# Mean of a vertex vector over the vertices of each cell.
#
# cells: vertex numbers of each cell, nc by nloc
# u: vertex vector
# nc: number of cells
# nloc: number of vertices of a cell
# m: output, one entry for each cell
function cell_mean_kernel(cells, u, nc, nloc, m)
    for c = 1:nc
        s = 0.0
        # running sum over the local vertices
        for a = 1:nloc
            v = cells[c, a]
            s += u[v]
        end
        m[c] = s / nloc
    end
    return nothing
end

# l2_cell_kernel(cells, vol, e, nc, nloc, dim, out)
#
# Add to out[1] the squared L2 norm of the linear field with the vertex values e.
# Each cell gives its measure times (sum of e squared + square of sum of e) divided by
# (dim + 1) * (dim + 2).
#
# cells: vertex numbers of each cell, nc by nloc
# vol: measure of each cell
# e: vertex vector
# nc: number of cells
# nloc: number of vertices of a cell
# dim: dimension
# out: length-1 array. The caller sets it to zero before the call.
function l2_cell_kernel(cells, vol, e, nc, nloc, dim, out)
    for c = 1:nc
        s1 = 0.0
        s2 = 0.0
        # running sums over the local vertices
        for a = 1:nloc
            v = cells[c, a]
            ea = e[v]
            s1 += ea * ea
            s2 += ea
        end
        out[1] = out[1] + vol[c] * (s1 + s2 * s2) / ((dim + 1) * (dim + 2))
    end
    return nothing
end

# h1_cell_kernel(g, vol, nc, out)
#
# Add to out[1] the sum over the cells of the cell measure times the squared length of g.
# With the gradient of the error, this is the squared H1 seminorm of the error.
#
# g: gradient of each cell, nc by 3
# vol: measure of each cell
# nc: number of cells
# out: length-1 array. The caller sets it to zero before the call.
function h1_cell_kernel(g, vol, nc, out)
    for c = 1:nc
        out[1] = out[1] + vol[c] * (g[c, 1] * g[c, 1] + g[c, 2] * g[c, 2] + g[c, 3] * g[c, 3])
    end
    return nothing
end

# facet_area_kernel(cvn, fcell, fopp, nf, area, nrm)
#
# Area and outward unit normal of each boundary facet. The facet lies in cell fcell,
# opposite to the local vertex fopp, so its outward area vector is stored in cvn.
#
# cvn: area vectors of the faces opposite each vertex, nc by 3 * nloc
# fcell: cell of each facet
# fopp: local vertex of the cell that lies opposite the facet
# nf: number of facets
# area: output, measure of each facet
# nrm: output, outward unit normal of each facet, nf by 3
function facet_area_kernel(cvn, fcell, fopp, nf, area, nrm)
    for f = 1:nf
        c = fcell[f]
        o = fopp[f]
        n1 = cvn[c, 3 * (o - 1) + 1]
        n2 = cvn[c, 3 * (o - 1) + 2]
        n3 = cvn[c, 3 * (o - 1) + 3]
        s = sqrt(n1 * n1 + n2 * n2 + n3 * n3)
        area[f] = s
        nrm[f, 1] = n1 / s
        nrm[f, 2] = n2 / s
        nrm[f, 3] = n3 / s
    end
    return nothing
end

# facet_load_kernel(fv, vdof, area, g, nf, nfv, b)
#
# Add the load of a flux g, constant on each facet, to the right-hand side. Each facet
# gives g times its measure divided by the number of its vertices to each vertex.
#
# fv: vertex numbers of each facet, nf by nfv
# vdof: dof of each vertex
# area: measure of each facet
# g: flux value of each facet
# nf: number of facets
# nfv: number of vertices of a facet (2 in 2-D, 3 in 3-D)
# b: right-hand side with one entry for each dof, updated in place
function facet_load_kernel(fv, vdof, area, g, nf, nfv, b)
    # one thread for each facet and local vertex
    for idx = 1:nf * nfv
        f = div(idx - 1, nfv) + 1
        a = mod(idx - 1, nfv) + 1
        v = fv[f, a]
        dd = vdof[v]
        b[dd] = b[dd] + g[f] * area[f] / nfv
    end
    return nothing
end

# row_sum_kernel(diag, edgeCoef, adjOff, adjEdge, n, mask, s)
#
# Sum of the absolute entries of each free row, divided by the diagonal. It bounds the largest
# eigenvalue of the diagonally scaled matrix.
#
# diag: diagonal entry of each dof
# edgeCoef: entry of each edge
# adjOff: start of the list of each dof in adjEdge, length n + 1
# adjEdge: edge of each list entry
# n: number of dofs
# mask: 1 for a free dof, 0 for a fixed dof
# s: output vector of length n
function row_sum_kernel(diag, edgeCoef, adjOff, adjEdge, n, mask, s)
    for i = 1:n
        t = abs(diag[i])
        # running sum over the neighbors of the dof
        for k = adjOff[i]:adjOff[i + 1] - 1
            e = adjEdge[k]
            t += abs(edgeCoef[e])
        end
        s[i] = mask[i] * t / (abs(diag[i]) + 1.0 - mask[i])
    end
    return nothing
end

# end of computing kernels

# ── Backend ──────────────────────────────────────────────────────────────

# A backend holds the functions that make and move arrays, and says how to call a kernel.
# The CPU backend calls the kernels as plain Julia functions. A GPU backend calls the port
# of each kernel, which has the name of the kernel and the suffix _<name>, for example
# vec_axpy_kernel_cuda.
struct Backend
    name::String
    dev::Function      # host array to device array
    host::Function     # device array to host array
    alloc::Function    # (T, dims...) to a device array that holds zero
    gpu::Bool
    cache::Dict{Symbol,Function}
end

cpu_backend() = Backend("cpu", copy, copy, (T, dims...) -> zeros(T, dims...), false, Dict{Symbol,Function}())

# Return the function that runs the kernel f on the backend.
function kern(be::Backend, f::Function)
    be.gpu || return f
    key = nameof(f)
    get!(be.cache, key) do
        getfield(Main, Symbol(string(key), "_", be.name))
    end
end

# Call a kernel on the backend.
kcall(be::Backend, f::Function, args...) = kern(be, f)(args...)

# ── Level: the data of one mesh ──────────────────────────────────────────

# Union-find root with path compression.
function _uf_find(parent::Vector{Int}, i::Int)
    while parent[i] != i
        parent[i] = parent[parent[i]]
        i = parent[i]
    end
    return i
end

# Return vdof (the dof of each vertex), rep (the first vertex of each dof) and nd.
# Vertices that are periodic images of each other share a dof. The dof numbers follow
# the order of the lowest vertex of each class.
function build_dofs(nv::Int, allPairs::AbstractMatrix{<:Integer})
    parent = collect(1:nv)
    for r in 1:size(allPairs, 1)
        a = _uf_find(parent, Int(allPairs[r, 1]))
        b = _uf_find(parent, Int(allPairs[r, 2]))
        a == b && continue
        parent[max(a, b)] = min(a, b)
    end
    vdof = zeros(Int, nv)
    rep = Int[]
    for v in 1:nv
        r = _uf_find(parent, v)
        if r == v
            push!(rep, v)
            vdof[v] = length(rep)
        else
            vdof[v] = vdof[r]
        end
    end
    return vdof, rep, length(rep)
end

# Return the adjacency lists of the dofs in CSR form: adjOff, adjEdge and adjOther.
# An edge that joins two vertices of different dofs appears in the list of each dof.
# An edge with both ends in one dof is an error.
function build_adjacency(nd::Int, edges::AbstractMatrix{<:Integer}, vdof::Vector{Int})
    ne = size(edges, 1)
    cnt = zeros(Int, nd + 1)
    for e in 1:ne
        a = vdof[edges[e, 1]]
        b = vdof[edges[e, 2]]
        a == b && error("build_adjacency: edge $e joins a dof to itself (a periodic direction with one cell)")
        cnt[a + 1] += 1
        cnt[b + 1] += 1
    end
    adjOff = cumsum(cnt) .+ 1
    adjEdge = zeros(Int, adjOff[end] - 1)
    adjOther = zeros(Int, adjOff[end] - 1)
    pos = copy(adjOff[1:nd])
    for e in 1:ne
        a = vdof[edges[e, 1]]
        b = vdof[edges[e, 2]]
        adjEdge[pos[a]] = e;  adjOther[pos[a]] = b;  pos[a] += 1
        adjEdge[pos[b]] = e;  adjOther[pos[b]] = a;  pos[b] += 1
    end
    return adjOff, adjEdge, adjOther
end

# The local edges of a cell, in the order of cell_to_edge.
function local_pairs(dim::Int)
    pa = dim == 2 ? [1, 1, 2] : [1, 1, 1, 2, 2, 3]
    pb = dim == 2 ? [2, 3, 3] : [2, 3, 4, 3, 4, 4]
    return pa, pb
end

# The data of one mesh on the device: the matrices, the masks and the transfer arrays.
mutable struct Level
    be::Backend
    m::Any                 # the host mesh, from load_mesh
    dim::Int
    nv::Int
    nc::Int
    nloc::Int
    npair::Int
    nd::Int
    vdof::Vector{Int}      # host
    rep::Vector{Int}       # host
    adjOff::Vector{Int}    # host copies, for the tests
    adjEdge::Vector{Int}
    adjOther::Vector{Int}
    # device arrays
    d_vdof::Any
    d_rep::Any
    d_cells::Any
    d_cvn::Any
    d_vol::Any
    d_c2e::Any
    d_pairA::Any
    d_pairB::Any
    d_adjOff::Any
    d_adjEdge::Any
    d_adjOther::Any
    d_diag::Any            # stiffness
    d_edge::Any
    d_mdiag::Any           # mass
    d_medge::Any
    d_mask::Any
    d_ones::Any
    d_dinv::Any
    d_tmp::Any             # length 1, for the dot product
    mask::Vector{Float64}  # host copy of the mask
    facets::Any            # boundary facets, or nothing
    lmax::Float64
    lmin::Float64
end

# Build the data of one level from a mesh that load_mesh returned. The matrices are
# assembled by the kernels. The mask starts with every dof free.
function Level(be::Backend, m)
    dim = m.dim
    nv = size(m.pts, 1)
    nc = size(m.cells, 1)
    nloc = dim + 1
    npair = size(m.c2e, 2)
    vdof, rep, nd = m.allPairs === nothing || isempty(m.allPairs) ? (collect(1:nv), collect(1:nv), nv) :
                    build_dofs(nv, m.allPairs)
    adjOff, adjEdge, adjOther = build_adjacency(nd, m.edges, vdof)
    pa, pb = local_pairs(dim)
    cvnFlat = zeros(nc, 3 * nloc)
    for c in 1:nc, a in 1:nloc, k in 1:3
        cvnFlat[c, 3 * (a - 1) + k] = m.cvn[c, a, k]
    end
    L = Level(be, m, dim, nv, nc, nloc, npair, nd, vdof, rep, adjOff, adjEdge, adjOther,
              be.dev(Int.(vdof)), be.dev(Int.(rep)), be.dev(Int.(m.cells)), be.dev(cvnFlat),
              be.dev(Float64.(m.cellVol)), be.dev(Int.(m.c2e)), be.dev(pa), be.dev(pb),
              be.dev(adjOff), be.dev(adjEdge), be.dev(adjOther),
              be.alloc(Float64, nd), be.alloc(Float64, size(m.edges, 1)),
              be.alloc(Float64, nd), be.alloc(Float64, size(m.edges, 1)),
              be.dev(ones(nd)), be.dev(ones(nd)), be.alloc(Float64, nd), be.alloc(Float64, 1),
              ones(nd), nothing, 0.0, 0.0)
    ne = size(m.edges, 1)
    kcall(be, stiff_diag_kernel, L.d_cvn, L.d_vol, L.d_cells, L.d_vdof, nc, nloc, dim, L.d_diag)
    kcall(be, stiff_edge_kernel, L.d_cvn, L.d_vol, L.d_c2e, L.d_pairA, L.d_pairB, nc, npair, dim, L.d_edge)
    kcall(be, mass_diag_kernel, L.d_vol, L.d_cells, L.d_vdof, nc, nloc, dim, L.d_mdiag)
    kcall(be, mass_edge_kernel, L.d_vol, L.d_c2e, nc, npair, dim, L.d_medge)
    set_mask!(L, ones(nd))
    return L
end

# Set the mask of the level (1 for a free dof, 0 for a fixed dof) and the scaled diagonal.
function set_mask!(L::Level, mask::Vector{Float64})
    be = L.be
    L.mask = copy(mask)
    L.d_mask = be.dev(mask)
    diagHost = be.host(L.d_diag)
    L.d_dinv = be.dev([mask[i] / diagHost[i] for i in 1:L.nd])
    return L
end

# Apply the matrix (stiffness) or the mass matrix. The mask is the level mask, or all ones.
function apply!(L::Level, x, y; mass::Bool = false, masked::Bool = true)
    be = L.be
    kcall(be, sym_matvec_kernel, mass ? L.d_mdiag : L.d_diag, mass ? L.d_medge : L.d_edge,
          L.d_adjOff, L.d_adjEdge, L.d_adjOther, masked ? L.d_mask : L.d_ones, x, L.nd, y)
    return y
end

# ── vector helpers on the backend ────────────────────────────────────────

newvec(L::Level) = L.be.alloc(Float64, L.nd)

function vzero!(be::Backend, x, n::Int)
    kcall(be, vec_zero_kernel, x, n)
    return x
end

function vcopy!(be::Backend, x, y, n::Int)
    kcall(be, vec_copy_kernel, x, y, n)
    return y
end

function axpy!(be::Backend, a::Float64, x, y, n::Int)
    kcall(be, vec_axpy_kernel, a, x, y, n)
    return y
end

# Dot product of two device vectors. The result is a number on the host.
function vdot(L::Level, x, y)
    be = L.be
    kcall(be, vec_zero_kernel, L.d_tmp, 1)
    kcall(be, vec_dot_kernel, x, y, L.nd, L.d_tmp)
    return be.host(L.d_tmp)[1]
end

# ── Boundary facets ──────────────────────────────────────────────────────

# Return the axis (1, 2 or 3) of a box side marker, or 0 for another marker.
# In 2-D the markers 2 and 4 are x, and 1 and 3 are y.
# In 3-D the markers 1 and 2 are x, 3 and 4 are y, and 5 and 6 are z.
function marker_axis(dim::Int, mk::Int)
    dim == 2 && return mk in (2, 4) ? 1 : mk in (1, 3) ? 2 : 0
    return mk in (1, 2) ? 1 : mk in (3, 4) ? 2 : mk in (5, 6) ? 3 : 0
end

# Return the boundary facets that are not on a periodic side. The result has the vertex
# numbers fv (nf by dim), the cell, the local vertex opposite the facet, and the marker.
function boundary_facets(m; skipPeriodic::Bool = true)
    dim = m.dim
    nloc = dim + 1
    fv = Vector{Vector{Int}}()
    fc = Int[]
    fo = Int[]
    fm = Int[]
    if dim == 3
        for f in 1:size(m.faceVerts, 1)
            mk = Int(m.faceMk[f])
            ax = marker_axis(3, mk)
            ax > 0 && skipPeriodic && m.periodic[ax] && continue
            c = Int(m.faceCell[f])
            verts = [Int(m.faceVerts[f, j]) for j in 1:3]
            opp = 0
            for a in 1:nloc
                if !(m.cells[c, a] in verts)
                    opp = a
                end
            end
            opp == 0 && error("boundary_facets: face $f is not a face of its cell $c")
            push!(fv, verts); push!(fc, c); push!(fo, opp); push!(fm, mk)
        end
    else
        pa, pb = local_pairs(2)
        for c in 1:size(m.cells, 1), p in 1:3
            e = m.c2e[c, p]
            mk = Int(m.edgeMk[e])
            mk > 0 || continue
            ax = marker_axis(2, mk)
            ax > 0 && skipPeriodic && m.periodic[ax] && continue
            opp = 6 - pa[p] - pb[p]
            push!(fv, [Int(m.edges[e, 1]), Int(m.edges[e, 2])]); push!(fc, c); push!(fo, opp); push!(fm, mk)
        end
    end
    nf = length(fv)
    fvm = zeros(Int, nf, dim)
    for f in 1:nf, a in 1:dim
        fvm[f, a] = fv[f][a]
    end
    return (fv = fvm, cell = fc, opp = fo, mark = fm)
end

# Return the mask of the level for the Dirichlet markers. A dof is fixed when one of its
# vertices lies on a boundary facet with a marker in the list.
function dirichlet_mask(L::Level, facets, markers)
    mask = ones(L.nd)
    for f in eachindex(facets.mark)
        facets.mark[f] in markers || continue
        for a in 1:L.dim
            mask[L.vdof[facets.fv[f, a]]] = 0.0
        end
    end
    return mask
end

# ── Conjugate gradients and Chebyshev smoothing ──────────────────────────

# Estimate the largest eigenvalue of dinv * A on the free dofs with the power method.
function estimate_lmax!(L::Level; iters::Int = 20)
    be = L.be
    n = L.nd
    # a fixed start vector that is zero on the fixed dofs
    x = be.dev([mask * (0.3 + sin(1.7 * i)) for (i, mask) in enumerate(L.mask)])
    y = newvec(L)
    lam = 1.0
    for _ in 1:iters
        apply!(L, x, y)
        kcall(be, vec_mul_kernel, L.d_dinv, y, n, y)
        ny = sqrt(vdot(L, y, y))
        nx = sqrt(vdot(L, x, x))
        lam = ny / nx
        # the next vector is y divided by its norm
        kcall(be, vec_zero_kernel, x, n)
        axpy!(be, 1.0 / ny, y, x, n)
    end
    return lam
end

# One smoothing sweep of the Chebyshev iteration of degree deg on A x = b. The matrix is
# scaled by the inverse diagonal. The eigenvalue interval is [lmin, lmax]. With zeroinit
# the sweep starts from x = 0 and skips the first residual.
function cheb_smooth!(L::Level, x, b, deg::Int, zeroinit::Bool)
    be = L.be
    n = L.nd
    lmax, lmin = L.lmax, L.lmin
    theta = 0.5 * (lmax + lmin)
    delta = 0.5 * (lmax - lmin)
    sigma = theta / delta
    rho = 1.0 / sigma
    r = L.be.alloc(Float64, n)
    d = L.be.alloc(Float64, n)
    ax = L.be.alloc(Float64, n)
    if zeroinit
        kcall(be, vec_zero_kernel, x, n)
        kcall(be, vec_copy_kernel, b, r, n)
    else
        apply!(L, x, ax)
        kcall(be, vec_sub_kernel, b, ax, n, r)
    end
    kcall(be, cheb_first_kernel, 1.0 / theta, L.d_dinv, r, d, x, n)
    for _ in 2:deg
        apply!(L, x, ax)
        kcall(be, vec_sub_kernel, b, ax, n, r)
        rhoNew = 1.0 / (2.0 * sigma - rho)
        kcall(be, cheb_update_kernel, rhoNew * rho, 2.0 * rhoNew / delta, L.d_dinv, r, d, x, n)
        rho = rhoNew
    end
    return x
end

# Preconditioned conjugate gradients for A x = b on the free dofs. precond!(z, r) must
# apply a symmetric positive operator. Return the iteration count and the residual history.
function pcg!(L::Level, x, b, precond!; tol::Float64 = 1e-10, maxit::Int = 200)
    be = L.be
    n = L.nd
    r = newvec(L); z = newvec(L); p = newvec(L); ap = newvec(L)
    kcall(be, vec_zero_kernel, x, n)
    kcall(be, vec_copy_kernel, b, r, n)
    bnorm = sqrt(vdot(L, b, b))
    bnorm == 0.0 && return 0, [0.0]
    hist = Float64[1.0]
    precond!(z, r)
    kcall(be, vec_copy_kernel, z, p, n)
    rz = vdot(L, r, z)
    for it in 1:maxit
        apply!(L, p, ap)
        alpha = rz / vdot(L, p, ap)
        axpy!(be, alpha, p, x, n)
        axpy!(be, -alpha, ap, r, n)
        rel = sqrt(vdot(L, r, r)) / bnorm
        push!(hist, rel)
        rel < tol && return it, hist
        precond!(z, r)
        rzNew = vdot(L, r, z)
        beta = rzNew / rz
        rz = rzNew
        kcall(be, vec_xpay_kernel, z, beta, p, n)
    end
    return maxit, hist
end

# ── Multigrid ────────────────────────────────────────────────────────────

# The levels of a hierarchy, coarsest first, and the transfer arrays.
# The arrays p1[k] and p2[k] give the two parent dofs on level k - 1 of each dof on level k.
# The entries p1[1] and p2[1] are nothing.
mutable struct Multigrid
    levels::Vector{Level}
    p1::Vector{Any}
    p2::Vector{Any}
    inconsistent::Int      # number of fine vertices whose periodic images have other parents
    deg::Int               # Chebyshev degree of the smoother
    alpha::Float64         # lmin = lmax / alpha
    xs::Vector{Any}
    bs::Vector{Any}
    coarseFactor::Any      # Cholesky factor of the coarsest matrix, or nothing (then conjugate gradients solve it)
end

# Build the multigrid from the meshes of a hierarchy (coarsest first) and the Dirichlet
# markers. Each level gets its own mask.
function Multigrid(be::Backend, meshes::Vector, markers::Vector{Int}; deg::Int = 3, alpha::Float64 = 4.0,
                   pin::Bool = false)
    levels = Level[]
    for m in meshes
        L = Level(be, m)
        L.facets = boundary_facets(m)
        mask = dirichlet_mask(L, L.facets, markers)
        # a problem without a Dirichlet dof is singular: pin the dof of vertex 1 (the same point on every level)
        pin && all(mask .== 1.0) && (mask[L.vdof[1]] = 0.0)
        set_mask!(L, mask)
        push!(levels, L)
    end
    p1 = Any[nothing]
    p2 = Any[nothing]
    bad = 0
    for k in 2:length(levels)
        Lf, Lc = levels[k], levels[k - 1]
        vp = Lf.m.hierarchy.vertexParents
        a1 = zeros(Int, Lf.nd)
        a2 = zeros(Int, Lf.nd)
        for v in 1:Lf.nv
            dd = Lf.vdof[v]
            q1 = Lc.vdof[vp[v, 1]]
            q2 = Lc.vdof[vp[v, 2]]
            if Lf.rep[dd] == v
                a1[dd] = q1
                a2[dd] = q2
            elseif min(a1[dd], a2[dd]) != min(q1, q2) || max(a1[dd], a2[dd]) != max(q1, q2)
                bad += 1
            end
        end
        push!(p1, be.dev(a1))
        push!(p2, be.dev(a2))
    end
    mg = Multigrid(levels, p1, p2, bad, deg, alpha, Any[], Any[], nothing)
    for L in levels
        L.lmax = 1.1 * estimate_lmax!(L)
        L.lmin = L.lmax / alpha
        push!(mg.xs, newvec(L))
        push!(mg.bs, newvec(L))
    end
    # a single level keeps the plain conjugate gradient solve, because the tests use it as an iterative solver
    length(levels) > 1 && (mg.coarseFactor = dense_factor(levels[1], 4000))
    return mg
end

# Return the Cholesky factor of the matrix of the level L, or nothing when L has more than maxN dofs or the factor fails.
# One factor serves every V-cycle. It replaces 200 conjugate gradient steps, which are slow on a GPU because
# each step waits for the host.
function dense_factor(L::Level, maxN::Int)
    n = L.nd
    n <= maxN || return nothing
    be = L.be
    A = zeros(n, n)
    e = zeros(n)
    y = newvec(L)
    for j in 1:n
        e[j] = 1.0
        apply!(L, be.dev(e), y)
        A[:, j] = be.host(y)
        e[j] = 0.0
    end
    A = 0.5 * (A + A')
    # One BLAS thread. On a node with a CPU limit, 16 threads made the factor of 943 dofs 600 times slower (23.7 s, not 0.04 s).
    nthr = BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        return cholesky(Symmetric(A))
    catch
        return nothing
    finally
        BLAS.set_num_threads(nthr)
    end
end

# Solve the coarsest level with conjugate gradients, with the same iteration count each time.
function coarse_solve!(L::Level, x, b)
    be = L.be
    n = L.nd
    kcall(be, vec_zero_kernel, x, n)
    r = newvec(L); p = newvec(L); ap = newvec(L)
    kcall(be, vec_copy_kernel, b, r, n)
    kcall(be, vec_copy_kernel, b, p, n)
    rr = vdot(L, r, r)
    rr == 0.0 && return x
    rr0 = rr
    for _ in 1:min(n, 200)
        apply!(L, p, ap)
        alpha = rr / vdot(L, p, ap)
        axpy!(be, alpha, p, x, n)
        axpy!(be, -alpha, ap, r, n)
        rrNew = vdot(L, r, r)
        rrNew <= 1e-28 * rr0 && break
        kcall(be, vec_xpay_kernel, r, rrNew / rr, p, n)
        rr = rrNew
    end
    return x
end

# One V(2,2)-cycle on level k. x holds the start vector and receives the result.
function vcycle!(mg::Multigrid, k::Int, x, b; zeroinit::Bool = false)
    L = mg.levels[k]
    be = L.be
    if k == 1
        if mg.coarseFactor === nothing
            coarse_solve!(L, x, b)
        else
            # the factor lives on the host: copy the small vectors
            copyto!(x, be.dev(mg.coarseFactor \ be.host(b)))
        end
        return x
    end
    cheb_smooth!(L, x, b, mg.deg, zeroinit)
    ax = newvec(L)
    r = newvec(L)
    apply!(L, x, ax)
    kcall(be, vec_sub_kernel, b, ax, L.nd, r)
    Lc = mg.levels[k - 1]
    bc = mg.bs[k - 1]
    xc = mg.xs[k - 1]
    kcall(be, vec_zero_kernel, bc, Lc.nd)
    kcall(be, restrict_kernel, r, mg.p1[k], mg.p2[k], L.d_mask, L.nd, bc)
    # the coarse right-hand side is zero on the fixed dofs of the coarse level
    kcall(be, vec_mul_kernel, bc, Lc.d_mask, Lc.nd, bc)
    vcycle!(mg, k - 1, xc, bc; zeroinit = true)
    kcall(be, prolong_add_kernel, xc, mg.p1[k], mg.p2[k], L.d_mask, L.nd, x)
    cheb_smooth!(L, x, b, mg.deg, false)
    return x
end

# Solve A x = b on the finest level with conjugate gradients, preconditioned by one V-cycle.
function mg_pcg!(mg::Multigrid, x, b; tol::Float64 = 1e-10, maxit::Int = 100)
    k = length(mg.levels)
    L = mg.levels[k]
    precond! = (z, r) -> vcycle!(mg, k, z, r; zeroinit = true)
    return pcg!(L, x, b, precond!; tol = tol, maxit = maxit)
end

# Geometric mean of the residual reduction of a history: the convergence factor.
function conv_factor(hist::Vector{Float64})
    length(hist) < 2 && return 0.0
    return (hist[end] / hist[1])^(1 / (length(hist) - 1))
end
